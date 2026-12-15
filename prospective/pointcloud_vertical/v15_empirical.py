"""Additional donor trajectory diagnostic after inspecting V15. No focal-animal donors."""
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from v15_move import load,distances,quantiles,output,REPS

def kernel(d,b):
    ids=np.flatnonzero(d.tag!=b)
    assert np.all(d.tag[ids]!=b)
    tree=cKDTree(np.column_stack([d.z[ids]/25,np.log(d.dt[ids])/np.log(1.2)]))
    return ids,tree

def draw(d,ii,donors,rng,L,n=REPS):
    ids,tree=donors
    J=np.empty((len(ii),n),dtype=np.int32)
    age=np.zeros(n,int)
    starts=gap=0
    j=np.zeros(n,int)
    for t,i in enumerate(ii):
        if d.start[i]:
            z=np.full(n,d.z[i])
            restart=np.ones(n,bool)
        else:
            assert t>0 and i==ii[t-1]+1
            z=d.end[j]
            j=(j+1)%len(d.z)
            restart=(age>=L)|d.start[j]|(abs(d.dt[j]-d.dt[i])>.2*d.dt[i])
        m=restart.sum()
        if m:
            # Query once per distinct simulated height in this row.
            u,back=np.unique(z[restart],return_inverse=True)
            q=np.column_stack([u/25,np.full(len(u),np.log(d.dt[i])/np.log(1.2))])
            near=tree.query(q,k=25)[1]
            j[restart]=ids[near[back,rng.integers(25,size=m)]]
            starts+=int(m)
            gap+=float(abs(d.z[j[restart]]-z[restart]).sum())
            age[restart]=0
        age+=1
        J[t]=j
    assert (d.tag[J]!=d.tag[ii[0]]).all()
    assert not (d.s[J]==d.s[ii[0]]).any()
    assert J.size<=L*starts
    path=d.end[J]
    bad=int((abs(d.dt[J]-d.dt[ii,None])>.2*d.dt[ii,None]).sum())
    return path,np.array([J.size,starts,gap,bad])

def mae(d,ii,path):
    orig=np.roll(path,1,axis=0)
    mask=d.start[ii]
    orig[mask]=d.z[ii[mask],None]
    return np.mean(abs(path-orig),axis=0)

def average(v):
    return np.mean([np.mean([x for k,x in v.items() if k[0]==b],axis=0) for b in sorted({k[0] for k in v})],axis=0)

def main():
    d=load()
    rng=np.random.default_rng(20261217)
    sims={k:{} for k in [0,1,10,30]}
    ma={k:{} for k in sims}
    diagnostics={L:np.zeros(4) for L in [1,10,30]}
    for b in np.unique(d.tag[d.repeat]):
        donors=kernel(d,b)
        for s in np.unique(d.s[d.tag==b]):
            ii=np.flatnonzero(d.s==s)
            for L in sims:
                if L==0:path=d.end[ii,None]
                else:
                    path,stats=draw(d,ii,donors,rng,L)
                    diagnostics[L]+=stats
                sims[L][b,int(s)]=quantiles(path,d.dt[ii])
                ma[L][b,int(s)]=mae(d,ii,path)
            print('completed',b,s,flush=True)
    res=dict(sha=d.sha,reps=REPS)
    for L,records in sims.items():
        v=distances(records)
        v['mean_abs_step']=average(ma[L])
        row={k:(x[0] if L==0 else np.quantile(x,[.025,.5,.975])) for k,x in v.items()}
        if L:
            n,r,g,bad=diagnostics[L]
            row.update(mean_block=n/r,mean_origin_gap=g/r,interval_outside_20pct=bad/n)
        res[str(L)]=row
    assert abs(res['0']['T']-9.580771417684034)<1e-6
    assert abs(res['0']['mean_abs_step']-33.7006)<.0001
    output(res)
    Path('V15_result.json').rename('V15_empirical.json')

if __name__=='__main__':main()
