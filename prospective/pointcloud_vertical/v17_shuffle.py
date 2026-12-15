"""Fixed-endpoint step-order sensitivity analysis for V15 distances."""
import numpy as np
from v15_move import load,quantiles,distances

def regular(d,ii):
    valid=(d.dt[ii]>=25)&(d.dt[ii]<=35)
    new=d.start[ii].copy()
    new[0]=True
    new|=~valid
    new[1:]|=~valid[:-1]
    return valid,np.cumsum(new)

def shuffle(d,ii,L,bounded,rng,R):
    y=d.delta[ii]
    cell=d.cell[ii]
    regular_step,seg=regular(d,ii)
    lo=min(d.z[ii].min(),d.end[ii].min())
    hi=max(d.z[ii].max(),d.end[ii].max())
    Y=np.repeat(y[:,None],R,axis=1)
    P=np.repeat(d.end[ii,None],R,axis=1)
    rejected=np.zeros(R,int)
    for s in np.unique(seg[regular_step]):
        ix=np.flatnonzero(seg==s)
        for start in range(0,len(ix),L):
            jj=ix[start:start+L]
            if len(jj)<2:continue
            rows=ii[jj]
            assert np.all(np.diff(rows)==1)
            keys=3*cell[jj]+np.sign(y[jj]).astype(int)
            for key in np.unique(keys):
                g=jj[keys==key]
                if len(g)<2:continue
                perm=rng.random((len(g),R)).argsort(axis=0)
                Y[g]=y[g[perm]]
            proposed=d.z[rows[0]]+np.cumsum(Y[jj],axis=0)
            assert np.max(abs(proposed[-1]-d.end[rows[-1]]))<1e-7
            if bounded:
                bad=(proposed.min(0)<lo-1e-8)|(proposed.max(0)>hi+1e-8)
                rejected+=bad*len(jj)
                if bad.any():
                    Y[np.ix_(jj,bad)]=y[jj,None]
                    proposed[:,bad]=d.end[rows,None]
            proposed[-1]=d.end[rows[-1]]
            P[jj]=proposed
    assert np.all(np.sign(Y)==np.sign(y)[:,None])
    assert np.allclose(abs(Y).sum(0),abs(y).sum(),atol=1e-7,rtol=0)
    if bounded:assert P.min()>=lo-1e-7 and P.max()<=hi+1e-7
    return P,Y,rejected

def correlation(d,ii,Y):
    v,seg=regular(d,ii)
    mag=np.log1p(abs(Y))
    out=[]
    for k in (2,5,10):
        j=np.flatnonzero(v[k:]&(seg[k:]==seg[:-k]))
        x=mag[j];y=mag[j+k]
        x-=x.mean(0);y-=y.mean(0)
        out.append((x*y).sum(0)/np.sqrt((x*x).sum(0)*(y*y).sum(0)))
    return np.array(out)

def summarize(d,L=0,bounded=True,R=1000):
    rng=np.random.default_rng(20261216)
    rec={};corr={};changed=0;rejected=0
    for sid in np.unique(d.s[d.repeat]):
        ii=np.flatnonzero(d.s==sid)
        b=d.tag[ii[0]]
        if L==0:P,Y=d.end[ii,None],d.delta[ii,None]
        else:
            P,Y,rj=shuffle(d,ii,L,bounded,rng,R)
            changed=changed+(abs(Y-d.delta[ii,None])>1e-9).sum(0)
            rejected=rejected+rj
        rec[b,int(sid)]=quantiles(P,d.dt[ii])
        corr.setdefault(b,[]).append(correlation(d,ii,Y))
    out=distances(rec)
    for k,x in zip(['lag2','lag5','lag10'],np.mean([np.mean(c,axis=0) for c in corr.values()],axis=0)):
        out[k]=x
    if not L:return {k:x.item() for k,x in out.items()}
    out.update(moved=changed/d.repeat.sum(),rejected=rejected/d.repeat.sum())
    summary={k:np.quantile(x,[.025,.5,.975]) for k,x in out.items()}
    summary['deletion']={}
    for b in corr:
        tt=distances({k:v for k,v in rec.items() if k[0]!=b})['T']
        summary['deletion'][b]=np.quantile(tt,[.025,.5,.975])
    return summary

def main():
    from v17_input import save17
    from pathlib import Path
    import json
    d=load()
    ref=json.loads(Path(__file__).with_name('V15_result.json').read_text())
    obs=summarize(d)
    assert d.sha==ref['sha'] and d.repeat.sum()==9514
    for k,v in ref['sims']['observed'].items():assert abs(v-obs[k])<1e-8
    out=dict(sha=d.sha,reps=1000,observed=obs,observed_deletion=ref['deletions'])
    for L,bound in [(20,True),(10,True),(40,True),(20,False)]:
        tag=('bounded' if bound else 'free')+str(L)
        out[tag]=summarize(d,L,bound)
        print('completed',tag,flush=True)
    save17(out,'V17_shuffle.json')
if __name__=='__main__':main()
