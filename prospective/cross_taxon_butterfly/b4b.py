import pathlib,hashlib,json,collections,itertools,math
import numpy as np,openpyxl
N=4999
p=pathlib.Path('intake/17294046/Zelondo.xlsx')
assert hashlib.sha256(p.read_bytes()).hexdigest()=='9c7ed71c8eb1b3aef9ccf967f52b963bb8272f6cecdf1d92c80519a499b6852e'
w=openpyxl.load_workbook(p,read_only=True,data_only=True)
it=w['Total'].iter_rows(min_col=1,max_col=18,values_only=True);h=next(it)
def norm(x):return ' '.join(str(x).strip().split()) if x is not None else ''
rows=[tuple(norm(x) for x in r) for r in it if any(x is not None for x in r)]
assert len(rows)==7046 and all(r[15].lower()=='trampa' and r[9].lower() in ('dosel','sotobosque') and r[14].lower() in ('wet','dry') and r[16].lower() in ('banana','shrimp') for r in rows)
sites=sorted({r[17] for r in rows})
assert len(sites)==3
def getcounts(bait,unit):
    rr=[r for r in rows if bait=='pooled' or r[16].lower()==bait]
    if unit=='incidence':
        r=set((x[17],x[3],x[14].lower(),x[9].lower(),x[7],x[8],x[10],x[11],x[12],x[16].lower()) for x in rr)
        return collections.Counter(x[:4] for x in r)
    return collections.Counter((r[17],r[3],r[14].lower(),r[9].lower()) for r in rr)
def statistic(q,ix,W):
    i,j,k,l=ix.T
    a=q[:,i,:]-q[:,j,:];b=q[:,k,:]-q[:,l,:]
    prod=a*b
    return (np.where(abs(prod)<=1e-12,.5,prod>0)*W[None,:,None]).sum(axis=1),(((abs(a)-abs(b))**2)*W[None,:,None]).sum(axis=1)
def smooth(h,n,cap):
    sc=np.minimum(n,cap)/n
    H=h*sc+.5;L=(n-h)*sc+.5
    return np.log(H/L),1/H+1/L
def st(obs,v):
    v=np.asarray(v)
    return dict(obs=float(obs),null=float(v.mean()),p=float((1+np.sum(v>=obs-1e-12))/(N+1)),null95=np.quantile(v,[.025,.975]).tolist())
def run(bait,unit,cut,cap,seed):
    c=getcounts(bait,unit)
    rr=[]
    for a,s in sorted({(a,s) for a,s,t,l in c}):
        v=[[c[a,s,t,l] for l in ('sotobosque','dosel')] for t in ('wet','dry')]
        if min(map(sum,v))>=cut:rr.append((a,s,v))
    by=collections.defaultdict(dict)
    for i,(a,s,v) in enumerate(rr):by[a][s]=i
    ix=[];led=[];rpt=set();pairs=set()
    for a,b in itertools.combinations(sorted(by),2):
        common=sorted(by[a].keys()&by[b].keys())
        pp=list(itertools.combinations(common,2))
        if not pp:continue
        start=len(ix)
        ix.extend((by[a][s],by[a][t],by[b][s],by[b][t]) for s,t in pp)
        led.append((a,b,common,start,len(ix)));rpt.update(common);pairs.update(pp)
    out=dict(bait=bait,unit=unit,cut=cut,cap=cap if math.isfinite(cap) else None,rows=len(rr),shared_taxa=len(rpt),contexts=len(led),comparisons=len(ix),unique_pairs=len(pairs),support=[dict(a=a,b=b,shared=len(s),pairs=d-k) for a,b,s,k,d in led])
    # Separate within-site temporal ordering, descriptive and label-permutation by site.
    if rr:
        vv=np.array([x[2] for x in rr],dtype=int);n=vv.sum(axis=2);high=vv[:,:,1]
        y,var=smooth(high,n,cap);q=high/n
        rng=np.random.default_rng(seed)
        ts=[];nulls=[];rnulls=[]
        for a,gg in sorted(by.items()):
            ids=np.array(list(gg.values()))
            if len(ids)<5:continue
            i,j=np.triu_indices(len(ids),1)
            def temp(x,z):
                pr=(x[:,i]-x[:,j])*(z[:,i]-z[:,j])
                return np.where(abs(pr)<=1e-12,.5,pr>0).mean(axis=1)
            u=y[ids];v=q[ids]
            ob=float(temp(u[:,0][None,:],u[:,1][None,:])[0]);ro=float(temp(v[:,0][None,:],v[:,1][None,:])[0])
            sim=[];simr=[]
            for start in range(0,N,128):
                k=min(128,N-start);perm=np.argsort(rng.random((k,len(ids))),axis=1)
                sim.extend(temp(np.tile(u[:,0],(k,1)),u[perm,1]))
                simr.extend(temp(np.tile(v[:,0],(k,1)),v[perm,1]))
            ts.append(dict(site=a,species=len(ids),pairs=len(i),rank=ob,raw_rank=ro,p=st(ob,sim)['p'],raw_p=st(ro,simr)['p']))
            nulls.append(sim);rnulls.append(simr)
        out['within_site_temporal']={'ledger':ts}
        if len(ts)>=3:
            out['within_site_temporal'].update(rank=st(np.mean([x['rank'] for x in ts]),np.mean(nulls,axis=0)),raw_rank=st(np.mean([x['raw_rank'] for x in ts]),np.mean(rnulls,axis=0)))
    if len(led)<3 or len(rpt)<5 or len(ix)<20:
        out['stop']='insufficient matched support';return out
    # Only matched species-site cells used in geographic comparisons.
    used=sorted(set(np.array(ix).ravel().tolist()));remap={v:k for k,v in enumerate(used)}
    ix=np.array([[remap[v] for v in row] for row in ix],dtype=int);rr=[rr[x] for x in used]
    vv=np.array([x[2] for x in rr],dtype=int);n=vv.sum(axis=2);high=vv[:,:,1]
    y,var=smooth(high,n,cap);q=high/n
    W=np.concatenate([np.repeat(1/(d-k)/len(led),d-k) for a,b,s,k,d in led])
    obs,gg=statistic(y[None,:,:],ix,W);ro,rgap=statistic(q[None,:,:],ix,W)
    obs=obs[0];ro=ro[0];gg=gg[0];rgap=rgap[0]
    detail=[]
    for a,b,s,k,d in led:
        r,g=statistic(y[None,:,:],ix[k:d],np.repeat(1/(d-k),d-k));r0,_=statistic(q[None,:,:],ix[k:d],np.repeat(1/(d-k),d-k))
        detail.append(dict(a=a,b=b,shared=len(s),pairs=d-k,rank=r[0].tolist(),raw_rank=r0[0].tolist(),gap=g[0].tolist()))
    X=np.column_stack([np.repeat(np.eye(len(rr)),2,axis=0)]+[np.array([int(r[0]==a and t==1) for r in rr for t in (0,1)]) for a in sites])
    sw=1/np.sqrt(var.ravel());mu=(X@np.linalg.lstsq(X*sw[:,None],y.ravel()*sw,rcond=None)[0]).reshape(len(rr),2)
    rng=np.random.default_rng(seed+1000);rn=[];rawrn=[];an=[];ggn=[];gcount=[]
    totalh=high.sum(axis=1);totn=n.sum(axis=1)
    for start in range(0,N,64):
        k=min(64,N-start)
        dh=rng.hypergeometric(totalh,totn-totalh,n[:,1],size=(k,len(rr)))
        hh=np.stack([totalh-dh,dh],axis=2)
        sim,_=smooth(hh,n[None,:,:],cap)
        r,g=statistic(sim,ix,W);r0,_=statistic(hh/n[None,:,:],ix,W)
        rn.extend(r[:,1]-r[:,0]);rawrn.extend(r0[:,1]-r0[:,0]);gcount.extend(g[:,0]-g[:,1])
        sim=mu[None,:,:]+rng.normal(size=(k,len(rr),2))*np.sqrt(var)[None,:,:]
        r,g=statistic(sim,ix,W);an.extend(r[:,1]-r[:,0]);ggn.extend(g[:,0]-g[:,1])
    tests={'count_rank':st(obs[1]-obs[0],rn),'count_raw':st(ro[1]-ro[0],rawrn),'additive_rank':st(obs[1]-obs[0],an)}
    last=0
    for j,k in enumerate(sorted(tests,key=lambda k:tests[k]['p'])):
        last=max(last,min(1,(len(tests)-j)*tests[k]['p']));tests[k]['holm']=last
    out.update(rank=obs.tolist(),raw_rank=ro.tolist(),delta_rank=float(obs[1]-obs[0]),delta_raw=float(ro[1]-ro[0]),gap_mse=gg.tolist(),raw_gap_mse=rgap.tolist(),tests=tests,gap_contrast_count=st(gg[0]-gg[1],gcount),gap_contrast_additive=st(gg[0]-gg[1],ggn),ledger=detail,matched_cells=len(rr))
    return out
out={}
specs=[('pooled','capture',5,30),('banana','capture',5,30),('shrimp','capture',5,30),('pooled','incidence',5,30),('pooled','capture',10,30),('pooled','capture',5,np.inf)]
for j,(b,u,c,cap) in enumerate(specs):
    key=f'{b}_{u}_{c}_'+('30' if cap==30 else 'inf');out[key]=run(b,u,c,cap,120851+j)
    print('RESULT',key,json.dumps(out[key]),flush=True)
pathlib.Path('b4b_results.json').write_text(json.dumps(out,indent=2,allow_nan=False))
