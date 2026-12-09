"""P1 code-conditional paired-observer rank/gap. Frozen design in P1_PROTOCOL.md."""
import argparse, collections, hashlib, itertools, json, math, pathlib
import numpy as np
import pandas as pd
HASH="715a4ff20f8960d8a6717eb684fc5554cc57f4736ce9aa02e6a79741d2e84b2b"
N=4999
O="Canopy1 Ground0"; V="V Dist"; S="Tree Number"; J="Survey number"; T="taxon"
def read(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==HASH
    d=pd.read_csv(path,encoding="utf-8-sig")
    assert len(d)==9613 and d.shape[1]==16 and not d.isna().any().any()
    assert d.duplicated().sum()==1398 and set(d[V])==set(range(1,6)) and set(d[O])=={0,1}
    d[T]=d.Genus+" "+d.Species
    assert d[T].nunique()==145 and d.Family.nunique()==33
    assert d.groupby(T).Genus.nunique().max()==1
    assert d.groupby([S,J])[O].nunique().eq(2).all() and d.groupby(S)[J].nunique().eq(5).all()
    assert d[S].nunique()==12 and d.groupby([S,J]).ngroups==60
    maxcount=int(d.groupby([S,J,T,O]).size().unstack(fill_value=0).max(axis=1).sum())
    assert maxcount==6223
    return d,dict(raw_rows=len(d),distinct_rows=int(len(d.drop_duplicates())),taxa=int(d[T].nunique()),families=int(d.Family.nunique()),sites=12,surveys=60,max_observer_count=maxcount,code_counts={str(k):int(v) for k,v in d[V].value_counts().items()})
def cells(d,low,high,cut,cap):
    x=d[d[V].isin(low+high)].copy();x["upper"]=x[V].isin(high).astype(int)
    g=x.groupby([S,T,O]).upper.agg(["size","sum"])
    c=[]
    for (s,t),a in g.groupby(level=[0,1]):
        if len(a)!=2 or a["size"].min()<cut:continue
        a=a.droplevel([0,1]).sort_index()
        n=a["size"].to_numpy();h=a["sum"].to_numpy();l=n-h
        f=np.minimum(n,cap)/n;H=.5+h*f;L=.5+l*f
        c.append(dict(site=int(s),taxon=t,genus=t.split()[0],low=l.astype(int).tolist(),upper=h.astype(int).tolist(),n=n.astype(int).tolist(),y=np.log(H/L).tolist(),v=(1/H+1/L).tolist(),raw=(h/n).tolist()))
    return c
def pair_index(c,omit=None):
    p=collections.defaultdict(dict)
    for i,z in enumerate(c):
        if z["site"]!=omit:p[z["site"]][z["taxon"]]=i
    idx=[];w=[];led=[];species=set();pairs=set()
    for a,b in itertools.combinations(sorted(p),2):
        ss=sorted(set(p[a])&set(p[b]))
        if len(ss)<2:continue
        pp=list(itertools.combinations(ss,2));start=len(idx)
        for s,t in pp:
            idx.append([p[a][s],p[a][t],p[b][s],p[b][t]]);w.append(1/len(pp));species.update((s,t));pairs.add((s,t))
        led.append(dict(a=a,b=b,shared=len(ss),n=len(pp),start=start,end=len(idx)))
    ix=np.array(idx,dtype=int).reshape(-1,4);w=np.array(w,dtype=float)
    if led:w/=len(led)
    return ix,w,led,dict(context_pairs=len(led),comparisons=len(idx),unique_species_pairs=len(pairs),participating_taxa=len(species),contributing_sites=len({z[k] for z in led for k in ("a","b")}))
def valid(s):return s["context_pairs"]>=3 and s["participating_taxa"]>=5
def rank(a,b,w):
    z=a*b
    return np.sum(np.where(np.abs(z)<=1e-12,.5,(z>0).astype(float))*w,axis=-1)
def metrics(y,ix,w):
    # y shape (..., 2, cells). Outputs (..., two observers) and (..., cross rank).
    a=y[...,ix[:,0]]-y[...,ix[:,1]];b=y[...,ix[:,2]]-y[...,ix[:,3]]
    rr=rank(a,b,w);cross=(rank(a[...,0,:],b[...,1,:],w)+rank(a[...,1,:],b[...,0,:],w))/2
    gap=np.sum((np.abs(a)-np.abs(b))**2*w,axis=-1)
    signed=np.sum((a-b)**2*w,axis=-1)
    ties=np.sum((np.abs(a*b)<=1e-12)*w,axis=-1)
    return rr,cross,gap,signed,ties
def ref(o,z):
    z=np.asarray(z)
    return dict(obs=float(o),mean=float(z.mean()),p=float((1+np.sum(z>=o-1e-12))/(len(z)+1)),central95=[float(x) for x in np.quantile(z,[.025,.975])])
def holm(d):
    last=0;out={}
    for i,k in enumerate(sorted(d,key=d.get)):
        last=max(last,min(1,(len(d)-i)*d[k]));out[k]=last
    return out
def obs_only(c):
    ix,w,led,sup=pair_index(c)
    if not valid(sup):return dict(scored=False,cells=len(c),support=sup)
    y=np.array([z["y"] for z in c]).T
    r,x,g,sg,t=metrics(y,ix,w)
    return dict(scored=True,cells=len(c),support=sup,rank=r.tolist(),mean_rank=float(r.mean()),cross=float(x),gap=g.tolist())
def arm(d,low,high,cut,cap,seed,deletions=False):
    c=cells(d,low,high,cut,cap);ix,w,led,sup=pair_index(c)
    res=dict(low=low,high=high,cut=cut,cap=None if math.isinf(cap) else cap,cells=len(c),support=sup,scored=valid(sup))
    if not valid(sup):return res
    y=np.array([z["y"] for z in c]).T;v=np.array([z["v"] for z in c]).T
    raw=np.array([z["raw"] for z in c]).T
    r,x,g,sg,t=metrics(y,ix,w);rr,rx,_,_,rt=metrics(raw,ix,w)
    species=sorted({z["taxon"] for z in c});sites=sorted({z["site"] for z in c})
    X=np.asarray([[int(z["taxon"]==s) for s in species]+[int(z["site"]==s) for s in sites] for z in c],float)
    mu=[];wls=[]
    for o in (0,1):
        coef=np.linalg.lstsq(X/np.sqrt(v[o])[:,None],y[o]/np.sqrt(v[o]),rcond=None)[0]
        m=X@coef;mu.append(m);wls.append(float(np.max(np.abs(X.T@((y[o]-m)/v[o])))))
    assert max(wls)<1e-8
    mu=np.asarray(mu)
    rng=np.random.default_rng(seed);global_groups=collections.defaultdict(list);genus_groups=collections.defaultdict(list)
    for i,z in enumerate(c):
        global_groups[z["site"]].append(i);genus_groups[z["site"],z["genus"]].append(i)
    null={"rank":[],"genus":[],"cross":[],"gap0":[],"gap1":[]}
    for start in range(0,N,64):
        n=min(64,N-start)
        for k,groups in [("rank",global_groups),("genus",genus_groups)]:
            ids=np.tile(np.arange(len(c)),(n,1))
            for j in groups.values():
                if len(j)>1:ids[:,j]=np.asarray(j)[np.argsort(rng.random((n,len(j))),axis=1)]
            p=y[:,ids].transpose(1,0,2)
            rn,xn,_,_,_=metrics(p,ix,w);null[k].extend(rn.mean(axis=1).tolist())
            if k=="rank":null["cross"].extend(xn.tolist())
        sim=mu[None,:,:]+np.sqrt(v)[None,:,:]*rng.normal(size=(n,2,len(c)))
        _,_,gg,_,_=metrics(sim,ix,w);null["gap0"].extend(gg[:,0].tolist());null["gap1"].extend(gg[:,1].tolist())
    refs={k:ref(o,null[k]) for k,o in [("rank",r.mean()),("genus",r.mean()),("cross",x),("gap0",g[0]),("gap1",g[1])]}
    for k in ("gap0","gap1"):refs[k]["ratio"]=refs[k]["obs"]/refs[k]["mean"]
    ctx=[]
    for z in led:
        i=ix[z["start"]:z["end"]];ww=np.ones(len(i))/len(i)
        a,b,g2,s2,t2=metrics(y,i,ww)
        ctx.append({k:z[k] for k in ("a","b","shared","n")}|dict(rank=a.tolist(),cross=float(b),gap=g2.tolist(),signed=s2.tolist(),ties=t2.tolist()))
    # Scalar reference calculation from original count ledger. No independent biological sampling.
    acc=np.zeros((2,3));xc=0;checks=0
    for ids,weight in zip(ix,w):
        yy=[]
        for i in ids:
            z=c[i];n=np.array(z["n"]);f=np.minimum(n,cap)/n
            yy.append(np.log((.5+np.array(z["upper"])*f)/(.5+np.array(z["low"])*f)))
        a=yy[0]-yy[1];b=yy[2]-yy[3]
        def sgn(a,b):return .5 if abs(a*b)<=1e-12 else float(a*b>0)
        for o in (0,1):acc[o]+=weight*np.array([sgn(a[o],b[o]),(abs(a[o])-abs(b[o]))**2,(a[o]-b[o])**2])
        xc+=weight*(sgn(a[0],b[1])+sgn(a[1],b[0]))/2;checks+=8
    errs=np.r_[np.abs(acc-np.array([r,g,sg]).T).ravel(),abs(xc-x)]
    assert max(errs)<1e-10
    same_site=[]
    for s,ids in sorted(global_groups.items()):
        pp=np.asarray(list(itertools.combinations(ids,2)),dtype=int).reshape(-1,2)
        if len(pp):same_site.append(dict(site=s,rank=float(rank(y[0,pp[:,0]]-y[0,pp[:,1]],y[1,pp[:,0]]-y[1,pp[:,1]],np.ones(len(pp))/len(pp))),pairs=len(pp)))
    diag={}
    same=np.asarray([c[a]["genus"]==c[b]["genus"] for a,b,_,_ in ix])
    for k,mask in [("same_genus",same),("different_genus",~same)]:
        if mask.any():
            a,b,_,_,_=metrics(y,ix[mask],w[mask]/w[mask].sum());diag[k]=dict(n=int(mask.sum()),weight=float(w[mask].sum()),rank=a.tolist(),cross=float(b))
    ages=d.groupby(S)["Forest Age"].first().to_dict()
    for k,choose in [("same_age",lambda z:ages[z["a"]]==ages[z["b"]]),("different_age",lambda z:ages[z["a"]]!=ages[z["b"]])]:
        sub=[z for z in ctx if choose(z)]
        if sub:diag[k]=dict(context_pairs=len(sub),rank=np.mean([z["rank"] for z in sub],axis=0).tolist(),cross=float(np.mean([z["cross"] for z in sub])),gap=np.mean([z["gap"] for z in sub],axis=0).tolist())
    res.update(rank=r.tolist(),mean_rank=float(r.mean()),cross=float(x),raw_rank=rr.tolist(),raw_cross=float(rx),ties=t.tolist(),raw_ties=rt.tolist(),gap=g.tolist(),signed=sg.tolist(),references=refs,holm=holm({k:z["p"] for k,z in refs.items()}),genus_movable_cells=sum(len(j) for j in genus_groups.values() if len(j)>1),same_site_cross_rank=float(np.mean([z["rank"] for z in same_site])),same_site_ledger=same_site,diagnostics=diag,readback=dict(checks=checks,max_error=float(max(errs)),wls_residual=wls),cell_ledger=c,context_ledger=ctx)
    if deletions:
        res["leave_site"]=[dict(omit=int(s),**obs_only([z for z in c if z["site"]!=s])) for s in sites]
        res["leave_survey_index"]=[dict(omit=int(j),**obs_only(cells(d[d[J]!=j],low,high,cut,cap))) for j in sorted(d[J].unique())]
    return res
def main():
    p=argparse.ArgumentParser();p.add_argument("source",type=pathlib.Path);p.add_argument("output",type=pathlib.Path);a=p.parse_args()
    d,audit=read(a.source)
    # Predeclared configurations. Deduplication happens before adding the derived taxon label, which is deterministic.
    cfg=[("primary",d,[1,2],[4,5],5,30),("min10",d,[1,2],[4,5],10,30),("uncapped",d,[1,2],[4,5],5,math.inf),("middle_upper",d,[1,2],[3,4,5],5,30),("middle_lower",d,[1,2,3],[4,5],5,30),("extreme",d,[1],[5],5,30),("exact_dedup",d.drop_duplicates(),[1,2],[4,5],5,30),("heard_code0",d[d["H0 S1 HS2"]==0],[1,2],[4,5],5,30)]
    arms={k:arm(z,low,high,cut,cap,20261209+i,k=="primary") for i,(k,z,low,high,cut,cap) in enumerate(cfg)}
    assert arms["primary"]["cells"]==169 and arms["primary"]["support"]["comparisons"]==2623 and arms["primary"]["support"]["participating_taxa"]==22
    result=dict(audit=audit,source_sha256=HASH,simulations=N,arms=arms)
    a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    summary={k:{a:b for a,b in v.items() if a not in ("cell_ledger","context_ledger","same_site_ledger")} for k,v in arms.items()}
    print("P1_SUMMARY "+json.dumps(dict(audit=audit,arms=summary),allow_nan=False))
    print("P1_RESULT_SHA256 "+hashlib.sha256(a.output.read_bytes()).hexdigest())
if __name__=="__main__":main()
