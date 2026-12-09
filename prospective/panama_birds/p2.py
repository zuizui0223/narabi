"""P2 fixed counts and matched spatial-temporal comparisons. Run only on pinned P1 input."""
import argparse, collections, functools, hashlib, itertools, json, math, pathlib
import numpy as np
from scipy.stats import hypergeom
from scipy.special import expit
from scipy.optimize import minimize
from p1 import read, cells, pair_index, valid, metrics, holm, ref, O,V,S,J,T
N=4999
@functools.lru_cache(None)
def pmf(n,h,m):
    assert n>=m and 0<=h<=n
    p=hypergeom.pmf(np.arange(m+1),n,h,m)
    assert abs(p.sum()-1)<1e-12
    return p
def matrices(c,m):
    # P(X>Y)-P(X<Y), probability of non-tie, and first/second moment of abs(log-odds gap).
    k=np.arange(m+1);D=np.sign(k[:,None]-k[None,:]);Q=np.abs(D)
    logit=np.log((k+.5)/(m-k+.5));G=np.abs(logit[:,None]-logit[None,:])
    pp=np.asarray([[pmf(int(z["n"][o]),int(z["upper"][o]),m) for z in c] for o in range(2)])
    out=[pp@M@pp.transpose(0,2,1) for M in (D,Q,G,G**2)]
    for a in out:assert np.isfinite(a).all()
    assert max(np.max(np.abs(out[0]+out[0].transpose(0,2,1))),np.max(np.abs(out[1]-out[1].transpose(0,2,1))))<1e-12
    return out
def evalA(D,Q,ix,w):
    a,b,c,d=ix.T;d1=D[:,a,b];d2=D[:,c,d];q1=Q[:,a,b];q2=Q[:,c,d]
    prod=np.sum(d1*d2*w,axis=1);nt=np.sum(q1*q2*w,axis=1)
    cp=float(np.sum((d1[0]*d2[1]+d1[1]*d2[0])*w)/2);cn=float(np.sum((q1[0]*q2[1]+q1[1]*q2[0])*w)/2)
    return dict(rank=(.5+.5*prod).tolist(),mean_rank=float(.5+.5*prod.mean()),cross=.5+.5*cp,non_tie=nt.tolist(),cross_non_tie=cn,conditional_rank=[float(.5+.5*p/q) if q>0 else None for p,q in zip(prod,nt)],conditional_cross=.5+.5*cp/cn if cn>0 else None)
def rarefy_arm(c,ix,w,m,seed):
    D,Q,_,_=matrices(c,m);o=evalA(D,Q,ix,w)
    a,b,j,k=ix.T;rng=np.random.default_rng(seed);groups=collections.defaultdict(list);gg=collections.defaultdict(list)
    for i,z in enumerate(c):
        groups[z["site"]].append(i);gg[z["site"],z["genus"]].append(i)
    vals={"rank":[],"genus":[],"cross":[]}
    for name,gr in [("rank",groups),("genus",gg)]:
        for start in range(0,N,64):
            n=min(N-start,64);ids=np.tile(np.arange(len(c)),(n,1))
            for g in gr.values():
                if len(g)>1:ids[:,g]=np.asarray(g)[np.argsort(rng.random((n,len(g))),axis=1)]
            x=D[:,ids[:,a],ids[:,b]];y=D[:,ids[:,j],ids[:,k]]
            vals[name].extend((.5+.5*np.sum(x*y*w,axis=-1).mean(axis=0)).tolist())
            if name=="rank":vals["cross"].extend((.5+.25*np.sum((x[0]*y[1]+x[1]*y[0])*w,axis=-1)).tolist())
    refs={k:ref(o["cross"] if k=="cross" else o["mean_rank"],v) for k,v in vals.items()}
    # Enumerate one representative comparison directly, independent of matrix multiplication.
    a,b,j,k=ix[0]
    checks=0;err=0
    for i,l in [(a,b),(j,k)]:
        for v in range(2):
            p,q=[pmf(int(c[k]["n"][v]),int(c[k]["upper"][v]),m) for k in (i,l)]
            expected=sum(p[x]*q[y]*int(np.sign(x-y)) for x in range(m+1) for y in range(m+1))
            err=max(err,abs(expected-D[v,i,l]));checks+=1
    assert err<1e-12
    return dict(m=m,**o,references=refs,holm=holm({k:v["p"] for k,v in refs.items()}),genus_movable=sum(len(v) for v in gg.values() if len(v)>1),readback=dict(checks=checks,max_error=err))
def gap_values(H,n,ix,w):
    f=np.minimum(n,30)/n
    y=np.log((H*f+.5)/((n-H)*f+.5))
    a,b,c,d=ix.T
    return np.sum((np.abs(y[...,a]-y[...,b])-np.abs(y[...,c]-y[...,d]))**2*w,axis=-1)
def count_null(c,ix,w,seed,weak=False):
    rng=np.random.default_rng(seed);species=sorted({z["taxon"] for z in c});sites=sorted({z["site"] for z in c})
    X=np.asarray([[1]+[int(z["taxon"]==s) for s in species]+[int(z["site"]==s) for s in sites] for z in c],float)
    gr=collections.defaultdict(list)
    for i,z in enumerate(c):gr[z["taxon"]].append(i)
    out={}
    for o in range(2):
        n=np.asarray([z["n"][o] for z in c],int);h=np.asarray([z["upper"][o] for z in c],int)
        obs=float(gap_values(h,n,ix,w))
        # Exact conditional distribution of independent Bernoulli records given species total.
        sim=np.zeros((N,len(c)),int)
        for ids in gr.values():
            total=int(n[ids].sum());rem=np.full(N,int(h[ids].sum()),int)
            for i in ids[:-1]:
                sim[:,i]=rng.hypergeometric(rem,total-rem,int(n[i]));rem-=sim[:,i];total-=int(n[i])
            sim[:,ids[-1]]=rem
            assert np.all(sim[:,ids].sum(axis=1)==h[ids].sum())
        assert np.all((sim>=0)&(sim<=n))
        def gref(x):
            r=ref(obs,x);r["ratio"]=obs/r["mean"];return r
        out["conditional"+str(o)]=gref(gap_values(sim,n,ix,w))
        for lam in ([1.,.1] if weak else [1.]):
            penalty=np.r_[0.,np.full(X.shape[1]-1,lam)]
            def fun(b):
                eta=X@b
                return float(np.sum(n*np.logaddexp(0,eta)-h*eta)+.5*np.sum(penalty*b*b)),X.T@(n*expit(eta)-h)+penalty*b
            b=minimize(fun,np.zeros(X.shape[1]),jac=True,method="L-BFGS-B",options={"ftol":1e-13,"gtol":1e-8,"maxiter":2000})
            grad=float(np.max(np.abs(fun(b.x)[1])));assert b.success and grad<1e-4,(b.message,grad)
            p=expit(X@b.x);sim=rng.binomial(n,p,size=(N,len(c)))
            rr=gref(gap_values(sim,n,ix,w));rr.update(fit_gradient=grad,penalty=lam,p_range=[float(p.min()),float(p.max())])
            out[f"additive_{lam:g}_{o}"]=rr
    adj=holm({k:v["p"] for k,v in out.items() if not k.startswith("additive_0.1")})
    return dict(references=out,holm=adj)
def arm(d,old,key,low,high,m,seed,gaps=True):
    c=cells(d,low,high,m,30);ix,w,led,sup=pair_index(c)
    z=dict(cells=len(c),support=sup,scored=valid(sup))
    if not valid(sup):return z
    y=np.array([x["y"] for x in c]).T
    r,x,g,_,_=metrics(y,ix,w)
    r0=old["arms"][key]
    assert sup==r0["support"] and len(c)==r0["cells"]
    err=max(abs(r.mean()-r0["mean_rank"]),abs(x-r0["cross"]),np.max(np.abs(g-r0["gap"])))
    assert err<1e-11,(key,err)
    z.update(old_reproduced_error=float(err),original_rank=r.tolist(),original_cross=float(x),old_gap=g.tolist(),old_normal_gap_ratio=[r0["references"]["gap0"]["ratio"],r0["references"]["gap1"]["ratio"]],equal_count=rarefy_arm(c,ix,w,m,seed))
    if gaps:z["count_gap"]=count_null(c,ix,w,seed+100,key=="primary")
    return z
def scale(d,low,high,m):
    x=d[d[V].isin(low+high)].copy();x["h"]=x[V].isin(high).astype(int)
    g=x.groupby([S,J,T,O]).h.agg(["size","sum"]).reset_index()
    tax=set();spair=set();led=[];support_pairs=set();splits=set();checks=0;err=0.
    for omit in range(1,6):
        vv=sorted(set(range(1,6))-{omit})
        for b in vv[1:]:
            hs=[(vv[0],b),tuple(j for j in vv if j not in (vv[0],b))]
            ro=[]
            for half in hs:
                c=cells(d[d[J].isin(half)],low,high,m,30)
                # Counts before scoring; both observers retained by cells().
                maps=collections.defaultdict(dict)
                for z in c:maps[z["site"]][z["taxon"]]=z
                ro.append(maps)
            for s,t in itertools.combinations(range(1,13),2):
                ss=sorted(set(ro[0][s])&set(ro[1][s])&set(ro[0][t])&set(ro[1][t]))
                if len(ss)<2:continue
                # order: site s half0, site s half1, site t half0, site t half1.
                cc=[ro[h][site][sp] for site in (s,t) for h in (0,1) for sp in ss]
                D,Q,G,G2=matrices(cc,m);n=len(ss);a,b=np.triu_indices(n,1)
                # context-specific expected sign and moments for identical pairs
                A=np.asarray([D[:,a+i*n,b+i*n] for i in range(4)])
                B=np.asarray([Q[:,a+i*n,b+i*n] for i in range(4)])
                C=np.asarray([G[:,a+i*n,b+i*n] for i in range(4)])
                E=np.asarray([G2[:,a+i*n,b+i*n] for i in range(4)])
                raw=np.array([z["raw"] for z in cc]).T
                F=np.asarray([np.sign(raw[:,a+i*n]-raw[:,b+i*n]) for i in range(4)])
                def ax(edges):
                    v=[(A[i]*A[j],B[i]*B[j],E[i]+E[j]-2*C[i]*C[j],F[i]*F[j]) for i,j in edges]
                    z=np.mean(v,axis=0) # stat × obs × pair
                    return dict(sign=float(z[0].mean()),non_tie=float(z[1].mean()),gap=float(z[2].mean()),raw_rank=float(.5+.5*z[3].mean()),by_observer_rank=(.5+.5*z[0].mean(axis=-1)).tolist(),by_observer_gap=z[2].mean(axis=-1).tolist())
                spatial=ax([(0,2),(1,3)]);temporal=ax([(0,1),(2,3)])
                # Direct first moment check for first pair, observer 0 in each context.
                for i in range(4):
                    u,v=cc[i*n+a[0]],cc[i*n+b[0]]
                    p=pmf(u["n"][0],u["upper"][0],m);q=pmf(v["n"][0],v["upper"][0],m)
                    direct=sum(p[k]*q[l]*int(np.sign(k-l)) for k in range(m+1) for l in range(m+1))
                    err=max(err,abs(direct-A[i,0,0]));checks+=1
                tax.update(ss);spair.update(itertools.combinations(ss,2));support_pairs.add((s,t));splits.add((omit,hs[0],hs[1]))
                led.append(dict(site_a=s,site_b=t,omit=omit,halves=[list(h) for h in hs],n_pairs=len(a),taxa=ss,spatial=spatial,temporal=temporal))
    assert err<1e-12
    support=dict(comparisons=sum(z["n_pairs"] for z in led),site_pairs=len(support_pairs),splits=len(splits),taxa=len(tax),unique_species_pairs=len(spair),blocks=len(led))
    def agg(records):
        gr=collections.defaultdict(list)
        for z in records:gr[z["site_a"],z["site_b"]].append(z)
        if not gr:return None
        taxa={t for z in records for t in z["taxa"]};sp={(z["omit"],tuple(z["halves"][0]),tuple(z["halves"][1])) for z in records}
        if len(taxa)<5 or len(gr)<3 or len(sp)<3:return dict(scored=False,taxa=len(taxa),site_pairs=len(gr),splits=len(sp))
        out={}
        for k in ("spatial","temporal"):
            p={a:np.mean([np.mean([z[k][a] for z in v],axis=0) for v in gr.values()],axis=0) for a in ("sign","non_tie","gap","raw_rank","by_observer_rank","by_observer_gap")}
            out[k]=dict(rank=float(.5+.5*p["sign"]),conditional_rank=float(.5+.5*p["sign"]/p["non_tie"]) if p["non_tie"]>0 else None,non_tie=float(p["non_tie"]),gap=float(p["gap"]),raw_rank=float(p["raw_rank"]),by_observer_rank=p["by_observer_rank"].tolist(),by_observer_gap=p["by_observer_gap"].tolist())
        return dict(scored=True,taxa=len(taxa),site_pairs=len(gr),splits=len(sp),**out,rank_difference=out["spatial"]["rank"]-out["temporal"]["rank"],gap_difference=out["spatial"]["gap"]-out["temporal"]["gap"],raw_difference=out["spatial"]["raw_rank"]-out["temporal"]["raw_rank"])
    result=agg(led)
    return dict(m=m,low=low,high=high,support=support,estimate=result,leave_site=[dict(omit=i,estimate=agg([z for z in led if i not in (z["site_a"],z["site_b"])])) for i in range(1,13)],leave_omitted_index_group=[dict(omit=i,estimate=agg([z for z in led if z["omit"]!=i])) for i in range(1,6)],readback=dict(checks=checks,max_error=err),ledger=led)
def main():
    p=argparse.ArgumentParser();p.add_argument("source",type=pathlib.Path);p.add_argument("prior",type=pathlib.Path);p.add_argument("output",type=pathlib.Path);args=p.parse_args()
    d,audit=read(args.source);b=args.prior.read_bytes();assert hashlib.sha256(b).hexdigest()=="e46fe525c75362c485cc2f5767bc8d27bb30a691e4be8eb638955dda6b0b738e";old=json.loads(b)
    cfg=[("primary",[1,2],[4,5],5),("min10",[1,2],[4,5],10),("middle_upper",[1,2],[3,4,5],5),("middle_lower",[1,2,3],[4,5],5)]
    counts={k:arm(d,old,k,l,h,m,20261209+i,k!="min10") for i,(k,l,h,m) in enumerate(cfg)}
    scales={f"{k}_m{m}":scale(d,l,h,m) for k,l,h,_ in cfg if k!="min10" for m in (3,5)}
    assert scales["primary_m3"]["support"]["comparisons"]==6867 and scales["primary_m5"]["support"]["comparisons"]==360
    out=dict(audit=audit,simulations=N,count_arms=counts,scale_arms=scales)
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("P2_SUMMARY "+json.dumps(dict(audit=audit,count_arms=counts,scale_arms={k:{a:b for a,b in v.items() if a!="ledger"} for k,v in scales.items()}),allow_nan=False))
    print("P2_RESULT_SHA256 "+hashlib.sha256(args.output.read_bytes()).hexdigest())
if __name__=="__main__":main()
