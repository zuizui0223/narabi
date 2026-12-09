"""G7: fixed count-boundary versus extra nonlinear trait map; no target fitting."""
import collections as C, hashlib, itertools as I, json, math, pathlib as P, sys
import numpy as np
ROOT=P.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"prospective/taxonomic_rank"))
from g4 import read_arm,features,weights,support,gate,groupset,check,G1HASH
from g5 import complete_rows,train_logistic,categorical,clip,logbern
BASE=ROOT/"prospective/taxonomic_rank"
OUT=ROOT/"results/g7";OUT.mkdir(parents=True,exist_ok=True)
G5HASH="d3a35caaa6abe82ec0d7e5bf7bbd04a08d5a075076dc61914031ffdcbcd92298"
G6HASH="93ad108f3213fae06aa46c5d90d3edf10ab83fc1d0f01df89e053711e037bdc6"
MODELS=("B0","Bq","Bd","Bqd","Bqd_mid","L_equal","L_sep","N_sep","L_joint","N_joint")
CONTRASTS=[("L_equal","Bd"),("L_sep","L_equal"),("N_sep","L_sep"),("L_sep","Bd"),("N_sep","Bd"),("L_joint","B0"),("N_joint","B0"),("N_joint","L_joint"),("L_joint","Bqd_mid"),("N_joint","Bqd_mid"),("L_sep","Bqd_mid"),("N_sep","Bqd_mid")]
delta=np.sign(np.arange(6)[:,None]-np.arange(6)[None,:])
def avg(v,w):return float(np.asarray(v)@w)
def hyper(n,h):
    assert n>=5 and 0<=h<=n
    return np.array([math.comb(h,k)*math.comb(n-h,5-k)/math.comb(n,5) for k in range(6)])
def exact(a,b):
    assert len(a["n"])==len(b["n"])
    pp=[]
    for n,h,m,k in zip(a["n"],a["upper"],b["n"],b["upper"]):
        p=hyper(n,h);q=hyper(m,k);pr=np.outer(p,q)
        pp.append([float(pr[delta<0].sum()),float(pr[delta==0].sum()),float(pr[delta>0].sum())])
    return np.mean(pp,axis=0)
def frac(a):return float(np.mean(np.array(a["upper"])/np.array(a["n"])))
def binpmf(p):
    p=float(clip(p))
    return np.array([math.comb(5,k)*p**k*(1-p)**(5-k) for k in range(6)])
def kernel(pa,pb):
    z=np.outer(binpmf(pa),binpmf(pb));lo=float(z[delta<0].sum());hi=float(z[delta>0].sum())
    assert abs(z.sum()-1)<1e-12 and lo+hi>0
    return [float(clip(lo+hi)),float(clip(hi/(lo+hi)))]
def species_features(r):
    return np.array(r["mid"])+np.array(r["x"])/2,np.array(r["mid"])-np.array(r["x"])/2
def train_species(rr,lam):
    wt=weights(rr);ab=[species_features(r) for r in rr]
    x=np.array([z for a,b in ab for z in (a,b)])
    y=np.array([v for r in rr for v in (r["fa"],r["fb"])])
    w=np.repeat(wt/2,2)
    assert abs(w.sum()-1)<1e-12
    mu=w@x;sd=np.sqrt(w@((x-mu)**2));use=sd>1e-12
    assert use.any()
    def basic(x):return (x[:,use]-mu[use])/sd[use]
    z=basic(x);qm=w@(z*z)
    def linear(x):return basic(x)
    def nonlinear(x):
        z=basic(x)
        return np.column_stack([z,z*z-qm])
    L=train_logistic(linear(x),y,w,lam,True);N=train_logistic(nonlinear(x),y,w,lam,True)
    assert L is not None and N is not None
    return (lambda a:L[0](linear(a))), (lambda a:N[0](nonlinear(a))), dict(gradient=max(L[1],N[1]),fallbacks=int(L[2])+int(N[2]),rows=len(x),train_species=len({r[k] for r in rr for k in ("a","b")}),train_support=support(rr))
def read_training(g,trait,old):
    a=g["arms"]["P1_m5"];r,au=read_arm(a);c=complete_rows(r,features(trait["traits"]["bird"],"bird"))
    assert len(c)==896 and support(c)==old["cohorts"]["P1"]["support"]
    cells={(r["panel"],r["taxon"]):r for r in a["counts"]}
    for r in c:
        ca,cb=cells[r["panel"],r["a"]],cells[r["panel"],r["b"]]
        t=exact(ca,cb);assert abs(t[2]-t[0]-r["y"])<1e-10 and abs(t[0]+t[2]-r["q"])<1e-10
        r["fa"]=frac(ca);r["fb"]=frac(cb);r["truth"]=t.tolist();r["site"]=r["unit"]
    return c,dict(audit=au,checks=len(c)*2)
def p1_target(train,old,fold):
    rows=old["cohorts"]["P1"]["fits"][fold]["ledger"]
    m={(r["panel"],r["a"],r["b"]):r for r in train};assert len(rows)==len(train)==896
    out=[]
    for r in rows:
        z=m[r["panel"],r["a"],r["b"]];assert max(abs(z["q"]-r["q"]),abs(z["y"]-r["y"]),abs(z["w"]-r["w_original"]))<1e-10
        assert np.max(abs(np.array(z["truth"])-np.array(r["truth"])))<1e-10
        out.append(dict(**z,weight=r["weight"],pred=r["pred"],excluded_genera=list(groupset(z))))
    return out
def external_target(arm,lam):
    f=arm.get("fits",{}).get(lam,{})
    if "ledger" not in f:return None
    counts={(r["unit"],r["taxon"]):dict(n=[r["n"]],upper=[r["upper"]]) for r in arm["cell_ledger"]}
    out=[];trait={}
    for r in f["ledger"]:
        ca,cb=counts[r["unit"],r["a"]],counts[r["unit"],r["b"]]
        t=exact(ca,cb);assert np.max(abs(t-np.array(r["truth"])))<1e-10
        for s,x in zip((r["a"],r["b"]),species_features(r)):
            if s in trait:assert np.max(abs(trait[s]-x))<1e-10
            else:trait[s]=x
        out.append(dict(**r,fa=frac(ca),fb=frac(cb)))
    return out
def run(train,target,lam,mode):
    # Training exclusively P1; external rows used only for prediction and scoring.
    groups=C.defaultdict(list)
    for i,r in enumerate(target):
        ex=tuple(sorted(r["excluded_genera"]))
        groups[(ex,r["unit"] if mode=="strict" else "")].append(i)
    out=[None]*len(target);checks=0;fits=[];stops=C.Counter()
    for (ex,unit),ids in groups.items():
        tr=[r for r in train if r["ga"] not in ex and r["gb"] not in ex and (mode!="strict" or r["unit"]!=unit)]
        ts=support(tr);ds=support([r for r in tr if r["q"]>1e-12])
        if not gate(ts) or not gate(ds):
            stops["train_support"]+=len(ids);continue
        L,N,fit=train_species(tr,lam);fit.update(excluded=list(ex),held_unit=unit);fits.append(fit)
        xx=np.array([x for j in ids for x in species_features(target[j])])
        lp=L(xx).reshape(-1,2);np0=N(xx).reshape(-1,2)
        for i,j in enumerate(ids):
            r=target[j];la,lb=map(float,lp[i]);na,nb=map(float,np0[i]);pbar=(la+lb)/2
            le=kernel(pbar,pbar);ls=kernel(la,lb);ns=kernel(na,nb);direction=r["pred"]["Bd"][1]
            rev=kernel(lb,la);assert abs(ls[0]-rev[0])<1e-12 and abs(ls[1]+rev[1]-1)<1e-12;checks+=2
            pr={**r["pred"],"L_equal":[le[0],direction],"L_sep":[ls[0],direction],"N_sep":[ns[0],direction],"L_joint":ls,"N_joint":ns}
            assert set(pr)==set(MODELS)
            p0=(r["fa"]+r["fb"])/2;oe=kernel(p0,p0)[0];os=kernel(r["fa"],r["fb"])[0]
            out[j]=dict(**{k:v for k,v in r.items() if k!="pred"},pred=pr,p_linear=[la,lb],p_nonlinear=[na,nb],q_equal=le[0],q_sep=ls[0],oracle_observed_fraction_equal_q=oe,oracle_observed_fraction_sep_q=os)
    # Do not compare changed support to frozen model scores.
    assert not stops and all(r is not None for r in out),(mode,dict(stops))
    return out,dict(fits=len(fits),solver_fallbacks=sum(x["fallbacks"] for x in fits),max_gradient=max(x["gradient"] for x in fits),symmetry_checks=checks,folds=fits)
def summarize(rows,meta,external,broad,old_scores):
    w=np.array([r["weight"] for r in rows]);assert abs(w.sum()-1)<1e-10
    if external:assert np.max(abs(w-weights(rows)))<1e-10
    else:assert np.max(abs(w-weights(rows)))<1e-10
    truth=np.array([r["truth"] for r in rows]);q=truth[:,0]+truth[:,2];y=truth[:,2]-truth[:,0];mass=avg(q,w);cond=np.divide(truth[:,2],q,out=np.full(len(q),.5),where=q>0)
    assert mass>0 and np.max(abs(truth.sum(1)-1))<1e-10
    scores={};loss={};err=0.;checks=0
    for k in MODELS:
        v=np.array([r["pred"][k] for r in rows]);p=categorical(v[:,0],v[:,1])
        assert np.min(p)>0 and np.max(abs(p.sum(1)-1))<1e-12
        ll=-np.sum(truth*np.log(p),axis=1);ql=logbern(q,v[:,0]);dl=q*logbern(cond,v[:,1])
        e=float(np.max(abs(ll-ql-dl)));assert e<1e-10;err=max(err,e);checks+=len(rows)
        b=1+np.sum(p*p,1)-2*np.sum(p*truth,1);qb=q*(1-v[:,0])**2+(1-q)*v[:,0]**2
        scores[k]=dict(log=avg(ll,w),brier=avg(b,w),q_log=avg(ql,w),q_brier=avg(qb,w),direction_log=avg(dl,w)/mass,mean_q=avg(v[:,0],w),conditional_direction_accuracy=.5+.5*avg(np.sign(v[:,1]-.5)*y,w)/mass)
        loss[k]=dict(log=ll,brier=b,q_log=ql)
        if k in old_scores:
            for f in ("log","brier","q_log"):
                e=abs(scores[k][f]-old_scores[k][f]);assert e<1e-9,(k,f,e);err=max(err,e);checks+=1
    def meets(rr):
        return gate(support(rr)) and (not external or len({r["site"] for r in rr})>=3)
    gr=C.defaultdict(list)
    for i,r in enumerate(rows):gr[groupset(r)].append(i)
    comps={}
    for a,b in CONTRASTS:
        d=loss[b]["log"]-loss[a]["log"];g=avg(d,w);bg=avg(loss[b]["brier"]-loss[a]["brier"],w);qg=avg(loss[b]["q_log"]-loss[a]["q_log"],w)
        if (a,b) in CONTRASTS[:5]:assert abs(g-qg)<1e-10
        gp=[dict(genera=list(k),gain=avg(d[ix],w[ix]/w[ix].sum())) for k,ix in gr.items()]
        frac=float(np.mean([z["gain"]>1e-12 for z in gp]))
        def deletion(by):
            values=sorted({r["site"] for r in rows}) if by=="site" else sorted({v for r in rows for v in (r["ga"],r["gb"])})
            out=[]
            for k in values:
                ix=[i for i,r in enumerate(rows) if (r["site"]!=k if by=="site" else k not in (r["ga"],r["gb"]))]
                rr=[rows[i] for i in ix]
                out.append(dict(omit=k,gain=avg(d[ix],weights(rr)) if meets(rr) else None))
            return out
        ds,dg=deletion("site"),deletion("genus");vs=[v["gain"] for v in ds if v["gain"] is not None];vg=[v["gain"] for v in dg if v["gain"] is not None]
        comps[a+"_vs_"+b]=dict(log_gain=g,relative_log_gain=g/scores[b]["log"],brier_gain=bg,q_log_gain=qg,positive_fraction=frac,improved_groups=sum(z["gain"]>1e-12 for z in gp),site_deletions=ds,genus_deletions=dg,genus_pair_ledger=gp,minimum_supported_deletion=min(vs+vg) if vs or vg else None,gate=bool(broad and g>0 and bg>0 and frac>=.6 and vs and vg and min(vs+vg)>0))
    qe=np.array([r["q_equal"] for r in rows]);qs=np.array([r["q_sep"] for r in rows]);oe=np.array([r["oracle_observed_fraction_equal_q"] for r in rows]);os=np.array([r["oracle_observed_fraction_sep_q"] for r in rows])
    def diag(z):return dict(mean=avg(z,w),mae=avg(abs(z-q),w),mse=avg((z-q)**2,w))
    diagnostic=dict(mean_observed_q=mass,linear_equal=diag(qe),linear_sep=diag(qs),predicted_q_increment=avg(qs-qe,w),observed_fraction_equal=diag(oe),observed_fraction_sep=diag(os),observed_fraction_q_increment=avg(os-oe,w),predicted_mean_boundary_proximity=avg([abs(sum(r["p_linear"])/2-.5) for r in rows],w),observed_mean_boundary_proximity=avg([abs((r["fa"]+r["fb"])/2-.5) for r in rows],w))
    return dict(support=support(rows),broad_support=bool(broad),scores=scores,comparisons=comps,diagnostic=diagnostic,readback=dict(checks=checks,max_error=err),fit=meta,ledger=rows)
def slim(v):
    if isinstance(v,dict):return {k:slim(x) for k,x in v.items() if k not in ("ledger","folds","site_deletions","genus_deletions","genus_pair_ledger")}
    if isinstance(v,list):return [slim(x) for x in v]
    return v
def main():
    g=json.loads(check((BASE/"G1_RESULT.json").read_bytes(),G1HASH));trait=json.loads(check((BASE/"G4_TRAITS.json").read_bytes(),"636319308eef6d383edbe5f1e5e917332849e72f",True));g5=json.loads(check((BASE/"G5_RESULT.json").read_bytes(),G5HASH));g6=json.loads(check((ROOT/"prospective/avian_external_transfer/results/G6_RESULT.json").read_bytes(),G6HASH))
    train,audit=read_training(g,trait,g5);out=dict(protocol="G7",source_hashes=dict(G1=G1HASH,G5=G5HASH,G6=G6HASH),training=audit,analytic_equal_p=[dict(p=p,q=kernel(p,p)[0]) for p in (.01,.1,.25,.5,.75,.9,.99)],P1={},external={})
    for mode,lam in I.product(("genus","strict"),(.1,1.)):
        fold=f"{mode}_{lam}";t=p1_target(train,g5,fold);pred,meta=run(train,t,lam,mode)
        v=summarize(pred,meta,False,True,g5["cohorts"]["P1"]["fits"][fold]["scores"])
        out["P1"][fold]=v
    for lam in (.1,1.):
        z=out["P1"][f"strict_{lam}"];g=out["P1"][f"genus_{lam}"]
        for k,r in z["comparisons"].items():r["gate"]=bool(r["gate"] and g["comparisons"][k]["log_gain"]>0)
    for key,arm in g6["arms"].items():
        out["external"][key]={}
        for lam in (.1,1.):
            f=arm.get("fits",{}).get(str(lam),{});t=external_target(arm,str(lam))
            if t is None:
                out["external"][key][str(lam)]=dict(scored=False,reason="G6 support stop",support=f.get("scored_support",arm["all_support"]));continue
            pred,meta=run(train,t,lam,"external")
            v=summarize(pred,meta,True,f["broad_support"] and f["retained_original_weight"]>=.5,f["scores"])
            v["scored"]=True;v["retained_original_weight"]=f["retained_original_weight"]
            out["external"][key][str(lam)]=v
    p=OUT/"G7_RESULT.json";p.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    (OUT/"G7_SUMMARY.json").write_text(json.dumps(slim(out),indent=2,allow_nan=False)+"\n")
    for k,v in out["P1"].items():print("G7_ARM P1/"+k+" "+json.dumps(slim(v),allow_nan=False),flush=True)
    for k,arms in out["external"].items():
        for lam,v in arms.items():print("G7_ARM "+k+"/"+lam+" "+json.dumps(slim(v),allow_nan=False),flush=True)
    print("G7_RESULT_SHA256 "+hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=="__main__":main()
