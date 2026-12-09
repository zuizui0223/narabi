import collections as C, csv, hashlib, io, itertools as I, json, math, pathlib as P, sys, zipfile
import numpy as np
import pandas as pd
import requests
ROOT=P.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"prospective/taxonomic_rank"))
from g4 import read_arm,features,weights,support,gate,groupset,check,G1HASH,pmf,finite
from g5 import complete_rows,train_logistic,categorical,clip,logbern,NAMES
BASE=ROOT/"prospective/taxonomic_rank"
OUT=ROOT/"results/g6";OUT.mkdir(parents=True,exist_ok=True)
def filehash(b):return hashlib.sha256(b).hexdigest()
def avg(v,w):return float(np.asarray(v)@w)
def extended_gate(rr):
    return bool(gate(support(rr)) and len({r["site"] for r in rr})>=3)
def main():
    raw=check((ROOT/"intake/g6w.zip").read_bytes(),"025e30dcbd6c5d43a903e68cb487d061724e907bc08df36826bfd5076c681476")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        source=check(z.read("foraging27Nov2021.csv"),"958835dfcab3f4156a31ba65a4451e8eace95833fa841c843268ca01e73ae89b")
        focal=set(pd.read_csv(io.BytesIO(check(z.read("addedNames.csv"),"bac98e493e88a17231287d949d086b23669d5f5d612f7ff634e2b9a6610db79e"))).species)
        cw=pd.read_csv(io.BytesIO(check(z.read("jetzCrosswalk.csv"),"a71421e188579f8bfd8e2508b13a5efb097e539c2ee94ae351fa9c645d3aeb1f")))
    cross={r.orig.replace("_"," "):r.jetz.replace("_"," ") for r in cw.itertuples()}
    d=pd.read_csv(io.BytesIO(source));assert len(d)==2118
    dt=pd.to_datetime(d.Date,format="%d-%b-%y",errors="coerce");d["year"]=dt.dt.year;d["month"]=dt.dt.month
    first=d[d["Num in Series"]==1]
    bad=set(first.loc[first.Observation.duplicated(keep=False),"Observation"])
    for col in ["Species","Location","Country","Date"]:
        bad.update(d.groupby("Observation")[col].nunique(dropna=False).loc[lambda x:x>1].index)
    df=first[~first.Observation.isin(bad)&first.Observation.notna()&first.Location.notna()&first.Species.notna()&first.year.notna()&np.isfinite(first["Height (m)"])&np.isfinite(first["Canopy (m)"])&first["Height (m)"].ge(0)&first["Canopy (m)"].gt(0)].copy()
    df["rel"]=df["Height (m)"]/df["Canopy (m)"]
    url="https://raw.githubusercontent.com/stephchia/bird-morphology-tda/757d16598fa00ce0e5696a22a54807ad2d299e01/data/raw/AVONET_birdtree.csv"
    response=requests.get(url,timeout=60);response.raise_for_status()
    av=check(response.content,"06a77cbc16dfda6c9f8ed2640476f8cc0d319b7253e0b7f4f165f841bc2e71d1")
    tab=list(csv.DictReader(io.StringIO(av.decode("utf-8-sig"))));names={r["Species3"]:r for r in tab};assert len(tab)==len(names)==9993
    def morph(s):
        k=s if s in names else cross.get(s)
        if k not in names:return None
        a=names[k]
        if a["Inference"]!="NO" or finite(a["Total.individuals"]) is None:return None
        v=[finite(a[c]) for c in ["Hand-Wing.Index","Wing.Length","Tarsus.Length"]]
        if any(x is None for x in v):return None
        return dict(morph=[v[0],math.log(v[1]),math.log(v[2]/v[1])],matched=k,method="exact" if k==s else "author_crosswalk")
    g=json.loads(check((BASE/"G1_RESULT.json").read_bytes(),G1HASH))
    traits=json.loads(check((BASE/"G4_TRAITS.json").read_bytes(),"636319308eef6d383edbe5f1e5e917332849e72f",True))
    rows,audit=read_arm(g["arms"]["P1_m5"])
    train=complete_rows(rows,features(traits["traits"]["bird"],"bird"))
    assert len(train)==896 and support(train)["species"]==22
    f=features(traits["traits"]["bird"],"bird")
    for s in {r[k] for r in train for k in ("a","b")}:
        assert morph(s) is not None and np.max(np.abs(np.array(morph(s)["morph"])-f[s]["morph"]))<1e-10
    target_traits={s:morph(s) for s in sorted(set(df.Species))}
    report=dict(protocol="G6W",source_sha256=filehash(source),traits_sha256=filehash(av),train_support=support(train),source_rows=len(d),first_valid_rows=len(df),bad_observation_ids=len(bad),arms={})
    def make(sub,period,cut):
        z=sub.copy()
        if cut=="extremes":z=z[(z.rel<=1/3)|(z.rel>=2/3)].copy();z["high"]=z.rel>=2/3
        else:z["high"]=z.rel>=.5
        z["unit"]=z.Location if period=="site" else z.Location+"|"+z.year.astype(int).astype(str)
        cells=[];rr=[]
        for u,t in z.groupby("unit"):
            cc=[]
            for s,st in t.groupby("Species"):
                if len(st)>=5:cc.append((s,len(st),int(st.high.sum())))
            for s,n,h in cc:cells.append(dict(unit=u,site=t.Location.iloc[0],taxon=s,n=n,upper=h))
            pp=[(a,b) for a,b in I.combinations(sorted(cc),2) if a[0].split()[0]!=b[0].split()[0]]
            for (a,n,h),(b,m,k) in pp:
                p0=pmf(n,h);p1=pmf(m,k)
                pr=np.outer(p0,p1);delta=np.sign(np.arange(6)[:,None]-np.arange(6)[None,:])
                y=float(np.sum(pr*delta));q=float(np.sum(pr*np.abs(delta)))
                rr.append(dict(a=a,b=b,ga=a.split()[0],gb=b.split()[0],site=t.Location.iloc[0],unit=u,panel=u,w=1/len(pp),q=q,y=y))
        return rr,cells,len(z)
    def evaluate(rr,lam):
        fullw=weights(rr)
        complete=complete_rows(rr,{s:t for s,t in target_traits.items() if t is not None})
        keep={(r["unit"],r["a"],r["b"]) for r in complete}
        traitcov=float(sum(w for r,w in zip(rr,fullw) if (r["unit"],r["a"],r["b"]) in keep))
        out=dict(complete_support=support(complete),trait_coverage=traitcov,stops={})
        if not complete:return out
        by=C.defaultdict(list)
        for r in complete:by[groupset(r)].append(r)
        scored=[];stops=C.Counter()
        for gp,ts in by.items():
            # Group may contain author synonyms; exclude every equivalent genus.
            ex=set(gp)|{target_traits[r[k]]["matched"].split()[0] for r in ts for k in ("a","b")}
            tr=[r for r in train if r["ga"] not in ex and r["gb"] not in ex]
            if not gate(support(tr)) or not gate(support([r for r in tr if r["q"]>1e-12])):
                stops["train_support"]+=len(ts);continue
            w=weights(tr);q=np.clip(np.array([r["q"] for r in tr]),0,1);y=np.clip(np.array([r["y"] for r in tr]),-q,q)
            q0=avg(q,w);wc=w*q;wc/=wc.sum()
            cd=np.clip(np.divide(q+y,2*q,out=np.full(len(q),.5),where=q>0),0,1)
            X=np.array([r["x"] for r in tr]);M=np.array([r["mid"] for r in tr]);mm=w@M
            Z=np.column_stack([abs(X),M-mm])
            fq=train_logistic(abs(X),q,w,lam,True);fd=train_logistic(X,cd,wc,lam,False);fm=train_logistic(Z,q,w,lam,True)
            if any(v is None for v in (fq,fd,fm)):stops["constant"]+=len(ts);continue
            tx=np.array([r["x"] for r in ts]);tm=np.array([r["mid"] for r in ts])
            pq=fq[0](abs(tx));pd=fd[0](tx);pm=fm[0](np.column_stack([abs(tx),tm-mm]))
            assert np.max(abs(pd+fd[0](-tx)-1))<1e-12
            for i,r in enumerate(ts):
                qq=float(np.clip(r["q"],0,1));yy=float(np.clip(r["y"],-qq,qq));truth=[(qq-yy)/2,1-qq,(qq+yy)/2]
                pred=dict(B0=[float(clip(q0)),.5],Bq=[float(pq[i]),.5],Bd=[float(clip(q0)),float(pd[i])],Bqd=[float(pq[i]),float(pd[i])],Bqd_mid=[float(pm[i]),float(pd[i])])
                scored.append(dict(**r,truth=truth,pred=pred,excluded_genera=sorted(ex),train_support=support(tr)))
        out["stops"]=dict(stops);out["scored_support"]=support(scored)
        key={(r["unit"],r["a"],r["b"]) for r in scored}
        out["retained_original_weight"]=float(sum(w for r,w in zip(rr,fullw) if (r["unit"],r["a"],r["b"]) in key))
        broad=extended_gate(scored) and out["retained_original_weight"]>=.5
        narrow=support(scored)["species"]>=5 and support(scored)["species_pairs"]>=10
        out["broad_support"]=bool(broad);out["narrow_support"]=bool(narrow)
        if not (broad or narrow):return out
        w=weights(scored);q=np.array([r["q"] for r in scored]);truth=np.array([r["truth"] for r in scored]);scores={};loss={}
        for model in NAMES:
            pp=np.array([r["pred"][model] for r in scored]);ph=categorical(pp[:,0],pp[:,1]);assert np.max(abs(ph.sum(1)-1))<1e-12 and np.min(ph)>0
            l=-np.sum(truth*np.log(ph),1);b=1+np.sum(ph**2,1)-2*np.sum(truth*ph,1)
            ql=logbern(np.clip(q,0,1),pp[:,0]);cd=np.divide(truth[:,2],q,out=np.full(len(q),.5),where=q>0);dl=q*logbern(cd,pp[:,1])
            assert np.max(abs(l-ql-dl))<1e-10
            scores[model]=dict(log=avg(l,w),brier=avg(b,w),q_log=avg(ql,w),direction_log=avg(dl,w)/avg(q,w) if avg(q,w)>0 else None)
            loss[model]=(l,b)
        comparisons={}
        for a,b in [("Bqd","B0"),("Bqd_mid","B0"),("Bqd_mid","Bqd"),("Bqd_mid","Bd"),("Bqd","Bd"),("Bd","B0"),("Bq","B0")]:
            delta=loss[b][0]-loss[a][0];bg=avg(loss[b][1]-loss[a][1],w);gain=avg(delta,w)
            gg=C.defaultdict(list)
            for i,r in enumerate(scored):gg[groupset(r)].append(i)
            frac=float(np.mean([avg(delta[ix],w[ix]/w[ix].sum())>1e-12 for ix in gg.values()]))
            def delete(field,values):
                ret=[]
                for v in sorted(values):
                    ix=[i for i,r in enumerate(scored) if (r["site"]!=v if field=="site" else v not in (r["ga"],r["gb"]))]
                    s=[scored[i] for i in ix];ret.append(dict(omit=v,gain=avg(delta[ix],weights(s)) if extended_gate(s) else None))
                return ret
            ds=delete("site",{r["site"] for r in scored});dg=delete("genus",{v for r in scored for v in (r["ga"],r["gb"])})
            vs=[r["gain"] for r in ds if r["gain"] is not None];vg=[r["gain"] for r in dg if r["gain"] is not None]
            comparisons[a+"_vs_"+b]=dict(log_gain=gain,relative_log_gain=gain/scores[b]["log"],brier_gain=bg,positive_fraction=frac,leave_site=ds,leave_genus=dg,positive_gate=bool(broad and gain>0 and bg>0 and frac>=.6 and vs and vg and min(vs+vg)>0))
        out.update(scores=scores,comparisons=comparisons,ledger=[dict(**r,weight=float(ww)) for r,ww in zip(scored,w)])
        return out
    sets={"Ecuador":df[df.Country=="Ecuador"],"USA_all":df[(df.Country=="USA")&df.month.between(4,10)],"USA_focal":df[(df.Country=="USA")&df.month.between(4,10)&df.Species.isin(focal)]}
    for group,sub in sets.items():
        for period,cut in I.product(("site_year","site"),("extremes","half")):
            rr,cells,n=make(sub,period,cut);name=group+"_"+period+"_"+cut
            v=dict(eligible_records=n,cells=len(cells),all_support=support(rr),sites=len({r["site"] for r in rr}),fits={},cell_ledger=cells)
            if rr:
                for lam in (.1,1.):v["fits"][str(lam)]=evaluate(rr,lam)
            report["arms"][name]=v
    def slim(v):
        if isinstance(v,dict):return {k:slim(x) for k,x in v.items() if k not in ("ledger","cell_ledger","leave_site","leave_genus")}
        if isinstance(v,list):return [slim(x) for x in v]
        return v
    p=OUT/"G6_RESULT.json";p.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    (OUT/"G6_SUMMARY.json").write_text(json.dumps(slim(report),indent=2,allow_nan=False)+"\n")
    print("G6_RESULT_SHA256 "+filehash(p.read_bytes()),flush=True)
    for k,v in report["arms"].items():
        print("G6_ARM "+k+" "+json.dumps(slim(v),allow_nan=False),flush=True)
if __name__=="__main__":main()
