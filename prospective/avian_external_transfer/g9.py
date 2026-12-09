"""G9 held-site metric and canopy-proportional predictions, no G6 refit."""
import argparse,collections as C,hashlib,io,itertools as I,json,math,pathlib as P,zipfile
import numpy as np
import pandas as pd
ROOT=P.Path(__file__).resolve().parents[2];OUT=ROOT/"results/g9";OUT.mkdir(parents=True,exist_ok=True)
H="Height (m)";K="Canopy (m)";S="Location";T="Species"
HASH="958835dfcab3f4156a31ba65a4451e8eace95833fa841c843268ca01e73ae89b"
MODELS=("C0","C1","A","R","T","B")
COMPS=(("R","A"),("B","A"),("B","R"),("R","T"),("A","C0"),("R","C1"))
def source(path):
    raw=path.read_bytes();assert hashlib.sha256(raw).hexdigest()=="025e30dcbd6c5d43a903e68cb487d061724e907bc08df36826bfd5076c681476"
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None;b=z.read("foraging27Nov2021.csv")
    assert hashlib.sha256(b).hexdigest()==HASH
    d=pd.read_csv(io.BytesIO(b));assert len(d)==2118
    dt=pd.to_datetime(d.Date,format="%d-%b-%y",errors="coerce")
    d["year"]=dt.dt.year;d["month"]=dt.dt.month
    first=d[d["Num in Series"]==1]
    bad=set(first.loc[first.Observation.duplicated(keep=False),"Observation"])
    for col in [T,S,"Country","Date"]:
        bad.update(d.groupby("Observation")[col].nunique(dropna=False).loc[lambda x:x>1].index)
    f=first[~first.Observation.isin(bad)&first.Observation.notna()&first[S].notna()&first[T].notna()&first.year.notna()&np.isfinite(first[H])&np.isfinite(first[K])&first[H].ge(0)&first[K].gt(0)].copy()
    assert len(f)==1618 and len(bad)==2
    assert not f.Observation.duplicated().any()
    usa=f[(f.Country=="USA")&f.month.between(4,10)]
    wrong=usa[S]=="Gamboa Rainforest Lodge, Panama"
    info=dict(raw_rows=len(d),valid_first=len(f),ambiguous_ids=len(bad),above_canopy=int((f[H]>f[K]).sum()),usa_explicit_country_location_conflict=int(wrong.sum()),countries={str(k):int(v) for k,v in f.groupby("Country").size().items()})
    return {"USA":usa[~wrong].copy(),"Ecuador":f[f.Country=="Ecuador"].copy()},info
def weight_train(df):
    # equal species -> donor sites -> observations; index aligned with reset frame.
    w=np.zeros(len(df));gp=df.groupby(T,sort=True)
    for s,sp in gp:
        gs=sp.groupby(S,sort=True)
        for _,site in gs:w[site.index]=1/gp.ngroups/gs.ngroups/len(site)
    assert abs(w.sum()-1)<1e-12
    return w
def metric_support(rows):
    return dict(events=len(rows),sites=len({r["site"] for r in rows}),species=len({r["species"] for r in rows}),cells=len({(r["site"],r["species"]) for r in rows}))
def gate(rows):
    s=metric_support(rows);return s["sites"]>=5 and s["species"]>=10 and s["cells"]>=20 and s["events"]>=100
def wtest(rows):
    gr=C.defaultdict(lambda:C.defaultdict(list))
    for i,r in enumerate(rows):gr[r["site"]][r["species"]].append(i)
    w=np.zeros(len(rows))
    for ss in gr.values():
        for ix in ss.values():w[ix]=1/len(gr)/len(ss)/len(ix)
    assert abs(w.sum()-1)<1e-12
    return w
def ls(x,y,w):
    den=float(np.sum(w*x*x));assert den>0
    b=float(np.sum(w*x*y)/den);res=abs(float(np.sum(w*x*(y-x*b))))
    assert res<1e-7*max(1,abs(float(np.sum(w*x*y))))
    return b,res
def pairs(rows):
    gr=C.defaultdict(lambda:C.defaultdict(list))
    for r in rows:gr[r["site"]][r["species"]].append(r)
    pp=[];contexts=[];sp=set();distinct=set();keys=MODELS
    for site,ss in gr.items():
        if len(ss)<2:continue
        cells={}
        for tax,rr in ss.items():
            cells[tax]=dict(h=float(np.mean([r["h"] for r in rr])),relative=float(np.mean([r["h"]/r["canopy"] for r in rr])),pred={k:float(np.mean([r["pred"][k] for r in rr])) for k in keys})
        cc=[]
        for a,b in I.combinations(sorted(cells),2):
            u,v=cells[a],cells[b];d=u["h"]-v["h"];rel=u["relative"]-v["relative"];p={k:u["pred"][k]-v["pred"][k] for k in keys}
            cc.append(dict(site=site,a=a,b=b,obs_gap=d,relative_gap=rel,pred_gap=p));sp.update((a,b));distinct.add((a,b))
        pp.extend(cc);contexts.append((site,cc))
    def rank(a,b):return .5 if abs(a*b)<=1e-12 else float(a*b>0)
    if not pp:return dict(support=dict(sites=0,pairs=0,distinct_pairs=0,species=0),scored=False)
    def avg(fun):return float(np.mean([np.mean([fun(r) for r in v]) for _,v in contexts]))
    sup=dict(sites=len(contexts),pairs=len(pp),distinct_pairs=len(distinct),species=len(sp))
    out=dict(support=sup,scored=sup["sites"]>=3 and sup["distinct_pairs"]>=10 and sup["species"]>=5,observed_metric_relative_rank=avg(lambda r:rank(r["obs_gap"],r["relative_gap"])),models={})
    for k in keys:out["models"][k]=dict(rank=avg(lambda r:rank(r["obs_gap"],r["pred_gap"][k])),gap_mae=avg(lambda r:abs(abs(r["obs_gap"])-abs(r["pred_gap"][k]))),signed_gap_mae=avg(lambda r:abs(r["obs_gap"]-r["pred_gap"][k])))
    out["ledger"]=pp
    return out
def run(d,cut):
    d=d.reset_index(drop=True)
    d["siteC"]=d.groupby(S)[K].transform("median")
    ledger=[];folds=[];checks=0;maxres=0
    for site,te in d.groupby(S,sort=True):
        donor=d[d[S]!=site].copy()
        eligible=donor.groupby(T).agg(n=(H,"size"),sites=(S,"nunique")).query("n>=5 and sites>=2").index
        tr=donor[donor[T].isin(eligible)].reset_index(drop=True)
        ts=te.groupby(T).size();test=te[te[T].isin(ts[ts>=cut].index.intersection(eligible))].copy()
        if test.empty:continue
        assert not tr.empty and site not in set(tr[S])
        w=weight_train(tr);y=tr[H].to_numpy(float);c=tr[K].to_numpy(float);sc=tr["siteC"].to_numpy(float)
        ix={s:sp.index.to_numpy() for s,sp in tr.groupby(T)}
        def fit(x,group=True,ww=w):
            nonlocal maxres,checks
            if not group:
                b,res=ls(x,y,ww);checks+=1;maxres=max(maxres,res);return b
            ans={}
            for s,j in ix.items():
                b,res=ls(x[j],y[j],ww[j]);ans[s]=b;checks+=1;maxres=max(maxres,res)
            return ans
        one=np.ones(len(y))
        a0=fit(one,False);a1=fit(c,False);A=fit(one);R=fit(c);siteR=fit(sc)
        opt=None
        for beta in np.linspace(0,1.5,31):
            x=c**beta;k=fit(x);pred=x*np.array([k[s] for s in tr[T]])
            loss=float(np.sum(w*(y-pred)**2))
            if opt is None or loss<opt[0]-1e-12:opt=(loss,float(beta),k)
        _,beta,B=opt
        ww=w/(c*c);Ar=fit(one,ww=ww);Rr=fit(c,ww=ww)
        for s,j in ix.items():
            rr=float(np.sum(w[j]*(y[j]/c[j]))/np.sum(w[j]))
            assert abs(rr-Rr[s])<1e-12;checks+=1
        folds.append(dict(site=site,train_events=len(tr),train_species=len(ix),train_sites=int(tr[S].nunique()),target_events=len(test),target_species=int(test[T].nunique()),beta=beta,train_best_mse=opt[0]))
        for _,r in test.iterrows():
            s=r[T];hh=float(r[H]);cc=float(r[K])
            pred=dict(C0=a0,C1=a1*cc,A=A[s],R=R[s]*cc,T=siteR[s]*float(r["siteC"]),B=B[s]*cc**beta)
            assert all(np.isfinite(v) and v>=0 for v in pred.values())
            ledger.append(dict(observation=float(r.Observation),site=site,species=s,h=hh,canopy=cc,site_canopy=float(r["siteC"]),pred=pred,relative_pred=dict(A=Ar[s]/cc,R=Rr[s]),donor_sites=int(tr[tr[T]==s][S].nunique()),donor_records=len(ix[s]),beta=beta))
    sup=metric_support(ledger);out=dict(source_events=len(d),cut=cut,support=sup,gate=gate(ledger),folds=folds,scored=False,fit_equation_checks=checks,max_fit_residual=maxres)
    # source-only support census of direct recurrent pairs, without outcomes
    by=d.groupby([S,T]).size().reset_index(name="n")
    p0={s:set(z[T]) for s,z in by[by.n>=cut].groupby(S)}
    pp=[];pairs0=set()
    for a,b in I.combinations(sorted(p0),2):
        ss=sorted(p0[a]&p0[b]);p=list(I.combinations(ss,2))
        if p:pp.append(dict(a=a,b=b,shared=len(ss),pairs=len(p)));pairs0.update(p)
    out["direct_recurrence_support"]=dict(context_pairs=len(pp),pair_comparisons=sum(r["pairs"] for r in pp),distinct_pairs=len(pairs0),context_ledger=pp)
    if sup["sites"]<3 or sup["species"]<5:return out
    out["scored"]=True;w=wtest(ledger);assert len({r["observation"] for r in ledger})==len(ledger)
    for r,v in zip(ledger,w):r["weight"]=float(v)
    h=np.array([r["h"] for r in ledger]);c=np.array([r["canopy"] for r in ledger])
    loss={};scores={}
    for k in MODELS:
        pred=np.array([r["pred"][k] for r in ledger]);e=h-pred
        loss[k]=e**2;scores[k]=dict(mse=float(w@loss[k]),mae=float(w@abs(e)),relative_mse=float(w@((e/c)**2)),bias=float(w@(pred-h)))
    rel={}
    for k in ("A","R"):
        err=h/c-np.array([r["relative_pred"][k] for r in ledger]);rel[k]=dict(mse=float(w@(err**2)),mae=float(w@abs(err)))
    comp={}
    for a,b in COMPS:
        delta=loss[b]-loss[a];gain=float(w@delta)
        def sub(ix):
            rr=[ledger[i] for i in ix]
            return float(wtest(rr)@delta[ix]) if rr else None
        group=C.defaultdict(list)
        for i,r in enumerate(ledger):group[r["site"]].append(i)
        site=[dict(site=s,gain=sub(ix)) for s,ix in sorted(group.items())]
        dels={}
        for key in ("site","species"):
            z=[]
            for omit in sorted({r[key] for r in ledger}):
                ix=[i for i,r in enumerate(ledger) if r[key]!=omit];rr=[ledger[i] for i in ix]
                z.append(dict(omit=omit,support=metric_support(rr),gain=sub(ix) if gate(rr) else None))
            dels[key]=z
        ds=[z["gain"] for z in dels["site"] if z["gain"] is not None];dp=[z["gain"] for z in dels["species"] if z["gain"] is not None]
        wins=sum(z["gain"]>1e-12 for z in site);frac=wins/len(site)
        comp[a+"_vs_"+b]=dict(gain=gain,relative_gain=gain/scores[b]["mse"] if scores[b]["mse"]>0 else None,site_wins=wins,site_fraction=frac,site_ledger=site,deletions=dels,minimum_site_deletion=min(ds) if ds else None,minimum_species_deletion=min(dp) if dp else None,positive_gate=bool(gate(ledger) and gain>0 and frac>=.6 and ds and dp and min(ds+dp)>0))
    out.update(scores=scores,comparisons=comp,relative_refit=rel,pair_forecast=pairs(ledger),ledger=ledger)
    return out
def slim(x):
    if isinstance(x,dict):return {k:slim(v) for k,v in x.items() if k not in ("ledger","context_ledger","site_ledger","deletions")}
    if isinstance(x,list):return [slim(v) for v in x]
    return x
def main():
    a=argparse.ArgumentParser();a.add_argument("archive",type=P.Path);args=a.parse_args()
    cohorts,info=source(args.archive);out=dict(protocol="G9",source_sha256=HASH,source_audit=info,arms={})
    for name,d in cohorts.items():
        bbox=(d.Latitude.between(24,50)&d.Longitude.between(-125,-66)) if name=="USA" else (d.Latitude.between(-5.5,2)&d.Longitude.between(-82,-74))
        for label,z,cut in (("primary",d,5),("min3",d,3),("min10",d,10),("within_canopy",d[d[H]<=d[K]],5),("geo_complete",d[bbox],5)):
            v=run(z,cut);key=name+"_"+label;out["arms"][key]=v
            print("G9_ARM "+key+" "+json.dumps(slim(v),allow_nan=False),flush=True)
    p=OUT/"G9_RESULT.json";p.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    (OUT/"G9_SUMMARY.json").write_text(json.dumps(slim(out),indent=2,allow_nan=False)+"\n")
    print("G9_RESULT_SHA256 "+hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=="__main__":main()
