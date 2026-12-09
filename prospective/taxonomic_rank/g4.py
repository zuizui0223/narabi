"""G4 frozen directional trait transfer, held two genera and held context unit."""
import collections as C,csv,functools,hashlib,io,itertools as I,json,math,pathlib as P,zipfile
import numpy as np
import openpyxl,requests
from scipy.stats import hypergeom
ROOT=P.Path(__file__).resolve().parents[2];OUT=ROOT/"results/g4";OUT.mkdir(parents=True,exist_ok=True)
BASE=ROOT/"prospective/taxonomic_rank"
G1HASH="2898f9454c40e8cd4c11c2ded5d779c3123f1770c602f2687da0c1275cbae3ee"
def check(raw,digest,git=False):
    v=hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest() if git else hashlib.sha256(raw).hexdigest()
    assert v==digest,(v,digest)
    return raw
def finite(x):
    try:
        a=float(x)
        return a if np.isfinite(a) and a>0 else None
    except (ValueError,TypeError):return None
def source(g):
    z=json.loads((BASE/"G4_BAT_INPUT.json").read_text());bat=z["bat"]
    out={"bat":bat};receipt={"bat_sources":z["bat_sources"]}
    with zipfile.ZipFile(ROOT/"intake/g4_moth.zip") as zz:
        names=[n for n in zz.namelist() if n.rsplit("/",1)[-1]=="S0007485324000816sup002.xlsx"];assert len(names)==1
        raw=check(zz.read(names[0]),"edfc7f1642bd51f59d2e276185b2dd1d07c4904c9adc0c965430b2e8869eb8e5")
    rows=list(openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)["SpeciesPerSite"].values)
    assert rows[2][1]=="Species" and rows[2][3]=="mean fore wing length [mm]"
    moth={str(r[1]):finite(r[3]) for r in rows[3:] if r[1] is not None}
    old=json.loads((BASE/"G3_TRAIT_INPUT.json").read_text())["moth"]
    assert all(moth[k]==v for k,v in old.items())
    taxa={x["taxon"] for x in g["arms"]["M2_m5"]["counts"]}
    out["moth"]={k:moth.get(k) for k in sorted(taxa)}
    receipt["moth"]={"workbook_sha256":hashlib.sha256(raw).hexdigest(),"g3_exact_readback":len(old),"source_species":len(moth)}
    url="https://raw.githubusercontent.com/stephchia/bird-morphology-tda/757d16598fa00ce0e5696a22a54807ad2d299e01/data/raw/AVONET_birdtree.csv"
    try:
        r=requests.get(url,timeout=40);r.raise_for_status();raw=check(r.content,"ee00cd347179844041f490e6eb3e3f902cd0ed94",True)
        tab=list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))));names={r["Species3"]:r for r in tab};assert len(names)==len(tab)==9993
        taxa={x["taxon"] for x in g["arms"]["P1_m5"]["counts"]};bird={}
        for s in sorted(taxa):
            a=names.get(s)
            if not a:bird[s]=dict(status="unmatched");continue
            if a["Inference"]!="NO" or finite(a["Total.individuals"]) is None:
                bird[s]=dict(status="inference_or_no_individuals",inference=a["Inference"],total=a["Total.individuals"]);continue
            bird[s]=dict(status="measured",total=int(float(a["Total.individuals"])),family=a["Family3"],HWI=finite(a["Hand-Wing.Index"]),wing=finite(a["Wing.Length"]),tarsus=finite(a["Tarsus.Length"]),diet=a["Trophic.Niche"] if a["Trophic.Niche"] not in ("NA","") else None)
        out["bird"]=bird;receipt["bird"]={"url":url,"git_blob":"ee00cd347179844041f490e6eb3e3f902cd0ed94","sha256":hashlib.sha256(raw).hexdigest(),"rows":len(tab),"status":dict(C.Counter(x["status"] for x in bird.values())),"source":"AVONET BirdTree mirror; not verified official release bytes"}
    except Exception as e:
        receipt["bird"]={"error":str(e)};out["bird"]={}
    (OUT/"G4_TRAITS.json").write_text(json.dumps(dict(receipts=receipt,traits=out),indent=2,allow_nan=False)+"\n")
    print("G4_INTAKE "+json.dumps(receipt),flush=True)
    return out,receipt
@functools.lru_cache(None)
def pmf(n,h):
    p=hypergeom.pmf(np.arange(6),n,h,5);assert abs(p.sum()-1)<1e-12;return p
def read_arm(a):
    c=a["counts"];pan=C.defaultdict(dict)
    for i,z in enumerate(c):
        assert z["taxon"] not in pan[z["panel"]]
        pan[z["panel"]][z["taxon"]]=i
    obs=len(c[0]["n"]);P0=np.asarray([[pmf(int(z["n"][o]),int(z["upper"][o])) for z in c] for o in range(obs)])
    delta=np.sign(np.arange(6)[:,None]-np.arange(6)[None,:])
    D=P0@delta@P0.transpose(0,2,1);Q=P0@np.abs(delta)@P0.transpose(0,2,1)
    ledger=a["context_ledger"];groups=C.Counter(tuple(z["group"]) for z in ledger)
    pooled={};old=0.;mass=0.;comp=0;checks=0
    for z in ledger:
        u,v=pan[z["a"]],pan[z["b"]];ss=sorted(set(u)&set(v))
        assert len(ss)==z["shared"] and len(ss)*(len(ss)-1)//2==z["pairs"]
        w=1/len(groups)/groups[tuple(z["group"])]/z["pairs"]
        for s,t in I.combinations(ss,2):
            i,j,k,l=u[s],u[t],v[s],v[t];prod=float(np.mean(D[:,i,j]*D[:,k,l]));old+=w*(.5+.5*prod);comp+=1
            if c[i]["genus"]==c[j]["genus"]:continue
            assert c[i]["genus"]==c[k]["genus"] and c[j]["genus"]==c[l]["genus"]
            for p,q in ((i,j),(k,l)):
                assert c[p]["panel"]==c[q]["panel"] and c[p]["unit"]==c[q]["unit"]
                key=(c[p]["panel"],s,t)
                rec=pooled.setdefault(key,dict(panel=key[0],unit=c[p]["unit"],a=s,b=t,ga=c[p]["genus"],gb=c[q]["genus"],y=float(D[:,p,q].mean()),q=float(Q[:,p,q].mean()),w=0.))
                rec["w"]+=w/2;mass+=w/2
                assert abs(rec["y"])<=rec["q"]+1e-10
        # Direct exact PMF sign check in one pair per context and each observer.
        i,j=u[ss[0]],u[ss[1]]
        for o in range(obs):
            p,q=P0[o,i],P0[o,j];v0=sum(p[r]*q[s]*int(np.sign(r-s)) for r in range(6) for s in range(6))
            assert abs(v0-D[o,i,j])<1e-12;checks+=1
    assert comp==a["support"]["comparisons"] and abs(old-a["rank"])<1e-10
    assert abs(sum(r["w"] for r in pooled.values())-mass)<1e-10
    return list(pooled.values()),dict(g1_rank=old,comparisons=comp,endpoint_rows=len(pooled),intergenus_mass=mass,checks=checks)
def features(traits,kind):
    out={};log=math.log
    if kind=="bat":
        for s,z in traits.items():
            f=None if z["AR"] is None or z["PF"] is None else [log(z["AR"]),log(z["PF"])]
            diet=None if z["diet"] is None else [v/100 for v in z["diet"]]
            out[s]=dict(morph=f,diet=diet,mass=[log(z["mass"])] if z["mass"] else None)
    elif kind=="moth":
        out={s:dict(morph=[log(v)] if v is not None else None,diet=None,mass=None) for s,v in traits.items()}
    else:
        dietvals=sorted({z["diet"] for z in traits.values() if z.get("diet") is not None})
        for s,z in traits.items():
            f=[z.get(k) for k in ("HWI","wing","tarsus")]
            out[s]=dict(morph=[f[0],log(f[1]),log(f[2]/f[1])] if all(v is not None for v in f) else None,diet=[float(z["diet"]==k) for k in dietvals] if z.get("diet") is not None else None,mass=None)
    return out
def groupset(r):return tuple(sorted((r["ga"],r["gb"])))
def pairset(r):return (r["a"],r["b"])
def weights(rr):
    g=C.defaultdict(lambda:C.defaultdict(list))
    for i,r in enumerate(rr):g[groupset(r)][pairset(r)].append(i)
    w=np.zeros(len(rr))
    for pairs in g.values():
        for ids in pairs.values():
            z=np.array([rr[i]["w"] for i in ids]);w[ids]=z/z.sum()/len(pairs)/len(g)
    assert abs(w.sum()-1)<1e-12
    return w
def support(rr):
    return dict(rows=len(rr),genera=len({z for r in rr for z in (r["ga"],r["gb"])}),genus_pairs=len({groupset(r) for r in rr}),species_pairs=len({pairset(r) for r in rr}),units=len({r["unit"] for r in rr}),species=len({z for r in rr for z in (r["a"],r["b"])}))
def gate(s):return s["genera"]>=10 and s["species_pairs"]>=30 and s["units"]>=3
def wmean(x,w):return float(np.asarray(x)@w)
def evaluate(complete,modelnames,mode,lam):
    n=len(complete);w=weights(complete);y=np.array([r["y"] for r in complete]);q=np.array([r["q"] for r in complete]);X={k:np.asarray([r["X"][k] for r in complete],float) for k in modelnames}
    pred={k:np.full(n,np.nan) for k in modelnames};folds=C.defaultdict(list)
    for i,r in enumerate(complete):folds[(groupset(r),r["unit"] if mode=="strict" else "")].append(i)
    stops=C.Counter();checked=0
    for (gg,unit),ii in folds.items():
        ids=[j for j,r in enumerate(complete) if r["ga"] not in gg and r["gb"] not in gg and (mode!="strict" or r["unit"]!=unit)]
        train=[complete[j] for j in ids]
        if not gate(support(train)):stops["train_support"]+=len(ii);continue
        wt=weights(train);ys=y[ids];pp={}
        for k in modelnames:
            x=X[k][ids];sc=np.sqrt(np.sum(x*x*wt[:,None],axis=0));use=sc>1e-12
            if not use.any():break
            xx=x[:,use]/sc[use];bb=np.linalg.solve(xx.T@(xx*wt[:,None])+lam*np.eye(sum(use)),xx.T@(ys*wt))
            residual=xx.T@(xx*wt[:,None])@bb+lam*bb-xx.T@(ys*wt)
            assert np.max(np.abs(residual))<1e-9
            vv=np.clip((X[k][ii][:,use]/sc[use])@bb,-1,1);pp[k]=vv;checked+=1
        if len(pp)!=len(modelnames):stops["constant_model"]+=len(ii);continue
        for k in modelnames:pred[k][ii]=pp[k]
    ok=np.isfinite(pred[modelnames[0]]);assert all(np.array_equal(ok,np.isfinite(pred[k])) for k in modelnames)
    rid=np.flatnonzero(ok);r=[complete[j] for j in rid];ss=support(r);coverage=float(w[ok].sum())
    ret=dict(mode=mode,lambda_=lam,support=ss,retained_weight=coverage,stops=dict(stops),scored=gate(ss) and coverage>=.5,fit_equation_checks=checked)
    if not ret["scored"]:return ret
    ww=weights(r);yy=y[ok];qq=q[ok];e0=yy**2;base=wmean(e0,ww)
    def improvement(mask,delta):
        if not mask.any() or not gate(support([z for z,k in zip(r,mask) if k])):return None
        wr=weights([z for z,k in zip(r,mask) if k]);return wmean(delta[mask],wr)
    out={};led=[]
    for k in modelnames:
        p=pred[k][ok];e=(yy-p)**2;diff=e0-e;mse=wmean(e,ww);d=base-mse
        gr=C.defaultdict(list)
        for j,z in enumerate(r):gr[groupset(z)].append(j)
        per=[]
        for gg,ids in gr.items():
            v=ww[ids];per.append(dict(genus_pair=list(gg),n=len(ids),improvement=wmean(diff[ids],v/v.sum())))
        units=sorted({z["unit"] for z in r});gs=sorted({t for z in r for t in (z["ga"],z["gb"])})
        du=[dict(omit=u,improvement=improvement(np.array([z["unit"]!=u for z in r]),diff)) for u in units]
        dg=[dict(omit=g,improvement=improvement(np.array([g not in (z["ga"],z["gb"]) for z in r]),diff)) for g in gs]
        frac=float(np.mean([x["improvement"]>0 for x in per]));valid_del=[x["improvement"] for x in du+dg if x["improvement"] is not None]
        # Expected direction given non-tie; predicted zero contributes chance.
        direction=.5+.5*wmean(np.sign(p)*yy,ww)/wmean(qq,ww) if wmean(qq,ww)>0 else None
        out[k]=dict(baseline_mse=base,mse=mse,relative_improvement=d/base if base>0 else None,improvement=d,direction_given_non_tie=direction,genus_pair_positive_fraction=frac,non_tie_mass=wmean(qq,ww),genus_pair_ledger=per,leave_unit=du,leave_genus=dg,robust=(d>0 and frac>=.6 and len(valid_del)>0 and min(valid_del)>0))
    if "diet" in modelnames and "combined" in modelnames:
        d=(yy-pred["diet"][ok])**2-(yy-pred["combined"][ok])**2;dm=wmean(d,ww)
        gr=C.defaultdict(list)
        for j,z in enumerate(r):gr[groupset(z)].append(j)
        frac=np.mean([wmean(d[ids],ww[ids]/ww[ids].sum())>0 for ids in gr.values()])
        du=[improvement(np.array([z["unit"]!=u for z in r]),d) for u in sorted({z["unit"] for z in r})]
        dg=[improvement(np.array([g not in (z["ga"],z["gb"]) for z in r]),d) for g in sorted({t for z in r for t in (z["ga"],z["gb"])})]
        vd=[v for v in du+dg if v is not None]
        out["incremental"]=dict(improvement=dm,relative_improvement=dm/out["diet"]["mse"] if out["diet"]["mse"]>0 else None,genus_pair_positive_fraction=float(frac),minimum_supported_deletion=min(vd) if vd else None,robust=bool(dm>0 and frac>=.6 and vd and min(vd)>0))
    for i,j in enumerate(rid):
        z=complete[j];led.append(dict(panel=z["panel"],unit=z["unit"],a=z["a"],b=z["b"],ga=z["ga"],gb=z["gb"],y=float(y[j]),q=float(q[j]),weight=float(ww[i]),pred={k:float(pred[k][j]) for k in modelnames}))
    ret.update(models=out,ledger=led)
    return ret
def model_arm(rows,f,kind,main):
    names={"morph":["morph"],"dietmatched":["morph","diet","combined"],"massmatched":["morph","mass","combined"]}[main];c=[]
    for r in rows:
        a=f.get(r["a"],{});b=f.get(r["b"],{})
        need=["morph"] if main=="morph" else ["morph","diet"] if main=="dietmatched" else ["morph","mass"]
        if any(a.get(k) is None or b.get(k) is None for k in need):continue
        x={k:(np.array(a[k])-np.array(b[k])).tolist() for k in need}
        if len(need)>1:x["combined"]=x[need[0]]+x[need[1]]
        c.append(dict(**r,X=x))
    sup=support(c);ret=dict(support=sup,coverage_original_weight=sum(r["w"] for r in c)/sum(r["w"] for r in rows),scored=gate(sup))
    if not ret["scored"]:return ret
    out={}
    for mode,lam in I.product(("genus","strict"),(.1,1.)):
        out[mode+"_"+str(lam)]=evaluate(c,names,mode,lam)
    ret["fits"]=out
    for k in names+["incremental"]:
        x=out["genus_0.1"];z=out["strict_0.1"]
        if x["scored"] and z["scored"] and k in x["models"] and k in z["models"]:
            z["models"][k]["positive_gate"]=bool(z["models"][k]["robust"] and x["models"][k]["improvement"]>0)
    return ret
def summarize(d):
    if isinstance(d,dict):return {k:summarize(v) for k,v in d.items() if k not in ("ledger","genus_pair_ledger","leave_unit","leave_genus")}
    if isinstance(d,list):return [summarize(v) for v in d]
    return d
def main():
    g=json.loads(check((BASE/"G1_RESULT.json").read_bytes(),G1HASH));traits,receipt=source(g)
    out={}
    for cohort,kind in (("bat_capture","bat"),("bat_acoustic","bat"),("M2","moth"),("P1","bird")):
        rows,audit=read_arm(g["arms"][cohort+"_m5"]);f=features(traits[kind],kind)
        results={}
        for arm in (["morph","dietmatched","massmatched"] if kind=="bat" else ["morph","dietmatched"] if kind=="bird" else ["morph"]):
            results[arm]=model_arm(rows,f,kind,arm)
        out[cohort]=dict(audit=audit,arms=results)
        print("G4_COHORT "+cohort+" "+json.dumps(summarize(out[cohort]),allow_nan=False),flush=True)
    result=dict(protocol="G4",source_receipts=receipt,cohorts=out)
    p=OUT/"G4_RESULT.json";p.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    (OUT/"G4_SUMMARY.json").write_text(json.dumps(summarize(result),indent=2,allow_nan=False)+"\n")
    print("G4_RESULT_SHA256 "+hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=="__main__":main()
