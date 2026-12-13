"""V4A: hypothetical clearance-conditioned heights on V3A return masks."""
import argparse,hashlib,zipfile,json,itertools as I,pathlib as P
import numpy as np
from scipy import ndimage as ndi
from real_cloud import SOURCES,read,get,profile
from metrics import normalize
from topology import volume,geom
ROOT=P.Path(__file__).resolve().parents[2];OUT=ROOT/"results/pointcloud_v4a";OUT.mkdir(parents=True,exist_ok=True)
BETAS=(-2,0,2);PAIR=list(I.combinations(BETAS,2));STRUCT=ndi.generate_binary_structure(3,1)
def profiles(occ,dom,res):
    comp=dom&~occ
    d=ndi.distance_transform_edt(np.pad(comp,1,constant_values=False),sampling=res)[1:-1,1:-1,1:-1]
    ans={}
    for q in (0,2,4):
        eligible=comp&(d>q);lab,n=ndi.label(eligible,structure=STRUCT)
        cnt=np.bincount(lab[eligible],minlength=n+1);cnt[0]=0
        big=int(cnt.max(initial=0));ties=int((cnt[1:]==big).sum()) if big else 0
        largest=lab==int(np.flatnonzero(cnt==big)[0]) if big else np.zeros_like(dom)
        ans[str(q)]={"A":eligible.sum((0,1)).tolist(),"L":largest.sum((0,1)).tolist(),"ties":ties}
    return ans
def mu(a,z,beta):
    w=np.asarray(a,float)*np.exp(beta*z);return float(w@z/w.sum())
def supported(a,res):
    return np.sum(a)>=20*(2/res)**3 and np.count_nonzero(a)>=3
def evaluate(pr,res):
    z=(np.arange(len(pr["0"]["A"]))+.5)*res/20
    ans={}
    for kind in ("A","L"):
        a=np.array(pr["0"][kind],float);b=np.array(pr["2"][kind],float);c=np.array(pr["4"][kind],float)
        out=dict(n0=int(a.sum()),n2=int(b.sum()),n4=int(c.sum()),layers0=int(np.count_nonzero(a)),layers2=int(np.count_nonzero(b)),feasible4=bool(supported(c,res)))
        ans[kind]=out
        if not(supported(a,res) and supported(b,res)):out["stop"]="insufficient capacity";continue
        m={str(r):{str(k):mu(v,z,k) for k in BETAS} for r,v in [(0,a),(2,b)]}
        assert all(np.all(np.diff(list(v.values()))>0) for v in m.values())
        out["mean_m"]={r:{k:2+20*v for k,v in q.items()} for r,q in m.items()}
        out["same_beta_shift"]={str(k):20*(m["2"][str(k)]-m["0"][str(k)]) for k in BETAS}
        out["cross_gaps"]={};out["common_gap_change"]={}
        for lo,hi in PAIR:
            out["common_gap_change"][f"{lo}:{hi}"]=20*((m["2"][str(hi)]-m["2"][str(lo)])-(m["0"][str(hi)]-m["0"][str(lo)]))
            for rl,rh in [(0,2),(2,0)]:
                out["cross_gaps"][f"{lo}@{rl}:{hi}@{rh}"]=20*(m[str(rh)][str(hi)]-m[str(rl)][str(lo)])
        if kind=="A":
            assert np.all(b<=a)
            q=np.divide(b,a,out=np.zeros_like(a),where=a>0)
            errs=[]
            for k in BETAS:
                w=a*np.exp(k*z);w/=w.sum();v=w@q
                cov=w@(z*q)-(w@z)*v
                errs.append(abs(cov/v-(m["2"][str(k)]-m["0"][str(k)])))
            out["identity_error"]=float(max(errs));assert max(errs)<1e-10
    return ans
def stats(v):
    v=list(v);return dict(n=len(v),min=float(min(v)) if v else None,median=float(np.median(v)) if v else None,max=float(max(v)) if v else None)
def signs(v):
    v=list(v);return dict(**stats(v),positive=sum(x>1e-10 for x in v),negative=sum(x< -1e-10 for x in v),ties=sum(abs(x)<=1e-10 for x in v))
def summarize(windows,arm,kind):
    v=[w["arms"][arm][kind] for w in windows];g=[z for z in v if "same_beta_shift" in z]
    s=dict(attempted=len(v),admitted=len(g),engineering_gate=len(g)>=10,feasible4=sum(z["feasible4"] for z in v))
    if not g:return s
    s["same_beta_shift"]={k:signs(z["same_beta_shift"][k] for z in g) for k in g[0]["same_beta_shift"]}
    s["common_gap_change"]={k:signs(z["common_gap_change"][k] for z in g) for k in g[0]["common_gap_change"]}
    s["cross_gaps"]={k:signs(z["cross_gaps"][k] for z in g) for k in g[0]["cross_gaps"]}
    s["scenarios_with_context_reversal"]=sum(q["positive"]>0 and q["negative"]>0 for q in s["cross_gaps"].values())
    s["scenarios_any_reversed"]=sum(q["negative"]>0 for q in s["cross_gaps"].values())
    if kind=="A":s["max_identity_error"]=max(z["identity_error"] for z in g)
    if len(g)>1:
        concord=[]
        for k in g[0]["cross_gaps"]:
            vals=[z["cross_gaps"][k] for z in g]
            concord.append(float(np.mean([.5 if abs(a)<=1e-10 or abs(b)<=1e-10 else float(a*b>0) for a,b in I.combinations(vals,2)])))
        s["cross_window_rank_concordance"]=float(np.mean(concord))
    return s
def sensitivity(windows,arm,kind):
    pairs=[(w["arms"]["primary"][kind],w["arms"][arm][kind]) for w in windows]
    pairs=[(a,b) for a,b in pairs if "same_beta_shift" in a and "same_beta_shift" in b]
    if not pairs:return {"n":0}
    return dict(n=len(pairs),abs_beta0_shift_difference=stats(abs(a["same_beta_shift"]["0"]-b["same_beta_shift"]["0"]) for a,b in pairs),cross_gap_sign_disagreements=int(sum(np.sign(a["cross_gaps"][k])!=np.sign(b["cross_gaps"][k]) for a,b in pairs for k in a["cross_gaps"])),cross_gap_comparisons=6*len(pairs))
def run(f,archive):
    xy,z,c,ret,meta=read(f);lo=xy.min(0)+15
    expected={tuple(w["window"]):w for w in archive["windows"] if "primary" in w};ws=[]
    for (ix,iy),old in expected.items():
        u=xy-(lo+40*np.array([ix,iy]));target=np.flatnonzero(np.all((u>=0)&(u<40),axis=1))
        h=normalize(xy,z,c==2,target);v=np.isfinite(h)&(h>=-1);ux=u[target][v];vh=np.maximum(h[v],0);vc=c[target][v];vr=ret[target][v]
        mask=np.zeros((20,20),bool);mask[tuple(np.floor(ux/2).astype(int).T)]=True
        veg=np.isin(vc,[1,3,4,5]);pr=profile(ux[veg],vh[veg]);assert abs(pr["H95"]-old["H95"])<1e-9
        ca=np.isin(vc,[1,3,4,5,6]);x=ux[ca];y=vh[ca];rr=vr[ca];dom=np.repeat(mask[:,:,None],10,axis=2)
        occ=volume(x,y,dom,2);g=geom(occ,dom,2)
        assert g["occupied"]==old["primary"]["occupied"] and g["domain"]==old["primary"]["domain"]
        pp=profiles(occ,dom,2)
        for k in pp:
            assert np.allclose(np.array(pp[k]["A"])/mask.sum(),old["primary"]["complement"][k]["layer_fraction"])
            assert abs(sum(pp[k]["L"])/dom.sum()-old["primary"]["complement"][k]["largest_fraction"])<1e-12
        dom1=np.repeat(np.repeat(mask,2,axis=0),2,axis=1);dom1=np.repeat(dom1[:,:,None],20,axis=2)
        allpr={"primary":pp,"first":profiles(volume(x[rr==1],y[rr==1],dom,2),dom,2),"one_m":profiles(volume(x,y,dom1,1),dom1,1)}
        ws.append(dict(window=[ix,iy],H95=pr["H95"],profile=allpr,arms={k:evaluate(q,1 if k=="one_m" else 2) for k,q in allpr.items()}))
    summary={a:{k:summarize(ws,a,k) for k in ("A","L")} for a in ("primary","first","one_m")}
    summary["paired_sensitivity"]={a:{k:sensitivity(ws,a,k) for k in ("A","L")} for a in ("first","one_m")}
    return dict(summary=summary,windows=ws,units=meta["z_unit_verified"])
def main():
    ap=argparse.ArgumentParser();ap.add_argument("archive",type=P.Path);args=ap.parse_args()
    with zipfile.ZipFile(args.archive) as z:
        assert z.testzip() is None;name=next(n for n in z.namelist() if P.PurePosixPath(n).name=="V3A_RESULT.json");raw=z.read(name);old=json.loads(raw)
    out=dict(archive_sha256=hashlib.sha256(args.archive.read_bytes()).hexdigest(),ledger_sha256=hashlib.sha256(raw).hexdigest(),sources={})
    for name,url,kind,sha in SOURCES[:2]:
        f,receipt=get(name,url,kind,sha)
        try:
            assert receipt["sha256"]==old[name]["source"]["sha256"]
            ans=run(f,old[name]);out["sources"][name]=ans
            for a in ("primary","first","one_m"):
                for k in ("A","L"):print("V4A "+name+" "+a+" "+k+" "+json.dumps(ans["summary"][a][k],allow_nan=False),flush=True)
            print("V4A_SENS "+name+" "+json.dumps(ans["summary"]["paired_sensitivity"],allow_nan=False),flush=True)
        finally:f.unlink(missing_ok=True)
    (OUT/"V4A_RESULT.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
