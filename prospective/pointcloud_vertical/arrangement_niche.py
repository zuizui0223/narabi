"""V4B signed decomposition and layer-count-preserving reference."""
import argparse,hashlib,zipfile,json,pathlib as P,itertools as I
import numpy as np
from scipy import ndimage as ndi
from metrics import normalize
from real_cloud import SOURCES,read,get
from topology import volume,shuffle
from clearance_niche import profiles as original_profiles,evaluate
ROOT=P.Path(__file__).resolve().parents[2]
OUT=ROOT/"results/pointcloud_v4b";OUT.mkdir(parents=True,exist_ok=True)
STRUCT=ndi.generate_binary_structure(3,1)
PAIRS=("-2:0","-2:2","0:2")
KEYS=("C_A","C_L","D","cross_A","cross_L")
def profiles(occ,dom,res,boundary):
    if boundary=="full":return original_profiles(occ,dom,res)
    comp=dom&~occ
    d=ndi.distance_transform_edt(np.pad(comp,((1,1),(1,1),(0,0)),constant_values=False),sampling=res)[1:-1,1:-1,:]
    out={}
    for q in (0,2,4):
        a=comp&(d>q)
        lab,n=ndi.label(a,structure=STRUCT)
        cnt=np.bincount(lab[a],minlength=n+1);cnt[0]=0
        big=int(cnt.max(initial=0))
        l=(lab==int(np.flatnonzero(cnt==big)[0])) if big else np.zeros_like(a)
        out[str(q)]=dict(A=a.sum((0,1)).tolist(),L=l.sum((0,1)).tolist(),ties=int((cnt[1:]==big).sum()) if big else 0)
    return out
def scores(occ,dom,res,boundary):
    a=evaluate(profiles(occ,dom,res,boundary),res)
    out={}
    for k,kind in [("C_A","A"),("C_L","L")]:
        v=a[kind]
        if "common_gap_change" in v:
            out[k]=v["common_gap_change"]
            out["cross_"+kind]=v["cross_gaps"]["0@0:2@2"]
    if "C_A" in out and "C_L" in out:
        out["D"]={k:float(out["C_L"][k]-out["C_A"][k]) for k in PAIRS}
        for k in PAIRS:assert abs(out["C_A"][k]+out["D"][k]-out["C_L"][k])<1e-10
    return out
def val(s,k,p="-2:2"):
    v=s.get(k)
    if v is None:return None
    return v[p] if isinstance(v,dict) else v
def stat(v):
    v=[float(x) for x in v if x is not None]
    return dict(n=len(v),min=min(v,default=None),median=float(np.median(v)) if v else None,max=max(v,default=None),positive=sum(x>1e-10 for x in v),negative=sum(x<-1e-10 for x in v),ties=sum(abs(x)<=1e-10 for x in v))
def paired(a,b,k,p="-2:2"):
    x,y=val(a,k,p),val(b,k,p)
    return None if x is None or y is None else float(x-y)
def test():
    dom=np.ones((20,20,10),bool);occ=np.zeros_like(dom)
    full=scores(occ,dom,2,"full");openz=scores(occ,dom,2,"open_z")
    assert full["C_A"]["-2:2"]<0 and abs(openz["C_A"]["-2:2"])<1e-10
    assert abs(full["D"]["-2:2"])<1e-10 and abs(openz["D"]["-2:2"])<1e-10
    # Completely occupied cannot be scored; not interpreted as zero compression.
    assert scores(dom,dom,2,"full")=={}
    rng=np.random.default_rng(1);occ[3:5,4:6,:]=True
    q=shuffle(occ,dom,rng)
    assert np.array_equal(q.sum((0,1)),occ.sum((0,1)))
    print("V4B_TEST_PASS",flush=True)
def masks(f,source):
    xy,z,c,ret,meta=read(f);lo=xy.min(0)+15
    for old in source["windows"]:
        ix,iy=old["window"];u=xy-(lo+40*np.array([ix,iy]))
        target=np.flatnonzero(np.all((u>=0)&(u<40),axis=1))
        h=normalize(xy,z,c==2,target);v=np.isfinite(h)&(h>=-1)
        ux=u[target][v];vh=np.maximum(h[v],0);vc=c[target][v];vr=ret[target][v]
        m=np.zeros((20,20),bool);m[tuple(np.floor(ux/2).astype(int).T)]=True
        ca=np.isin(vc,[1,3,4,5,6]);x=ux[ca];y=vh[ca];rr=vr[ca]
        dom=np.repeat(m[:,:,None],10,axis=2)
        dom1=np.repeat(np.repeat(m,2,axis=0),2,axis=1);dom1=np.repeat(dom1[:,:,None],20,axis=2)
        arms={"primary":(volume(x,y,dom,2),dom,2),"first":(volume(x[rr==1],y[rr==1],dom,2),dom,2),"one_m":(volume(x,y,dom1,1),dom1,1)}
        for k,(o,d,s) in arms.items():
            assert original_profiles(o,d,s)==old["profile"][k],(ix,iy,k,"V4A ledger mismatch")
        yield dict(window=[ix,iy],H95=old["H95"]),arms
def one_window(w,arms,source):
    w["arms"]={}
    for name,(occ,dom,res) in arms.items():
        w["arms"][name]={}
        for bd in ("full","open_z"):
            w["arms"][name][bd]=dict(observed=scores(occ,dom,res,bd),empty=scores(np.zeros_like(occ),dom,res,bd))
    occ,dom,res=arms["primary"];ix,iy=w["window"]
    rng=np.random.default_rng(20261213+1009*ix+37*iy+(0 if source=="Megaplot" else 100000))
    ref={bd:[] for bd in ("full","open_z")}
    for i in range(199):
        q=shuffle(occ,dom,rng)
        for bd in ref:ref[bd].append(scores(q,dom,res,bd))
    for bd,vals in ref.items():
        a=w["arms"]["primary"][bd];a["null_draws"]=vals
        a["reference"]={}
        for k in KEYS:
            for p in (PAIRS if k in ("C_A","C_L","D") else ("-2:2",)):
                v=[val(s,k,p) for s in vals];st=stat(v);o=val(a["observed"],k,p)
                a["reference"][k+":"+p]=dict(summary=st,observed=o,contrast=float(o-st["median"]) if st["n"]>=160 and o is not None else None)
    return w
def summarize(windows):
    out={}
    for name in ("primary","first","one_m"):
        for bd in ("full","open_z"):
            a=[w["arms"][name][bd] for w in windows]
            z={}
            for k in KEYS:
                for p in (PAIRS if k in ("C_A","C_L","D") else ("-2:2",)):
                    key=k+":"+p
                    st=dict(observed=stat(val(v["observed"],k,p) for v in a),empty=stat(val(v["empty"],k,p) for v in a),observed_minus_empty=stat(paired(v["observed"],v["empty"],k,p) for v in a))
                    if name=="primary":
                        st.update(null_medians=stat(v["reference"][key]["summary"]["median"] for v in a if v["reference"][key]["summary"]["n"]>=160),obs_minus_null=stat(v["reference"][key]["contrast"] for v in a),null_draw_support=stat(v["reference"][key]["summary"]["n"] for v in a))
                    z[key]=st
            out[name+":"+bd]=z
        a=[w["arms"][name] for w in windows]
        out[name+":boundary_difference"]={k+":"+p:stat(paired(v["full"]["observed"],v["open_z"]["observed"],k,p) for v in a) for k in KEYS for p in (PAIRS if k in ("C_A","C_L","D") else ("-2:2",))}
    return out
def main():
    test();ap=argparse.ArgumentParser();ap.add_argument("archive",type=P.Path);args=ap.parse_args()
    with zipfile.ZipFile(args.archive) as z:
        assert z.testzip() is None
        names=[n for n in z.namelist() if P.PurePosixPath(n).name=="V4A_RESULT.json"];assert len(names)==1
        raw=z.read(names[0]);old=json.loads(raw)
    assert len(old["sources"]["Megaplot"]["windows"])==18 and len(old["sources"]["MixedConifer"]["windows"])==1
    out=dict(archive_sha256=hashlib.sha256(args.archive.read_bytes()).hexdigest(),ledger_sha256=hashlib.sha256(raw).hexdigest(),sources={})
    for name,url,kind,expected in SOURCES[:2]:
        f,receipt=get(name,url,kind,expected)
        try:ws=[one_window(w,arms,name) for w,arms in masks(f,old["sources"][name])]
        finally:f.unlink(missing_ok=True)
        s=summarize(ws);out["sources"][name]=dict(source=receipt,windows=ws,summary=s)
        for k,v in s.items():
            # Full adjacent-pair and per-window draws in artifact; compact exact extreme pair summaries in logs.
            print("V4B "+name+" "+k+" "+json.dumps({q:x for q,x in v.items() if q.endswith(":-2:2") or q.startswith("cross_")},allow_nan=False),flush=True)
    (OUT/"V4B_RESULT.json").write_text(json.dumps(out,allow_nan=False,separators=(",",":"))+"\n")
    print("V4B_HASH "+json.dumps({k:out[k] for k in ("archive_sha256","ledger_sha256")}),flush=True)
if __name__=="__main__":main()
