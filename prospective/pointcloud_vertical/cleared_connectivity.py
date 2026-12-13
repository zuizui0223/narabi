"""V4D fixed post-clearance profiles, graph references only."""
import argparse,hashlib,json,pathlib as P,zipfile,itertools as I
import numpy as np
from scipy import ndimage as ndi
from real_cloud import SOURCES,read,get
from halo_niche import make_masks,core_slice,calc,labelpick,stats
from clearance_niche import supported,mu
ROOT=P.Path(__file__).resolve().parents[2];OUT=ROOT/"results/pointcloud_v4d";OUT.mkdir(parents=True,exist_ok=True)
STRUCT=ndi.generate_binary_structure(3,1)
ARMS=[("h8",8,2,False,99),("h12",12,2,False,49),("h8_first",8,2,True,49),("h8_1m",8,1,False,49)]
KEYS=("C_L","C_K","C_W")
def gap(a,z):
    return float(20*(mu(a,z,2)-mu(a,z,-2)))
def eligible(occ,dom,res):
    comp=dom&~occ
    edt=ndi.distance_transform_edt(np.pad(comp,1,constant_values=False),sampling=res)[1:-1,1:-1,1:-1]
    return {r:comp&(edt>r) for r in (0,2)}
def label_profiles(lab,mask):
    # Profile counts in each core-intersecting component. Index 0 excluded.
    z=np.broadcast_to(np.arange(mask.shape[2]),mask.shape)
    ids=lab[mask];k=z[mask];n=int(lab.max())+1
    mat=np.bincount(ids*mask.shape[2]+k,minlength=n*mask.shape[2]).reshape(n,mask.shape[2])
    assert not mat[0].any()
    return mat
def geometry(a,sl,res):
    core=a[sl];lab,_=ndi.label(a,structure=STRUCT);lc=lab[sl]
    klab,_=ndi.label(core,structure=STRUCT)
    A=core.sum((0,1))
    li=labelpick(lc,core);ki=labelpick(klab,core)
    L=(lc==li).sum((0,1)) if li else np.zeros_like(A)
    K=(klab==ki).sum((0,1)) if ki else np.zeros_like(A)
    mats=label_profiles(lc,core);sizes=mats.sum(1);mats=mats[sizes>0];sizes=sizes[sizes>0]
    assert np.array_equal(mats.sum(0),A)
    z=(np.arange(len(A))+.5)*res/20
    # Weighted average of component gaps; vectorized and include 1-layer components.
    if len(sizes):
        lo=mats*np.exp(-2*z);hi=mats*np.exp(2*z)
        gs=20*((hi@z)/hi.sum(1)-(lo@z)/lo.sum(1))
        W=float(sizes@gs/sizes.sum())
        if len(sizes)==1:assert abs(W-gap(A,z))<1e-10
    else:W=None
    return dict(A=A,L=L,K=K,W=W,ncomp=int(len(sizes)),largest_share=float(L.sum()/A.sum()) if A.sum() else None)
def evaluate_masks(masks,sl,res):
    assert not (masks[2]&~masks[0]).any()
    g={r:geometry(masks[r],sl,res) for r in (0,2)}
    z=(np.arange(len(g[0]["A"]))+.5)*res/20
    out={}
    for kind in ("A","L","K"):
        if all(supported(g[r][kind],res) for r in (0,2)):
            out["C_"+kind]=gap(g[2][kind],z)-gap(g[0][kind],z)
    if "C_A" in out:out["C_W"]=g[2]["W"]-g[0]["W"]
    for kind in ("L","K","W"):
        if "C_"+kind in out and "C_A" in out:out["D_"+kind]=out["C_"+kind]-out["C_A"]
    aux={str(r):dict(ncomp=g[r]["ncomp"],largest_share=g[r]["largest_share"]) for r in (0,2)}
    profiles={str(r):{k:g[r][k].tolist() for k in ("A","L","K")} for r in (0,2)}
    return out,aux,profiles
def randomize(masks,dom,sl,rng,mode):
    v={r:masks[r].copy() for r in (0,2)}
    orig0=masks[0][sl];orig2=masks[2][sl];d=dom[sl]
    a0=v[0][sl];a2=v[2][sl]
    for j in range(d.shape[2]):
        n0=int(orig0[:,:,j].sum());n2=int(orig2[:,:,j].sum())
        if mode=="nested":
            ix=rng.choice(np.flatnonzero(d[:,:,j].ravel()),n0,replace=False)
            q=np.zeros(d.shape[:2],bool);q.ravel()[ix]=True;a0[:,:,j]=q
        else:ix=np.flatnonzero(orig0[:,:,j].ravel())
        q=np.zeros(d.shape[:2],bool);q.ravel()[rng.choice(ix,n2,replace=False)]=True;a2[:,:,j]=q
    assert not(v[2]&~v[0]).any()
    for r in (0,2):
        assert np.array_equal(v[r][sl].sum((0,1)),masks[r][sl].sum((0,1)))
    if mode=="strict_only":assert np.array_equal(v[0],masks[0])
    return v
def tests():
    d=np.ones((4,4,4),bool);sl=(slice(None),)*3
    # Same per-layer count, one pattern separated into two components.
    a=np.zeros_like(d);a[0,:,:]=True;a[3,:,:]=True
    b=np.zeros_like(d);b[:2,:,:]=True
    ga=geometry(a,sl,2);gb=geometry(b,sl,2)
    assert np.array_equal(ga["A"],gb["A"]) and ga["ncomp"]==2 and gb["ncomp"]==1
    rng=np.random.default_rng(123);m={0:a,2:a.copy()};m[2][:,:,0]=False
    for mode in ("nested","strict_only"):randomize(m,d,sl,rng,mode)
    print("V4D_TEST_PASS",flush=True)
def one_window(occ,dom,res,halo,n,seed,old):
    sl=core_slice(halo,res);m=eligible(occ,dom,res)
    o,aux,p=evaluate_masks(m,sl,res)
    for r in (0,2):
        for k in ("A","L","K"):assert p[str(r)][k]==old["observed"]["profiles"][str(r)][k],(r,k,"V4C profile mismatch")
    for k in ("C_A","C_L","C_K"):
        ov=old["observed"]["scores"].get(k)
        if ov is None:assert k not in o
        else:assert abs(o[k]-ov)<1e-10
    out=dict(observed=o,aux=aux,profile=p,references={})
    for j,mode in enumerate(("nested","strict_only")):
        rng=np.random.default_rng(seed+99991*j);draws=[];maxerr=0.
        for i in range(n):
            q=randomize(m,dom,sl,rng,mode);v,g,_=evaluate_masks(q,sl,res)
            if "C_A" in o:
                er=abs(v["C_A"]-o["C_A"]);maxerr=max(maxerr,er);assert er<1e-10
            for k in KEYS:
                if k in v and k in o and "C_A" in o:
                    d="D_"+k[-1];assert abs((v[k]-o[k])-(v[d]-o[d]))<1e-10
            draws.append(dict(scores=v,aux=g))
        ref={}
        for k in KEYS:
            s=stats(v["scores"].get(k) for v in draws)
            ref[k]=dict(null=s,contrast=float(o[k]-s["median"]) if k in o and s["n"]>=(80 if n==99 else 40) else None)
        out["references"][mode]=dict(max_A_error=maxerr,draws=draws,summary=ref)
    return out
def run(f,old,name):
    xy,z,c,ret,meta=read(f);lo=xy.min(0)+15;ws=[]
    for w in old["windows"]:
        ix,iy=w["window"];start=lo+40*np.array([ix,iy]);ent=dict(window=w["window"],arms={});ws.append(ent)
        for ai,(key,h,res,first,n) in enumerate(ARMS):
            orig=w["arms"][key]
            if "observed" not in orig:ent["arms"][key]={"stop":"V4C support stop"};continue
            occ,dom,audit=make_masks(xy,z,c,ret,start,h,res,first)
            assert occ is not None
            seed=20261213+1009*ix+37*iy+100000*(name!="Megaplot")+1000000*ai
            ent["arms"][key]=one_window(occ,dom,res,h,n,seed,orig)
    return ws
def summary(ws):
    out={}
    for key,_,_,_,_ in ARMS:
        v=[w["arms"][key] for w in ws if "observed" in w["arms"][key]]
        s=dict(admitted=len(v),observed={k:stats(a["observed"].get(k) for a in v) for k in ("C_A",*KEYS)},refs={})
        for mode in ("nested","strict_only"):
            q={}
            for k in KEYS:
                st=stats(a["references"][mode]["summary"][k]["contrast"] for a in v)
                q[k]=dict(contrast=st,valid_draws=stats(a["references"][mode]["summary"][k]["null"]["n"] for a in v))
            q["max_A_error"]=max((a["references"][mode]["max_A_error"] for a in v),default=None)
            st=q["C_L"]["contrast"];q["gate"]=bool(st["n"]>=10 and st["positive"]/st["n"]>=.75 and st["median"]>0)
            s["refs"][mode]=q
        s["both_gate"]=all(x["gate"] for x in s["refs"].values())
        s["components"]={str(r):stats(a["aux"][str(r)]["ncomp"] for a in v) for r in (0,2)}
        out[key]=s
    return out
def main():
    tests();ap=argparse.ArgumentParser();ap.add_argument("archive",type=P.Path);args=ap.parse_args()
    sha=hashlib.sha256(args.archive.read_bytes()).hexdigest();assert sha=="fc9af020e45ad46bbf13a3cb9f7bff405b9ccb2cd48300dee3f7c0cc5d61af3e"
    with zipfile.ZipFile(args.archive) as z:
        assert z.testzip() is None;name=next(n for n in z.namelist() if P.PurePosixPath(n).name=="V4C_RESULT.json");raw=z.read(name)
    assert hashlib.sha256(raw).hexdigest()=="5853c3b976c8c9b43b4ce4c0b7dd3978e26bc663f1007aaf0de30032084fb3bc"
    old=json.loads(raw);out=dict(archive_sha256=sha,sources={})
    for name,url,kind,expected in SOURCES[:2]:
        f,receipt=get(name,url,kind,expected)
        try:ws=run(f,old["sources"][name],name)
        finally:f.unlink(missing_ok=True)
        s=summary(ws);out["sources"][name]=dict(source=receipt,windows=ws,summary=s)
        for k,v in s.items():print("V4D "+name+" "+k+" "+json.dumps(v,allow_nan=False),flush=True)
    (OUT/"V4D_RESULT.json").write_text(json.dumps(out,allow_nan=False,separators=(",",":"))+"\n")
if __name__=="__main__":main()
