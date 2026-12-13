"""V5D: spatially held-out local terrain reconstruction; reuse V5C unchanged graph endpoints."""
import argparse,hashlib,json,pathlib as P
import numpy as np
from scipy.spatial import cKDTree
import requests,laspy
import finland_external as base
ROOT=P.Path(__file__).resolve().parents[2]
EXPECTED_SHA={
"test1.laz":"e7edeeec581bcf81714472451244406b01e7d7fdbd2e6418b33be854eead619b",
"test2.laz":"2809d0c41141b12f4f3ffcb42ad0abdc3bd5c2ad8066d60ff287a853d013837d",
"train1.laz":"e847485729564573804c78d58d49e585a6f71684433882c7f3d90df58fa6da78",
"train2.laz":"e14b5de59f8cf95d00711ffb37f6216142d89a55276119bb4ebc880e024f8179",
"train3.laz":"968c7d033ff7e254899a506be04eb645a243ca0227b238a9f6d585100ce8570f",
"train4.laz":"eaddf8f182d8f577529d01c83b473c524ea1779e04d64d69f410258de0e0bdd2"}
def bins(xy,z):
    g=np.floor(xy/.25).astype(int);_,inv=np.unique(g,axis=0,return_inverse=True)
    order=np.argsort(inv,kind="stable");groups=np.split(order,np.flatnonzero(np.diff(inv[order]))+1)
    return np.array([np.median(np.column_stack((xy[q],z[q])),axis=0) for q in groups])
def predict(g,xy):
    if len(g)<3:return np.full(len(xy),np.nan)
    tree=cKDTree(g[:,:2]);d,i=tree.query(xy,k=4,distance_upper_bound=3)
    ok=np.isfinite(d);safe=np.minimum(i,len(g)-1);w=np.where(ok,1/np.maximum(d,.001)**2,0.)
    z=np.divide((w*g[safe,2]).sum(1),w.sum(1),out=np.full(len(xy),np.nan),where=w.sum(1)>0)
    exact=d[:,0]<1e-9;z[exact]=g[safe[exact,0],2]
    z[~exact&((ok.sum(1)<3)|(d[:,0]>1.5))]=np.nan
    return z
def error(v):
    v=np.asarray(v,float);return dict(n=len(v),median_abs=float(np.median(abs(v))) if len(v) else None,q95_abs=float(np.quantile(abs(v),.95)) if len(v) else None,bias=float(np.mean(v)) if len(v) else None,rmse=float(np.sqrt(np.mean(v*v))) if len(v) else None)
def cv(g):
    ij=np.floor(g[:,:2]).astype(int);fold=(ij[:,0]%2)*2+ij[:,1]%2
    inside=np.all((g[:,:2]>=0)&(g[:,:2]<16),axis=1);err=[];rows=[]
    for i in range(4):
        a=(fold==i)&inside;te=g[a];p=predict(g[fold!=i],te[:,:2]);ok=np.isfinite(p);v=p[ok]-te[ok,2]
        err.extend(v);rows.append(dict(fold=i,held=len(te),coverage=float(ok.mean()) if len(te) else 0,**error(v)))
    e=error(err);gate=bool(sum(x["held"] for x in rows)>=20 and all(x["held"]>=5 and x["coverage"]>=.8 for x in rows) and e["n"] and e["median_abs"]<=.25 and e["q95_abs"]<=.75)
    return dict(folds=rows,pooled=e,gate=gate)
def test():
    x,y=np.meshgrid(np.arange(-2,18,.25),np.arange(-2,18,.25));g=np.column_stack((x.ravel(),y.ravel(),10+.05*x.ravel()+.03*y.ravel()))
    assert cv(g)["gate"]
    assert np.isnan(predict(g,np.array([[100.,100.]]))[0])
    assert abs(predict(g,g[:1,:2])[0]-g[0,2])<1e-10
    print("V5D_TEST_PASS",flush=True)
def load(path,d):
    las=laspy.read(path);fields=list(las.point_format.dimension_names);crs=las.header.parse_crs()
    d["header"]=dict(points=len(las.points),fields=fields,crs=crs.to_wkt() if crs else None,mins=las.header.mins.tolist(),maxs=las.header.maxs.tolist(),scales=las.header.scales.tolist())
    if crs:
        parts=crs.sub_crs_list if crs.is_compound else [crs]
        hor=next((q for q in parts if q.is_projected),None);ver=next((q for q in parts if q.is_vertical),None)
        if hor is None or any(abs(float(q.unit_conversion_factor)-1)>1e-8 for q in hor.axis_info[:2]):raise ValueError("horizontal CRS not projected metres")
        if ver is not None and (abs(float(ver.axis_info[0].unit_conversion_factor)-1)>1e-8 or ver.axis_info[0].direction.lower()!="up"):raise ValueError("vertical CRS conflict")
    if "semantic_GT" not in fields:raise ValueError("missing semantic_GT")
    c=np.asarray(las["semantic_GT"]);assert np.isfinite(c).all() and np.array_equal(c,c.astype(int)) and np.isin(c,np.arange(6)).all()
    c=c.astype(int);xy=np.column_stack((las.x,las.y));z=np.asarray(las.z)
    v=~np.asarray(las.withheld,dtype=bool)&np.isfinite(z)&np.isfinite(xy).all(1)
    lo=xy[v].min(0);hi=xy[v].max(0);center=(lo+hi)/2
    if np.any(hi-lo<16):raise ValueError("extent below fixed 16m footprint")
    u=xy-(center-8);ground=v&(c==0)&np.all((u>=-4)&(u<20),axis=1)
    if ground.sum()<20:raise ValueError("too few ground points")
    g=bins(u[ground],z[ground]);a=dict(ground_points=int(ground.sum()),ground_bins=len(g),raw_ground_median=float(np.median(z[ground])),cv=cv(g),unit_basis="metric source; explicit CRS absent" if crs is None else "metric projected header")
    d["terrain"]=a
    if not a["cv"]["gate"]:raise ValueError("terrain spatial CV gate")
    target=v&np.all((u>=0)&(u<16),axis=1);xy=u[target];zz=z[target];cc=c[target];h=zz-predict(g,xy);ok=np.isfinite(h)
    core=np.all((xy>=4)&(xy<12),axis=1)
    def frac(m):return float(ok[m].mean()) if m.any() else 0
    a.update(prediction_support=frac(np.ones(len(h),bool)),core_prediction_support=frac(core),halo_prediction_support=frac(~core),below_minus1=float(np.mean(h[ok]<-1)) if ok.any() else None,ground_residual=error(h[ok&(cc==0)]),target_points=len(h))
    if min(a["prediction_support"],a["core_prediction_support"],a["halo_prediction_support"])<.8 or a["below_minus1"]>=.05:raise ValueError("terrain prediction support gate")
    keep=ok&(h>=-1);return xy[keep],np.maximum(h[keep],0),cc[keep]
def main():
    test();ap=argparse.ArgumentParser();ap.add_argument("file",choices=sorted(base.EXPECTED));args=ap.parse_args();name=args.file
    out=ROOT/"results/pointcloud_v5d"/name.replace(".laz","");out.mkdir(parents=True,exist_ok=True)
    d=dict(name=name,record=17172162,actual_clearance=[0,1]);path=out/name
    try:
        r=requests.get("https://zenodo.org/api/records/17172162",timeout=(10,30));r.raise_for_status();j=r.json()
        f=next(q for q in j["files"] if q["key"]==name)
        d["source"]=base.receipt(f,path);assert d["source"]["sha256"]==EXPECTED_SHA[name]
        base.load=load
        base.run(path,d,20261213+1009*sorted(base.EXPECTED).index(name))
    except Exception as e:d["stop"]=type(e).__name__+": "+str(e)
    finally:
        path.unlink(missing_ok=True)
        (out/"V5D_FILE.json").write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
    print("V5D_FILE "+name+" "+json.dumps({k:v for k,v in d.items() if k not in ("header","arms")},allow_nan=False),flush=True)
    if "arms" in d:
        for k,v in d["arms"].items():print("V5D_ARM "+name+" "+k+" "+json.dumps({q:x for q,x in v.items() if q!="profiles"},allow_nan=False),flush=True)
if __name__=="__main__":main()
