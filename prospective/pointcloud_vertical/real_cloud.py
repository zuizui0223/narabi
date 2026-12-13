"""V1B: checksum-pinned real cloud, equal-column vertical profiles and thinning."""
import hashlib,json,pathlib as P,itertools as I,math
import numpy as np
import requests,laspy
from metrics import normalize
ROOT=P.Path(__file__).resolve().parents[2]
OUT=ROOT/"results/pointcloud_v1b";OUT.mkdir(parents=True,exist_ok=True)
SOURCES=[
("Megaplot","https://raw.githubusercontent.com/r-lidar/lidR/master/inst/extdata/Megaplot.laz","git","c63c63d317fc728e7bfe6608d0338cb9651a3dfb"),
("MixedConifer","https://raw.githubusercontent.com/r-lidar/lidR/master/inst/extdata/MixedConifer.laz","git","4dd67faeb32edb3ab9a4e52802e4fba041fb7420"),
("Asiago_pre","https://zenodo.org/records/17934978/files/Asiago_preTaglio_AirborneLS-UTM32.laz?download=1","md5","8f8ede7c55b64540c3bd86e80ad92869")]
GRID=np.linspace(0,1.5,61)
def profile(xy,h,weighted=True):
    if len(h)<20 or np.sum(h>2)<20:return None
    H=float(np.quantile(h[h>2],.95))
    if not np.isfinite(H) or H<=0:return None
    r=h/H
    if weighted:
        _,inv,n=np.unique(np.floor(xy/2).astype(int),axis=0,return_inverse=True,return_counts=True)
        w=1/n[inv]
    else:w=np.ones(len(h))
    order=np.argsort(r);rr=r[order];cs=np.r_[0,np.cumsum(w[order])];cs/=cs[-1]
    cdf=cs[np.searchsorted(rr,GRID,side="right")]
    frac=[float(w[r<1/3].sum()/w.sum()),float(w[(r>=1/3)&(r<2/3)].sum()/w.sum()),float(w[r>=2/3].sum()/w.sum())]
    return dict(H95=H,n=len(h),n_columns=int(len(np.unique(np.floor(xy/2).astype(int),axis=0))),cdf=cdf.tolist(),bands=frac)
def dist(a,b):
    return float(np.mean(np.abs(np.array(a["cdf"])-b["cdf"])))
def get(name,url,kind,expected):
    with requests.get(url,stream=True,timeout=(10,30),headers={"User-Agent":"narabi reproducible point cloud pilot"}) as r:
        r.raise_for_status();b=bytearray()
        for chunk in r.iter_content(1<<20):
            b.extend(chunk)
            if len(b)>30_000_000:raise ValueError("size cap")
    value=hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest() if kind=="git" else hashlib.md5(b).hexdigest()
    if value!=expected:raise ValueError("source hash mismatch")
    f=OUT/(name+".laz");f.write_bytes(b)
    return f,dict(bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),verified=kind+":"+value)
def read(f):
    p=laspy.read(f);crs=p.header.parse_crs();parts=crs.sub_crs_list if crs and crs.is_compound else [crs] if crs else []
    hor=next((x for x in parts if x.is_projected),None);ver=next((x for x in parts if x.is_vertical),None)
    if crs and hor is None:raise ValueError("explicit CRS is not projected")
    fac=float(hor.axis_info[0].unit_conversion_factor) if hor else 1.
    if hor and abs(fac-float(hor.axis_info[1].unit_conversion_factor))>1e-12:raise ValueError("unequal horizontal units")
    if ver is not None and ver.axis_info[0].direction.lower()!="up":raise ValueError("non-up vertical axis")
    zfac=float(ver.axis_info[0].unit_conversion_factor) if ver else 1.
    cls=np.asarray(p.classification);keep=~np.asarray(p.withheld,dtype=bool)&~np.isin(cls,[7,18])
    xy=np.column_stack((np.asarray(p.x)[keep]*fac,np.asarray(p.y)[keep]*fac))
    z=np.asarray(p.z)[keep]*zfac;c=cls[keep];ret=np.asarray(p.return_number)[keep]
    meta=dict(header_points=len(p.points),retained=len(z),crs=crs.to_wkt() if crs else None,horizontal_m_factor=fac,vertical_m_factor=zfac,xy_unit_verified=hor is not None,z_unit_verified=ver is not None,engineering_only=True,class_counts={str(k):int((c==k).sum()) for k in np.unique(c)},bounds=[xy.min(0).tolist(),xy.max(0).tolist()])
    return xy,z,c,ret,meta
def run(f):
    xy,z,c,ret,meta=read(f)
    if (c==2).sum()<3:return dict(meta=meta,stop="missing classified ground")
    # use whole cloud for the fixed window survey; normalize only once.
    lo=xy.min(0)+15;hi=xy.max(0)-15
    nx=int((hi[0]-lo[0])//40);ny=int((hi[1]-lo[1])//40)
    if nx<1 or ny<1:return dict(meta=meta,stop="no 40m window with margin")
    windows=[];rng=np.random.default_rng(20261213)
    for ix,iy in list(I.product(range(nx),range(ny)))[:36]:
        start=lo+40*np.array([ix,iy]);u=xy-start
        target=np.flatnonzero(np.all((u>=0)&(u<40),axis=1))
        if len(target)<100:windows.append(dict(window=[ix,iy],stop="low returns"));continue
        h=normalize(xy,z,c==2,target);valid=np.isfinite(h)&(h>=-1)
        vxy=u[target][valid];vh=np.maximum(h[valid],0);vc=c[target][valid];vr=ret[target][valid]
        cov=len(np.unique(np.floor(vxy/2).astype(int),axis=0))/400
        w=dict(window=[ix,iy],returns=len(target),ground_supported=float(np.mean(np.isfinite(h))),coverage=cov)
        windows.append(w)
        if valid.sum()<100 or w["ground_supported"]<.8 or cov<.8:w["stop"]="coverage/normalization gate";continue
        veg=np.isin(vc,[1,3,4,5]);x=vxy[veg];y=vh[veg]
        pr=profile(x,y)
        if pr is None:w["stop"]="vegetation support";continue
        w["primary"]=pr
        w["raw"]=profile(x,y,False)
        w["first"]=profile(vxy[veg&(vr==1)],vh[veg&(vr==1)])
        labels=np.isin(vc,[3,4,5]);w["classified_only"]=profile(vxy[labels],vh[labels])
        trials=[]
        for i in range(20):
            a=rng.choice(len(y),len(y)//2,replace=False);q=profile(x[a],y[a])
            if q:trials.append([abs(pr["H95"]-q["H95"]),dist(pr,q)])
        w["thinning"]=dict(n=len(trials),median_abs_h95=float(np.median(np.array(trials)[:,0])) if trials else None,median_cdf_distance=float(np.median(np.array(trials)[:,1])) if trials else None)
    good=[w for w in windows if "primary" in w];pairs=[]
    for a,b in I.combinations(good,2):
        p,q=a["primary"],b["primary"];dh=abs(p["H95"]-q["H95"])/((p["H95"]+q["H95"])/2)
        pairs.append(dict(a=a["window"],b=b["window"],relative_height_difference=dh,profile_distance=dist(p,q),matched=dh<=.1))
    summary=dict(n_windows=len(windows),admitted=len(good),pairs=len(pairs))
    for k,group in (("similar_h95",[p for p in pairs if p["matched"]]),("other_h95",[p for p in pairs if not p["matched"]])):
        summary[k]=dict(n=len(group),median_cdf_distance=float(np.median([p["profile_distance"] for p in group])) if group else None,max_cdf_distance=max([p["profile_distance"] for p in group],default=None))
    for k,other in (("raw","raw"),("first","first"),("classified_only","classified_only")):
        ds=[dist(w["primary"],w[other]) for w in good if w[other]]
        summary[k+"_vs_primary"]=dict(n=len(ds),median_cdf_distance=float(np.median(ds)) if ds else None)
    tr=[w["thinning"] for w in good if w["thinning"]["n"]]
    summary["thinning"]=dict(n=len(tr),median_abs_h95=float(np.median([w["median_abs_h95"] for w in tr])) if tr else None,median_cdf_distance=float(np.median([w["median_cdf_distance"] for w in tr])) if tr else None)
    return dict(meta=meta,summary=summary,windows=windows,pairs=pairs)
def main():
    result={}
    for n,u,k,h in SOURCES:
        entry=dict(url=u);result[n]=entry;f=None
        try:f,receipt=get(n,u,k,h);entry["source"]=receipt;entry.update(run(f))
        except Exception as e:entry["stop"]=str(e)
        finally:
            if f:f.unlink(missing_ok=True)
        print("V1B "+n+" "+json.dumps({k:v for k,v in entry.items() if k not in ("windows","pairs","meta")},allow_nan=False),flush=True)
    (OUT/"V1B_RESULT.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("V1B_GEOMETRY_SOURCES",sum(x.get("summary",{}).get("admitted",0)>0 for x in result.values()))
if __name__=="__main__":main()
