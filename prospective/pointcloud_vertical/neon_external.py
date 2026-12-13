"""V5A bounded independent NEON forest tile challenge."""
import argparse,hashlib,json,pathlib as P,re,sys,time
import numpy as np
import requests,laspy
from pyproj import CRS,Transformer
from metrics import normalize
from real_cloud import profile
from halo_niche import make_masks,core_slice,calc,reference,stats
from cleared_connectivity import eligible,evaluate_masks,randomize
ROOT=P.Path(__file__).resolve().parents[2]
API="https://data.neonscience.org/api/v0"
PROD="DP1.30003.001"
CAP=250_000_000
CENTRES=[(x,y) for x in (200,400,600,800) for y in (250,500,750)]
S=requests.Session();S.headers["User-Agent"]="narabi reproducible forest structure validation"
def data(url):
    r=S.get(url,timeout=(12,35));r.raise_for_status();return r.json()["data"]
def pick(site,audit):
    d=data(API+"/products/"+PROD)
    ss=[q for q in d["siteCodes"] if q["siteCode"]==site];assert len(ss)==1
    dates=[x for x in ss[0]["availableMonths"] if "2021-01"<=x<="2024-12"]
    if not dates:raise ValueError("no dates 2021-24")
    def mnum(m):return int(m[:4])*12+int(m[5:])
    month=min(dates,key=lambda m:(abs(mnum(m)-mnum("2022-07")),m))
    audit["month"]=month
    sd=data(API+"/sites/"+site)
    lat=float(sd["siteLatitude"]);lon=float(sd["siteLongitude"]);zone=int((lon+180)//6)+1
    ex,ny=Transformer.from_crs(4326,32600+zone if lat>=0 else 32700+zone,always_xy=True).transform(lon,lat)
    audit["site_reference"]=dict(lat=lat,lon=lon,utm_zone=zone)
    x=data(API+"/data/"+PROD+"/"+site+"/"+month)
    cand=[]
    for f in x["files"]:
        name=f["name"];m=re.search(r"_(\d{6})_(\d{7})_.*classified.*\.laz$",name,re.I)
        if not m or "unclassified" in name.lower():continue
        e,n=map(int,m.groups());size=int(f.get("size") or 0)
        a=dict(name=name,e=e,n=n,size=size,distance=float(np.hypot(e+500-ex,n+500-ny)))
        cand.append((a,f))
    audit["manifest"]=[a for a,f in cand]
    if not cand:raise ValueError("no documented classified tiles")
    eligible_files=[(a,f) for a,f in cand if 0<a["size"]<=CAP]
    if not eligible_files:raise ValueError("no classified tile within cap")
    a,f=min(eligible_files,key=lambda q:(q[0]["distance"],q[0]["name"]))
    audit["chosen"]=dict(**a,md5=f.get("md5"),release=x.get("release"))
    return a,f
def acquire(f,path):
    sha=hashlib.sha256();md=hashlib.md5();n=0
    with S.get(f["url"],stream=True,timeout=(15,60)) as r:
        r.raise_for_status()
        with path.open("wb") as out:
            for chunk in r.iter_content(1<<20):
                n+=len(chunk)
                if n>CAP:raise ValueError("download exceeds cap")
                sha.update(chunk);md.update(chunk);out.write(chunk)
    if n!=int(f["size"]):raise ValueError("file size mismatch")
    expected=f.get("md5")
    if expected and re.fullmatch(r"[0-9a-fA-F]{32}",expected) and md.hexdigest()!=expected.lower():raise ValueError("MD5 mismatch")
    return dict(bytes=n,sha256=sha.hexdigest(),md5=md.hexdigest(),md5_verified=bool(expected and expected.lower()==md.hexdigest()))
def read_windows(path,e,n):
    blocks=[[] for _ in CENTRES]
    with laspy.open(path) as f:
        h=f.header;crs=h.parse_crs()
        if not crs:raise ValueError("missing CRS")
        parts=crs.sub_crs_list if crs.is_compound else [crs]
        hor=next((q for q in parts if q.is_projected),None);vert=next((q for q in parts if q.is_vertical),None)
        if hor is None or any(abs(float(q.unit_conversion_factor)-1)>1e-8 for q in hor.axis_info[:2]):raise ValueError("not projected metres")
        if vert is not None and (abs(float(vert.axis_info[0].unit_conversion_factor)-1)>1e-8 or vert.axis_info[0].direction.lower()!="up"):raise ValueError("vertical CRS conflict")
        # nominal tile bounds may include a tiny margin; stop gross mismatch
        if np.any(h.mins[:2]<np.array([e,n])-10) or np.any(h.maxs[:2]>np.array([e,n])+1010):raise ValueError("tile header bounds conflict")
        audit=dict(point_count=int(h.point_count),crs=crs.to_wkt(),vertical_header_verified=vert is not None,vertical_units_basis="NEON product metres",bounds=[h.mins.tolist(),h.maxs.tolist()])
        for q in f.chunk_iterator(500000):
            x=np.asarray(q.x);y=np.asarray(q.y);z=np.asarray(q.z);c=np.asarray(q.classification);ret=np.asarray(q.return_number)
            keep=~np.asarray(q.withheld,dtype=bool)&~np.isin(c,[7,18])
            for i,(a,b) in enumerate(CENTRES):
                mask=keep&(abs(x-(e+a))<=43)&(abs(y-(n+b))<=43)
                if mask.any():blocks[i].append(np.column_stack((x[mask],y[mask],z[mask],c[mask],ret[mask])))
    return [np.concatenate(v) if v else np.empty((0,5)) for v in blocks],audit
def graph_refs(occ,dom,res,seed,ndraw):
    sl=core_slice(8,res);m=eligible(occ,dom,res);o,aux,pr=evaluate_masks(m,sl,res);refs={}
    for i,k in enumerate(("nested","strict_only")):
        rng=np.random.default_rng(seed+i*99991);vals=[]
        for j in range(ndraw):
            q=randomize(m,dom,sl,rng,k);v,_,_=evaluate_masks(q,sl,res)
            if "C_A" in o:assert abs(o["C_A"]-v["C_A"])<1e-10
            vals.append(v)
        refs[k]={}
        for key in ("C_L","C_K","C_W"):
            s=stats(v.get(key) for v in vals);refs[k][key]=dict(null=s,contrast=float(o[key]-s["median"]) if key in o and s["n"]>=(80 if ndraw==99 else 40) else None)
    return dict(observed=o,aux=aux,profiles=pr,refs=refs)
def window(a,e,n,centre,i):
    out=dict(centre=list(centre),arms={})
    if len(a)<100:out["stop"]="low return count";return out
    xy=a[:,:2];z=a[:,2];c=a[:,3].astype(int);ret=a[:,4].astype(int)
    start=np.array([e+centre[0]-20,n+centre[1]-20])
    u=xy-start;t=np.flatnonzero(np.all((u>=0)&(u<40),axis=1));h=normalize(xy,z,c==2,t);valid=np.isfinite(h)&(h>=-1)
    ux=u[t][valid];vh=np.maximum(h[valid],0);vc=c[t][valid]
    col=np.floor(ux/2).astype(int);cov=len(np.unique(col,axis=0))/400
    vg=np.isin(vc,[1,3,4,5]);p=profile(ux[vg],vh[vg]);upper=np.unique(col[vg&(vh>5)],axis=0);high=len(upper)/400
    halo=np.all((u>=-8)&(u<48),axis=1)
    out["audit"]=dict(core_coverage=cov,core_high_return_columns=high,H95=p["H95"] if p else None,ground=int(((c==2)&halo).sum()),core_ground_support=float(np.isfinite(h).mean()) if len(h) else 0,classes={str(k):int((vc==k).sum()) for k in np.unique(vc)})
    if cov<.8 or high<.3 or p is None or p["H95"]<10 or out["audit"]["ground"]<20 or out["audit"]["core_ground_support"]<.8:out["stop"]="forest proxy/core support";return out
    for key,res,first,ndraw in [("primary",2,False,99),("one_m",1,False,49),("first",2,True,49)]:
        occ,dom,audit=make_masks(xy,z,c,ret,start,8,res,first);ent=dict(audit=audit);out["arms"][key]=ent
        if occ is None:ent["stop"]="halo support";continue
        seed=20261213+1009*i+100000*(res==1)+1000000*first
        ent["graph"]=graph_refs(occ,dom,res,seed,ndraw)
        if key=="primary":
            obs=calc(occ,dom,res,8)["scores"]
            ref,di,mix=reference(occ,dom,8,seed);ent["occupied_reference"]={}
            for mode,vals in ref.items():
                s=stats(x.get("C_A") for x in vals);v=obs.get("C_A")
                ent["occupied_reference"][mode]=dict(null=s,contrast=float(v-s["median"]) if v is not None and s["n"]>=80 and (mode!="both" or mix) else None)
            ent["mix_basic"]=mix;ent["chain_diagnostics"]=di
    return out
def gate(s):return bool(s["n"]>=10 and s["positive"]/s["n"]>=.75 and s["median"]>0)
def summary(ws):
    v=[w["arms"]["primary"] for w in ws if "graph" in w.get("arms",{}).get("primary",{})]
    a={mode:stats(w["occupied_reference"][mode]["contrast"] for w in v) for mode in ("layer","both")}
    out=dict(windows=len(ws),primary_admitted=len(v),occupied=a,occupied_gate=gate(a["both"]),graph={})
    for key in ("primary","one_m","first"):
        a=[w["arms"][key]["graph"] for w in ws if "graph" in w.get("arms",{}).get(key,{})]
        refs={mode:{k:stats(w["refs"][mode][k]["contrast"] for w in a) for k in ("C_L","C_K","C_W")} for mode in ("nested","strict_only")}
        out["graph"][key]=dict(n=len(a),observed={k:stats(w["observed"].get(k) for w in a) for k in ("C_A","C_L","C_K","C_W")},refs=refs,L_gate=all(gate(x["C_L"]) for x in refs.values()))
    return out
def main():
    ap=argparse.ArgumentParser();ap.add_argument("site",choices=["BART","HARV","WREF"]);args=ap.parse_args()
    out=ROOT/"results/pointcloud_v5a"/args.site;out.mkdir(parents=True,exist_ok=True)
    d=dict(site=args.site,audit={},windows=[]);path=out/"tile.laz"
    try:
        a,f=pick(args.site,d["audit"]);d["audit"]["download"]=acquire(f,path);blocks,d["audit"]["header"]=read_windows(path,a["e"],a["n"])
        for i,(q,centre) in enumerate(zip(blocks,CENTRES)):
            w=window(q,a["e"],a["n"],centre,i);d["windows"].append(w)
            print("V5A_WINDOW "+args.site+" "+str(i)+" "+json.dumps({"stop":w.get("stop"),"audit":w.get("audit"),"primary":w.get("arms",{}).get("primary",{}).get("graph",{}).get("observed")},allow_nan=False),flush=True)
        d["summary"]=summary(d["windows"])
    except Exception as ex:
        d["stop"]=type(ex).__name__+": "+str(ex)
        print("V5A_STOP "+args.site+" "+d["stop"],flush=True)
    finally:
        path.unlink(missing_ok=True)
        (out/"V5A_RESULT.json").write_text(json.dumps(d,allow_nan=False,indent=2)+"\n")
    print("V5A "+args.site+" "+json.dumps({"stop":d.get("stop"),"chosen":d["audit"].get("chosen"),"download":d["audit"].get("download"),"summary":d.get("summary")},allow_nan=False),flush=True)
if __name__=="__main__":main()
