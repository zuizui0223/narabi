"""Bounded USGS source/geometry pilot. No biological fitting or ecological admission."""
import argparse,hashlib,json,pathlib as P,sys,io,math
from urllib.parse import urlparse
import numpy as np
import pandas as pd
import requests
from pyproj import CRS,Transformer
import laspy
from metrics import normalize,profile
ROOT=P.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"prospective/avian_external_transfer"))
from g9 import source,HASH
OUT=ROOT/"results/pointcloud_v1";OUT.mkdir(parents=True,exist_ok=True)
API="https://tnmaccess.nationalmap.gov/api/v1"
CAP=150_000_000
SESSION=requests.Session()
SESSION.headers["User-Agent"]="narabi open ecological lidar research pilot"

def save(name,x):
    (OUT/name).write_text(json.dumps(x,indent=2,allow_nan=False,default=str)+"\n")

def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def get_json(url,params=None):
    r=SESSION.get(url,params=params,timeout=(10,35))
    r.raise_for_status();return r.json(),r.url

def datasets():
    data,url=get_json(API+"/datasets");save("datasets.json",data)
    tags=[]
    for d in data:
        for obj in [d,*d.get("tags",[])]:
            name=str(obj.get("title",""));tag=obj.get("sbDatasetTag")
            if tag and "lidar point cloud" in name.lower():tags.append(tag)
    if not tags:raise ValueError("LPC dataset tag missing")
    return sorted(set(tags)),url

def download(url,path):
    if urlparse(url).scheme!="https":raise ValueError("non-HTTPS source")
    total=0
    with SESSION.get(url,stream=True,timeout=(10,40)) as r:
        r.raise_for_status()
        if int(r.headers.get("Content-Length",0))>CAP:raise ValueError("content exceeds cap")
        try:
            with path.open("wb") as f:
                for b in r.iter_content(1<<20):
                    total+=len(b)
                    if total>CAP:raise ValueError("stream exceeds cap")
                    f.write(b)
        except BaseException:
            path.unlink(missing_ok=True);raise
    return total

def tile(path,lon,lat):
    with laspy.open(path) as f:
        crs=f.header.parse_crs()
        if crs is None:raise ValueError("missing CRS")
        parts=crs.sub_crs_list if crs.is_compound else [crs]
        horiz=next((p for p in parts if p.is_projected),None)
        if horiz is None:raise ValueError("no projected CRS")
        ax=horiz.axis_info
        if len(ax)<2 or abs(ax[0].unit_conversion_factor-ax[1].unit_conversion_factor)>1e-12:raise ValueError("ambiguous XY units")
        factor=float(ax[0].unit_conversion_factor)
        vert=next((p for p in parts if p.is_vertical),None)
        vertical_axes=vert.axis_info if vert is not None else crs.axis_info[2:3]
        if len(vertical_axes)!=1 or vertical_axes[0].direction.lower()!="up":raise ValueError("missing explicit up-axis vertical unit")
        zfactor=float(vertical_axes[0].unit_conversion_factor)
        if not all(np.isfinite(v) and v>0 for v in [factor,zfactor]):raise ValueError("invalid unit factor")
        cx,cy=Transformer.from_crs(4326,horiz,always_xy=True).transform(lon,lat)
        if not np.isfinite([cx,cy]).all():raise ValueError("invalid transform")
        mins=f.header.mins;maxs=f.header.maxs
        if min(cx-mins[0],maxs[0]-cx,cy-mins[1],maxs[1]-cy)*factor<120:raise ValueError("ROI not fully inside single tile bbox")
        rows=[]
        for points in f.chunk_iterator(1_000_000):
            x=(np.asarray(points.x)-cx)*factor;y=(np.asarray(points.y)-cy)*factor
            c=np.asarray(points.classification)
            keep=(x*x+y*y<=120**2)&~np.asarray(points.withheld,dtype=bool)&~np.isin(c,[7,18])
            if keep.any():rows.append(np.column_stack((x[keep],y[keep],np.asarray(points.z)[keep]*zfactor,c[keep],np.asarray(points.return_number)[keep])))
        if not rows:raise ValueError("empty local point cloud")
        a=np.concatenate(rows);xy=a[:,:2];z=a[:,2];cls=a[:,3];ret=a[:,4]
        ix=np.flatnonzero(np.linalg.norm(xy,axis=1)<=100)
        h=np.full(len(z),np.nan);h[ix]=normalize(xy,z,cls==2,ix)
        p=[profile(xy,h,cls,ret,r) for r in (25,50,100)]
        return dict(crs_wkt=crs.to_wkt(),xy_factor=factor,z_factor=zfactor,header_points=int(f.header.point_count),
                    las_creation_date=str(f.header.creation_date),creation_is_not_acquisition=True,
                    local_points=len(a),ground_points=int((cls==2).sum()),profiles=p,geometry_gate=all(x["geometry_gate"] for x in p))

def main():
    arg=argparse.ArgumentParser();arg.add_argument("archive",type=P.Path);args=arg.parse_args()
    cohort,audit=source(args.archive);d=cohort["USA"]
    geo=d[d.Latitude.between(24,50)&d.Longitude.between(-125,-66)].copy()
    groups=[]
    for (s,lat,lon),g in geo.groupby(["Location","Latitude","Longitude"],sort=True):
        groups.append(dict(site=str(s),lat=float(lat),lon=float(lon),n=len(g),species=int(g.Species.nunique()),years=sorted(map(int,g.year.unique()))))
    groups.sort(key=lambda x:(-x["n"],x["site"],x["lat"],x["lon"]))
    chosen=[];sites=set();coords=set()
    for g in groups:
        loc=(g["lat"],g["lon"])
        if g["site"] not in sites and loc not in coords:
            chosen.append(g);sites.add(g["site"]);coords.add(loc)
        if len(chosen)==3:break
    receipt=dict(source_sha256=HASH,source_audit=audit,usa_events=len(d),coordinate_events=len(geo),
                 coordinate_sites=int(geo.Location.nunique()),coordinate_groups=len(groups),all_groups=groups,
                 selected=chosen,ecological_matches=0,ecological_fit=False,attempts=[])
    save("receipt.json",receipt)
    try:tags,url=datasets();receipt.update(dataset_tags=tags,dataset_url=url)
    except Exception as e:
        receipt["catalog_error"]=str(e);save("receipt.json",receipt);print("V1_CATALOG_STOP",e);return
    for i,g in enumerate(chosen):
        lat,lon=g["lat"],g["lon"];entry=dict(coordinate=g,attempts=[]);receipt["attempts"].append(entry)
        try:
            dy=.002;dx=dy/max(.2,math.cos(math.radians(lat)))
            data,url=get_json(API+"/products",dict(datasets=",".join(tags),bbox=f"{lon-dx},{lat-dy},{lon+dx},{lat+dy}",max=50))
            save(f"catalog_{i}.json",data);entry.update(query=url,total=data.get("total"),returned=len(data.get("items",[])))
            candidates=[]
            for item in data.get("items",[]):
                link=item.get("downloadURL") or ""
                if urlparse(link).path.lower().endswith((".las",".laz")):
                    try:size=int(item.get("sizeInBytes") or 0)
                    except (TypeError,ValueError):size=0
                    if size<=CAP:candidates.append((size or CAP,link,item))
            for j,(_,link,item) in enumerate(sorted(candidates,key=lambda x:(x[0],x[1]))[:2]):
                a=dict(url=link,metadata=item);entry["attempts"].append(a)
                path=OUT/f"temp_{i}_{j}.laz"
                try:
                    a["bytes"]=download(link,path);a["sha256"]=sha(path)
                    a["geometry"]=tile(path,lon,lat)
                    if a["geometry"]["geometry_gate"]:break
                except Exception as e:a["stop"]=str(e)
                finally:path.unlink(missing_ok=True)
            if not candidates:entry["stop"]="no eligible LAS/LAZ under size cap in returned catalog"
        except Exception as e:entry["stop"]=str(e)
        finally:save("receipt.json",receipt)
    print("V1_RECEIPT",json.dumps({k:v for k,v in receipt.items() if k not in ("all_groups","attempts")},default=str))
    print("V1_GEOMETRY_PASS",sum(any(a.get("geometry",{}).get("geometry_gate") for a in e["attempts"]) for e in receipt["attempts"]))
if __name__=="__main__":main()
