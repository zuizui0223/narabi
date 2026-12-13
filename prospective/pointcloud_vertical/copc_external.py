"""V6B official STAC tile manifest, full-file bounded read; fixed Swallow query."""
import hashlib,json,pathlib as P,time,re
from urllib.parse import urljoin,urlparse
import numpy as np
import requests,laspy
from pyproj import CRS,Transformer
from shapely.geometry import shape,box
from shapely.ops import unary_union
import ept_external as ept
import neon_external as base
ROOT=P.Path(__file__).resolve().parents[2]
SITE="SWALLOW";PREFIX="https://noaa-nos-coastal-lidar-pds.s3.amazonaws.com/laz/geoid18/8499/"
MANIFEST=PREFIX+"stac/noaa_copc_item_collection_m8499.json";CAP=200_000_000;START=time.monotonic()
S=requests.Session();S.headers["User-Agent"]="narabi bounded public NOAA STAC source validation"
def get(url,a,path=None,cap=20_000_000):
    if time.monotonic()-START>240:raise ValueError("wall cap")
    n=0;sha=hashlib.sha256();md=hashlib.md5();buf=bytearray()
    with S.get(url,stream=True,timeout=(12,35)) as r:
        r.raise_for_status()
        if r.headers.get("Content-Length") and int(r.headers["Content-Length"])>min(cap,CAP-a["transfer_bytes"]):raise ValueError("declared transfer cap")
        f=path.open("wb") if path else None
        try:
            for b in r.iter_content(1<<20):
                n+=len(b);a["transfer_bytes"]+=len(b)
                if n>cap or a["transfer_bytes"]>CAP or time.monotonic()-START>240:raise ValueError("transfer/time cap")
                sha.update(b);md.update(b)
                if f:f.write(b)
                else:buf.extend(b)
        finally:
            if f:f.close()
    return (None if path else bytes(buf)),dict(bytes=n,sha256=sha.hexdigest(),md5=md.hexdigest())
def asset_url(href):
    if href.startswith("s3://noaa-nos-coastal-lidar-pds/"):href="https://noaa-nos-coastal-lidar-pds.s3.amazonaws.com/"+href.split("/",3)[3]
    h=urljoin(MANIFEST,href);u=urlparse(h)
    if u.scheme!="https" or u.hostname not in ("noaa-nos-coastal-lidar-pds.s3.amazonaws.com","noaa-nos-coastal-lidar-pds.s3.us-east-1.amazonaws.com"):raise ValueError("unexpected asset host")
    return h
def select(j,q):
    if j.get("type")!="FeatureCollection":raise ValueError("not a feature collection")
    selected=[]
    for item in j["features"]:
        g=shape(item["geometry"])
        if g.is_empty or not g.is_valid:raise ValueError("invalid STAC geometry")
        if not g.intersects(q):continue
        assets=[(k,x) for k,x in item["assets"].items() if re.search(r"\.laz$",urlparse(x.get("href","")).path,re.I)]
        if len(assets)!=1:raise ValueError("ambiguous or absent LAZ asset "+str(item["id"]))
        k,a=assets[0];selected.append((item["id"],g,k,a))
    if not selected or len(selected)>4:raise ValueError("intersecting tile count outside cap")
    if not unary_union([g for _,g,_,_ in selected]).buffer(1e-10).covers(q):raise ValueError("STAC footprints do not cover fixed query")
    return sorted(selected,key=lambda x:x[0])
def crs_for(h,uri):
    crs=h.parse_crs()
    if crs is None:raise ValueError("missing LAS CRS")
    parts=crs.sub_crs_list if crs.is_compound else [crs]
    hor=next((q for q in parts if q.is_geographic or q.is_projected),None)
    if hor is None:raise ValueError("unrecognized horizontal CRS")
    if hor.is_geographic and len(hor.axis_info)>=3:
        if abs(float(hor.axis_info[2].unit_conversion_factor)-1)>1e-8:raise ValueError("nonmetric ellipsoidal Z")
        # geographic 3D conflicts with documented orthometric asset; do not guess
        raise ValueError("ellipsoidal CRS conflicts with geoid18 distribution")
    ver=next((q for q in parts if q.is_vertical),None)
    if ver is not None and (abs(float(ver.axis_info[0].unit_conversion_factor)-1)>1e-8 or ver.axis_info[0].direction.lower()!="up"):raise ValueError("vertical CRS conflict")
    if ver is None and "/geoid18/8499/" not in uri:raise ValueError("vertical metre basis absent")
    return hor,ver,crs
def read_tile(path,uri,e,n,utm,remaining):
    rows=[];count=0
    with laspy.open(path) as r:
        h=r.header;hor,ver,crs=crs_for(h,uri)
        if h.point_count>remaining:raise ValueError("decoded point cap")
        tf=Transformer.from_crs(hor,utm,always_xy=True)
        audit=dict(points=int(h.point_count),crs=crs.to_wkt(),vertical_basis=ver.to_string() if ver else "NOAA 8499 geoid18 orthometric metres",bounds=[h.mins.tolist(),h.maxs.tolist()])
        for p in r.chunk_iterator(500000):
            if time.monotonic()-START>240:raise ValueError("acquisition wall cap")
            count+=len(p);x,y=tf.transform(np.asarray(p.x),np.asarray(p.y));z=np.asarray(p.z);c=np.asarray(p.classification);rr=np.asarray(p.return_number)
            ok=np.isfinite(x)&np.isfinite(y)&np.isfinite(z)&~np.asarray(p.withheld,dtype=bool)&~np.isin(c,[7,18])&(abs(x-e)<=163)&(abs(y-n)<=123)
            if ok.any():rows.append(np.column_stack((x[ok],y[ok],z[ok],c[ok],rr[ok])))
        if count!=h.point_count:raise ValueError("decoded count mismatch")
    a=np.concatenate(rows) if rows else np.empty((0,5));audit["accepted"]=len(a)
    return a,audit
def tests():
    q=box(0,0,2,1);feat=[]
    for i,(x,y) in enumerate([(0,1),(1,2)]):
        feat.append(dict(id=str(i),geometry=box(x,0,y,1).__geo_interface__,assets={"data":{"href":"a.laz"}}))
    assert len(select(dict(type="FeatureCollection",features=feat),q))==2
    try:select(dict(type="FeatureCollection",features=feat[:1]),q)
    except ValueError:pass
    else:raise AssertionError("partial coverage accepted")
    print("V6B_TEST_PASS",flush=True)
def main():
    tests();out=ROOT/"results/pointcloud_v6b";out.mkdir(parents=True,exist_ok=True);a=dict(manifest=MANIFEST,transfer_bytes=0,tiles=[])
    d=dict(site=SITE,audit=a,windows=[]);p=out/"input.laz"
    try:
        lat,lon,_=ept.SITES[SITE];utm=CRS.from_epsg(32617);e,n=Transformer.from_crs(4326,utm,always_xy=True).transform(lon,lat)
        q=box(*Transformer.from_crs(utm,4326,always_xy=True).transform_bounds(e-163,n-123,e+163,n+123,densify_pts=21))
        a.update(reference=[lat,lon],centre_utm=[e,n],bbox_wgs84=list(q.bounds),utm=utm.to_string())
        raw,rec=get(MANIFEST,a);a["manifest_receipt"]=rec;j=json.loads(raw);a["manifest_items"]=len(j["features"])
        items=select(j,q);a["selected"]=[{"id":i,"asset":k,"href":x["href"],"bbox":list(g.bounds),"metadata":{u:v for u,v in x.items() if u!="href"}} for i,g,k,x in items]
        print("V6B_MANIFEST "+json.dumps({k:v for k,v in a.items() if k!="tiles"},allow_nan=False),flush=True)
        chunks=[];remaining=25_000_000
        for i,g,k,x in items:
            uri=asset_url(x["href"]);t=dict(id=i,url=uri);a["tiles"].append(t)
            expected=x.get("file:size")
            if isinstance(expected,(int,float)) and expected>CAP-a["transfer_bytes"]:raise ValueError("STAC file size cap")
            _,t["receipt"]=get(uri,a,p,cap=CAP)
            if expected is not None and int(expected)!=t["receipt"]["bytes"]:raise ValueError("STAC file size mismatch")
            # STAC file:checksum commonly multihash; verify recognized raw digest formats.
            checksum=x.get("file:checksum")
            if isinstance(checksum,str):
                if re.fullmatch(r"[0-9a-fA-F]{32}",checksum):assert checksum.lower()==t["receipt"]["md5"]
                elif re.fullmatch(r"[0-9a-fA-F]{64}",checksum):assert checksum.lower()==t["receipt"]["sha256"]
                elif re.fullmatch(r"1220[0-9a-fA-F]{64}",checksum):assert checksum[4:].lower()==t["receipt"]["sha256"]
            v,t["header"]=read_tile(p,uri,e,n,utm,remaining);remaining-=t["header"]["points"];chunks.append(v);p.unlink()
        v=np.concatenate(chunks)
        if not len(v):raise ValueError("no retained returns")
        a["retained_points"]=len(v);a["class_counts"]={str(k):int((v[:,3]==k).sum()) for k in np.unique(v[:,3])}
        print("V6B_INTAKE "+json.dumps({k:x for k,x in a.items() if k!="tiles"},allow_nan=False),flush=True)
        for i,c in enumerate(ept.CENTRES):
            w=base.window(v[(abs(v[:,0]-e-c[0])<=43)&(abs(v[:,1]-n-c[1])<=43)],e,n,c,i)
            w["terrain_diagnostic"]=ept.diagnostic(v[(abs(v[:,0]-e-c[0])<=43)&(abs(v[:,1]-n-c[1])<=43)],e,n,c)
            d["windows"].append(w)
            print("V6B_WINDOW "+str(i)+" "+json.dumps({"stop":w.get("stop"),"audit":w.get("audit"),"terrain_diagnostic":w["terrain_diagnostic"],"primary":w.get("arms",{}).get("primary",{}).get("graph",{}).get("observed")},allow_nan=False),flush=True)
        d["summary"]=base.summary(d["windows"])
    except Exception as ex:
        d["stop"]=type(ex).__name__+": "+str(ex)
        print("V6B_STOP "+d["stop"],flush=True)
    finally:
        p.unlink(missing_ok=True);(out/"V6B_RESULT.json").write_text(json.dumps(d,allow_nan=False,indent=2)+"\n")
    print("V6B_RESULT "+json.dumps({"stop":d.get("stop"),"audit":a,"summary":d.get("summary")},allow_nan=False),flush=True)
if __name__=="__main__":main()
