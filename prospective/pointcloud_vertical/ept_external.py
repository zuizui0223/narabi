"""V6 public EPT full-resolution subset reader, fixed UTM windows."""
import argparse,hashlib,io,json,math,pathlib as P,time
import numpy as np
import requests,laspy
from pyproj import CRS,Transformer
import neon_external as base
from finland_terrain import bins,cv
ROOT=P.Path(__file__).resolve().parents[2]
SITES={
"SERC":(38.890131,-76.560014,"https://noaa-nos-coastal-lidar-pds.s3.amazonaws.com/entwine/geoid18/10311"),
"SWALLOW":(39.49667,-79.42528,"https://s3-us-west-2.amazonaws.com/usgs-lidar-public/MD_Garret_Co_2014_2017"),
"STONE":(36.3873,-81.0273,"https://s3-us-west-2.amazonaws.com/usgs-lidar-public/NC_Phase4_Wilkes_2017_2019")}
CENTRES=[(x,y) for x in (-120,-40,40,120) for y in (-80,0,80)]
CAP=200_000_000
class Intake:
    def __init__(self,url,audit):
        self.url=url;self.a=audit;self.start=time.monotonic();self.total=0;self.s=requests.Session();self.s.headers["User-Agent"]="narabi bounded research EPT subset"
    def get(self,path,cap=20_000_000):
        if time.monotonic()-self.start>240:raise ValueError("acquisition wall cap")
        with self.s.get(self.url+"/"+path,timeout=(10,25),stream=True) as r:
            r.raise_for_status()
            buf=bytearray()
            for x in r.iter_content(1<<20):
                self.total+=len(x);self.a["transfer_bytes"]=self.total
                if self.total>CAP or len(buf)+len(x)>cap or time.monotonic()-self.start>240:raise ValueError("acquisition transfer/time cap")
                buf.extend(x)
        return bytes(buf)
def overlap(key,b,q):
    d,x,y,z=map(int,key.split("-"));assert 0<=d<=30 and all(0<=k<2**d for k in (x,y,z))
    span=(np.asarray(b[3:])-b[:3])/(2**d);lo=np.asarray(b[:3])+span*np.array([x,y,z]);hi=lo+span
    return bool(lo[0]<=q[2] and hi[0]>=q[0] and lo[1]<=q[3] and hi[1]>=q[1])
def plan(reader,meta,q):
    todo=["0-0-0-0"];seen=set();nodes={}
    while todo:
        page=todo.pop()
        if page in seen:continue
        seen.add(page)
        if len(seen)>60:raise ValueError("hierarchy page cap")
        raw=reader.get("ept-hierarchy/"+page+".json",8_000_000);h=json.loads(raw)
        reader.a.setdefault("hierarchy",[]).append(dict(key=page,sha256=hashlib.sha256(raw).hexdigest(),entries=len(h)))
        if page not in h or not isinstance(h[page],int) or h[page]<0:raise ValueError("invalid hierarchy root")
        for k,v in h.items():
            if not overlap(k,meta["bounds"],q):continue
            if v==-1:
                if k==page:raise ValueError("self-referencing hierarchy")
                todo.append(k)
            elif isinstance(v,int) and v>=0:
                if k in nodes and nodes[k]!=v:raise ValueError("conflicting node count")
                if v:nodes[k]=v
            else:raise ValueError("invalid hierarchy count")
    if not nodes:raise ValueError("no intersecting nodes")
    if len(nodes)>500 or sum(nodes.values())>8_000_000:raise ValueError("node/point cap")
    return sorted(nodes.items(),key=lambda t:tuple(map(int,t[0].split("-"))))
def crs_parts(meta,site):
    s=meta["srs"];w=s.get("wkt");parts=[]
    if w:
        c=CRS.from_wkt(w);parts=c.sub_crs_list if c.is_compound else [c]
    if not parts and s.get("horizontal"):parts=[CRS.from_user_input(f"{s.get('authority','EPSG')}:{s['horizontal']}")]
    hor=next((c for c in parts if c.is_projected),None)
    ver=next((c for c in parts if c.is_vertical),None)
    if ver is None and s.get("vertical"):ver=CRS.from_user_input(f"{s.get('authority','EPSG')}:{s['vertical']}")
    if hor is None:raise ValueError("EPT horizontal projected CRS required")
    if ver is not None:
        if not ver.is_vertical or abs(ver.axis_info[0].unit_conversion_factor-1)>1e-8 or ver.axis_info[0].direction.lower()!="up":raise ValueError("vertical CRS conflict")
        basis=ver.to_string()
    elif site=="SERC":basis="NOAA InPort 75711 metric elevations; explicit vertical CRS absent"
    else:raise ValueError("vertical metre units not verified")
    return hor,basis
def acquire(site,a):
    lat,lon,url=SITES[site];zone=int((lon+180)//6)+1;utm=CRS.from_epsg(32600+zone)
    e,n=Transformer.from_crs(4326,utm,always_xy=True).transform(lon,lat)
    a.update(reference=[lat,lon],utm=utm.to_string(),centre_utm=[e,n],url=url)
    reader=Intake(url,a);raw=reader.get("ept.json",2_000_000);meta=json.loads(raw)
    a["ept"]=meta;a["metadata_sha256"]=hashlib.sha256(raw).hexdigest()
    if meta.get("dataType")!="laszip":raise ValueError("unsupported EPT dataType")
    hor,basis=crs_parts(meta,site);a["vertical_basis"]=basis
    q=Transformer.from_crs(utm,hor,always_xy=True).transform_bounds(e-163,n-123,e+163,n+123,densify_pts=21)
    a["query_bounds_ept"]=q
    bc=meta["boundsConforming"]
    if not (bc[0]<=q[0]<=q[2]<=bc[3] and bc[1]<=q[1]<=q[3]<=bc[4]):raise ValueError("conforming bounds fail")
    nodes=plan(reader,meta,q);a["planned_nodes"]=len(nodes);a["planned_points"]=sum(v for k,v in nodes);a["nodes"]=[]
    chunks=[];tf=Transformer.from_crs(hor,utm,always_xy=True)
    for k,count in nodes:
        data=reader.get("ept-data/"+k+".laz",30_000_000);las=laspy.read(io.BytesIO(data))
        if len(las.points)!=count:raise ValueError("node count mismatch "+k)
        x,y=tf.transform(np.asarray(las.x),np.asarray(las.y));z=np.asarray(las.z);c=np.asarray(las.classification);rr=np.asarray(las.return_number)
        valid=np.isfinite(x)&np.isfinite(y)&np.isfinite(z)&~np.asarray(las.withheld,dtype=bool)&~np.isin(c,[7,18])&(abs(x-e)<=163)&(abs(y-n)<=123)
        if valid.any():chunks.append(np.column_stack((x[valid],y[valid],z[valid],c[valid],rr[valid])))
        a["nodes"].append(dict(key=k,count=count,bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),accepted=int(valid.sum())))
    if not chunks:raise ValueError("no retained points")
    v=np.concatenate(chunks);a["retained_points"]=len(v);a["class_counts"]={str(k):int((v[:,3]==k).sum()) for k in np.unique(v[:,3])}
    return v,e,n
def diagnostic(q,e,n,c):
    u=q[:,:2]-np.array([e+c[0]-8,n+c[1]-8]);g=(q[:,3]==2)&np.all((u>=-4)&(u<20),axis=1)
    if g.sum()<20:return {"stop":"few ground points","n":int(g.sum())}
    return cv(bins(u[g],q[g,2]))
def test():
    b=[0,0,0,8,8,8];q=(.1,.1,1.9,1.9)
    assert overlap("2-0-0-3",b,q) and not overlap("2-2-0-0",b,q)
    class Fake:
        def __init__(self):self.a={}
        def get(self,p,cap):
            d={"0-0-0-0":4,"1-0-0-0":3,"1-0-0-1":-1,"1-1-1-0":10} if p.endswith("0-0-0-0.json") else {"1-0-0-1":5,"2-0-0-2":6}
            return json.dumps(d).encode()
    assert dict(plan(Fake(),{"bounds":b},q))=={"0-0-0-0":4,"1-0-0-0":3,"1-0-0-1":5,"2-0-0-2":6}
    print("V6_TEST_PASS",flush=True)
def main():
    test();ap=argparse.ArgumentParser();ap.add_argument("site",choices=SITES);args=ap.parse_args()
    d=dict(site=args.site,audit={},windows=[]);out=ROOT/"results/pointcloud_v6"/args.site;out.mkdir(parents=True,exist_ok=True)
    try:
        v,e,n=acquire(args.site,d["audit"])
        print("V6_INTAKE "+args.site+" "+json.dumps({k:x for k,x in d["audit"].items() if k not in ("nodes","hierarchy","ept")},allow_nan=False),flush=True)
        for i,c in enumerate(CENTRES):
            q=v[(abs(v[:,0]-e-c[0])<=43)&(abs(v[:,1]-n-c[1])<=43)]
            w=base.window(q,e,n,c,i)
            w["terrain_diagnostic"]=diagnostic(q,e,n,c)
            d["windows"].append(w)
            print("V6_WINDOW "+args.site+" "+str(i)+" "+json.dumps({"stop":w.get("stop"),"audit":w.get("audit"),"terrain_diagnostic":w["terrain_diagnostic"],"primary":w.get("arms",{}).get("primary",{}).get("graph",{}).get("observed")},allow_nan=False),flush=True)
        d["summary"]=base.summary(d["windows"])
    except Exception as ex:
        d["stop"]=type(ex).__name__+": "+str(ex);print("V6_STOP "+args.site+" "+d["stop"],flush=True)
    finally:
        (out/"V6_RESULT.json").write_text(json.dumps(d,allow_nan=False,indent=2)+"\n")
    print("V6 "+args.site+" "+json.dumps({"stop":d.get("stop"),"audit":{k:v for k,v in d["audit"].items() if k not in ("nodes","hierarchy","ept")},"summary":d.get("summary")},allow_nan=False),flush=True)
if __name__=="__main__":main()
