"""V6C: bounded full-resolution query of the two verified NOAA COPC objects."""
import hashlib,io,json,pathlib as P,re,time
import numpy as np
import requests,laspy
from laspy.copc import CopcReader,Bounds
from pyproj import CRS,Transformer
from shapely.geometry import box
import copc_external as prior
import ept_external as ept
import neon_external as base
ROOT=P.Path(__file__).resolve().parents[2]
CAP=200_000_000
MANIFEST_HASH="a1ffb2c7a7473455823a45e65ff9c1abe261cdfbc4b2e6c24eddb8f6214bd947"
IDS=["BLK_4_20150412_17SPD634371.copc.laz","BLK_4_20150412_17SPD634373.copc.laz"]
class RangeIO(io.RawIOBase):
    def __init__(self,url,a,t):
        self.url=url;self.a=a;self.t=t;self.pos=0
        self.session=requests.Session();self.session.headers.update({"User-Agent":"narabi bounded public COPC query","Accept-Encoding":"identity"})
        self._deadline()
        with self.session.head(url,timeout=(12,25),allow_redirects=True) as r:
            r.raise_for_status();self.size=int(r.headers["Content-Length"]);self.etag=r.headers.get("ETag")
        t.update(object_bytes=self.size,etag=self.etag,ranges=[])
    def _deadline(self):
        if time.monotonic()-prior.START>240:raise ValueError("acquisition wall cap")
    def readable(self):return True
    def seekable(self):return True
    def tell(self):return self.pos
    def seek(self,off,whence=0):
        if whence==0:p=off
        elif whence==1:p=self.pos+off
        elif whence==2:p=self.size+off
        else:raise ValueError("bad seek whence")
        if p<0:raise ValueError("negative seek")
        self.pos=int(p);return self.pos
    def read(self,n=-1):
        if n is None or n<0:n=max(0,self.size-self.pos)
        n=min(int(n),max(0,self.size-self.pos))
        if n==0:return b""
        self._deadline()
        if self.a["transfer_bytes"]+n>CAP:raise ValueError("range transfer cap")
        lo=self.pos;hi=lo+n-1;headers={"Range":f"bytes={lo}-{hi}"}
        if self.etag:headers["If-Match"]=self.etag
        with self.session.get(self.url,headers=headers,timeout=(12,30),stream=True) as r:
            r.raise_for_status()
            if r.status_code!=206 or r.headers.get("Content-Range")!=f"bytes {lo}-{hi}/{self.size}":raise ValueError("exact HTTP range not honored")
            if self.etag and r.headers.get("ETag") not in (None,self.etag):raise ValueError("object changed")
            buf=bytearray()
            for chunk in r.iter_content(1<<20):
                self.a["transfer_bytes"]+=len(chunk);buf.extend(chunk)
                self._deadline()
                if len(buf)>n or self.a["transfer_bytes"]>CAP:raise ValueError("range cap or length mismatch")
        if len(buf)!=n:raise ValueError("short range")
        self.t["ranges"].append(dict(lo=lo,hi=hi,sha256=hashlib.sha256(buf).hexdigest()))
        self.pos+=n
        return bytes(buf)
    def readinto(self,b):
        raw=self.read(len(b));b[:len(raw)]=raw;return len(raw)
    def close(self):
        if not self.closed:self.session.close()
        super().close()
class BoundedReader(CopcReader):
    def __init__(self,stream,a,t):
        self.audit=a;self.tile=t;super().__init__(stream,http_num_threads=1)
    def _fetch_and_decrompress_points_of_nodes(self,nodes):
        n=int(sum(x.point_count for x in nodes))
        self.audit["planned_points"]+=n
        if self.audit["planned_points"]>8_000_000:raise ValueError("decoded-node point cap")
        self.tile.update(planned_nodes=len(nodes),planned_points=n)
        p=super()._fetch_and_decrompress_points_of_nodes(nodes)
        if len(p)!=n:raise ValueError("decoded node count mismatch")
        return p
def read_asset(uri,e,n,utm,a,t):
    with BoundedReader(RangeIO(uri,a,t),a,t) as reader:
        h=reader.header;hor,ver,crs=prior.crs_for(h,uri)
        q=Transformer.from_crs(utm,hor,always_xy=True).transform_bounds(e-163,n-123,e+163,n+123,densify_pts=21)
        lo=np.array(q[:2])-h.scales[:2];hi=np.array(q[2:])+h.scales[:2]
        t.update(header_points=int(h.point_count),crs=crs.to_wkt(),vertical_basis=ver.to_string() if ver else "documented NOAA geoid18 metres",query_bounds=[lo.tolist(),hi.tolist()])
        p=reader.query(bounds=Bounds(lo,hi),resolution=None,level=None)
        x,y=Transformer.from_crs(hor,utm,always_xy=True).transform(np.asarray(p.x),np.asarray(p.y));z=np.asarray(p.z);c=np.asarray(p.classification);rr=np.asarray(p.return_number)
        ok=np.isfinite(x)&np.isfinite(y)&np.isfinite(z)&~np.asarray(p.withheld,dtype=bool)&~np.isin(c,[7,18])&(abs(x-e)<=163)&(abs(y-n)<=123)
        t.update(query_points=len(p),accepted=int(ok.sum()),range_count=len(t["ranges"]),range_bytes=sum(v["hi"]-v["lo"]+1 for v in t["ranges"]))
        return np.column_stack((x[ok],y[ok],z[ok],c[ok],rr[ok]))
def test():
    # seek semantics independent of networking; test EOF and invalid seek.
    obj=RangeIO.__new__(RangeIO);obj.size=100;obj.pos=0;obj.session=requests.Session()
    assert obj.seek(-10,2)==90 and obj.seek(4,1)==94 and obj.seek(0)==0
    assert obj.read(0)==b""
    try:obj.seek(-1)
    except ValueError:pass
    else:raise AssertionError("negative seek accepted")
    obj.close();prior.tests();print("V6C_TEST_PASS",flush=True)
def main():
    test();out=ROOT/"results/pointcloud_v6c";out.mkdir(parents=True,exist_ok=True)
    a=dict(manifest=prior.MANIFEST,transfer_bytes=0,planned_points=0,tiles=[]);d=dict(site="SWALLOW",audit=a,windows=[])
    try:
        lat,lon,_=ept.SITES["SWALLOW"];utm=CRS.from_epsg(32617);e,n=Transformer.from_crs(4326,utm,always_xy=True).transform(lon,lat)
        q=box(*Transformer.from_crs(utm,4326,always_xy=True).transform_bounds(e-163,n-123,e+163,n+123,densify_pts=21))
        a.update(reference=[lat,lon],centre_utm=[e,n],bbox_wgs84=list(q.bounds),utm=utm.to_string())
        raw,rec=prior.get(prior.MANIFEST,a);a["manifest_receipt"]=rec;assert rec["sha256"]==MANIFEST_HASH
        j=json.loads(raw);items=prior.select(j,q);assert [i for i,g,k,x in items]==IDS
        chunks=[]
        for i,g,k,x in items:
            uri=prior.asset_url(x["href"]);t=dict(id=i,url=uri);a["tiles"].append(t);v=read_asset(uri,e,n,utm,a,t)
            if i==IDS[0]:
                assert len(v)==464257,(len(v),"V6B full-file count mismatch")
                t["full_file_count_match"]=True
            chunks.append(v)
            print("V6C_TILE "+json.dumps({k:v for k,v in t.items() if k!="ranges"},allow_nan=False),flush=True)
        v=np.concatenate(chunks);assert len(v)>0
        a["retained_points"]=len(v);a["class_counts"]={str(k):int((v[:,3]==k).sum()) for k in np.unique(v[:,3])}
        print("V6C_INTAKE "+json.dumps({k:x for k,x in a.items() if k!="tiles"},allow_nan=False),flush=True)
        for i,c in enumerate(ept.CENTRES):
            w0=v[(abs(v[:,0]-e-c[0])<=43)&(abs(v[:,1]-n-c[1])<=43)]
            w=base.window(w0,e,n,c,i);w["terrain_diagnostic"]=ept.diagnostic(w0,e,n,c);d["windows"].append(w)
            print("V6C_WINDOW "+str(i)+" "+json.dumps({"stop":w.get("stop"),"audit":w.get("audit"),"terrain_diagnostic":w["terrain_diagnostic"],"primary":w.get("arms",{}).get("primary",{}).get("graph",{}).get("observed")},allow_nan=False),flush=True)
        d["summary"]=base.summary(d["windows"])
    except Exception as ex:
        d["stop"]=type(ex).__name__+": "+str(ex);print("V6C_STOP "+d["stop"],flush=True)
    finally:
        (out/"V6C_RESULT.json").write_text(json.dumps(d,allow_nan=False,indent=2)+"\n")
    print("V6C_RESULT "+json.dumps({"stop":d.get("stop"),"audit":{k:v for k,v in a.items() if k!="tiles"},"tiles":[{k:v for k,v in t.items() if k!="ranges"} for t in a["tiles"]],"summary":d.get("summary")},allow_nan=False),flush=True)
if __name__=="__main__":main()
