"""V5C small-scale independent semantic point-cloud geometry."""
import hashlib,json,pathlib as P,random
import numpy as np
from scipy import ndimage as ndi
import requests,laspy
from real_cloud import profile
from halo_niche import bits,unpack,trades,layer_draw,inject,stats
from cleared_connectivity import evaluate_masks,randomize
ROOT=P.Path(__file__).resolve().parents[2];OUT=ROOT/"results/pointcloud_v5c";OUT.mkdir(parents=True,exist_ok=True)
EXPECTED={"test1.laz":"2c36cc760602d75fee4bd466f7da9a8f","test2.laz":"1476d103d889dfdde238c76a9253e8ff","train1.laz":"8d24c31df17ef58e58fd25f8bad23238","train2.laz":"b24cf74f9feba6dce5b4014c95a6312c","train3.laz":"5f360b14e2720482fe9916ca702973d0","train4.laz":"b29fd542abbe35dd606793531d43ce12"}
KEYS=("C_A","C_L","C_K","C_W")
def receipt(f,path):
    name=f["key"];assert f["checksum"]=="md5:"+EXPECTED[name] and f["size"]<=50_000_000
    n=0;md=hashlib.md5();sha=hashlib.sha256()
    with requests.get(f["links"]["self"],stream=True,timeout=(10,45)) as r:
        r.raise_for_status()
        with path.open("wb") as o:
            for b in r.iter_content(1<<20):
                n+=len(b)
                if n>50_000_000:raise ValueError("file cap")
                md.update(b);sha.update(b);o.write(b)
    assert n==f["size"] and md.hexdigest()==EXPECTED[name]
    return dict(bytes=n,sha256=sha.hexdigest(),md5=md.hexdigest())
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
    ground=z[v&(c==0)];d["ground_audit"]=dict(n=len(ground),median_abs=float(np.median(abs(ground))) if len(ground) else None,q95_abs=float(np.quantile(abs(ground),.95)) if len(ground) else None,class_counts={str(k):int(np.sum(v&(c==k))) for k in range(6)})
    if len(ground)<20 or d["ground_audit"]["median_abs"]>.25 or d["ground_audit"]["q95_abs"]>1:raise ValueError("normalized height not verified by semantic ground")
    lo=xy[v].min(0);hi=xy[v].max(0);center=(lo+hi)/2
    if np.any(hi-lo<16):raise ValueError("extent below fixed 16m footprint")
    start=center-8;u=xy-start
    keep=v&(z>=-1)&np.all((u>=0)&(u<16),axis=1)
    return u[keep],np.maximum(z[keep],0),c[keep]
def build(xy,z,c,res,m):
    if res==.5:m=np.repeat(np.repeat(m,2,0),2,1)
    dom=np.repeat(m[:,:,None],int(26/res),axis=2);occ=np.zeros_like(dom)
    v=c!=0;idx=np.floor(np.column_stack((xy[v],z[v]))/res).astype(int)
    idx=idx[np.all((idx>=0)&(idx<np.array(dom.shape)),axis=1)]
    occ[tuple(idx.T)]=True;occ&=dom
    q=int(4/res);sl=(slice(q,q+int(8/res)),slice(q,q+int(8/res)),slice(int(2/res),int(22/res)))
    return occ,dom,sl
def masks(occ,dom,res):
    a=dom&~occ;d=ndi.distance_transform_edt(np.pad(a,1,constant_values=False),sampling=res)[1:-1,1:-1,1:-1]
    # Existing library keys 0/2; actual strict threshold is 1 in this test.
    return {0:a,2:a&(d>1)}
def graph(occ,dom,sl,res,seed,n):
    m=masks(occ,dom,res);o,aux,pr=evaluate_masks(m,sl,res);refs={}
    for j,mode in enumerate(("nested","strict_only")):
        rng=np.random.default_rng(seed+99991*j);vals=[]
        for i in range(n):
            q=randomize(m,dom,sl,rng,mode);v,_,_=evaluate_masks(q,sl,res)
            if "C_A" in o:assert abs(v["C_A"]-o["C_A"])<1e-10
            vals.append(v)
        refs[mode]={}
        for k in KEYS[1:]:
            s=stats(v.get(k) for v in vals);refs[mode][k]=dict(null=s,contrast=float(o[k]-s["median"]) if k in o and s["n"]>=(80 if n==99 else 40) else None)
    return dict(observed=o,aux=aux,profiles=pr,refs=refs)
def rawref(occ,dom,sl,seed):
    msk=dom[sl][:,:,0];m=occ[sl][msk].copy();base=evaluate_masks(masks(occ,dom,1),sl,1)[0]
    rng=np.random.default_rng(seed);a=[];b=[];diag=[]
    for _ in range(99):
        x=layer_draw(m,rng);assert np.array_equal(x.sum(0),m.sum(0))
        a.append(evaluate_masks(masks(inject(occ,sl,msk,x),dom,1),sl,1)[0])
    for ch in range(3):
        rr=random.Random(seed+98731*(ch+1));rows=bits(m);n=len(rows);trades(rows,rr,10*n);hm=[]
        for i in range(33):
            trades(rows,rr,n);x=unpack(rows,m.shape[1]);assert np.array_equal(x.sum(0),m.sum(0)) and np.array_equal(x.sum(1),m.sum(1));hm.append(float(np.mean(x!=m)))
            b.append(evaluate_masks(masks(inject(occ,sl,msk,x),dom,1),sl,1)[0])
        diag.append(stats(hm))
    mix=all(q["max"]>0 for q in diag) and np.median([q["median"] for q in diag])>0
    out=dict(mix_basic=bool(mix),hamming=diag)
    for mode,vs in [("layer",a),("both",b)]:
        s=stats(v.get("C_A") for v in vs)
        out[mode]=dict(null=s,contrast=float(base["C_A"]-s["median"]) if "C_A" in base and s["n"]>=80 and (mode!="both" or mix) else None)
    return out
def run(path,d,seed):
    xy,z,c=load(path,d);m=np.zeros((16,16),bool);col=np.floor(xy).astype(int);m[tuple(col.T)]=True
    core=(xy>=4).all(1)&(xy<12).all(1);mc=m[4:12,4:12];halo=np.ones_like(m);halo[4:12,4:12]=False;ring=np.zeros_like(m);ring[[0,-1],:]=True;ring[:,[0,-1]]=True
    vg=(c!=0)&core;hi=z[vg&(z>2)];high=len(np.unique(col[vg&(z>5)],axis=0))/64
    d["support"]=dict(core_columns=float(mc.mean()),halo_columns=float(m[halo].mean()),ring_columns=float(m[ring].mean()),ground=int((c==0).sum()),H95=float(np.quantile(hi,.95)) if len(hi)>=20 else None,high_columns=high,points=len(z))
    s=d["support"]
    if min(s["core_columns"],s["halo_columns"],s["ring_columns"])<.8 or s["ground"]<20 or high<.3 or s["H95"] is None or s["H95"]<10:raise ValueError("core/halo/forest support stop")
    d["arms"]={}
    for res,n,key in [(1,99,"primary"),(.5,49,"half_m")]:
        occ,dom,sl=build(xy,z,c,res,m)
        a=graph(occ,dom,sl,res,seed+100000*(res==.5),n);d["arms"][key]=a
        if key=="primary":a["raw"]=rawref(occ,dom,sl,seed)
def gate(s):return bool(s["n"]>=4 and s["positive"]/s["n"]>=.75 and s["median"]>0)
def main():
    d=dict(record=17172162,actual_clearance=[0,1],core_m=[8,8,20],files={})
    j=requests.get("https://zenodo.org/api/records/17172162",timeout=(10,30));j.raise_for_status();j=j.json();d["doi"]=j.get("doi");d["license"]=j["metadata"].get("license")
    for i,name in enumerate(sorted(EXPECTED)):
        v={};d["files"][name]=v;path=OUT/name
        try:
            f=next(f for f in j["files"] if f["key"]==name);v["source"]=receipt(f,path);run(path,v,20261213+1009*i)
        except Exception as e:v["stop"]=type(e).__name__+": "+str(e)
        finally:path.unlink(missing_ok=True)
        print("V5C_FILE "+name+" "+json.dumps({k:x for k,x in v.items() if k!="header"},allow_nan=False),flush=True)
    s={}
    for arm in ("primary","half_m"):
        a=[v["arms"][arm] for v in d["files"].values() if arm in v.get("arms",{})]
        q=dict(n=len(a),observed={k:stats(v["observed"].get(k) for v in a) for k in KEYS},refs={mode:{k:stats(v["refs"][mode][k]["contrast"] for v in a) for k in KEYS[1:]} for mode in ("nested","strict_only")})
        q["L_gate"]=all(gate(x["C_L"]) for x in q["refs"].values())
        if arm=="primary":
            q["raw"]={mode:stats(v["raw"][mode]["contrast"] for v in a) for mode in ("layer","both")}
            q["raw_both_gate"]=gate(q["raw"]["both"])
        s[arm]=q
    d["summary"]=s
    print("V5C_SUMMARY "+json.dumps(s,allow_nan=False),flush=True)
    (OUT/"V5C_RESULT.json").write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
