"""V3A: topology of return-complement; no inferred free air."""
import itertools as I,json,pathlib as P,hashlib
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from metrics import normalize
from real_cloud import SOURCES,read,get,profile
ROOT=P.Path(__file__).resolve().parents[2];OUT=ROOT/"results/pointcloud_v3a";OUT.mkdir(parents=True,exist_ok=True)
STRUCT=ndi.generate_binary_structure(3,1)
THR=(0,2,4)
def volume(xy,h,dom,res):
    shape=dom.shape; a=np.column_stack((xy,h))
    ix=np.floor((a-np.array([0,0,2]))/res).astype(int)
    keep=np.all((ix>=0)&(ix<np.array(shape)),axis=1)
    v=np.zeros(shape,bool)
    q=ix[keep]
    if len(q):v[tuple(q.T)]=True
    return v&dom
def geom(occ,dom,res):
    assert occ.shape==dom.shape and not (occ&~dom).any() and dom.any()
    # False outside padded window; distances to recorded occupied OR outside-domain centres.
    comp=dom&~occ
    d=ndi.distance_transform_edt(np.pad(comp,1,constant_values=False),sampling=res)[1:-1,1:-1,1:-1]
    out={"occupied":int(occ.sum()),"domain":int(dom.sum()),"occupied_by_layer":occ.sum((0,1)).tolist(),"complement":{}}
    for q in THR:
        avail=comp&(d>q);labels,n=ndi.label(avail,structure=STRUCT)
        counts=np.bincount(labels[avail],minlength=n+1);counts[0]=0
        biggest=int(counts.max(initial=0))
        def span(ax):
            a=set(np.take(labels,0,axis=ax).ravel());b=set(np.take(labels,-1,axis=ax).ravel())
            return bool((a&b)-{0})
        layer_d=dom.sum((0,1))
        out["complement"][str(q)]=dict(n=int(avail.sum()),fraction=float(avail.sum()/dom.sum()),largest_fraction=float(biggest/dom.sum()),largest_of_eligible=float(biggest/avail.sum()) if avail.any() else None,components=int(n),span=[span(j) for j in range(3)],layer_fraction=(avail.sum((0,1))/layer_d).tolist())
    return out
def primary(g):return g["complement"]["2"]["largest_fraction"]
def shuffle(occ,dom,rng):
    v=np.zeros_like(occ)
    for j in range(v.shape[2]):
        n=int(occ[:,:,j].sum());allowed=np.flatnonzero(dom[:,:,j].ravel())
        q=rng.choice(allowed,n,replace=False)
        zz=np.zeros(v.shape[:2],bool);zz.ravel()[q]=True;v[:,:,j]=zz
    assert np.array_equal(v.sum((0,1)),occ.sum((0,1)))
    return v
def stat(v):
    a=list(v);return dict(n=len(a),median=float(np.median(a)) if a else None,min=float(min(a)) if a else None,max=float(max(a)) if a else None)
def tests():
    dom=np.ones((8,8,6),bool);wall=np.zeros_like(dom);wall[3,:,:]=True
    scatter=np.zeros_like(dom);scatter[::2,::4,:]=True
    assert np.array_equal(wall.sum((0,1)),scatter.sum((0,1)))
    a=geom(wall,dom,2);b=geom(scatter,dom,2)
    assert not a["complement"]["0"]["span"][0] and b["complement"]["0"]["span"][0]
    assert a["complement"]["0"]["largest_fraction"]<b["complement"]["0"]["largest_fraction"]
    e=geom(np.zeros_like(dom),dom,2);f=geom(dom,dom,2)
    assert e["complement"]["0"]["largest_fraction"]==1 and f["complement"]["0"]["largest_fraction"]==0
    hole=dom.copy();hole[3,:,:]=False
    assert not geom(np.zeros_like(dom),hole,2)["complement"]["0"]["span"][0]
    rng=np.random.default_rng(123);assert np.array_equal(shuffle(wall,dom,rng).sum((0,1)),wall.sum((0,1)))
    print("V3A_TEST_PASS",flush=True)
def ground_centres(xy,z,ground,centres):
    # Add fictitious z=0 target points, then negate terrain-normalized heights.
    m=len(xy);n=len(centres);x=np.vstack((xy,centres));zz=np.r_[z,np.zeros(n)]
    g=np.r_[ground,np.zeros(n,bool)]
    return -normalize(x,zz,g,np.arange(m,m+n))
def point_distances(xy,z,c,start,dom,res,margin_idx,margin_h):
    # Candidate point distances, use 15m surrounding margin; no free-space interpretation.
    keep=np.isin(c[margin_idx],[1,3,4,5,6])&np.isfinite(margin_h)&(margin_h>=.5)
    k=margin_idx[keep]
    if not len(k):return {"stop":"no candidate obstacle points"}
    ix=np.argwhere(dom);centres=start+(ix[:,:2]+.5)*res;hh=2+(ix[:,2]+.5)*res
    unique,inv=np.unique(centres,axis=0,return_inverse=True)
    g=ground_centres(xy,z,c==2,unique)[inv]
    valid=np.isfinite(g)
    # Distances restricted to centres with valid terrain for both comparisons.
    if not valid.any():return {"stop":"no terrain-supported centres"}
    flat=cKDTree(np.column_stack((xy[k],margin_h[keep]))).query(np.column_stack((centres[valid],hh[valid])))[0]
    actual=cKDTree(np.column_stack((xy[k],z[k]))).query(np.column_stack((centres[valid],hh[valid]+g[valid])))[0]
    return dict(n=int(valid.sum()),centre_support=float(valid.mean()),median_flat=float(np.median(flat)),median_original_xyz=float(np.median(actual)),median_abs_difference=float(np.median(abs(flat-actual))))
def run(f,source_name):
    xy,z,c,ret,meta=read(f)
    if (c==2).sum()<3:return dict(meta=meta,stop="missing classified ground")
    lo=xy.min(0)+15;hi=xy.max(0)-15
    nx,ny=np.floor((hi-lo)/40).astype(int)
    if min(nx,ny)<1:return dict(meta=meta,stop="no window")
    windows=[]
    for ix,iy in list(I.product(range(nx),range(ny)))[:36]:
        start=lo+40*np.array([ix,iy]);u=xy-start
        target=np.flatnonzero(np.all((u>=0)&(u<40),axis=1))
        w=dict(window=[ix,iy],returns=len(target));windows.append(w)
        if len(target)<100:w["stop"]="low returns";continue
        h=normalize(xy,z,c==2,target);v=np.isfinite(h)&(h>=-1)
        ux=u[target][v];vh=np.maximum(h[v],0);vc=c[target][v];vr=ret[target][v]
        mask=np.zeros((20,20),bool)
        col=np.floor(ux/2).astype(int);mask[tuple(col.T)]=True
        w.update(coverage=float(mask.mean()),ground_supported=float(np.isfinite(h).mean()))
        if v.sum()<100 or w["coverage"]<.8 or w["ground_supported"]<.8:w["stop"]="normalization/coverage";continue
        veg=np.isin(vc,[1,3,4,5]);pr=profile(ux[veg],vh[veg])
        if pr is None:w["stop"]="H95 support";continue
        w["H95"]=pr["H95"];w["band_above_H95_fraction"]=float(np.clip((22-pr["H95"])/20,0,1))
        w["classes"]={str(k):int((vc==k).sum()) for k in np.unique(vc)}
        candidate=np.isin(vc,[1,3,4,5,6]);x=ux[candidate];y=vh[candidate];rr=vr[candidate]
        dom=np.repeat(mask[:,:,None],10,axis=2);occ=volume(x,y,dom,2)
        if not occ.any():w["stop"]="no candidate obstacle voxel in band";continue
        obs=geom(occ,dom,2);w["primary"]=obs
        rng=np.random.default_rng(20261213+ix*1009+iy*37+(0 if source_name=="Megaplot" else 100000))
        null={str(k):[] for k in THR}
        for j in range(199):
            a=geom(shuffle(occ,dom,rng),dom,2)
            for k in THR:null[str(k)].append(a["complement"][str(k)]["largest_fraction"])
        w["null"]={k:dict(stat(a),observed=obs["complement"][k]["largest_fraction"],delta=float(obs["complement"][k]["largest_fraction"]-np.median(a))) for k,a in null.items()}
        w["first"]=geom(volume(x[rr==1],y[rr==1],dom,2),dom,2)
        dom1=np.repeat(np.repeat(mask,2,axis=0),2,axis=1);dom1=np.repeat(dom1[:,:,None],20,axis=2)
        w["one_m"]=geom(volume(x,y,dom1,1),dom1,1)
        cls=np.isin(vc,[3,4,5]);inside=(vh>=2)&(vh<22)
        if np.sum(cls&inside)>=20:w["classified"]=geom(volume(ux[cls],vh[cls],dom,2),dom,2)
        else:w["classified_stop"]="fewer than 20 classified vegetation returns in band"
        thin=[]
        for j in range(20):
            take=rng.choice(len(y),len(y)//2,replace=False)
            q=geom(volume(x[take],y[take],dom,2),dom,2)
            thin.append(abs(primary(q)-primary(obs)))
        w["thin_abs_delta"]=float(np.median(thin))
        margin=np.flatnonzero(np.all((u>=-15)&(u<55),axis=1))
        mh=normalize(xy,z,c==2,margin)
        w["point_distances"]=point_distances(xy,z,c,start,dom,2,margin,mh)
    good=[w for w in windows if "primary" in w]
    pairs=[]
    for a,b in I.combinations(good,2):
        h1,h2=a["H95"],b["H95"];d=abs(h1-h2)/((h1+h2)/2)
        pairs.append(dict(a=a["window"],b=b["window"],matched=d<=.1,relative_H_diff=d,abs_topology_delta=abs(primary(a["primary"])-primary(b["primary"]))))
    delta=[w["null"]["2"]["delta"] for w in good]
    summary=dict(attempted=len(windows),admitted=len(good),engineering_gate=len(good)>=10,
        primary=stat(primary(w["primary"]) for w in good),
        null_delta=stat(delta),null_positive=sum(v>1e-12 for v in delta),null_negative=sum(v<-1e-12 for v in delta),null_ties=sum(abs(v)<=1e-12 for v in delta),
        threshold_sensitivity={str(k):stat(w["primary"]["complement"][str(k)]["largest_fraction"] for w in good) for k in THR},
        span_counts={str(k):[sum(w["primary"]["complement"][str(k)]["span"][j] for w in good) for j in range(3)] for k in THR},
        matched_H95=stat(p["abs_topology_delta"] for p in pairs if p["matched"]),
        other_H95=stat(p["abs_topology_delta"] for p in pairs if not p["matched"]),
        first_abs_delta=stat(abs(primary(w["first"])-primary(w["primary"])) for w in good),
        one_m_abs_delta=stat(abs(primary(w["one_m"])-primary(w["primary"])) for w in good),
        half_return_abs_delta=stat(w["thin_abs_delta"] for w in good),
        classified_support=sum("classified" in w for w in good),
        distance_original=stat(w["point_distances"]["median_original_xyz"] for w in good if "median_original_xyz" in w["point_distances"]),
        distance_flat_vs_original=stat(w["point_distances"]["median_abs_difference"] for w in good if "median_abs_difference" in w["point_distances"]),
        unit_verified=dict(xy=meta["xy_unit_verified"],z=meta["z_unit_verified"]))
    return dict(meta=meta,summary=summary,windows=windows,pairs=pairs)
def main():
    tests();d={}
    for name,url,kind,expected in SOURCES[:2]:
        entry=dict(url=url);d[name]=entry;f=None
        try:f,receipt=get(name,url,kind,expected);entry["source"]=receipt;entry.update(run(f,name))
        except Exception as e:entry["stop"]=str(e)
        finally:
            if f:f.unlink(missing_ok=True)
        print("V3A "+name+" "+json.dumps({k:v for k,v in entry.items() if k not in ("windows","pairs","meta")},allow_nan=False),flush=True)
    (OUT/"V3A_RESULT.json").write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
    print("V3A_ENGINEERING_SOURCES "+str(sum(x.get("summary",{}).get("engineering_gate",False) for x in d.values())),flush=True)
if __name__=="__main__":main()
