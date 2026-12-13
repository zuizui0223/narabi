"""V3B exact opaque-voxel ray evidence and conditional topology bounds."""
import json,pathlib as P,itertools as I
import numpy as np
from scipy import ndimage as ndi
ROOT=P.Path(__file__).resolve().parents[2];OUT=ROOT/"results/pointcloud_v3b";OUT.mkdir(parents=True,exist_ok=True)
SHAPE=(24,24,16);TH=(0,1,2);STRUCT=ndi.generate_binary_structure(3,1)
def path_cells(a,b,shape):
    a=np.asarray(a,float);b=np.asarray(b,float);d=b-a
    if np.all(d==0):return np.empty(0,dtype=int)
    ts=[0.,1.]
    for k,n in enumerate(shape):
        if d[k]!=0:
            t=(np.arange(n+1)-a[k])/d[k]
            ts.extend(t[(t>0)&(t<1)])
    t=np.unique(ts)
    dt=np.diff(t);mid=(t[1:]+t[:-1])/2
    x=np.floor(a+mid[:,None]*d).astype(int)
    keep=(dt>1e-12)&np.all((x>=0)&(x<np.asarray(shape)),axis=1)
    if not keep.any():return np.empty(0,dtype=int)
    return np.ravel_multi_index(x[keep].T,shape)
def trace(occ,paths,include_misses=True,rng=None,missprob=0.):
    flat=occ.ravel();hit=np.zeros_like(flat);through=np.zeros_like(flat);n_hit=0;n_miss=0
    for ix in paths:
        if not len(ix):continue
        k=np.flatnonzero(flat[ix])
        if missprob and len(k):k=k[rng.random(len(k))>=missprob]
        if len(k):
            j=int(k[0]);hit[ix[j]]=True;through[ix[:j]]=True;n_hit+=1
        else:
            n_miss+=1
            if include_misses:through[ix]=True
    conflict=int((hit&through).sum());through&=~hit
    return hit.reshape(occ.shape),through.reshape(occ.shape),dict(hits=n_hit,misses=n_miss,conflict=conflict)
def measures(mask):
    d=ndi.distance_transform_edt(np.pad(mask,1,constant_values=False))[1:-1,1:-1,1:-1]
    z={}
    for t in TH:
        eligible=mask&(d>t)
        labs,n=ndi.label(eligible,structure=STRUCT)
        counts=np.bincount(labs[eligible],minlength=n+1);counts[0]=0
        z[str(t)]=dict(eligible=float(eligible.mean()),largest=float(counts.max(initial=0)/mask.size))
    return z
def score(occ,paths,misses=True,rng=None,missprob=0.):
    o,t,meta=trace(occ,paths,misses,rng,missprob);u=~(o|t);actual=~occ
    low=measures(t);truth=measures(actual);upper=measures(~o)
    checks=[]
    for k in low:
        for m in low[k]:
            a,b,c=low[k][m],truth[k][m],upper[k][m]
            checks.append(a<=b+1e-12 and b<=c+1e-12)
    if missprob==0:
        assert not (o&~occ).any() and not(t&occ).any() and meta["conflict"]==0 and all(checks)
    return dict(**meta,occupied=float(o.mean()),traversed=float(t.mean()),unknown=float(u.mean()),
        naive_false_empty=float((occ&~o).sum()/max(1,(~o).sum())),
        traversed_false_empty=float((occ&t).sum()/max(1,t.sum())),traversed_true_empty_recall=float((actual&t).sum()/max(1,actual.sum())),
        low=low,truth=truth,upper=upper,width={k:{m:upper[k][m]-low[k][m] for m in low[k]} for k in low},all_bounds_valid=all(checks),bound_failures=len(checks)-sum(checks))
def make_scene(seed):
    rng=np.random.default_rng(seed);x,y,z=np.indices(SHAPE);v=np.zeros(SHAPE,bool)
    for i in range(8):
        a,b=rng.integers(3,21,size=2);cz=int(rng.integers(9,14));rx,ry=rng.integers(2,5,size=2);rz=int(rng.integers(2,4))
        v|=((x==a)&(y==b)&(z<10))|((((x-a)/rx)**2+((y-b)/ry)**2+((z-cz)/rz)**2)<=1)
    w=np.zeros_like(v)
    for k in range(SHAPE[2]):
        q=np.zeros(SHAPE[0]*SHAPE[1],bool);q[rng.choice(len(q),int(v[:,:,k].sum()),replace=False)]=True
        w[:,:,k]=q.reshape(SHAPE[:2])
    assert np.array_equal(v.sum((0,1)),w.sum((0,1)))
    return v,w
def rays():
    a,b,c=SHAPE;vertical=[];oblique=[];side=[]
    for i,j in I.product(range(a),range(b)):
        x,y=i+.5,j+.5
        vertical.append(path_cells((x,y,c+1),(x,y,-1),SHAPE))
        for s in [-8,8]:oblique.append(path_cells((x+s,y,c+1),(x,y,-1),SHAPE))
    for j,k in I.product(range(b),range(c)):
        y,z=j+.5,k+.5
        side.extend([path_cells((-1,y,z),(a+1,y,z),SHAPE),path_cells((a+1,y,z),(-1,y,z),SHAPE)])
    for i,k in I.product(range(a),range(c)):
        x,z=i+.5,k+.5
        side.extend([path_cells((x,-1,z),(x,b+1,z),SHAPE),path_cells((x,b+1,z),(x,-1,z),SHAPE)])
    return {"top":vertical,"top_oblique":vertical+oblique,"all":vertical+oblique+side}
def test():
    s=(4,4,4);v=np.zeros(s,bool);v[:,:,2]=True
    paths=[path_cells((i+.5,j+.5,5),(i+.5,j+.5,-1),s) for i,j in I.product(range(4),repeat=2)]
    o,t,meta=trace(v,paths)
    assert np.all(o[:,:,2]) and np.all(t[:,:,3]) and not t[:,:,:2].any()
    assert len(path_cells((-1,-1,-1),(5,5,5),s))==4
    assert len(path_cells((-1,-1,2),(-1,5,2),s))==0
    assert len(path_cells((1,1,1),(1,1,1),s))==0
    assert len(path_cells((.5,.5,1.5),(.5,.5,3.5),s))==3
    empty=np.zeros(s,bool);oo,tt,_=trace(empty,paths,False);assert not oo.any() and not tt.any()
    assert trace(empty,paths,True)[1].all()
    a=np.zeros(s,bool);a[:2]=True;b=a.copy();b[2]=True
    for q in TH:
        for m in ["eligible","largest"]:assert measures(a)[str(q)][m]<=measures(b)[str(q)][m]
    print("V3B_TEST_PASS",flush=True)
def stats(a):
    a=list(a);return dict(n=len(a),median=float(np.median(a)),min=float(min(a)),max=float(max(a)))
def main():
    test();rs=rays();rows=[]
    for seed in range(20261213,20261219):
        v,w=make_scene(seed)
        for scene,occ in [("clustered",v),("shuffled",w)]:
            prev=None
            for config,paths in rs.items():
                z=score(occ,paths)
                if prev is not None:
                    assert z["unknown"]<=prev["unknown"]+1e-12
                    for k in z["width"]:
                        for m in z["width"][k]:assert z["width"][k][m]<=prev["width"][k][m]+1e-12
                prev=z;rows.append(dict(seed=seed,scene=scene,config=config,arm="ideal",truth_occupied=float(occ.mean()),**z))
            z=score(occ,rs["all"],False)
            rows.append(dict(seed=seed,scene=scene,config="all",arm="hit_only",truth_occupied=float(occ.mean()),**z))
            z=score(occ,rs["all"],True,np.random.default_rng(seed+1+(scene=="shuffled")*100),.15)
            rows.append(dict(seed=seed,scene=scene,config="all",arm="missed_obstacle",truth_occupied=float(occ.mean()),**z))
    summ={}
    for arm,config in [("ideal","top"),("ideal","top_oblique"),("ideal","all"),("hit_only","all"),("missed_obstacle","all")]:
        q=[v for v in rows if v["arm"]==arm and v["config"]==config]
        k=arm+"_"+config
        s={m:stats(v[m] for v in q) for m in ["occupied","traversed","unknown","naive_false_empty","traversed_false_empty","traversed_true_empty_recall","conflict"]}
        s["valid_bounds"]=sum(v["all_bounds_valid"] for v in q);s["n"]=len(q)
        s["topology"]={t:{m:{x:stats(v[x][t][m] for v in q) for x in ["low","truth","upper","width"]} for m in ["largest","eligible"]} for t in map(str,TH)}
        summ[k]=s
        print("V3B "+k+" "+json.dumps({**{m:s[m] for m in ["n","unknown","naive_false_empty","traversed_false_empty","traversed_true_empty_recall","conflict","valid_bounds"]},"clearance1_largest":s["topology"]["1"]["largest"]},allow_nan=False),flush=True)
    # Known scene differences and whether ideal evidence establishes the direction.
    diff=[]
    for config in rs:
        for seed in range(20261213,20261219):
            a,b=[next(v for v in rows if v["seed"]==seed and v["scene"]==sc and v["arm"]=="ideal" and v["config"]==config) for sc in ["clustered","shuffled"]]
            m="largest";t="1";l=a["low"][t][m]-b["upper"][t][m];u=a["upper"][t][m]-b["low"][t][m];truth=a["truth"][t][m]-b["truth"][t][m]
            assert l-1e-12<=truth<=u+1e-12
            diff.append(dict(seed=seed,config=config,lower=l,truth=truth,upper=u,identified=bool(l>0 or u<0)))
    ds={c:dict(truth=stats(v["truth"] for v in diff if v["config"]==c),identified=sum(v["identified"] for v in diff if v["config"]==c),n=6) for c in rs}
    print("V3B_ARRANGEMENT "+json.dumps(ds,allow_nan=False),flush=True)
    (OUT/"V3B_RESULT.json").write_text(json.dumps(dict(shape=SHAPE,rays={k:len(v) for k,v in rs.items()},summary=summ,paired_summary=ds,paired=diff,rows=rows),indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
