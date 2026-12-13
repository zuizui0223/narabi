"""V1D independent direct foliage profiles, source-verified; no animal outcomes."""
import io,hashlib,json,itertools as I,pathlib as P
import numpy as np
import pandas as pd
import requests
ROOT=P.Path(__file__).resolve().parents[2];OUT=ROOT/"results/pointcloud_v1d";OUT.mkdir(parents=True,exist_ok=True)
BANDS=["0-1m","1-2m","2-4m","4-8m","8-16m","16-24m","24-32m","over32m"]
MID=np.array([.5,1.5,3,6,12,20,28]);WIDTH=np.array([1,1,2,4,8,8,8]);BETAS=np.array([-4,-2,0,2,4])
PAIRS=list(I.combinations(range(5),2))
def getfile(j,name):
    matches=[f for f in j["files"] if P.Path(f["key"]).name.lower()==name.lower()]
    if len(matches)!=1:raise ValueError("file name missing/ambiguous "+name)
    f=matches[0]
    if f["size"]>20_000_000:raise ValueError("size cap")
    res=requests.get(f["links"]["self"],timeout=(10,40));res.raise_for_status();b=res.content
    alg,chk=f["checksum"].split(":");assert len(b)==f["size"] and hashlib.new(alg,b).hexdigest()==chk
    return b,dict(name=f["key"],checksum=f["checksum"],sha256=hashlib.sha256(b).hexdigest(),bytes=len(b))
def make(arr,H,width=True):
    w=arr[:,:7].mean(0)*(WIDTH if width else 1)
    if w.sum()==0:return None
    return (MID/H,w/w.sum(),H)
def cdf(x,w,grid):
    return (w[:,None]*(x[:,None]<=grid[None,:])).sum(0)
def distance(p,q):
    x,w,_=p;y,v,_=q
    cuts=np.unique(np.r_[0,x,y]);md=(cuts[1:]+cuts[:-1])/2
    return float(np.dot(abs(cdf(x,w,md)-cdf(y,v,md)),np.diff(cuts))/max(1,cuts[-1]))
def grid_distance(p,q):
    g=np.linspace(0,4,161);return float(np.mean(abs(cdf(p[0],p[1],g)-cdf(q[0],q[1],g))))
def gaps(p):
    x,w,_=p;eta=BETAS[:,None]*x;v=np.exp(eta-eta.max(1,keepdims=True))*w
    v/=v.sum(1,keepdims=True);m=v@x
    assert np.all(np.diff(m)>=-1e-12)
    return np.array([m[b]-m[a] for a,b in PAIRS])
def gap(p,q):
    return float(np.mean(abs(gaps(p)-gaps(q)))*(p[2]+q[2])/2)
def stat(v):
    return dict(n=len(v),median=float(np.median(v)) if len(v) else None,max=float(max(v)) if len(v) else None)
def summarize_pairs(pairs,k):
    by={}
    for y in sorted({p["year"] for p in pairs}):
        pp=[p for p in pairs if p["year"]==y]
        by[y]={f:stat([p[f] for p in pp]) for f in ["cdf","grid_cdf","gap"]}
    return dict(n=len(pairs),years=len(by),fragments=len({p[a] for p in pairs for a in ("a","b")}),by_year=by,equal_year_median_of_year_medians={f:stat([z[f]["median"] for z in by.values()]) for f in ["cdf","grid_cdf","gap"]},pooled_descriptive={f:stat([p[f] for p in pairs]) for f in ["cdf","grid_cdf","gap"]})
def arm(groups,primary,width):
    rng=np.random.default_rng(20261213);profiles=[];splits=[];stops=[]
    for (y,s),d in groups:
        a=d[BANDS].to_numpy(float);H=float(d.CanopyHeight.mean())
        if len(a)<10 or (primary and np.any(a[:,7]>0)):
            stops.append(dict(year=str(y),fragment=s,n=len(a),over32=float(a[:,7].mean()),reason="low n" if len(a)<10 else "open top band present"));continue
        v=make(a,H,width)
        if v is None:stops.append(dict(year=str(y),fragment=s,n=len(a),reason="zero proxy"));continue
        profiles.append(dict(year=str(y),fragment=s,n=len(a),H=H,over32=float(a[:,7].mean()),p=v))
        ss=[];gg=[]
        for i in range(20):
            order=rng.permutation(len(a));n=len(a)//2
            p=make(a[order[:n]],H,width);q=make(a[order[n:2*n]],H,width)
            if p is not None and q is not None:ss.append(distance(p,q));gg.append(gap(p,q))
        if ss:splits.append(dict(year=str(y),fragment=s,n=len(ss),cdf=float(np.median(ss)),gap=float(np.median(gg))))
    pairs=[]
    for a,b in I.combinations(profiles,2):
        if a["year"]!=b["year"] or a["fragment"]==b["fragment"]:continue
        rel=abs(a["H"]-b["H"])/((a["H"]+b["H"])/2)
        pairs.append(dict(year=a["year"],a=a["fragment"],b=b["fragment"],relative_H_diff=rel,matched=rel<=.1,cdf=distance(a["p"],b["p"]),grid_cdf=grid_distance(a["p"],b["p"]),gap=gap(a["p"],b["p"])))
    matched=summarize_pairs([p for p in pairs if p["matched"]],"matched")
    summary=dict(profiles=len(profiles),stops=len(stops),matched=matched,other=summarize_pairs([p for p in pairs if not p["matched"]],"other"),split_cdf=stat([s["cdf"] for s in splits]),split_gap=stat([s["gap"] for s in splits]),gate=bool(matched["years"]>=3 and matched["n"]>=10 and matched["fragments"]>=5))
    for z in profiles:z["p"]=[z["p"][0].tolist(),z["p"][1].tolist(),z["p"][2]]
    return dict(summary=summary,profiles=profiles,stops=stops,pairs=pairs,splits=splits)
def main():
    u="https://zenodo.org/api/records/10077040";rr=requests.get(u,timeout=(10,30));rr.raise_for_status();j=rr.json()
    if j["metadata"].get("access_right")!="open":raise ValueError("not open")
    b,receipt=getfile(j,"04_allhabitat.csv");readme,rr=getfile(j,"00_README.txt")
    assert hashlib.md5(b).hexdigest()=="5e1bfbd29d881c09e0b5bf2f38dbd2f7" and hashlib.md5(readme).hexdigest()=="789f97b5e33ac1ecb02fda71ec4745ba"
    (OUT/"SOURCE_RECEIPT.json").write_text(json.dumps(dict(record=10077040,doi=j.get("doi"),license=j["metadata"].get("license"),files=[receipt,rr]),indent=2)+"\n")
    d=pd.read_csv(io.BytesIO(b));d.columns=d.columns.str.strip()
    required=["Year","Fragment","Point","CanopyHeight"]+BANDS
    if not set(required)<=set(d):raise ValueError("schema missing "+str(set(required)-set(d))+" available "+str(list(d)))
    keys=["Year","Fragment","Point"];dup=d.duplicated(keys,keep=False)
    for k in BANDS+["CanopyHeight"]:d[k]=pd.to_numeric(d[k],errors="coerce")
    good=(~dup)&d[keys].notna().all(axis=1)&d[BANDS].isin([0,1]).all(axis=1)&np.isfinite(d.CanopyHeight)&(d.CanopyHeight>0)
    clean=d[good].copy();groups=list(clean.groupby(["Year","Fragment"],sort=True))
    audit=dict(raw_rows=len(d),duplicate_key_rows=int(dup.sum()),complete_rows=len(clean),site_years=len(groups),fragments=int(clean.Fragment.nunique()),years=sorted(map(str,clean.Year.unique())),source=receipt)
    out=dict(audit=audit,arms={})
    print("V1D_AUDIT "+json.dumps(audit,allow_nan=False),flush=True)
    for key,primary,width in [("primary",True,True),("all_truncated",False,True),("equal_band",True,False),("all_equal_band",False,False)]:
        a=arm(groups,primary,width);out["arms"][key]=a
        print("V1D "+key+" "+json.dumps(a["summary"],allow_nan=False),flush=True)
    (OUT/"V1D_RESULT.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
