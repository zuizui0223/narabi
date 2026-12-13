"""V1C: finite-support structural null; deterministic, no animal outcomes."""
import argparse,itertools as I,json,zipfile,hashlib,pathlib as P
import numpy as np
from numpy.polynomial.legendre import leggauss
ROOT=P.Path(__file__).resolve().parents[2]
OUT=ROOT/"results/pointcloud_v1c";OUT.mkdir(parents=True,exist_ok=True)
GRID=np.linspace(0,1.5,61)
X=np.r_[0,(GRID[:-1]+GRID[1:])/2]
BETA=np.array([-4.,-2.,0.,2.,4.])
PAIRS=list(I.combinations(range(len(BETA)),2))
Q,QW=leggauss(64)
def reconstruct(profile):
    c=np.asarray(profile["cdf"],float)
    if c.shape!=GRID.shape or np.any(~np.isfinite(c)) or np.any(np.diff(c)<-1e-10) or c[0]<-1e-10 or c[-1]>1+1e-10:raise ValueError("invalid V1B CDF")
    tail=max(0.,1-c[-1])
    if tail>.01+1e-12:return None,tail
    w=np.maximum(0,np.diff(np.r_[0,c]))
    if np.count_nonzero(w>1e-12)<2:return None,tail
    return w/w.sum(),tail
def moments(x,w,beta):
    eta=np.asarray(beta)[...,None]*x
    v=np.exp(eta-np.max(eta,axis=-1,keepdims=True))*w
    v=v/v.sum(axis=-1,keepdims=True)
    m=np.sum(v*x,axis=-1)
    var=np.sum(v*(x-m[...,None])**2,axis=-1)
    return m,var
def gaps(m):
    return np.array([m[b]-m[a] for a,b in PAIRS])
def gauss(x,w,c,s):
    v=w*np.exp(-.5*((x-c)/s)**2)
    return float(np.dot(v,x)/v.sum())
def gauss_arms(x,w):
    out={}
    for name,a,b in [("narrow_low",.08,.30),("wide_low",.30,.08),("equal",.20,.20)]:
        d=gauss(x,w,.65,b)-gauss(x,w,.35,a)
        out[name]=d
    return out
def score(x,w):
    m,v=moments(x,w,BETA);g=gaps(m)
    check=[]
    for a,b in PAIRS:
        mid=(BETA[a]+BETA[b])/2;half=(BETA[b]-BETA[a])/2
        _,var=moments(x,w,mid+half*Q)
        check.append(abs((m[b]-m[a])-half*np.dot(QW,var)))
    assert np.min(g)>0 and max(check)<1e-9
    return dict(means=m.tolist(),gaps=g.tolist(),max_identity_error=float(max(check)),gaussian_differences=gauss_arms(x,w))
def stats(a):
    a=list(a)
    return dict(n=len(a),median=float(np.median(a)) if a else None,max=float(max(a)) if a else None)
def main():
    ap=argparse.ArgumentParser();ap.add_argument("archive",type=P.Path);args=ap.parse_args()
    sha=hashlib.sha256(args.archive.read_bytes()).hexdigest()
    with zipfile.ZipFile(args.archive) as z:
        assert z.testzip() is None
        names=[n for n in z.namelist() if P.PurePosixPath(n).name=="V1B_RESULT.json"]
        assert len(names)==1
        raw=z.read(names[0]);d=json.loads(raw)
    assert d["Megaplot"]["summary"]["admitted"]==18 and d["Megaplot"]["summary"]["similar_h95"]["n"]==94
    assert d["MixedConifer"]["summary"]["admitted"]==1
    assert d["Megaplot"]["source"]["sha256"]=="e6526a427e3a7554dc7fd9df13900b8365b2136c6ff219a9fc130844c853a627"
    assert d["MixedConifer"]["source"]["sha256"]=="b7af31a4cf752044e493c3620d4f4301aa41553dd840502569f2f110ad876eb3"
    # Exact mathematical counterexample, no point-cloud outcomes.
    low=gauss_arms(np.array([.05,.15]),np.array([.5,.5]))
    high=gauss_arms(np.array([.85,.95]),np.array([.5,.5]))
    assert low["narrow_low"]*high["narrow_low"]<0 and low["wide_low"]*high["wide_low"]<0
    assert low["equal"]>0 and high["equal"]>0
    ug=np.asarray(score(X,np.ones(len(X))/len(X))["gaps"])
    result=dict(artifact_zip_sha256=sha,ledger_sha256=hashlib.sha256(raw).hexdigest(),synthetic_counterexample={"low":low,"high":high},sources={})
    for name in ["Megaplot","MixedConifer"]:
        entries=[]
        for w in d[name]["windows"]:
            if "primary" not in w:continue
            pr=w["primary"];base,tail=reconstruct(pr);h=float(pr["H95"])
            e=dict(window=w["window"],H95=h,tail=tail);entries.append(e)
            if base is None:e["stop"]="tail or support";continue
            s=score(X,base);e.update(s)
            g=np.array(s["gaps"]);e["uniform_gap_mae"]=float(np.mean(abs(g-ug)))
            e["observation_sensitivity"]={}
            for k in ["first","raw","classified_only"]:
                if not w.get(k):continue
                a,tail2=reconstruct(w[k])
                if a is None:continue
                g2=np.asarray(score(X,a)["gaps"])
                e["observation_sensitivity"][k]=dict(tail=tail2,relative_gap_mae=float(np.mean(abs(g2-g))),common_H95_metric_gap_mae=float(h*np.mean(abs(g2-g))))
        good=[e for e in entries if "gaps" in e];p=[]
        for a,b in I.combinations(good,2):
            h1,h2=a["H95"],b["H95"];g1,g2=np.array(a["gaps"]),np.array(b["gaps"])
            diff=abs(g1-g2)
            p.append(dict(a=a["window"],b=b["window"],matched=abs(h1-h2)/((h1+h2)/2)<=.1,relative_gap_mae=float(diff.mean()),metric_gap_mae=float(np.mean(abs(h1*g1-h2*g2))),common_H95_metric_gap_mae=float((h1+h2)/2*diff.mean())))
        summary=dict(admitted=len(good),attempted=len(entries),strict_rank_all=bool(good and all(min(e["gaps"])>0 for e in good)),max_identity_error=max([e["max_identity_error"] for e in good],default=None),tail_max=max([e["tail"] for e in entries],default=None),uniform_gap_mae=stats(e["uniform_gap_mae"] for e in good))
        for k,f in [("matched",True),("other",False)]:
            q=[v for v in p if v["matched"]==f]
            summary[k]={key:stats(v[key] for v in q) for key in ["relative_gap_mae","metric_gap_mae","common_H95_metric_gap_mae"]}
        for k in ["first","raw","classified_only"]:
            q=[e["observation_sensitivity"][k] for e in good if k in e["observation_sensitivity"]]
            summary[k+"_sensitivity"]={key:stats(v[key] for v in q) for key in ["relative_gap_mae","common_H95_metric_gap_mae"]}
        summary["gaussian_arms"]={}
        for k in ["narrow_low","wide_low","equal"]:
            z=[e["gaussian_differences"][k] for e in good]
            summary["gaussian_arms"][k]=dict(n=len(z),positive=sum(x>1e-12 for x in z),negative=sum(x< -1e-12 for x in z),ties=sum(abs(x)<=1e-12 for x in z),min=min(z,default=None),max=max(z,default=None))
        result["sources"][name]=dict(summary=summary,windows=entries,pairs=p)
        print("V1C "+name+" "+json.dumps(summary,allow_nan=False),flush=True)
    print("V1C_COUNTEREXAMPLE "+json.dumps(result["synthetic_counterexample"],allow_nan=False),flush=True)
    print("V1C_HASHES "+json.dumps({k:result[k] for k in ["artifact_zip_sha256","ledger_sha256"]}),flush=True)
    (OUT/"V1C_RESULT.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
