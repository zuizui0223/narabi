"""V2B: exact fixed-margin conditional label likelihood, held literal sites."""
import argparse, itertools as I, json, math, pathlib as P,sys
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp
ROOT=P.Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/"prospective/avian_external_transfer"))
from g9 import source,HASH
OUT=ROOT/"results/pointcloud_v2b";OUT.mkdir(parents=True,exist_ok=True)
def logz(eta,k):
    # All n choose k assignments, using log-space DP; shift for conditioning.
    eta=np.asarray(eta,float);n=len(eta)
    if k>n//2:return float(eta.sum()+logz(-eta,n-k))
    if k==0:return 0.
    v=np.full(k+1,-np.inf);v[0]=0.
    for a in eta:v[1:]=np.logaddexp(v[1:],v[:-1]+a)
    return float(v[k])
def ll(eta,y):
    return float(eta[y].sum()-logz(eta,int(y.sum())))
def test():
    x=np.array([-2.,.5,1.,3.,-.1]);n=len(x)
    for k in range(n+1):
        brute=logsumexp([x[list(z)].sum() for z in I.combinations(range(n),k)])
        assert abs(logz(x,k)-brute)<1e-12
        y=np.arange(n)<k
        assert abs(ll(x,y)-ll(x+17,y))<1e-12
    print("V2B_DP_PASS",flush=True)
def panel(a,b):
    h=np.r_[a["Height (m)"],b["Height (m)"]].astype(float)
    c=np.r_[a["Canopy (m)"],b["Canopy (m)"]].astype(float)
    y=np.arange(len(h))>=len(a);x=h/10
    return dict(h=h,c=c,y=y,X={"M":x[:,None],"Q":np.column_stack((x,x*x)),"R":(h/c)[:,None]})
def support(rows):
    sites={z["site"] for z in rows};pairs={tuple(z["pair"]) for z in rows}
    return dict(sites=len(sites),pairs=len(pairs),species=len({s for p in pairs for s in p}),site_contrasts=len({tuple(sorted((z["site"],w))) for z in rows for w in z["donors"] if w in sites}),panels=len(rows),records_in_panels=sum(z["n"] for z in rows))
def gate(rows):
    s=support(rows);return s["sites"]>=5 and s["pairs"]>=10 and s["species"]>=5 and s["site_contrasts"]>=3
def agg(rows,fn):
    if not rows:return None
    d={}
    for z in rows:d.setdefault(z["site"],[]).append(fn(z))
    return float(np.mean([np.mean(x) for x in d.values()]))
def compare(rows,a,b):
    f=lambda z:z["loss"][b]-z["loss"][a]
    gain=agg(rows,f)
    sites=sorted({z["site"] for z in rows});taxa=sorted({s for z in rows for s in z["pair"]})
    sitegain={s:agg([z for z in rows if z["site"]==s],f) for s in sites}
    dels={}
    for name,keys in [("site",sites),("species",taxa)]:
        v=[]
        for k in keys:
            q=[z for z in rows if (z["site"]!=k if name=="site" else k not in z["pair"])]
            if gate(q):v.append(agg(q,f))
        dels[name]=dict(n=len(v),min=min(v,default=None))
    win=sum(v>1e-12 for v in sitegain.values())/len(sites) if sites else None
    ok=bool(gate(rows) and gain is not None and gain>0 and win>=.6 and all(v["n"]>0 and v["min"]>0 for v in dels.values()))
    return dict(gain=gain,site_fraction=win,site_gain=sitegain,deletions=dels,positive_gate=ok)
def fit(train,model,lam):
    npar=train[0]["X"][model].shape[1]
    def obj(theta):
        return -np.mean([ll(z["X"][model]@theta,z["y"])/len(z["y"]) for z in train])+.5*lam*np.dot(theta,theta)
    res=minimize(obj,np.zeros(npar),method="L-BFGS-B",bounds=[(-10,10)]*npar,options=dict(maxiter=250,ftol=1e-11,gtol=1e-6))
    if not res.success:raise RuntimeError("optimizer: "+str(res.message))
    return res.x,bool(np.any(abs(res.x)>=9.999))
def run(d,cut,lam):
    gr={}
    for (site,s),z in d.groupby(["Location","Species"]):
        if len(z)>=cut:gr.setdefault(str(site),{})[str(s)]=z
    pools={}
    for site,ds in sorted(gr.items()):
        for a,b in I.combinations(sorted(ds),2):pools.setdefault((a,b),{})[site]=panel(ds[a],ds[b])
    rows=[];rev=[]
    for pair,ps in sorted(pools.items()):
        if len(ps)<2:continue
        obs={s:float(z["h"][z["y"]].mean()-z["h"][~z["y"]].mean()) for s,z in ps.items()}
        for a,b in I.combinations(sorted(ps),2):
            u,v=obs[a],obs[b];rev.append(dict(pair=pair,a=a,b=b,rank=.5 if abs(u*v)<=1e-12 else float(u*v>0)))
        for s,z in sorted(ps.items()):
            donors=sorted(set(ps)-{s});train=[ps[k] for k in donors];n=len(z["y"]);k=int(z["y"].sum())
            v=dict(site=s,pair=pair,donors=donors,n=n,k=k,observed_gap=obs[s],loss={"N":(math.lgamma(n+1)-math.lgamma(k+1)-math.lgamma(n-k+1))/n},theta={},boundary={})
            for model in ["M","Q","R"]:
                theta,flag=fit(train,model,lam);v["theta"][model]=theta.tolist();v["boundary"][model]=flag
                v["loss"][model]=-ll(z["X"][model]@theta,z["y"])/n
            m=v["theta"]["M"][0];v["M_rank"]=.5 if abs(m*obs[s])<=1e-12 else float(m*obs[s]>0);rows.append(v)
    sup=support(rows);summary=dict(support=sup,gate=gate(rows),loss={k:agg(rows,lambda z:z["loss"][k]) for k in ["N","M","Q","R"]},M_direction=agg(rows,lambda z:z["M_rank"]),observed_rank=dict(n=len(rev),mean=float(np.mean([x["rank"] for x in rev])) if rev else None),comparisons={a+"_vs_"+b:compare(rows,a,b) for a,b in [("M","N"),("Q","M"),("R","M")]},boundary={k:sum(z["boundary"][k] for z in rows) for k in ["M","Q","R"]})
    return dict(summary=summary,ledger=rows,recurrence=rev)
def main():
    ap=argparse.ArgumentParser();ap.add_argument("archive",type=P.Path);args=ap.parse_args();test()
    cohorts,info=source(args.archive);out=dict(source_sha256=HASH,source_audit=info,arms={})
    for co,d in cohorts.items():
        for cut,lam in [(5,.01),(3,.01),(5,.1)]:
            k=f"{co}_min{cut}_lambda{lam}";a=run(d,cut,lam);out["arms"][k]=a
            print("V2B "+k+" "+json.dumps(a["summary"],allow_nan=False),flush=True)
    (OUT/"V2B_RESULT.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
