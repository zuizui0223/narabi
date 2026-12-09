"""G5 fixed two-stage probability transfer. Read frozen G1/G4 inputs; do not refit G4."""
import collections as C,hashlib,itertools as I,json,math,pathlib as P
import numpy as np
from scipy.special import expit
from scipy.optimize import minimize
from g4 import read_arm,features,weights,support,gate,groupset,check,G1HASH
ROOT=P.Path(__file__).resolve().parents[2];BASE=ROOT/"prospective/taxonomic_rank"
OUT=ROOT/"results/g5";OUT.mkdir(parents=True,exist_ok=True)
EPS=1e-6
G4HASH="fba1f6c7706959a445eee07f09f4563135758b3f8161c32eeed6f3688196545c"
NAMES=("B0","Bq","Bd","Bqd","Bqd_mid")
COMPARISONS=(("Bq","B0"),("Bd","B0"),("Bqd","B0"),("Bqd","Bd"),("Bqd","Bq"),("Bqd_mid","B0"),("Bqd_mid","Bqd"))
def wavg(a,w):return float(np.asarray(a)@w)
def clip(a):return np.clip(a,EPS,1-EPS)
def logbern(t,p):return -t*np.log(p)-(1-t)*np.log1p(-p)
def categorical(q,d):return np.stack([q*(1-d),1-q,q*d],axis=1)
def train_logistic(x,t,w,lam,intercept):
    # x already chosen for parity. Weighted RMS; drop constant symmetric columns.
    assert abs(w.sum()-1)<1e-10 and np.all((t>=0)&(t<=1))
    sc=np.sqrt(np.sum(x*x*w[:,None],axis=0))
    use=sc>1e-12
    if intercept:use &= np.sum((x-(w@x))**2*w[:,None],axis=0)>1e-24
    if not use.any():return None
    xx=x[:,use]/sc[use]
    if intercept:xx=np.column_stack([np.ones(len(xx)),xx])
    penalty=np.full(xx.shape[1],lam)
    if intercept:penalty[0]=0
    def fun(b):
        eta=xx@b
        return float(w@(np.logaddexp(0,eta)-t*eta)+.5*(penalty*b)@b),xx.T@(w*(expit(eta)-t))+penalty*b
    b0=np.zeros(xx.shape[1])
    if intercept:
        mu=clip(wavg(t,w));b0[0]=np.log(mu/(1-mu))
    opt=minimize(fun,b0,jac=True,method="L-BFGS-B",options=dict(ftol=1e-13,gtol=1e-9,maxiter=500))
    b=opt.x.copy();fallback=not opt.success
    if fallback:
        # Same convex objective, exact Hessian; verify a numerically stationary
        # solution despite L-BFGS line-search status. No model/gate modification.
        for _ in range(50):
            val,g=fun(b)
            p=expit(xx@b)
            H=xx.T@(xx*(w*p*(1-p))[:,None])+np.diag(penalty)
            step=np.linalg.solve(H,g)
            alpha=1.
            while alpha>=2**-30 and fun(b-alpha*step)[0]>val+1e-14:
                alpha*=.5
            assert alpha>=2**-30,"Newton line search"
            b=b-alpha*step
            if np.max(np.abs(fun(b)[1]))<1e-9:break
        assert np.linalg.eigvalsh(H).min()>0,"Nonconvex Hessian"
    grad=float(np.max(np.abs(fun(b)[1])))
    assert grad<2e-6,(str(opt.message),grad)
    def predict(z):
        zz=z[:,use]/sc[use]
        if intercept:zz=np.column_stack([np.ones(len(zz)),zz])
        return clip(expit(zz@b))
    return predict,grad,fallback
def complete_rows(rows,f):
    out=[]
    for r in rows:
        a=f.get(r["a"],{}).get("morph");b=f.get(r["b"],{}).get("morph")
        if a is None or b is None:continue
        aa=np.asarray(a);bb=np.asarray(b)
        out.append(dict(**r,x=(aa-bb).tolist(),mid=((aa+bb)/2).tolist()))
    return out
def crossfit(c,mode,lam):
    n=len(c);w=weights(c)
    q=np.clip(np.array([r["q"] for r in c]),0,1);y=np.array([r["y"] for r in c]);assert np.all(np.abs(y)<=q+1e-10)
    y=np.clip(y,-q,q)
    cond=np.divide(q+y,2*q,out=np.full(n,.5),where=q>0);cond=np.clip(cond,0,1)
    X=np.array([r["x"] for r in c]);M=np.array([r["mid"] for r in c]);A=np.abs(X)
    folds=C.defaultdict(list)
    for i,r in enumerate(c):folds[(groupset(r),r["unit"] if mode=="strict" else "")].append(i)
    predictions={k:np.full((n,2),np.nan) for k in NAMES}
    stops=C.Counter();gradmax=0;fits=0;fold_ledger=[];symchecks=0;fallbacks=0
    for (gg,unit),ii in folds.items():
        ids=np.array([j for j,r in enumerate(c) if r["ga"] not in gg and r["gb"] not in gg and (mode!="strict" or r["unit"]!=unit)],int)
        train=[c[j] for j in ids]
        ts=support(train);ds=support([c[j] for j in ids if q[j]>1e-12])
        reason=None
        if not gate(ts):reason="train_support"
        elif not gate(ds):reason="conditional_train_support"
        if reason is not None:
            stops[reason]+=len(ii);fold_ledger.append(dict(genera=list(gg),unit=unit,test_rows=len(ii),train=ts,conditional_train=ds,stop=reason));continue
        wt=weights(train);q0=wavg(q[ids],wt)
        if q0<=1e-12 or q0>=1-1e-12:
            stops["degenerate_q"]+=len(ii);fold_ledger.append(dict(genera=list(gg),unit=unit,test_rows=len(ii),train=ts,conditional_train=ds,stop="degenerate_q"));continue
        wc=wt*q[ids];wc/=wc.sum()
        mid_mean=wt@M[ids];Z=np.column_stack([A,M-mid_mean])
        fq=train_logistic(A[ids],q[ids],wt,lam,True)
        fd=train_logistic(X[ids],cond[ids],wc,lam,False)
        fm=train_logistic(Z[ids],q[ids],wt,lam,True)
        if fq is None or fd is None or fm is None:
            stops["constant_features"]+=len(ii);fold_ledger.append(dict(genera=list(gg),unit=unit,test_rows=len(ii),train=ts,conditional_train=ds,stop="constant_features"));continue
        pq=fq[0](A[ii]);pd=fd[0](X[ii]);pm=fm[0](Z[ii]);bq=np.full(len(ii),clip(q0));bd=np.full(len(ii),.5)
        assert np.max(np.abs(pd+fd[0](-X[ii])-1))<1e-12
        assert np.allclose(pq,fq[0](np.abs(-X[ii])),atol=1e-12,rtol=0)
        for k,qp,dp in (("B0",bq,bd),("Bq",pq,bd),("Bd",bq,pd),("Bqd",pq,pd),("Bqd_mid",pm,pd)):
            predictions[k][ii]=np.column_stack([qp,dp])
        symchecks+=2*len(ii);fits+=3;fallbacks+=sum(int(z[2]) for z in (fq,fd,fm));gradmax=max(gradmax,fq[1],fd[1],fm[1])
        fold_ledger.append(dict(genera=list(gg),unit=unit,test_rows=len(ii),train=ts,conditional_train=ds,q0=float(q0),stop=None))
    ok=np.isfinite(predictions["B0"][:,0]);assert all(np.array_equal(ok,np.isfinite(p[:,0])) for p in predictions.values())
    rr=[r for r,b in zip(c,ok) if b];ss=support(rr);retained=float(w[ok].sum())
    ret=dict(mode=mode,lambda_=lam,support=ss,retained_weight=retained,stops=dict(stops),scored=gate(ss) and retained>=.5,fit_checks=fits,solver_fallbacks=fallbacks,max_gradient=gradmax,symmetry_checks=symchecks,fold_ledger=fold_ledger)
    if not ret["scored"]:return ret
    ww=weights(rr);q=q[ok];y=y[ok];cond=cond[ok];truth=categorical(q,cond);assert np.max(np.abs(truth.sum(axis=1)-1))<1e-12
    assert np.max(np.abs(truth[:,2]-truth[:,0]-y))<1e-10
    mass=wavg(q,ww);assert mass>0
    gr=C.defaultdict(list)
    for i,r in enumerate(rr):gr[groupset(r)].append(i)
    units=sorted({r["unit"] for r in rr});genera=sorted({g for r in rr for g in (r["ga"],r["gb"])})
    scores={};loss={};checks=0;maxerr=0
    for k in NAMES:
        p=predictions[k][ok];pq,pd=p.T;ph=categorical(pq,pd)
        assert np.all(ph>0) and np.max(np.abs(ph.sum(axis=1)-1))<1e-12
        log=-np.sum(truth*np.log(ph),axis=1);lq=logbern(q,pq);ld=q*logbern(cond,pd)
        err=float(np.max(np.abs(log-lq-ld)));assert err<1e-10
        excess=np.sum((ph-truth)**2,axis=1)
        brier=1+np.sum(ph**2,axis=1)-2*np.sum(ph*truth,axis=1)
        bq=q*(1-pq)**2+(1-q)*pq**2;bd=q*(cond*(1-pd)**2+(1-cond)*pd**2)
        checks+=len(rr);maxerr=max(maxerr,err)
        loss[k]=dict(log=log,brier=brier,qlog=lq,dlog=ld,excess=excess)
        scores[k]=dict(log=wavg(log,ww),brier=wavg(brier,ww),excess_brier=wavg(excess,ww),q_log=wavg(lq,ww),q_brier=wavg(bq,ww),conditional_direction_log=wavg(ld,ww)/mass,conditional_direction_brier=wavg(bd,ww)/mass,predicted_mean_q=wavg(pq,ww),expected_direction_given_non_tie=.5+.5*wavg(np.sign(pd-.5)*y,ww)/mass)
    def deletion(mask,delta):
        rows=[r for r,m in zip(rr,mask) if m]
        return wavg(delta[mask],weights(rows)) if gate(support(rows)) else None
    compares={}
    for model,base in COMPARISONS:
        delta=loss[base]["log"]-loss[model]["log"];gain=wavg(delta,ww);bgain=scores[base]["brier"]-scores[model]["brier"]
        gledger=[dict(genera=list(gg),rows=len(ids),gain=wavg(delta[ids],ww[ids]/ww[ids].sum())) for gg,ids in gr.items()]
        frac=float(np.mean([r["gain"]>1e-12 for r in gledger]))
        du=[dict(omit=u,gain=deletion(np.array([r["unit"]!=u for r in rr]),delta)) for u in units]
        dg=[dict(omit=g,gain=deletion(np.array([g not in (r["ga"],r["gb"]) for r in rr]),delta)) for g in genera]
        vd=[r["gain"] for r in du+dg if r["gain"] is not None]
        compares[model+"_vs_"+base]=dict(log_gain=gain,relative_log_gain=gain/scores[base]["log"],brier_gain=bgain,relative_brier_gain=bgain/scores[base]["brier"],genus_pairs_improved=sum(r["gain"]>1e-12 for r in gledger),positive_fraction=frac,minimum_supported_deletion=min(vd) if vd else None,log_robust=bool(gain>0 and frac>=.6 and vd and min(vd)>0),genus_pair_ledger=gledger,leave_unit=du,leave_genus=dg)
    led=[]
    for i,j in enumerate(np.flatnonzero(ok)):
        z=c[j];led.append(dict(panel=z["panel"],unit=z["unit"],a=z["a"],b=z["b"],ga=z["ga"],gb=z["gb"],y=float(y[i]),q=float(q[i]),w_original=z["w"],weight=float(ww[i]),truth=truth[i].tolist(),pred={k:predictions[k][j].tolist() for k in NAMES}))
    ret.update(scores=scores,comparisons=compares,ledger=led,mean_q=mass,log_decomp_checks=checks,max_decomp_error=maxerr)
    return ret
def readback_g4(c,g4):
    old=g4.get("fits",{}).get("strict_0.1",{})
    if not old.get("scored"):return dict(scored=False)
    assert len(c)==old["support"]["rows"]==len(old["ledger"])
    ids={(r["panel"],r["a"],r["b"]):(r,w) for r,w in zip(c,weights(c))}
    err=0;checks=0
    for r in old["ledger"]:
        a,w=ids[r["panel"],r["a"],r["b"]]
        err=max(err,abs(a["y"]-r["y"]),abs(a["q"]-r["q"]),abs(w-r["weight"]));checks+=3
    assert err<1e-10
    return dict(scored=True,checks=checks,max_error=err)
def slim(x):
    if isinstance(x,dict):return {k:slim(v) for k,v in x.items() if k not in ("ledger","fold_ledger","genus_pair_ledger","leave_unit","leave_genus")}
    if isinstance(x,list):return [slim(v) for v in x]
    return x
def main():
    g=json.loads(check((BASE/"G1_RESULT.json").read_bytes(),G1HASH))
    traits=json.loads(check((BASE/"G4_TRAITS.json").read_bytes(),"636319308eef6d383edbe5f1e5e917332849e72f",True))
    g4=json.loads(check((BASE/"G4_RESULT.json").read_bytes(),G4HASH))
    out={}
    for cohort,kind in (("bat_capture","bat"),("bat_acoustic","bat"),("M2","moth"),("P1","bird")):
        rows,audit=read_arm(g["arms"][cohort+"_m5"]);f=features(traits["traits"][kind],kind)
        c=complete_rows(rows,f);s=support(c);old=g4["cohorts"][cohort]["arms"]["morph"]
        assert s==old["support"],(cohort,s,old["support"])
        cov=sum(r["w"] for r in c)/sum(r["w"] for r in rows);assert abs(cov-old["coverage_original_weight"])<1e-10
        v=dict(support=s,coverage_original_weight=cov,audit=audit,g4_readback=readback_g4(c,old),scored=gate(s))
        if v["scored"]:
            fits={}
            for mode,lam in I.product(("genus","strict"),(.1,1.)):
                fits[mode+"_"+str(lam)]=crossfit(c,mode,lam)
            if fits["strict_0.1"]["scored"] and fits["genus_0.1"]["scored"]:
                for k,z in fits["strict_0.1"]["comparisons"].items():
                    z["positive_gate"]=bool(z["log_robust"] and z["brier_gain"]>0 and fits["genus_0.1"]["comparisons"][k]["log_gain"]>0)
            v["fits"]=fits
        out[cohort]=v
        print("G5_COHORT "+cohort+" "+json.dumps(slim(v),allow_nan=False),flush=True)
    d=dict(protocol="G5",source=dict(g1_sha256=G1HASH,g4_sha256=G4HASH,traits_git_blob="636319308eef6d383edbe5f1e5e917332849e72f"),cohorts=out)
    p=OUT/"G5_RESULT.json";p.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
    (OUT/"G5_SUMMARY.json").write_text(json.dumps(slim(d),indent=2,allow_nan=False)+"\n")
    print("G5_RESULT_SHA256 "+hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=="__main__":main()
