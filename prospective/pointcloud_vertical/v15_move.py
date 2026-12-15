"""V15. Held-session density models and recursive distribution checks."""
import json
from itertools import combinations
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, stdtr, beta
from scipy.stats import t

BASE=Path(__file__).resolve().parent
LOGC=np.log(3/8)
HALF_DIFF=(4/3)*beta(.5,3.5)/beta(.5,2)**2
Z90=t.ppf(.95,4)
MODELS=['M0','M0t','M1','M2','M3','M3mean','M3scale','M1cell','M3cell','M3half','M3double']
METRICS=['crps','mae','nll','cover90']
REPS=1000

def amp(z):
    return np.log1p(np.minimum(abs(z),1200)/100)

def assess(delta,mu,sig):
    res=delta-mu
    x=res/sig
    lp=LOGC-2.5*np.log1p(x*x/4)
    crps=sig*(x*(2*stdtr(4,x)-1)+2*np.exp(lp)*(4+x*x)/3-HALF_DIFF)
    return np.column_stack([crps,abs(res),np.log(sig)-lp,abs(x)<=Z90])

class Fit:
    """Standardized coefficients. Random-effect SDs are fixed, not learned."""
    def __init__(self,d,ii,mode):
        self.mode=mode
        self.noise=(mode=='M0t')
        self.z,self.u,self.y=d.z[ii],d.u[ii],d.delta[ii]
        self.h=amp(self.z)
        # parameters: b0/10,b1/10,k0,k1,c0,c1,c2; weak global penalties
        self.prior=np.array([0.,0.,-3.,0.,3.,0.,0.])
        self.sd=np.array([5.,5.,3.,3.,3.,2.,2.])
        self.blocks=[]
        self.size=7
        mult={'M3half':.5,'M3double':2}.get(mode,1.)
        def block(kind,name,sd):
            idx=getattr(d,name)
            sl=slice(self.size,self.size+int(max(idx))+1)
            self.blocks.append((kind,name,idx[ii],sl,sd))
            self.size=sl.stop
        if mode in ['M2','M3','M3mean','M3half','M3double','M3cell']:block(0,'aid',5*mult)
        if mode in ['M3','M3mean','M3half','M3double','M3cell']:block(1,'aid',.6*mult)
        if mode in ['M3','M3scale','M3half','M3double','M3cell']:block(2,'aid',.25*mult)
        if mode.endswith('cell'):
            block(0,'cell',5.)
            block(2,'cell',.25)
    def objective(self,p):
        z,u,y,h=self.z,self.u,self.y,self.h
        offset=10*(p[0]+p[1]*u)
        lr=p[2]+p[3]*u
        ls=p[4]+p[5]*u
        if not self.noise:ls+=p[6]*h
        parts=[offset,lr,ls]
        for k,name,idx,sl,sd in self.blocks:
            parts[k]+=p[sl][idx]*sd
        rate=expit(lr)
        err=y if self.noise else y-offset+z*rate
        inv=np.exp(-2*ls)
        q=inv*err**2
        loss=np.sum(ls+2.5*np.log1p(q/4))
        go=-5*err*inv/(4+q)
        gr=-go*z*rate*(1-rate)
        gs=1-5*q/(4+q)
        grad=np.zeros_like(p)
        if not self.noise:
            grad[:4]=[10*go.sum(),10*(go*u).sum(),gr.sum(),(gr*u).sum()]
            grad[6]=(gs*h).sum()
        grad[4:6]=[gs.sum(),(gs*u).sum()]
        for k,name,idx,sl,sd in self.blocks:
            grad[sl]=np.bincount(idx,weights=[go,gr,gs][k],minlength=sl.stop-sl.start)*sd
        pen=(p[:7]-self.prior)/self.sd
        grad[:7]+=pen/self.sd
        grad[7:]+=p[7:]
        return loss+.5*(pen@pen+p[7:]@p[7:]),grad
    def fit(self):
        x=np.r_[self.prior,np.zeros(self.size-7)]
        r=minimize(self.objective,x,jac=True,method='L-BFGS-B',
                   bounds=[(-12,12)]*len(x),options={'ftol':1e-12,'gtol':1e-6,'maxiter':2500,'maxcor':20})
        if not r.success:raise ValueError((self.mode,r.message))
        self.p=r.x
        self.grad=float(max(abs(r.jac)))
        self.bound=bool(max(abs(r.x))>=11.999)
        return self
    def params(self,d,ii):
        p=self.p
        u=d.u[ii]
        parts=[10*(p[0]+p[1]*u),p[2]+p[3]*u,p[4]+p[5]*u]
        for k,name,idx,sl,sd in self.blocks:
            parts[k]+=p[sl][getattr(d,name)[ii]]*sd
        if self.noise:return np.zeros_like(u),np.zeros_like(u),parts[2],0.
        return parts[0],expit(parts[1]),parts[2],p[6]
    def predict(self,d,ii):
        b,k,c,h=self.params(d,ii)
        return b-k*d.z[ii],np.exp(c+h*amp(d.z[ii]))

def load():
    import v15_input,v14_origin
    from types import SimpleNamespace
    steps,sha=v15_input.data()
    old=json.loads((BASE/'V14_result.json').read_text())
    assert sha==old['sha256'] and len(steps)==9726
    keep=set()
    matched=v14_origin.score(steps,keep=keep)
    assert matched==old['primary']
    a,s,x,y,z,end,dt,j=map(np.asarray,zip(*steps))
    aid=np.unique(a,return_inverse=True)[1]
    cell=np.unique(np.column_stack([x//5000,y//5000]),axis=0,return_inverse=True)[1]
    primary=np.zeros(len(steps),bool)
    primary[list(keep)]=True
    primary &= np.isin(a,[k for k,v in matched['individuals'].items() if 'gain' in v])
    assert primary.sum()==2947
    repeat=np.isin(a,[b for b in np.unique(a) if len(np.unique(s[a==b]))>=2])
    u=np.clip(np.log(dt/30),-2,2)
    start=np.r_[True,(np.diff(s)!=0)|(np.diff(j)!=1)]
    assert np.all(z[~start]==np.roll(end,1)[~start])
    tag=np.array([b.split('_')[0] for b in a])
    assert len(np.unique(tag))==len(np.unique(a))
    return SimpleNamespace(z=z,end=end,delta=end-z,aid=aid,s=s,cell=cell,tag=tag,
        primary=primary,repeat=repeat,u=u,dt=dt,start=start,sha=sha)

def metrics(d,scores,mask):
    out={}
    for b in np.unique(d.tag[mask]):
        sub=mask&(d.tag==b)
        ids=np.unique(d.s[sub])
        avg=np.mean([np.mean(scores[sub&(d.s==i)],axis=0) for i in ids],axis=0)
        out[b]=dict(n=int(sub.sum()),sessions=len(ids),scores=avg)
    arr=np.stack([v['scores'] for v in out.values()])
    assert np.isfinite(arr).all()
    contrasts={}
    for m,n in [('M1','M3'),('M0','M1'),('M0t','M1'),('M1','M2'),('M1','M3mean'),
                ('M1','M3scale'),('M3mean','M3'),('M3scale','M3'),('M1cell','M3cell'),
                ('M1','M3half'),('M1','M3double')]:
        diff=arr[:,MODELS.index(m),:2]-arr[:,MODELS.index(n),:2]
        loo=(diff.sum(0)-diff)/(len(diff)-1)
        contrasts[m+'-'+n]=dict(mean=diff.mean(0),positive=(diff>0).sum(0),
            deletion=loo,support=(diff.mean(0)>0)&((diff>0).mean(0)>=2/3)&(loo.min(0)>0))
    def pack(a):
        return {m:dict(zip(METRICS,row if m!='M0' else row[:2])) for m,row in zip(MODELS,a)}
    for v in out.values():v['scores']=pack(v['scores'])
    return dict(n=int(mask.sum()),individuals=out,means=pack(arr.mean(0)),contrasts=contrasts)

def simulate(d,ii,params,innovations,fixed=False):
    b,k,c,h=params
    path=np.empty_like(innovations)
    for m,i in enumerate(ii):
        if d.start[i]:z=50. if fixed else d.z[i]
        else:
            assert m>0 and i==ii[m-1]+1
            z=path[m-1]
        path[m]=b[m]+(1-k[m])*z+np.exp(c[m]+h*amp(z))*innovations[m]
    assert np.isfinite(path).all()
    return path

def quantiles(path,w):
    # Inverse duration-weighted empirical CDF, returned as reps x 99
    o=np.argsort(path,axis=0)
    ranks=np.cumsum(w[o],axis=0)
    targets=np.arange(1,100)*w.sum()/100
    ix=np.stack([np.searchsorted(r,targets) for r in ranks.T])
    q=np.take_along_axis(path,o,axis=0).T
    return (np.take_along_axis(q,ix,axis=1),np.average(path<0,weights=w,axis=0))

def distances(records):
    by={}
    for name,(q,n) in records.items():
        by.setdefault(name[0],[]).append((q,n))
    def dist(x,y):return abs(x[0]-y[0]).mean(1)
    def avg(xs):return np.mean(list(xs),axis=0)
    B=avg(avg(dist(x,y) for x in v for y in w) for v,w in combinations(by.values(),2))
    W=avg(avg(dist(x,y) for x,y in combinations(v,2)) for v in by.values())
    H=avg(avg(x[0][:,49] for x in v) for v in by.values())
    N=avg(avg(x[1] for x in v) for v in by.values())
    return dict(B=B,W=W,T=B-W,mean_session_median=H,negative=N)

def analyse():
    d=load()
    scores=np.full((len(d.z),len(MODELS),4),np.nan)
    sims={k:{} for k in ['observed','common_exclude_animal','common_50m','common_exclude_session','M3_exclude_session']}
    rng=np.random.default_rng(20261216)
    other={}
    logs=[]
    for sid in np.unique(d.s[d.repeat]):
        ii=np.flatnonzero(d.s==sid)
        train=np.flatnonzero(d.s!=sid)
        b=d.tag[ii[0]]
        key=(b,int(sid))
        assert not np.intersect1d(train,ii).size
        scores[ii,0,:2]=abs(d.delta[ii,None])
        scores[ii,0,2:]=0
        par={}
        for m,mode in enumerate(MODELS[1:],1):
            model=Fit(d,train,mode).fit()
            logs.append([model.grad,model.bound])
            mu,sig=model.predict(d,ii)
            scores[ii,m]=assess(d.delta[ii],mu,sig)
            if mode in ('M1','M3'):par[mode]=model.params(d,ii)
        if b not in other:
            other[b]=Fit(d,np.flatnonzero(d.tag!=b),'M1').fit()
            logs.append([other[b].grad,other[b].bound])
        excl=other[b].params(d,ii)
        noise=rng.standard_t(4,size=(len(ii),REPS))
        sims['observed'][key]=quantiles(d.end[ii,None],d.dt[ii])
        for name,p in [('common_exclude_animal',excl),('common_50m',excl),
                       ('common_exclude_session',par['M1']),('M3_exclude_session',par['M3'])]:
            sims[name][key]=quantiles(simulate(d,ii,p,noise,name=='common_50m'),d.dt[ii])
        print('completed session',sid,len(ii),flush=True)
    assert np.all(~d.primary|d.repeat)
    result=dict(sha=d.sha,primary=metrics(d,scores,d.primary),repeat=metrics(d,scores,d.repeat),
        fit_count=len(logs),max_gradient=max(x[0] for x in logs),bounds=sum(int(x[1]) for x in logs),
        sessions=len(sims['observed']),segments=int(d.start[d.repeat].sum()),reps=REPS,
        dt_quantiles=np.quantile(d.dt[d.repeat],[0,.1,.5,.9,1]),sims={},deletions={})
    assert abs(result['primary']['means']['M0']['mae']-34.974794)<1e-6
    for name,records in sims.items():
        v=distances(records)
        result['sims'][name]={k:(x[0] if name=='observed' else np.quantile(x,[.025,.5,.975])) for k,x in v.items()}
    for b in other:
        sub={k:v for k,v in sims['observed'].items() if k[0]!=b}
        result['deletions'][b]=distances(sub)['T'][0]
    return result

def output(r):
    import base64,zlib,hashlib
    raw=(json.dumps(r,default=lambda x:x.tolist(),allow_nan=False,indent=2)+'\n').encode()
    Path('V15_result.json').write_bytes(raw)
    print('V15HASH',hashlib.sha256(raw).hexdigest())
    txt=base64.b64encode(zlib.compress(raw)).decode()
    for j in range(0,len(txt),3000):print('V15PART',j,txt[j:j+3000])
if __name__=='__main__':output(analyse())
