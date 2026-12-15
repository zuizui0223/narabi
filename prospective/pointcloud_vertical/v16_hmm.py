"""V16 cross-session signed changes and switching variability in observed AGL."""
import ctypes as ct
from pathlib import Path
import numpy as np
from scipy.special import stdtr,softmax
from scipy.optimize import minimize
from v15_move import load
import json,hashlib,zlib,base64
BASE=Path(__file__).resolve().parent
MODES=['H0','H1','H2','H3','IID','V']
CONTRASTS=['H0-H1','H2-H3','H0-H2','H1-H3','IID-H0','V-H0','H0-H3','IID-V']
func=ct.CDLL(str(BASE/'v16_kernel.so')).hmm
ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
func.argtypes=[ct.c_int,ptr,ptr,ct.c_int,ptr,ptr,ptr]
func.restype=ct.c_double
def kernel(p,X,mode):
    p=np.ascontiguousarray(p,dtype='d')
    X=np.ascontiguousarray(X,dtype='d')
    assert X.ndim==2 and X.shape[1]==6 and p.ndim==1 and X[:,3].min()>=0 and p.size>=17+8*(1+int(X[:,3].max()))
    g=np.zeros_like(p)
    ll=np.empty(len(X))
    filt=np.empty((len(X),3))
    loss=func(len(X),X,p,MODES.index(mode),g,ll,filt)
    return loss,g,ll,filt

def bounds_prior(n):
    centre=np.r_[np.tile([-.7,-.7],4),0.,0.,np.log([35.,35.,35.,18.,35.]),.5,0.,np.zeros(8*n)]
    sd=np.r_[[2.5]*8,1.5,1.5,.9,.9,1.,1.,1.,.7,.7,np.tile([.5]*3+[.25]*2+[.2]*3,n)]
    bounds=[(-10,10)]*8+[(-5,5)]*2+[(0,6.4)]*5+[(-2,2)]*2+[(-4,4)]*(8*n)
    return centre,sd,bounds

def starting(n,variant):
    p=bounds_prior(n)[0]
    if variant==0:
        p[:6]=[1.5,-.5,-1.8,-1.8,-.5,1.5]
        p[10:15]=np.log([48,48,26,14,26])
    elif variant==1:
        p[:6]=[1.1,-2,-2,-2,-2,1.1]
        p[10:15]=np.log([8,13,25,8,82])
    else:
        p[:6]=[0,.8,-1,-1,.8,0]
        p[10:15]=np.log([15,8,80,20,12])
    return p

def fit(X,n,mode,initials):
    centre,sd,bounds=bounds_prior(n)
    def f(p):
        ll,g,*_=kernel(p,X,mode)
        norm=(p-centre)/sd
        return ll+norm@norm*.5,g+norm/sd
    fits=[]
    for init in initials:
        res=minimize(f,init,method='L-BFGS-B',jac=True,bounds=bounds,
                     options=dict(maxiter=850,ftol=2e-11,gtol=1e-5,maxcor=20))
        if res.success and np.isfinite(res.fun):fits.append(res)
    assert fits,mode
    fits.sort(key=lambda r:r.fun)
    r=fits[0]
    near=[i for i,(a,b) in enumerate(bounds) if min(r.x[i]-a,b-r.x[i])<1e-5]
    return r.x,dict(n=len(fits),span=fits[-1].fun-r.fun,bounds=near,iterations=r.nit,
                    grad=max(abs(np.delete(r.jac,near))))

def diagnostics(p,X,mode,post):
    aid=int(X[0,3])
    b=p[17+aid*8:25+aid*8]
    mat=np.zeros((3,3))
    mat[:,[0,2]]=p[:6].reshape(3,2)
    if mode in ('H1','H3'):mat+=np.diag(b[:3])
    if mode=='IID':mat[:,[0,2]]=p[6:8]
    mat=softmax(mat,axis=1)
    pi=np.linalg.solve(np.eye(3)-mat.T+np.ones((3,3)),np.ones(3))
    assert np.allclose(pi@mat,pi) and min(pi)>=0
    offsets=b[3:] if mode in ('H2','H3') else np.zeros(5)
    mu=np.r_[-1.,0.,1.]
    mu[[0,2]]*=np.exp(p[10:12]+offsets[:2])
    if mode=='V':mu*=0
    scale=np.exp(p[12:15]+offsets[2:])
    return dict(P=mat,stationary=pi,excess=mat.diagonal()-pi,mu=mu,scale=scale,
                correct=stdtr(4,abs(mu/scale))[[0,2]],filtered=post.mean(0))

def aggregate(d,mask,scores):
    vals={}
    for b in np.unique(d.tag[mask]):
        ok=mask&(d.tag==b)
        ss=np.unique(d.s[ok])
        x=np.mean([scores[ok&(d.s==s)].mean(0) for s in ss],axis=0)
        vals[b]=dict(n=int(ok.sum()),sessions=len(ss),nll=dict(zip(MODES,x)))
    mat=np.array([list(v['nll'].values()) for v in vals.values()])
    assert np.isfinite(mat).all()
    comp={}
    for pair in CONTRASTS:
        m,k=pair.split('-')
        gain=mat[:,MODES.index(m)]-mat[:,MODES.index(k)]
        dele=(gain.sum()-gain)/(len(gain)-1)
        comp[pair]=dict(gain=gain.mean(),positive=int((gain>0).sum()),deletion=dele,
                        support=bool(gain.mean()>0 and (gain>0).mean()>=2/3 and dele.min()>0))
    return dict(n=int(mask.sum()),individuals=vals,nll=dict(zip(MODES,mat.mean(0))),contrast=comp)

def run():
    d=load()
    assert d.primary.sum()==2947 and d.repeat.sum()==9514
    start=d.start|(d.dt>60)|np.r_[False,d.dt[:-1]>60]
    X=np.column_stack([d.delta,np.clip(d.u,-1,1),np.log((100+np.clip(d.z,0,1200))/200),
                       d.aid,start,d.s])
    assert np.isfinite(X).all()
    n=int(max(d.aid))+1
    scores=np.full((len(X),len(MODES)),np.nan)
    folds=[]
    for sid in np.unique(d.s[d.repeat]):
        mask=d.s==sid
        train,test=X[~mask],X[mask]
        assert test[0,4]==1 and np.all(train[:,5]!=sid)
        assert np.all(train[1:,4][np.diff(train[:,5])!=0]==1)
        b=d.tag[mask][0]
        f=dict(tag=b,session=int(sid),n=len(test),fit={},diag={})
        warm=None
        for j,m in enumerate(MODES):
            initial=[starting(n,k) for k in (0,1,2)]
            if m in ['H1','H2','H3']:initial=[warm,starting(n,1),starting(n,0)]
            p,r=fit(train,n,m,initial)
            if m=='H0':warm=p.copy()
            val,g,ss,post=kernel(p,test,m)
            assert np.allclose(post.sum(1),1.) and np.isclose(ss.sum(),val)
            scores[mask,j]=ss
            f['fit'][m]=r
            f['diag'][m]=diagnostics(p,test,m,post)
        folds.append(f)
        print('session',int(sid),'complete',flush=True)
    out=dict(sha=d.sha,folds=folds,segments=int(start[d.repeat].sum()))
    for name,sub in [('primary',d.primary),('repeat',d.repeat),('regular',d.repeat&(d.dt>=25)&(d.dt<=35))]:
        out[name]=aggregate(d,sub,scores)
    return out

def save(out,name='V16_result.json'):
    raw=(json.dumps(out,default=lambda x:x.tolist(),allow_nan=False,indent=2)+'\n').encode()
    Path(name).write_bytes(raw)
    print('V16HASH',hashlib.sha256(raw).hexdigest())
    txt=base64.b64encode(zlib.compress(raw)).decode()
    for j in range(0,len(txt),3000):print('V16PART',j,txt[j:j+3000])
if __name__=='__main__':save(run())
