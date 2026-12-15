"""Post hoc numerical sensitivity. Refit from training data only; original results remain unchanged."""
import numpy as np
from scipy.optimize import minimize
import v16_hmm as v

def alt(n):
    p=v.starting(n,0)
    p[:6]=[2,2.5,-4,-4,1.7,.3]
    p[10:15]=np.log([30.,40.,40.,20.,40.])
    return p

def refit(X,n,mode,initials,wide):
    centre,sd,bounds=v.bounds_prior(n)
    if wide:bounds[8:10]=[(-15,15)]*2
    def f(p):
        ll,g,*_=v.kernel(p,X,mode)
        norm=(p-centre)/sd
        return ll+norm@norm*.5,g+norm/sd
    fits=[]
    for init in initials:
        r=minimize(f,init,method='L-BFGS-B',jac=True,bounds=bounds,
                   options=dict(maxiter=1500,ftol=1e-11,gtol=1e-6,maxcor=20,maxls=60))
        if r.success:fits.append(r)
    assert fits
    r=min(fits,key=lambda x:x.fun)
    for _ in range(3):
        grad=np.array([g for x,g,(a,b) in zip(r.x,r.jac,bounds) if not (x-a<1e-6 and g>0 or b-x<1e-6 and g<0)])
        if max(abs(grad))<.03:break
        r=minimize(f,r.x,method='L-BFGS-B',jac=True,bounds=bounds,
                   options=dict(maxiter=1500,ftol=1e-14,gtol=1e-7,maxcor=20,maxls=60))
    assert r.success
    active=[i for i,(x,(a,b)) in enumerate(zip(r.x,bounds)) if min(x-a,b-x)<1e-6]
    return r.x,dict(bounds=active,max_grad=max(abs(np.delete(r.jac,active))),n=len(fits))

def main():
    d=v.load()
    start=d.start|(d.dt>60)|np.r_[False,d.dt[:-1]>60]
    X=np.column_stack([d.delta,np.clip(d.u,-1,1),np.log((100+np.clip(d.z,0,1200))/200),d.aid,start,d.s])
    n=int(max(d.aid))+1
    scores=np.full((len(X),6),np.nan)
    fits=[]
    for sid in np.unique(d.s[d.repeat]):
        mask=d.s==sid
        A,T=X[~mask],X[mask]
        assert T[0,4] and np.all(A[:,5]!=sid)
        row=dict(session=int(sid))
        strict,row['H0strict']=refit(A,n,'H0',[v.starting(n,i) for i in range(3)]+[alt(n)],False)
        scores[mask,5]=v.kernel(strict,T,'H0')[2]
        for j,m in enumerate(['H0','H1','H2','H3','IID']):
            if m=='H0':seeds=[strict,alt(n)]
            elif m=='IID':seeds=[v.starting(n,k) for k in range(3)]
            else:seeds=[warm,alt(n)]
            p,row[m]=refit(A,n,m,seeds,True)
            if m=='H0':warm=p
            scores[mask,j]=v.kernel(p,T,m)[2]
        fits.append(row)
        print('refitted',sid,flush=True)
    # Use the aggregation code with column 6 explicitly named as the strict H0 refit.
    v.MODES[5]='H0strict'
    v.CONTRASTS=['H0-H1','H2-H3','H0-H2','H1-H3','IID-H0','H0strict-H0']
    res={'sha':d.sha,'fits':fits}
    for k,mask in [('primary',d.primary),('repeat',d.repeat),('regular',d.repeat&(d.dt>=25)&(d.dt<=35))]:
        res[k]=v.aggregate(d,mask,scores)
    v.save(res,'V16_sensitivity.json')
if __name__=='__main__':main()
