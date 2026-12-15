"""Complementary observed-step diagnostic. No hidden-state labels."""
import numpy as np
from scipy.stats import rankdata
from v15_move import load
from v16_hmm import save

def corr(a,b):
    if np.std(a)*np.std(b)==0:return np.nan
    return np.corrcoef(a,b)[0,1]

def pair(d,ii,k):
    # Only link regular contiguous steps, including every intervening interval.
    good=(d.dt[ii]>=25)&(d.dt[ii]<=35)
    cumulative=np.cumsum(~good)
    seg=d.start[ii].cumsum()
    first=np.flatnonzero(good[:-k]&(seg[k:]==seg[:-k])&(cumulative[k:]==cumulative[:-k]))
    left=ii[first];right=ii[first+k]
    if len(left)<20:return None
    u=d.delta[left];v=d.delta[right]
    valid=(u!=0)&(v!=0)
    x=np.sign(u[valid]);y=np.sign(v[valid])
    if min(len(x),len(y))<20:return None
    match=np.mean(x==y)
    independence=(1+x.mean()*y.mean())/2
    result=[corr(x,y),corr(rankdata(abs(u)),rankdata(abs(v))),match,independence,match-independence]
    if not np.isfinite(result).all():return None
    return len(left),len(x),np.array(result)

def run():
    d=load()
    r={'sha':d.sha,'metrics':['sign_phi','magnitude_spearman','same_sign','independent_same','excess']}
    for k in [1,2,3,5,10,20]:
        by={}
        for b in np.unique(d.tag[d.repeat]):
            v=[]
            for sid in np.unique(d.s[d.tag==b]):
                a=pair(d,np.flatnonzero(d.s==sid),k)
                if a is not None:v.append(a)
            if v:
                by[b]=dict(n=sum(x[0] for x in v),n_sign=sum(x[1] for x in v),sessions=len(v),mean=np.mean([x[2] for x in v],axis=0))
        v=np.array([b['mean'] for b in by.values()])
        assert np.allclose(v[:,2]-v[:,3],v[:,4])
        r[str(k)]=dict(n=sum(b['n'] for b in by.values()),n_sign=sum(b['n_sign'] for b in by.values()),
              sessions=sum(b['sessions'] for b in by.values()),by=by,mean=v.mean(0),positive=(v>0).sum(0),
              deletion=(v.sum(0)-v)/(len(v)-1))
    return r
if __name__=='__main__':save(run(),'V16_lags.json')
