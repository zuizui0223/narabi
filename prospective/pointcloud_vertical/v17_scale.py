from v17_diagnostics import read,matrix,predict,aggregate
from v17_input import save17
from types import SimpleNamespace
import numpy as np
from scipy.stats import spearmanr

def scale(d):
    a=matrix(d,1)
    valid=d.repeat&(d.dt>=25)&(d.dt<=35)
    new=d.start|~valid|np.r_[True,~valid[:-1]]
    seg=np.cumsum(new)
    pos=np.arange(len(valid))
    first=np.maximum.accumulate(np.where(new,pos,0))
    ix=np.flatnonzero((a.i+3<len(pos))&((a.i-first[a.i]-10)%4==0))
    ix=ix[seg[a.i[ix]+3]==seg[a.i[ix]-10]]
    i=a.i[ix]
    assert np.all(np.diff(i)>=4) and len(np.unique(d.s[i]))==15
    past={}
    for h in [1,2,4]:
        j=i[:,None]+np.arange(-10,-2,h)
        assert (j[:,-1]+h==i-2).all()
        past[h]=np.log1p(abs(d.b[j+h-1,2:5]-d.a[j,2:5])).mean(1)
    out={'sha':d.sha,'n':len(i)}
    for g in [1,2,4]:
        delta=d.b[i+g-1,2:5]-d.a[i,2:5]
        assert np.max(abs(delta[:,0]-delta[:,1]+delta[:,2]))<1e-7
        X=a.X[ix].copy()
        X[:,2+7]=(d.dt[i[:,None]+np.arange(g)].mean(1)-30)/5
        t=SimpleNamespace(aid=d.aid[i],s=d.s[i],tag=d.tag[i],X=X,Y=np.log1p(abs(delta)))
        fits={}
        for k,name in enumerate(['agl','msl','terrain']):
            fits[name]={}
            for h in past:
                r=aggregate(t,predict(t,k,hist=past[h][:,k]))
                assert r['n']==len(i)
                fits[name][str(h)]=[r['pct'],r['positive'],r['mse']]
        by={}
        for sid in np.unique(t.s):
            mask=t.s==sid
            agl,msl,terr=delta[mask].T
            x=terr-terr.mean()
            y=msl-msl.mean()
            row=[spearmanr(msl,terr).statistic,(x@y)/(x@x),agl.std()/msl.std(),
                 np.mean(abs(agl)),np.mean(abs(msl)),np.mean(abs(terr))]
            by.setdefault(t.tag[mask][0],[]).append(row)
        means={k:np.mean(v,axis=0) for k,v in by.items()}
        out[str(g)]=dict(fits=fits,by=means,mean=np.mean(list(means.values()),axis=0))
    return out
if __name__=='__main__': save17(scale(read()),'V17_scale.json')
