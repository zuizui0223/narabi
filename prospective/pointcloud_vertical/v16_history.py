"""Post hoc transfer, no adjacent shared fix between target and history."""
from v15_move import load
from v16_hmm import save
import numpy as np

def run():
    d=load()
    valid=(d.dt>=25)&(d.dt<=35)&d.repeat
    seg=np.cumsum(d.start)
    i=np.arange(10,len(seg))
    i=i[(seg[i]==seg[i-10])&np.all(valid[i[:,None]-np.arange(11)],axis=1)]
    lag=i[:,None]-np.arange(2,11)
    assert np.all(d.s[lag]==d.s[i,None]) and np.all(lag+1<i[:,None])
    a=d.aid[i];s=d.s[i];c=d.cell[i]
    assert len(i)==7833 and len(np.unique(a))==7
    mag=np.log1p(abs(d.delta))
    z=np.sign(d.z[i])*np.log1p(abs(d.z[i]))
    knots=np.log1p([0,25,50,100,200,400,800])
    X=np.column_stack([np.ones(len(i)),z,np.maximum(0,z[:,None]-knots),(d.dt[i]-30)/5,np.eye(max(c)+1)[c]])
    h=mag[lag].mean(1)
    u=np.sign(d.delta[lag]).mean(1)
    y=np.column_stack([mag[i],d.delta[i]>0])
    names=['base','magnitude','sign','both']
    scores=np.full((len(i),4,2),np.nan)
    supported=np.zeros(len(i),bool)
    for b in np.unique(a):
        test=a==b
        train=~test
        supported[test]=np.bincount(c[train],minlength=max(c)+1)[c[test]]>=50
        for j,M in enumerate([X,np.column_stack([X,h]),np.column_stack([X,u]),np.column_stack([X,h,u])]):
            A=M[train]
            penalty=np.eye(A.shape[1])*10;penalty[0,0]=0
            beta=np.linalg.solve(A.T@A+penalty,A.T@y[train])
            pred=M[test]@beta
            pred[:,1]=np.clip(pred[:,1],0,1)
            scores[test,j]=(y[test]-pred)**2
    assert np.isfinite(scores).all()
    out=dict(sha=d.sha,models=names,outcomes=['log_magnitude_MSE','positive_change_Brier'])
    for scope,mask in [('all',np.ones(len(i),bool)),('shared',supported)]:
        vals={}
        for b in np.unique(a[mask]):
            ok=mask&(a==b)
            ids=np.unique(s[ok])
            losses=np.mean([scores[ok&(s==sid)].mean(0) for sid in ids],axis=0)
            vals[d.tag[i[ok][0]]]=dict(n=int(ok.sum()),sessions=len(ids),loss=losses)
        v=np.array([x['loss'] for x in vals.values()])
        gains=v[:,0:1,:]-v[:,1:,:]
        out[scope]=dict(n=int(mask.sum()),individuals=vals,means=v.mean(0),gain=gains.mean(0),
                     positive=(gains>0).sum(0),deletion=(gains.sum(0)-gains)/(len(v)-1))
    return out
if __name__=='__main__':save(run(),'V16_history.json')
