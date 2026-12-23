"""Session transfer of terrain following."""
from collections import defaultdict
from datetime import datetime
from types import SimpleNamespace
from pathlib import Path
import numpy as np
import json
from scipy.stats import spearmanr
from pyproj import Transformer
from v17_input import rows17,save17
from v15_move import load

def read():
    d=load()
    rows,sha=rows17()
    assert sha==d.sha
    g=defaultdict(list)
    proj=Transformer.from_crs(4326,3035,always_xy=True)
    for r in rows:
        key=r['animal-id'].strip(),r['BatDay'].strip()
        if not all(key):continue
        try:t=datetime.fromisoformat(r['timestamp'].strip().replace('Z','+00:00'))
        except ValueError:continue
        def num(k):
            try:return float(r[k])
            except (TypeError,ValueError):return np.nan
        x,y=proj.transform(num('location-long'),num('location-lat'))
        g[key].append((t,x,y,num('height_true'),num('height-above-msl'),num('height_terrain'),num('gps:hdop'),num('U.Component'),num('V.Component'),num('W.Component'),t.hour+t.minute/60))
    pre=[];post=[];sids=[]
    for sid,v in enumerate(g.values()):
        v.sort(key=lambda p:p[0])
        if sum(np.isfinite(p[1:4]).all() for p in v)<50:continue
        for a,b in zip(v,v[1:]):
            dt=(b[0]-a[0]).total_seconds()
            if 0<dt<=300 and np.isfinite(a[1:4]+b[1:4]).all():
                pre.append(a[1:]);post.append(b[1:]);sids.append(sid)
    a,b=np.array(pre),np.array(post)
    assert np.array_equal(d.s,sids) and np.array_equal(d.end,b[:,2]) and np.array_equal(d.z,a[:,2])
    d.a=a;d.b=b
    dx,dy=(b[:,:2]-a[:,:2]).T
    d.speed=np.hypot(dx,dy)/d.dt
    angle=np.arctan2(dy,dx)
    d.turn=np.arccos(np.clip(np.cos(angle-np.roll(angle,1)),-1,1))
    d.turn[d.start|(d.speed==0)|(np.roll(d.speed,1)==0)]=np.nan
    return d

from itertools import combinations as comb,product
from scipy.spatial import cKDTree
from v15_move import quantiles

d=read()
old=json.loads(Path('V19_result.json').read_text())
assert old['sha']==d.sha
I=[np.flatnonzero(d.s==s) for s in np.unique(d.s[d.repeat])]
tags=np.array([d.tag[i[0]] for i in I])
animals=np.unique(tags)
real={b:tuple(np.where(tags==b)[0]) for b in animals}
assert sorted(map(len,real.values()))==[2]*6+[3]
S=tuple(range(15))
def Q(i):return quantiles(d.end[i,None],d.dt[i])[0][0]
def D(q):
    a=np.asarray(q)
    return np.abs(a[:,None]-a[None,:]).mean(2)
def score(a,b,m):
    def within(g):return sum(m[i,j] for i,j in comb(g,2))/(len(g)*(len(g)-1)/2)
    return sum(m[i,j] for i,j in product(a,b))/(len(a)*len(b))-(within(a)+within(b))/2

groups=list(comb(S,2))+list(comb(S,3))
idx={g:k for k,g in enumerate(groups)}
N=len(groups)
def pairings(s):
    if not s:
        yield ()
        return
    for j in s[1:]:
        for rest in pairings(tuple(x for x in s[1:] if x!=j)):
            yield ((s[0],j),)+rest
from scipy.stats import binomtest
out=dict(sha=d.sha,tags=tags)
def balanced(v,labels=tags):
    return np.mean([np.mean(v[labels==a],0) for a in np.unique(labels)],0)
def windows(g):
    ok=d.repeat&(d.dt>=25)&(d.dt<=35)
    split=d.start|~ok|np.r_[True,~ok[:-1]]
    seg=np.cumsum(split)
    rows=np.arange(len(ok))
    offset=rows-np.maximum.accumulate(np.where(split,rows,0))
    a=rows[ok&(offset%g==0)&(rows+g<=len(ok))]
    return a[seg[a]==seg[a+g-1]]
def features(i,g,wind=True):
    j=i+g-1
    dt=np.array([d.dt[i+k] for k in range(g)]).sum(0)
    speed=sum(d.speed[i+k]*d.dt[i+k] for k in range(g))/dt
    h=d.b[j,4]-d.a[i,4]
    y=d.b[j,3]-d.a[i,3]
    t=d.a[i,9]*np.pi/12
    f=np.column_stack([np.maximum(h,0),np.minimum(h,0),d.a[i,4],speed,dt,np.sin(t),np.cos(t)])
    if wind:f=np.c_[f,d.a[i,6:9]]
    assert np.isfinite(f).all() and np.isfinite(y).all()
    return y,np.column_stack([f,d.z[i]])
def design(f,train):
    scale=f[train].std(0)
    scale[scale<1e-8]=1
    return np.c_[np.ones(len(f)),(f-f[train].mean(0))/scale],scale
def slopes(g):
    i=windows(g)
    y,f=features(i,g)
    rows=[]
    for v in I:
        mask=d.s[i]==d.s[v[0]]
        X,sd=design(f,mask)
        slope=np.linalg.lstsq(X[mask],y[mask],rcond=None)[0][1:3]/sd[:2]
        h=f[mask,:2].sum(1)
        raw=np.polyfit(h,y[mask],1)[0]
        simple=np.linalg.lstsq(np.c_[h,X[mask,3:]],y[mask],rcond=None)[0][0]
        rows.append([raw,simple,*slope,slope[0]-slope[1],int(mask.sum()),np.linalg.matrix_rank(X[mask])])
    r=np.asarray(rows)
    b=balanced(r[:,:5])
    by=np.array([r[tags==a,4].mean() for a in animals])
    return dict(session=r,mean=b,positive=int(sum(by>0)),sign_p=binomtest(int(sum(by>0)),7).pvalue)
out['slopes']={str(g*30):slopes(g) for g in [1,2,4,10]}
# Exact between minus within absolute distance for each session coefficient.
A=np.column_stack([v['session'][:,:5] for v in out['slopes'].values()])
M=abs(A[:,None]-A[None,:])
# Equal group sizes except one triple. Total cross-pair distance follows
# from total distance minus within distances, downweight triple edges.
def matching_stats(tri,mat):
    rem=[s for s in S if s not in tri]
    tt=M[list(tri)][:,list(tri)].sum((0,1))/6
    cross=M[list(tri)][:,rem].sum((0,1))/6
    rr=M[rem][:,rem]
    pp=rr[mat[:,:,0],mat[:,:,1]].sum(1)
    return (cross+(rr.sum((0,1))/2-pp)/4)/21-(tt+pp)/7
tri=next(g for g in real.values() if len(g)==3)
rem=[s for s in S if s not in tri]
obs=matching_stats(tri,np.array([[[rem.index(s) for s in g] for g in real.values() if len(g)==2]]))[0]
assert np.allclose(obs,np.mean([score(a,b,M) for a,b in comb(real.values(),2)],0))
tmp=np.array(list(pairings(tuple(range(12)))))
joint=0
hits=np.zeros_like(obs)
for tri in comb(S,3):
    stats=matching_stats(tri,tmp)
    hits+=(stats>=obs-1e-10).sum(0)
    joint+=int(np.sum(stats[:,1::5].mean(1)>=obs[1::5].mean()-1e-10))
out['joint']=[obs[1::5].mean(),joint,joint/4729725]
out['T']=obs.reshape(4,5)
out['p']=(hits/4729725).reshape(4,5)

# Session-held regressions. Slope deviations share a fixed shrinkage penalty.
def cv(g,pen,wind=True,simulate=False,split=False,floor=False):
    i=np.flatnonzero(d.repeat) if simulate else windows(g)
    y,f=features(i,g,wind)
    bat=(d.tag[i,None]==animals).astype(float)
    losses=[]
    R=256
    paths=np.zeros((len(d.s),3,R)) if simulate else None
    rng=np.random.default_rng(221223)
    if not split:f=np.c_[f[:,:2].sum(1),f[:,2:]]
    for v in I:
        test=d.s[i]==d.s[v[0]]
        train=~test
        X,sd=design(f,train)
        # uncentered signed increments for interactions
        inter=(bat[:,:,None]*(f[:,:2]/sd[:2])[:,None,:]).reshape(len(i),-1)
        if not split:inter=bat*(f[:,0]/sd[0])[:,None]
        Z=np.c_[X,bat,inter]
        models=[]
        for size in [X.shape[1],X.shape[1]+7,Z.shape[1]]:
            a=Z[train,:size]
            reg=np.ones(size)*1e-6
            reg[X.shape[1]:]=pen
            coef=np.linalg.solve(a.T@a+np.diag(reg),a.T@y[train])
            models.append((Z[test,:size]@coef,coef[X.shape[1]-1]/sd[-1],y[train]-a@coef))
        losses.append([np.mean((y[test]-pred)**2) for pred,_,_ in models])
        if not simulate:continue
        assert np.array_equal(i[test],v)
        # Identical residual blocks for all three models, sampled from training only.
        resid=models[1][2]
        tr=i[train]
        seg=np.cumsum(d.start)
        starts=np.flatnonzero((tr[9:]-tr[:-9]==9)&(seg[tr[9:]]==seg[tr[:-9]]))
        noise=resid[(rng.choice(starts,((len(v)+9)//10,R))[:,None,:]+np.arange(10)[None,:,None]).reshape(-1,R)]
        pred=np.array([m[0] for m in models])
        beta=np.array([m[1] for m in models])[:,None]
        for k,j in enumerate(v):
            z=d.z[j] if d.start[j] else paths[j-1]
            dh=d.b[j,4]-d.a[j,4]
            paths[j]=z+pred[:,k,None]+beta*(z-d.z[j])-dh+noise[k]
            if floor:paths[j]=np.maximum(paths[j],0)
    loss=np.array(losses)
    by=np.array([loss[tags==a].mean(0) for a in animals])
    result=dict(rmse=np.sqrt(by.mean(0)),by=np.sqrt(by),wins=int(sum(by[:,2]<by[:,1])))
    if simulate:result['replay']=evaluate(paths)
    return result
def evaluate(paths):
    pairs=defaultdict(list)
    err={}
    for c in np.unique(d.cell[d.repeat]):
        J=[i[d.cell[i]==c] for i in I]
        valid={t:tuple(s for s in real[t] if len(J[s])>=5) for t in animals}
        active=[t for t in animals if len(valid[t])>=2]
        if len(active)<2:continue
        q={}
        for t in active:
            for s in valid[t]:
                j=J[s]
                pred=quantiles(paths[j].reshape(len(j),-1),d.dt[j])[0].reshape(3,-1,99)
                truth=Q(j)
                q[s]=np.concatenate([np.broadcast_to(truth,(1,pred.shape[1],99)),pred])
                err[s,int(c)]=np.mean(abs(pred-truth),(1,2))
        for x,y in comb(active,2):
            a,b=valid[x],valid[y]
            def dist(g):
                return np.mean([np.abs(q[u]-q[v]).mean(-1) for u,v in g],0)
            pairs[x+'-'+y].append(dist(product(a,b))-(dist(comb(a,2))+dist(comb(b,2)))/2)
    avg={k:np.mean(v,0) for k,v in pairs.items()}
    t=np.mean(list(avg.values()),0)
    assert np.allclose(t[0],65.08409721489426)
    e=np.array([np.mean([v for (s,c),v in err.items() if tags[s]==b],0) for b in np.unique([tags[s] for s,c in err])])
    return dict(T=t.mean(1),interval=np.quantile(t,[.025,.975],axis=1),
        pair_mae=np.mean([abs(v[1:]-v[0]).mean(1) for v in avg.values()],0),
        pair={k:v.mean(1) for k,v in avg.items()},profile_mae=e.mean(0),profile_by=e,
        negative=(paths[d.repeat]<0).mean((0,2)))
out['cv']={str(g*30):{str(p):cv(g,p) for p in (10,100,1000)} for g in (1,2,4,10)}
out['raw']=cv(1,100,True,True)
out['floor']=cv(1,100,True,True,floor=True)
out['direction_floor']=cv(1,100,True,True,split=True,floor=True)
out['floor_nw']=cv(1,100,False,True,floor=True)
out['observed_negative']=float(np.mean(d.end[d.repeat]<0))
save17(out,'V22b_result.json')
