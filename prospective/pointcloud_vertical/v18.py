"""Session exposure standardization and held-session prediction."""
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
        g[key].append((t,x,y,num('height_true'),num('height-above-msl'),num('height_terrain'),num('gps:hdop'),num('U.Component'),num('V.Component'),num('W.Component')))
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

from v15_move import distances,quantiles
d=read()
h=d.a[:,4]
u,v,w=d.a[:,6:9].T
speed=np.hypot(u,v)
ok=d.repeat & np.isfinite(h+speed+w)
ss=np.unique(d.s[d.repeat])
keys=[(d.tag[d.s==s][0],int(s)) for s in ss]
tags=np.array([k[0] for k in keys])
animals=np.unique(tags)
weights=np.array([1/(tags==t).sum()/len(animals) for t in tags])
def score(q):
    r=dict(zip(keys,q))
    out={k:float(a[0]) for k,a in distances(r).items() if k in ['B','W','T']}
    out['omit']=[float(distances({k:a for k,a in r.items() if k[0]!=b})['T'][0]) for b in animals]
    return out
def measure(y,m):
    return score([quantiles(y[i,None],d.dt[i]) for s in ss for i in [m&(d.s==s)]])
out=dict(sha=d.sha,n=int(d.repeat.sum()),complete=int(ok.sum()),animals=animals,raw=measure(d.end,d.repeat))
assert all((ok&(d.s==s)).any() for s in ss)
out['exposure']={k:measure(y,ok) for k,y in dict(AGL=d.end,terrain=h,speed=speed,W=w).items()}
def codes(*a):
    return np.unique(np.column_stack(a),axis=0,return_inverse=True)[1].ravel()
def exchange(c):
    count=np.array([np.bincount(c[ok&(d.s==s)],minlength=c.max()+1) for s in ss])
    bins=np.where(count.min(0)>=5)[0]
    res=dict(shared=len(bins),total=int((count.sum(0)>0).sum()))
    if not len(bins):return res
    ii=[np.flatnonzero(ok&(d.s==s)&np.isin(c,bins)) for s in ss]
    mass=np.array([np.bincount(c[i],d.dt[i],minlength=c.max()+1)[bins] for i in ii])
    p=mass/mass.sum(1,keepdims=True)
    target=weights@p
    q=[np.searchsorted(bins,c[i]) for i in ii]
    unit=[d.dt[i]/m[b] for i,m,b in zip(ii,mass,q)]
    y=np.concatenate([d.end[i] for i in ii])
    base=np.concatenate([a*f for a,f in zip(unit,weights)])
    cat=np.concatenate(q)
    def pooled(t):return quantiles(y[:,None],base*t[cat])
    def own(ts):
        return score([quantiles(d.end[i,None],a*t[b]) for i,a,t,b in zip(ii,unit,ts,q)])
    swapped=[(weights[tags!=t]@p[tags!=t])/weights[tags!=t].sum() for t in tags]
    res.update(n=len(y),min_fraction=min(len(i)/sum(ok&(d.s==s)) for i,s in zip(ii,ss)),
               M0=score([pooled(target)]*len(ss)),M1=score([pooled(t) for t in p]),
               M2=own([target]*len(ss)),M3=own(p),others=own(swapped))
    return res
terrain=h//200
wind=w>=0
fast=speed>=np.median(speed[ok])
out['cut']=np.median(speed[ok])
out['exchange']={k:exchange(codes(*a)) for k,a in dict(terrain=[terrain],cell=[d.cell],
    W=[wind],speed=[fast],terrain_W=[terrain,wind],joint=[terrain,wind,fast],place_joint=[d.cell,terrain,wind,fast]).items()}
def predict(c,penalty):
    z=d.z
    x=np.column_stack([h,u,v,w,d.dt,z,np.maximum(0,z[:,None]-[0,50,200,500])])
    bat=(d.tag[:,None]==animals).astype(float)
    loc=(d.cell[:,None]==np.unique(d.cell[ok])).astype(float)
    rows=[]
    for t,s in keys:
        train=ok&(d.s!=s)
        test=ok&(d.s==s)
        for subset in [d.tag==t,d.tag!=t]:
            n=np.bincount(c[train&subset],minlength=c.max()+1)
            test &= n[c]>=5
        if not test.any():continue
        f=(x-x[train].mean(0))/np.maximum(x[train].std(0),1e-6)
        X=np.column_stack([np.ones(len(z)),f,loc])
        errors=[]
        for add in [None,bat,(bat[:,:,None]*f[:,None,:4]).reshape(len(z),-1)]:
            if add is not None:X=np.column_stack([X,add])
            a=X[train]
            reg=np.eye(a.shape[1])*penalty
            reg[0,0]=0
            coef=np.linalg.solve(a.T@a+reg,a.T@d.delta[train])
            errors.append(np.mean((X[test]@coef-d.delta[test])**2))
        rows.append((t,int(test.sum()),errors))
    means={t:np.mean([e for b,n,e in rows if b==t],0) for t in animals if any(b==t for b,n,e in rows)}
    return dict(sessions=len(rows),steps=sum(n for t,n,e in rows),mse=means,
                rmse=np.sqrt(np.mean(list(means.values()),0)) if means else None)
out['cv']={k+str(p):predict(codes(*a),p) for k,a in dict(band=[terrain,wind,d.z//100],
    local=[d.cell,terrain,wind,d.z//100]).items() for p in (10,100,1000)}
js=json.dumps(out,default=lambda x:x.tolist(),allow_nan=False)
Path('V18_result.json').write_text(js)
print('RESULT',js)
