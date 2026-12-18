"""Exact whole-session reassignment and four-track spatial support."""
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

full=D([Q(i) for i in I])
groups=list(comb(S,2))+list(comb(S,3))
idx={g:k for k,g in enumerate(groups)}
N=len(groups)
local=np.zeros((N,N,3))
used=set()
foot=set()
for c in np.unique(d.cell[d.repeat]):
    J={s:i[d.cell[i]==c] for s,i in enumerate(I)}
    ok={s for s,j in J.items() if len(j)>=5}
    if len(ok)<4:continue
    M=D([Q(J[s]) if s in ok else np.zeros(99) for s in S])
    valid=[(k,tuple(s for s in g if s in ok)) for k,g in enumerate(groups) if len(ok.intersection(g))>=2]
    for (k,a),(l,b) in comb(valid,2):
        if k>=105 and l>=105 or not set(groups[k]).isdisjoint(groups[l]):continue
        local[k,l]+=[1,score(a,b,M),score(a,b,full)]
        if groups[k] in real.values() and groups[l] in real.values():
            used.update(a+b)
            for s in a+b:foot.update(J[s])
local+=local.transpose(1,0,2).copy()
local[:,:,1:]/=np.maximum(1,local[:,:,:1])
def calc(ids):
    i,j=np.triu_indices(ids.shape[1],1)
    x=local[ids[:,i],ids[:,j]]
    n=(x[:,:,0]>0).sum(1)
    t,f=(x[:,:,1:].sum(1)/np.maximum(1,n[:,None])).T
    return np.column_stack([n,x[:,:,0].sum(1),t,t-f])
obs=calc(np.array([[idx[g] for g in real.values()]]))[0]
assert np.allclose(obs[[0,2,3]],[6,65.08409721489426,65.08409721489426-8.813835377654888])
assert len(foot)==2634 and len(used)==11
def pairings(s):
    if not s:
        yield ()
        return
    for j in s[1:]:
        for rest in pairings(tuple(x for x in s[1:] if x!=j)):
            yield ((s[0],j),)+rest
def exact(pool):
    # Each unlabeled allocation has one triple and a perfect matching.
    template=np.array(list(pairings(tuple(range(len(pool)-3)))))
    lookup=np.zeros((15,15),int)
    for p in comb(S,2):lookup[p]=idx[p]
    rows=[]
    for tri in comb(pool,3):
        a,b=np.array([s for s in pool if s not in tri])[template].transpose(2,0,1)
        rows.append(calc(np.column_stack([np.full(len(a),idx[tri]),lookup[a,b]])))
    r=np.concatenate(rows)
    assert len(r)=={15:4729725,11:17325}[len(pool)]
    out=dict(total=len(r),counts=np.bincount(r[:,0].astype(int)))
    for name,mask in dict(eligible=r[:,0]>0,six=r[:,0]==6,
            same_counts=(r[:,0]==6)&(r[:,1]==obs[1])).items():
        z=r[mask,2:]
        assert len(z)>0
        hits=(z>=obs[2:]-1e-8).sum(0)
        out[name]=dict(n=len(z),upper=hits,p=hits/len(z),quantiles=np.quantile(z,[.025,.5,.975],axis=0))
    return out
out=dict(sha=d.sha,observed=obs,all15=exact(S),subset11=exact(tuple(sorted(used))))
print('exact done',flush=True)
# Grid-free common support for two sessions from each animal.
xy=d.a[:,:2]
near=np.column_stack([cKDTree(xy[i]).query(xy)[0] for i in I])
for radius in (500,1000,2500,5000):
    res={}
    for a,b in comb(animals,2):
        vals=[]
        for g,h in product(comb(real[a],2),comb(real[b],2)):
            J=[I[s][near[I[s]][:,list(g+h)].max(1)<=radius] for s in g+h]
            if min(map(len,J))<5:continue
            m=D([Q(j) for j in J])
            vals.append([score((0,1),(2,3),m),score(g,h,full),sum(map(len,J))])
        if vals:res[a+'-'+b]=vals
    out[str(radius)]=dict(detail=res,mean=np.mean([np.mean(v,0)[:2] for v in res.values()],0) if res else None)
def describe(i):
    t=d.a[i,9]
    vel=(d.b[i,3]-d.a[i,3])/d.dt[i]
    x=np.column_stack([(t+12)%24-12,d.a[i,4],np.hypot(d.a[i,6],d.a[i,7]),d.a[i,8],
                       np.maximum(vel,0),np.maximum(-vel,0),d.end[i]>500,d.end[i]])
    return np.average(x,axis=0,weights=d.dt[i])
out['profile_fields']=['hour_around_midnight','terrain','horizontal_wind','W','up_MSL','down_MSL','above500','mean_AGL']
out['profiles']={}
for b,g in real.items():
    out['profiles'][b]=[]
    for s in g:
        j=I[s][np.isin(I[s],list(foot))]
        out['profiles'][b].append(dict(all=describe(I[s]),shared=describe(j) if len(j) else None,n=len(j)))
save17(out,'V20_result.json')
