"""Vertical distribution decomposition and track-level transitions."""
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
cuts=[200,300,500,800]
qs=[10,25,50,75,90,95]
names=['T']+['q'+str(q) for q in qs]+['cap'+str(h) for h in cuts]+['excess'+str(h) for h in cuts]+['excess_minus_cap500','fraction500']
P=len(names)
def matrix(J):
    q=np.array([Q(i) if len(i) else np.zeros(99) for i in J])
    dist=np.abs(q[:,None]-q[None,:])
    base=dist.mean(2)
    caps=[D(np.minimum(q,h)) for h in cuts]
    prop=np.array([np.average(d.end[i]>=500,weights=d.dt[i]) if len(i) else 0 for i in J])
    return np.stack([base,*[dist[:,:,k-1] for k in qs],*caps,*[base-x for x in caps],
        base-2*caps[2],abs(prop[:,None]-prop[None,:])],2)
loc=np.zeros((N,N,P+1))
detail={}
for c in np.unique(d.cell[d.repeat]):
    J=[i[d.cell[i]==c] for i in I]
    ok={s for s in S if len(J[s])>=5}
    if len(ok)<4:continue
    m=matrix(J)
    valid=[(k,tuple(s for s in g if s in ok)) for k,g in enumerate(groups) if len(ok.intersection(g))>=2]
    for (k,a),(l,b) in comb(valid,2):
        if k>=105 and l>=105 or not set(groups[k]).isdisjoint(groups[l]):continue
        loc[k,l,0]+=1
        loc[k,l,1:]+=score(a,b,m)
    for x,y in comb(animals,2):
        a,b=[tuple(s for s in real[t] if s in ok) for t in [x,y]]
        if min(len(a),len(b))<2:continue
        row=detail.setdefault(x+'-'+y,[])
        row.append(dict(n=[len(J[s]) for s in a+b],T=score(a,b,m),
            means=[np.average(d.end[J[s]],weights=d.dt[J[s]]) for s in a+b]))
loc[:,:,1:]/=np.maximum(loc[:,:,:1],1)
loc[:,:,0]=loc[:,:,0]>0
loc+=loc.transpose(1,0,2).copy()

# Count observed crossings and follow each to first observed return or break.
def events(i,h):
    low=d.z[i]<h
    enter=i[low&(d.end[i]>=h)]
    dur=[]
    censored=0
    for j in enter:
        k=j+1
        while k<=i[-1] and not d.start[k] and d.end[k]>=h:k+=1
        if k>i[-1] or d.start[k]:censored+=1
        else:dur.append(float(d.dt[j:k].sum()))
    def env(j):
        return np.column_stack([(d.a[j,9]+12)%24-12,d.a[j,4],np.hypot(d.a[j,6],d.a[j,7]),d.a[j,8],
            d.b[j,3]-d.a[j,3],d.b[j,4]-d.a[j,4]]).mean(0) if len(j) else None
    risk=i[low&(d.z[i]>=h-100)]
    return dict(n=len(enter),hours=d.dt[i[low]].sum()/3600,steps=int(low.sum()),seconds=dur,censored=censored,
        frac=np.average(d.end[i]>=h,weights=d.dt[i]),entry=env(enter),near_entry=env(risk[d.end[risk]>=h]),
        near_stay=env(risk[d.end[risk]<h]))
ev={str(h):[events(i,h) for i in I] for h in cuts}
features=np.array([[e['frac'],e['n']/e['hours'],e['n']/e['steps']] for e in ev['500']])
whole=np.concatenate([matrix(I),abs(features[:,None,1:]-features[None,:,1:])],2)
global_scores=np.zeros((N,N,P+2))
for k,a in enumerate(groups[:105]):
    for l in range(k+1,N):
        b=groups[l]
        if set(a).isdisjoint(b):global_scores[k,l]=global_scores[l,k]=score(a,b,whole)
ii,jj=np.triu_indices(7,1)
def calc(ids):
    x,y=ids[:,ii],ids[:,jj]
    r=loc[x,y].sum(1)
    assert np.all(r[:,0]>0)
    return np.column_stack([r[:,1:]/r[:,:1],global_scores[x,y].mean(1)])
obs=calc(np.array([[idx[g] for g in real.values()]]))[0]
assert np.isclose(obs[0],65.08409721489426)
labels=['local_'+x for x in names]+['whole_'+x for x in names+['rate500','prob500']]
counts=np.zeros(len(labels),int)
n=0
template=np.array(list(pairings(tuple(range(12)))))
lookup=np.zeros((15,15),int)
for p in comb(S,2):lookup[p]=idx[p]
for tri in comb(S,3):
    a,b=np.array([s for s in S if s not in tri])[template].transpose(2,0,1)
    r=calc(np.column_stack([np.full(len(a),idx[tri]),lookup[a,b]]))
    counts+=(r>=obs-1e-9).sum(0)
    n+=len(r)
assert n==4729725 and counts[0]==259913
def trim(h):
    vals=[]
    seen=set()
    for x,y in comb(animals,2):
        pair=[]
        for c in np.unique(d.cell[d.repeat]):
            J=[i[(d.cell[i]==c)&(d.end[i]<h)] for i in I]
            a,b=[tuple(s for s in real[t] if len(J[s])>=5) for t in [x,y]]
            if min(len(a),len(b))>=2:
                pair.append(score(a,b,D([Q(j) if len(j) else np.zeros(99) for j in J])))
                for s in a+b:seen.update(J[s])
        if pair:vals.append([x,y,np.mean(pair)])
    return dict(pairs=vals,n=len(seen),mean=np.mean([v[2] for v in vals]) if vals else None)
out=dict(sha=d.sha,n=n,tests={k:[v,c,c/n] for k,v,c in zip(labels,obs,counts)},names=names,detail=detail,
    tags=tags,events=ev,trim={str(h):trim(h) for h in cuts})
save17(out,'V21_result.json')
