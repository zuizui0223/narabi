"""Repeated use of shared cells by pairs of bats."""
from collections import defaultdict
from itertools import combinations, product
from v17_diagnostics import read
from v17_input import save17
from v15_move import quantiles
import numpy as np

d=read()
assert d.repeat.sum()==9514
sessions={s:np.flatnonzero(d.s==s) for s in np.unique(d.s[d.repeat])}
def profile(i):
    return quantiles(d.end[i,None],d.dt[i])[0][0]
full={s:profile(i) for s,i in sessions.items()}
def contrast(a,b,q):
    def dist(x,y):
        return np.mean(abs(q[x]-q[y]))
    B=np.mean([dist(x,y) for x,y in product(a,b)])
    W=np.mean([np.mean([dist(x,y) for x,y in combinations(g,2)]) for g in [a,b]])
    return np.array([B,W,B-W])
def analyse(size=5000,n=5,x=0,y=0,terrain=False,stay=False):
    def grid(p):
        return np.floor(p[:,:2]/size+[x,y]).astype(int)
    loc=grid(d.a)
    use=d.repeat.copy()
    if stay:use &= (loc==grid(d.b)).all(1)
    if terrain:
        use &= np.isfinite(d.a[:,4])
        loc=np.c_[loc,d.a[:,4]//200]
    cell=np.unique(loc,axis=0,return_inverse=True)[1].ravel()
    if size==5000 and not (x or y or terrain):assert np.array_equal(cell,d.cell)
    groups=defaultdict(lambda:defaultdict(dict))
    for s,ii in sessions.items():
        i=ii[use[ii]]
        for c in np.unique(cell[i]):
            j=i[cell[i]==c]
            if len(j)>=n:groups[c][d.tag[j[0]]][s]=j
    pairs=defaultdict(dict)
    steps=set()
    for c,g in groups.items():
        for a,b in combinations(sorted(t for t in g if len(g[t])>=2),2):
            data={**g[a],**g[b]}
            steps.update(np.concatenate(list(data.values())))
            local=contrast(g[a],g[b],{s:profile(j) for s,j in data.items()})
            pairs[a,b][int(c)]=np.r_[local,contrast(g[a],g[b],full)[2]]
    if not pairs:return dict(pairs=0)
    cells=sorted(set().union(*pairs.values()))
    bats=sorted({t for ab in pairs for t in ab})
    def summary(drop=None,exclude=None):
        v=[]
        for ab,cs in pairs.items():
            rows=[r for c,r in cs.items() if c!=exclude]
            if drop not in ab and rows:v.append(np.mean(rows,0))
        return np.mean(v,0) if v else [None]*4
    detail={'-'.join(ab):[len(cs),*np.mean(list(cs.values()),0)] for ab,cs in pairs.items()}
    return dict(pairs=len(pairs),cells=len(cells),steps=len(steps),sessions=len(np.unique(d.s[list(steps)])),
        positive=sum(r[3]>0 for r in detail.values()),mean=summary(),detail=detail,
        omit_bat={t:summary(drop=t)[2] for t in bats},
        omit_cell=[summary(exclude=c)[2] for c in cells],
        cell_pairs=[sum(c in cs for cs in pairs.values()) for c in cells])
out=dict(sha=d.sha,columns=['B','W','T','whole_session_T'],detail_prefix='number_of_cells')
for name,kw in dict(primary={},minimum10=dict(n=10),minimum20=dict(n=20),stay=dict(stay=True),
    terrain=dict(terrain=True),small=dict(size=2500),fine=dict(size=1000),large=dict(size=10000),
    east=dict(x=.5),north=dict(y=.5),both=dict(x=.5,y=.5)).items():
    out[name]=analyse(**kw)
save17(out,'V19_result.json')
