"""Selected-session duration diagnostic. Reassign all sessions before dropping missing medians."""
from itertools import combinations as comb, product
from pathlib import Path
import json
import numpy as np

def pairings(s):
    if not s:
        yield ()
        return
    for j in s[1:]:
        for rest in pairings(tuple(x for x in s[1:] if x!=j)):
            yield ((s[0],j),)+rest

def duration_test(tags,events):
    S=tuple(range(len(tags)))
    med=np.array([np.median(e['seconds']) if e['seconds'] else np.nan for e in events])
    groups=list(comb(S,2))+list(comb(S,3))
    lookup={g:k for k,g in enumerate(groups)}
    valid=[tuple(i for i in g if np.isfinite(med[i])) for g in groups]
    table=np.zeros((len(groups),len(groups),2))
    for k,a in enumerate(valid):
        if len(a)<2:continue
        for l,b in enumerate(valid[:k]):
            if len(b)<2 or not set(groups[k]).isdisjoint(groups[l]):continue
            def dist(pair):return abs(med[pair[0]]-med[pair[1]])
            v=np.mean(list(map(dist,product(a,b))))-np.mean([np.mean(list(map(dist,comb(g,2)))) for g in (a,b)])
            table[k,l]=table[l,k]=[1,v]
    def calc(ids):
        i,j=np.triu_indices(7,1)
        n,s=table[ids[:,i],ids[:,j]].sum(1).T
        return n,s/np.maximum(n,1)
    n,t=calc(np.array([[lookup[tuple(np.flatnonzero(tags==b))] for b in np.unique(tags)]]))
    out=dict(pairs=int(n[0]),sessions=int(np.isfinite(med).sum()))
    if not n[0]:return out
    tmp=np.array(list(pairings(tuple(range(12)))))
    mat=np.zeros((15,15),int)
    for p in comb(S,2):mat[p]=lookup[p]
    total=hits=0
    for tri in comb(S,3):
        x,y=np.array([i for i in S if i not in tri])[tmp].transpose(2,0,1)
        count,v=calc(np.column_stack([np.full(len(x),lookup[tri]),mat[x,y]]))
        total+=int(sum(count>0))
        hits+=int(sum((count>0)&(v>=t[0]-1e-9)))
    out.update(T_seconds=t[0],eligible=total,upper=hits,p=hits/total)
    return out

if __name__=='__main__':
    r=json.loads(Path('V21_result.json').read_text())
    result=duration_test(np.array(r['tags']),r['events']['500'])
    Path('V21_bouts.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)
