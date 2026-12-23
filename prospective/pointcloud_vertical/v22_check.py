import json
from itertools import combinations,product
import numpy as np
from pathlib import Path
r=json.loads(Path('V22_result.json').read_text())
t=np.array(r['tags'])
out={}
for k,v in r['slopes'].items():
    b=np.array(v['session'])[:,1]
    g={a:b[t==a] for a in np.unique(t)}
    def contrast(keys):
        B=np.mean([np.mean([abs(x-y) for x,y in product(g[a],g[c])]) for a,c in combinations(keys,2)])
        W=np.mean([np.mean([abs(x-y) for x,y in combinations(g[a],2)]) for a in keys])
        return [B,W,B-W]
    out[k]=dict(all=contrast(g),omit={a:contrast(sorted(set(g)-{a}))[2] for a in g},means={a:x.mean() for a,x in g.items()})
    assert np.isclose(out[k]['all'][2],r['T'][['30','60','120','300'].index(k)][1])
Path('V22_check.json').write_text(json.dumps(out,indent=2)+'\n')
for k,d in out.items():
    print(k,np.round(d['all'],4),np.round(list(d['omit'].values()),4),np.round(list(d['means'].values()),3))
