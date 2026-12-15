import numpy as np
from pathlib import Path
import json
base=Path(__file__).resolve().parent
r=json.loads((base/'V16_result.json').read_text())
for mode in ['H0','H1','H2','H3','IID','V']:
    print(mode)
    fits=[f['fit'][mode] for f in r['folds']]
    print('starts',min(f['n'] for f in fits),'boundary',sum(bool(f['bounds']) for f in fits),'max gradient',max(f['grad'] for f in fits),
          'span min/median/max',np.quantile([f['span'] for f in fits],[0,.5,1]))
    for k in ['mu','scale','correct','filtered','excess','P','stationary']:
        v=np.array([f['diag'][mode][k] for f in r['folds']])
        if mode in ['V','H0','H1']:print(k,np.median(v,axis=0).round(4))
s=json.loads((base/'V16_lags.json').read_text())
assert s['sha']==r['sha']
for k in [1,2,3,5,10,20]:
    u=s[str(k)]
    v=np.array([b['mean'] for b in u['by'].values()])
    assert np.allclose(v.mean(0),u['mean'])
    assert np.allclose([np.delete(v,i,axis=0).mean(0) for i in range(len(v))],u['deletion'])
    print(k,u['n'],u['n_sign'],len(v),u['sessions'],v.mean(0).round(4),u['positive'],np.min(u['deletion'],axis=0).round(4))
from v16_check import check
check(base/'V16_result.json')
check(base/'V16_sensitivity.json')
h=json.loads((base/'V16_history.json').read_text())
assert h['sha']==r['sha']==json.loads((base/'V16_sensitivity.json').read_text())['sha']
for k in ['all','shared']:
    d=h[k]
    a=np.array([v['loss'] for v in d['individuals'].values()])
    assert np.allclose(d['means'],a.mean(0))
    g=a[:,:1,:]-a[:,1:,:]
    assert np.allclose(d['gain'],g.mean(0))
    assert np.array_equal(d['positive'],(g>0).sum(0))
    assert np.allclose(d['deletion'],[np.delete(g,i,axis=0).mean(0) for i in range(len(g))])
    print(k,g.mean(0)/a.mean(0)[0]*100)
