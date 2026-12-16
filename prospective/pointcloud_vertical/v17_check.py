import numpy as np,json
from pathlib import Path
root=Path(__file__).resolve().parent
def read(k):return json.loads((root/f'V17_{k}.json').read_text())
def check():
    sh,sw,dx,sc=[read(k) for k in ('shuffle','swaps','diagnostics','scale')]
    baseline=json.loads((root/'V15_result.json').read_text())
    assert all(x['sha']==baseline['sha'] for x in (sh,sw,dx,sc))
    assert sh['reps']==sw['reps']==1000
    for col,v in baseline['sims']['observed'].items():assert abs(sh['observed'][col]-v)<1e-8
    for data in sh,sw:
        for k,v in data.items():
            if not isinstance(v,dict) or 'moved' not in v:continue
            assert 0<v['moved'][0]<=v['moved'][2]<=1
            assert len(v['deletion'])==7
            for key,a in v.items():
                if key!='deletion':assert np.all(np.diff(a)>=0)
            if data is sw:assert np.allclose(v['negative'],sh['observed']['negative'])
            print(k,'T difference',round(sh['observed']['T']-v['T'][1],3),'lag-2 attenuation %',round(100*(1-v['lag2'][1]/sh['observed']['lag2']),1))
    for k,x in dx['scores'].items():
        a=np.array([s['mse'] for s in x['individuals'].values()])
        assert np.allclose(x['mse'],a.mean(0))
        assert x['n']==sum(s['n'] for s in x['individuals'].values())
        assert np.isclose(x['pct'],100*(1-a.mean(0)[1]/a.mean(0)[0]))
        assert x['positive']==sum(a[:,0]>a[:,1])
    for k in ['1','2','4']:
        a=sc[k]
        assert len(a['by'])==7 and np.allclose(a['mean'],np.mean(list(a['by'].values()),0))
        for v in a['fits'].values():
            for pct,positive,mse in v.values():assert np.isclose(pct,100*(1-mse[1]/mse[0]))
    print('Input, V15 reproduction, aggregate scores, ranges, negative mask and time scales checked.')
if __name__=='__main__':check()
