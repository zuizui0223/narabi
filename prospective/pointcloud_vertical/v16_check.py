from pathlib import Path
import numpy as np, json

def check(path):
    r=json.loads(Path(path).read_text())
    if 'fits' in r:
        assert len(r['fits'])==15
        for f in r['fits']:
            for m in ['H0','H1','H2','H3','IID']:
                assert not f[m]['bounds'] and f[m]['max_grad']<.03
    else:assert len(r['folds'])==15
    for f in r.get('folds',[]):
        for m,d in f['diag'].items():
            assert np.allclose(np.sum(d['P'],axis=1),1)
            assert np.allclose(np.array(d['stationary'])@d['P'],d['stationary'])
            assert np.isclose(sum(d['filtered']),1)
            assert f['fit'][m]['n']>=2
    for sub,n in [('primary',2947),('repeat',9514),('regular',r['regular']['n'])]:
        x=r[sub]
        vals=list(x['individuals'].values())
        assert sum(a['n'] for a in vals)==x['n']==n
        for k,v in x['nll'].items():assert abs(v-np.mean([a['nll'][k] for a in vals]))<1e-10
        for k,v in x['contrast'].items():
            m1,m2=k.split('-')
            g=np.array([a['nll'][m1]-a['nll'][m2] for a in vals])
            assert abs(g.mean()-v['gain'])<1e-10
            assert sum(g>0)==v['positive']
            loo=[np.delete(g,i).mean() for i in range(len(g))]
            assert np.allclose(loo,v['deletion'])
            assert v['support']==(g.mean()>0 and 3*sum(g>0)>=2*len(g) and min(loo)>0)
        print(sub,x['n'],x['nll'])
if __name__=='__main__':check('V16_result.json')
