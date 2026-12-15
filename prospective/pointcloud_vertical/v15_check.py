"""Numerical checks on deterministic synthetic data and independent summary replay."""
import numpy as np
import json
from types import SimpleNamespace
from scipy.stats import t
from scipy.integrate import quad
from v15_move import Fit,MODELS,assess,amp,quantiles,distances,simulate,BASE
def tests():
    rng=np.random.default_rng(12)
    z=rng.uniform(-40,1400,150)
    u=rng.uniform(-2,2,150)
    d=SimpleNamespace(z=z,u=u,delta=rng.standard_t(4,150)*20,aid=np.arange(150)%4,cell=np.arange(150)%7)
    ii=np.arange(len(z))
    for m in MODELS[1:]:
        f=Fit(d,ii,m)
        p=np.r_[f.prior,np.zeros(f.size-7)]+rng.normal(size=f.size)*.1
        loss,g=f.objective(p)
        fd=np.array([(f.objective(p+e)[0]-f.objective(p-e)[0])/2e-6 for e in 1e-6*np.eye(len(p))])
        assert np.allclose(g,fd,rtol=1e-5,atol=1e-6),m
        f.p=p
        mu,sig=f.predict(d,ii)
        pen=.5*np.sum(((p[:7]-f.prior)/f.sd)**2)+.5*np.sum(p[7:]**2)
        assert abs(loss-pen-len(z)*np.log(3/8)-assess(d.delta,mu,sig)[:,2].sum())<1e-6
        f.fit()
    for y in [-2.,0.,4.]:
        ref=quad(lambda q:t.cdf(q,4)**2,-np.inf,y)[0]+quad(lambda q:t.sf(q,4)**2,y,np.inf)[0]
        assert abs(assess(np.array([y]),0.,1.)[0,0]-ref)<1e-8
    d.start=np.array([1,0,0,1],bool)
    d.z=np.array([1,3,6,8])
    path=simulate(d,np.arange(4),(np.ones(4),np.zeros(4),np.zeros(4),0.),np.zeros((4,2)))
    assert np.all(path.T==[2,3,4,9])
    q=quantiles(np.array([[1],[3]]),np.array([1.,3.]))
    assert q[0][0,24]==1 and q[0][0,25]==3
    v=distances({(a,i):(np.full((1,99),a*10+i),np.zeros(1)) for a in range(3) for i in range(2)})
    assert np.isclose(v['T'][0],40/3-1)
    print('Gradient, density, CRPS, path, weighting, distance tests passed')
def replay(file):
    r=json.loads(file.read_text())
    for level in ['primary','repeat']:
        x=r[level]
        vals=list(x['individuals'].values())
        assert x['n']==sum(v['n'] for v in vals)
        for model,fields in x['means'].items():
            for key,v in fields.items():
                assert abs(v-np.mean([a['scores'][model][key] for a in vals]))<1e-9
        for pair,comp in x['contrasts'].items():
            m,n=pair.split('-')
            g=np.array([[a['scores'][m][k]-a['scores'][n][k] for k in ['crps','mae']] for a in vals])
            assert np.allclose(g.mean(0),comp['mean'])
            assert np.array_equal((g>0).sum(0),comp['positive'])
            assert np.allclose([np.delete(g,i,axis=0).mean(0) for i in range(len(g))],comp['deletion'])
        print(level,len(vals),x['n'],x['contrasts']['M1-M3']['mean'])
    obs=r['sims']['observed']
    assert abs(obs['B']-obs['W']-obs['T'])<1e-8
if __name__=='__main__':
    tests()
    if (BASE/'V15_result.json').exists():replay(BASE/'V15_result.json')
