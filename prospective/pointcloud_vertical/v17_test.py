"""Synthetic invariants for V17. Does not download movement records."""
from types import SimpleNamespace
import numpy as np

def tests():
    from v17_shuffle import shuffle
    # A leading unrelated session checks nonzero global indexing. Two 20-step
    # windows, a long interval, one window, a recording gap and a final window.
    ii=np.arange(3,84)
    j=np.arange(len(ii))
    dt=np.full(84,30.)
    dt[ii[40]]=85.
    start=np.zeros(84,bool)
    start[[0,ii[0],ii[61]]]=True
    cell=np.full(84,99)
    cell[ii]=(j//2)%2
    delta=np.array([1.,-2.,3.]+[0.]*81)
    windows=[(0,20),(20,40),(41,61),(61,81)]
    for k,(a,b) in enumerate(windows):
        delta[ii[a:b]]=np.repeat(np.arange(1,11)+k,2)*np.tile([1,-1],10)
    delta[ii[40]]=17.
    z=np.empty(84)
    for i in range(84):
        if start[i]:z[i]={0:800.,3:120.,64:250.}[i]
        else:z[i]=z[i-1]+delta[i-1]
    d=SimpleNamespace(z=z,end=z+delta,delta=delta,cell=cell,start=start,dt=dt)
    R=64
    for bounded in (False,True):
        path,steps,*_=shuffle(d,ii,20,bounded,np.random.default_rng(1701),R)
        assert path.shape==steps.shape==(len(ii),R)
        assert np.all(np.sign(steps)==np.sign(delta[ii,None]))
        assert np.all(steps[40]==17.)
        assert np.unique(steps,axis=1).shape[1]>1
        assert np.any(steps!=delta[ii,None])
        expected=np.empty_like(path)
        for t,i in enumerate(ii):
            expected[t]=(z[i] if start[i] else expected[t-1])+steps[t]
        np.testing.assert_allclose(path,expected,atol=1e-9,rtol=0)
        for a,b in windows+[(40,41)]:
            assert np.allclose(path[b-1],d.end[ii[b-1]],atol=1e-9,rtol=0)
            ix=np.arange(a,b)
            for c in np.unique(cell[ii[ix]]):
                take=ix[cell[ii[ix]]==c]
                assert np.all(np.sort(steps[take],axis=0)==np.sort(delta[ii[take]])[:,None])
        if bounded:
            obs=np.r_[z[ii],d.end[ii]]
            assert path.min()>=obs.min()-1e-9 and path.max()<=obs.max()+1e-9
    print('V17 shuffle directions, windows, cells, interval, gap and bounds passed')

if __name__=='__main__':tests()
