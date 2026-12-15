"""Stress test using distant endpoint-preserving swaps, with fixed negative-AGL mask."""
import ctypes as ct
from pathlib import Path
import numpy as np
from v17_shuffle import regular,correlation
from v15_move import load,quantiles,distances
from v17_input import save17

swap=ct.CDLL(str(Path(__file__).with_name('v17_swap.so'))).run_swaps
ptr=lambda t:np.ctypeslib.ndpointer(dtype=t,flags='C_CONTIGUOUS')
swap.argtypes=[ct.c_int]*3+[ct.c_uint]+[ptr(np.int32)]*3+[ptr(np.float64)]*4
swap.restype=None

def permute(d,ii,R,sweeps,seed,cell=True,cap=np.inf):
    ok,seg=regular(d,ii)
    z=d.z[ii];e=d.end[ii];y=d.delta[ii]
    group=np.unique(np.column_stack([seg,d.cell[ii]*int(cell),np.sign(y)]),axis=0,return_inverse=True)[1]
    order=np.argsort(group).astype(np.int32)
    group=group[order]
    left=np.searchsorted(group,group).astype(np.int32)
    right=np.searchsorted(group,group,side='right').astype(np.int32)
    lo=np.maximum(np.maximum(e-cap,min(z.min(),e.min())),np.where(e<0,-np.inf,0.))
    hi=np.minimum(np.minimum(e+cap,max(z.max(),e.max())),np.where(e<0,np.nextafter(0.,-1.),np.inf))
    assert np.all((lo<=e)&(e<=hi))
    P=np.tile(e,(R,1));Y=np.tile(y,(R,1))
    swap(len(ii),R,sweeps,seed,order,left,right,lo,hi,P,Y)
    assert (P>=lo).all() and (P<=hi).all() and np.all((P<0)==(e<0))
    assert np.all(np.sign(Y)==np.sign(y)) and np.all(Y[:,~ok]==y[~ok])
    assert np.max(abs(P-e-np.cumsum(Y-y,axis=1)))<1e-6
    assert np.allclose(P[:,np.r_[seg[1:]!=seg[:-1],True]],e[np.r_[seg[1:]!=seg[:-1],True]],atol=1e-7,rtol=0)
    assert np.allclose(abs(Y).sum(1),abs(y).sum(),atol=1e-6,rtol=0)
    return P.T,Y.T

def run(d,sweeps,cell=True,cap=np.inf,R=1000):
    rec={};corr={};changed=0;disp=0
    for sid in np.unique(d.s[d.repeat]):
        ii=np.flatnonzero(d.s==sid)
        b=d.tag[ii[0]]
        P,Y=permute(d,ii,R,sweeps,17000+int(sid),cell,cap)
        changed=changed+(abs(Y-d.delta[ii,None])>1e-9).sum(0)
        disp=disp+abs(P-d.end[ii,None]).sum(0)
        rec[b,int(sid)]=quantiles(P,d.dt[ii])
        corr.setdefault(b,[]).append(correlation(d,ii,Y))
    out=distances(rec)
    for k,x in zip(['lag2','lag5','lag10'],np.mean([np.mean(c,axis=0) for c in corr.values()],axis=0)):
        out[k]=x
    out.update(moved=changed/d.repeat.sum(),mean_displacement=disp/d.repeat.sum())
    summary={k:np.quantile(x,[.025,.5,.975]) for k,x in out.items()}
    summary['deletion']={}
    for b in corr:
        tt=distances({k:v for k,v in rec.items() if k[0]!=b})['T']
        summary['deletion'][b]=np.quantile(tt,[.025,.5,.975])
    return summary
if __name__=='__main__':
    d=load()
    r={'sha':d.sha,'reps':1000}
    for label,args in [('short',(2,)),('long',(12,)),('local',(12,True,50)),('nocell',(12,False))]:
        r[label]=run(d,*args)
        print('complete',label,flush=True)
    save17(r,'V17_swaps.json')
