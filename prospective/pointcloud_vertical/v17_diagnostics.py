"""Use the same fixes for MSL, AGL and terrain. Leave the entire target animal out."""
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
        g[key].append((t,x,y,num('height_true'),num('height-above-msl'),num('height_terrain'),num('gps:hdop'),num('gps:maximum-signal-strength')))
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

def targets(d,g):
    ok=(d.dt>=25)&(d.dt<=35)&d.repeat
    fresh=d.start|~ok|np.r_[True,~ok[:-1]]
    seg=np.cumsum(fresh)
    ids=np.arange(len(ok))
    start=np.maximum.accumulate(np.where(fresh,ids,0))
    j=ids[(ids-start>=10*g)&((ids-start)%g==0)&(ids+g<=len(ok))]
    j=j[(seg[j+g-1]==seg[j-10*g])&ok[j]]
    lag=j[:,None]-np.arange(2,11)*g
    assert np.all(lag+g-1<=j[:,None]-2)
    return j,lag

def matrix(d,g):
    i,lag=targets(d,g)
    a=d.a; b=d.b
    end=i+g-1
    z=np.sign(d.z[i])*np.log1p(abs(d.z[i]))
    knots=np.log1p([0,25,50,100,200,400,800])
    iv=i[:,None]+np.arange(g)
    X=np.column_stack([np.ones(len(i)),z,np.maximum(0,z[:,None]-knots),
            (d.dt[iv].mean(1)-30)/5,np.eye(d.cell[i].max()+1)[d.cell[i]]])
    diff=b[end,2:5]-a[i,2:5]
    Y=np.log1p(abs(diff))
    H=np.log1p(abs(b[lag+g-1,2:5]-a[lag,2:5])).mean(1)
    hd=np.maximum(a[i,5],b[end,5])
    win=i[:,None]+np.arange(-10*g,g)
    hdmax=np.maximum(a[win,5],b[win,5]).max(1)
    q=np.column_stack([np.log1p(a[i,5]),np.log1p(a[lag,5]).mean(1)])
    context=np.column_stack([a[i,4]/200,np.log1p(d.speed[i-1]),np.nan_to_num(d.turn[i-1]),
               np.isnan(d.turn[i-1]),np.log1p(d.speed[lag]).mean(1),
               np.nan_to_num(d.turn[lag]).mean(1)])
    return SimpleNamespace(X=X,H=H,Y=Y,hd=hd,hdmax=hdmax,i=i,end=end,context=context,quality=q,
              aid=d.aid[i],s=d.s[i],tag=d.tag[i],finite=np.isfinite(Y).all(1)&np.isfinite(H).all(1))

def predict(t,k,extras=None,hist=None,mask=None):
    x=t.X if extras is None else np.column_stack([t.X,extras])
    h=t.H[:,k] if hist is None else hist
    y=t.Y[:,k]
    ok=np.isfinite(y)&np.isfinite(h)&np.isfinite(x).all(1)
    if mask is not None:ok&=mask
    loss=np.full((len(y),2),np.nan)
    for b in np.unique(t.aid[ok]):
        test=ok&(t.aid==b)
        train=ok&(t.aid!=b)
        assert not np.intersect1d(t.s[test],t.s[train]).size
        for j,M in enumerate([x,np.column_stack([x,h])]):
            A=M[train]
            p=np.eye(A.shape[1])*10
            p[0,0]=0.
            coef=np.linalg.solve(A.T@A+p,A.T@y[train])
            loss[test,j]=(y[test]-M[test]@coef)**2
    return loss

def aggregate(t,loss,valid=None):
    ok=np.isfinite(loss).all(1)
    if valid is not None:ok&=valid
    by={}
    for tag in np.unique(t.tag[ok]):
        ix=ok&(t.tag==tag)
        sid=np.unique(t.s[ix])
        m=np.mean([loss[ix&(t.s==s)].mean(0) for s in sid],axis=0)
        by[tag]=dict(n=int(ix.sum()),sessions=len(sid),mse=m)
    if not by:return dict(n=0)
    vals=np.array([v['mse'] for v in by.values()])
    gain=vals[:,0]-vals[:,1]
    m=vals.mean(0)
    return dict(n=int(ok.sum()),sessions=sum(x['sessions'] for x in by.values()),individuals=by,
                mse=m,pct=100*(1-m[1]/m[0]),positive=int((gain>0).sum()),
                delete_gain=(gain.sum()-gain)/(len(by)-1) if len(by)>1 else None)

def describe(d,ii,x,y):
    by={}
    for sid in np.unique(d.s[ii]):
        ix=ii[d.s[ii]==sid]
        ix=ix[np.isfinite(x[ix])&np.isfinite(y[ix])]
        if len(ix)<20 or np.std(x[ix])==0 or np.std(y[ix])==0:continue
        by.setdefault(d.tag[ix[0]],[]).append(spearmanr(x[ix],y[ix]).statistic)
    vals={k:np.mean(v) for k,v in by.items()}
    return dict(by=vals,mean=np.mean(list(vals.values())),positive=int(sum(v>0 for v in vals.values()))) if by else None

def main():
    d=read()
    out={'sha':d.sha}
    levels=np.r_[d.a[d.repeat,2:5],d.b[d.repeat,2:5]]
    error=levels[:,1]-levels[:,2]-levels[:,0]
    print('INPUT',np.nanquantile(abs(error),[.5,.95,1]),np.isfinite(d.a).sum(0),flush=True)
    out['source_checks']=dict(max_level_error=np.nanmax(abs(error)),median_level_error=np.nanmedian(abs(error)),
      missing_msl=int((~np.isfinite(levels[:,1])).sum()),signal=np.nanquantile(d.a[:,6],[0,.5,1]),signal_steps=int(np.isfinite(d.a[:,6]).sum()),signal_animals=len(np.unique(d.aid[np.isfinite(d.a[:,6])])))
    t=matrix(d,1)
    assert len(t.i)==7833
    ref=json.loads(Path(__file__).with_name('V16_history.json').read_text())['all']
    scores={}
    base=predict(t,0)
    scores['replay']=aggregate(t,base)
    assert np.max(abs(scores['replay']['mse']-np.array(ref['means'])[:2,0]))<1e-8
    for k,key in enumerate(['agl','msl','terrain']):
        l=predict(t,k,mask=t.finite)
        scores[key]=aggregate(t,l)
        scores[key+'_hd3']=aggregate(t,l,t.hd<=3)
        scores[key+'_window_hd3']=aggregate(t,l,t.hdmax<=3)
        scores[key+'_29_31']=aggregate(t,l,(d.dt[t.i]>=29)&(d.dt[t.i]<=31))
        scores[key+'_nonnegative']=aggregate(t,l,(d.z[t.i]>=0)&(d.end[t.i]>=0))
        scores[key+'_route']=aggregate(t,predict(t,k,t.context,mask=t.finite))
        extra=np.column_stack([t.context,t.quality])
        scores[key+'_route_quality']=aggregate(t,predict(t,k,extra,mask=t.finite))
        for g in [2,4]:
            b=matrix(d,g)
            scores[key+'_bin'+str(g)]=aggregate(b,predict(b,k,mask=b.finite))
    scores['agl_after_terrain_history']=aggregate(t,predict(t,0,np.column_stack([extra,t.H[:,2]]),mask=t.finite))
    scores['agl_after_msl_history']=aggregate(t,predict(t,0,np.column_stack([extra,t.H[:,1]]),mask=t.finite))
    out['scores']=scores
    out['associations']={}
    for k,key in enumerate(['agl','msl','terrain']):
        y=abs(d.b[:,2+k]-d.a[:,2+k])
        for name,x in dict(speed=d.speed,turn=d.turn,hdop=np.maximum(d.a[:,5],d.b[:,5]),
                           signal=np.minimum(d.a[:,6],d.b[:,6])).items():
            out['associations'][key+'_'+name]=describe(d,t.i[t.finite],x,y)
    save17(out,'V17_diagnostics.json')
if __name__=='__main__':main()
