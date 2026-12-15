import csv,io,hashlib,urllib.request,json,time
from datetime import datetime
from collections import defaultdict
from pathlib import Path
import numpy as np
from pyproj import Transformer

URL='https://datarepository.movebank.org/server/api/core/bitstreams/a6a6db33-0aca-4902-a58d-f32980c1a3e1/content'
def data():
    for attempt in range(3):
        try:
            req=urllib.request.Request(URL,headers={'User-Agent':'narabi-origin-transfer/1.0'})
            with urllib.request.urlopen(req,timeout=90) as f: b=f.read()
            assert len(b)==3630088 and hashlib.md5(b).hexdigest()=='e0f6faedfd1f21bac222d9da430ea5d8'
            break
        except Exception:
            if attempt==2:raise
            time.sleep(4)
    rows=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'),newline='')))
    assert len(rows)==9873
    g=defaultdict(list)
    proj=Transformer.from_crs(4326,3035,always_xy=True)
    for r in rows:
        a,s=r['animal-id'].strip(),r['BatDay'].strip()
        if not a or not s:continue
        try:t=datetime.fromisoformat(r['timestamp'].strip().replace('Z','+00:00'))
        except ValueError:continue
        try:
            x,y=proj.transform(float(r['location-long']),float(r['location-lat']))
            z=float(r['height_true'])
        except (TypeError,ValueError):x=y=z=np.nan
        g[a,s].append((t,x,y,z))
    steps=[]
    for si,((a,s),v) in enumerate(g.items()):
        v.sort(key=lambda p:p[0])
        if sum(np.isfinite(p[1:]).all() for p in v)<50:continue
        for j,((t,x,y,z),(u,X,Y,Z)) in enumerate(zip(v,v[1:])):
            dt=(u-t).total_seconds()
            if 0<dt<=300 and np.isfinite([x,y,z,X,Y,Z]).all():
                steps.append((a,si,x,y,z,Z,dt,j>=5 and j+1<len(v)-5))
    return steps,hashlib.sha256(b).hexdigest()

def score(steps,h=25,cell=5000,filter_by='all',targets=None,keep=None):
    a,s,x,y,z,end,dt,mid=map(np.array,zip(*steps))
    valid=np.ones(len(z),bool)
    if filter_by=='positive':valid=(z>=0)&(end>=0)
    if filter_by=='middle':valid=mid
    groups=defaultdict(list)
    for i in np.flatnonzero(valid):groups[x[i]//cell,y[i]//cell].append(i)
    by=defaultdict(lambda:defaultdict(list))
    diff=end-z
    for ids in groups.values():
        ids=np.array(ids)
        for i in ids:
            if targets is not None and i not in targets:continue
            dh=abs(z[ids]-z[i])
            dt_rel=abs(dt[ids]-dt[i])/dt[i]
            ok=(s[ids]!=s[i])&(dh<=h)&(dt_rel<=.2)
            if filter_by=='local':ok &= np.hypot(x[ids]-x[i],y[ids]-y[i])<=1000
            same=a[ids]==a[i]
            if not (np.any(ok&same) and np.any(ok&~same)):continue
            if keep is not None:keep.add(i)
            dist=(dh/h)**2+(dt_rel/.2)**2
            j,k=[ids[np.argmin(np.where(ok&mask,dist,np.inf))] for mask in [same,~same]]
            assert s[i]!=s[j] and a[i]==a[j] and a[i]!=a[k]
            by[a[i]][s[i]].append([abs(diff[i]-diff[j]),abs(diff[i]-diff[k]),abs(diff[i]),abs(z[i]-z[j]),abs(z[i]-z[k]),np.hypot(x[i]-x[j],y[i]-y[j]),np.hypot(x[i]-x[k],y[i]-y[k]),abs(dt[i]-dt[j]),abs(dt[i]-dt[k])])
    out={}; vals=[]
    keys='self other persistence h_self h_other xy_self xy_other dt_self dt_other'.split()
    def pack(m):
        return {k:round(float(v),6) for k,v in zip(keys+['gain','vs_zero'],[*m,m[1]-m[0],m[2]-m[0]])}
    for b,d in sorted(by.items()):
        n=sum(map(len,d.values()))
        out[b]=dict(n=n,sessions=len(d))
        if n>=50 and len(d)>=2:
            m=np.mean([np.mean(v,axis=0) for v in d.values()],axis=0)
            vals.append(m)
            out[b].update(pack(m))
    r=dict(available=int(valid.sum()),matched=sum(v['n'] for v in out.values()),eligible_steps=sum(v['n'] for v in out.values() if 'gain' in v),eligible=len(vals),individuals=out)
    if vals:
        g=np.array([m[1]-m[0] for m in vals])
        loo=(g.sum()-g)/(len(g)-1) if len(g)>1 else None
        r.update(pack(np.mean(vals,axis=0)),positive=int(sum(g>0)),deletion=None if loo is None else list(loo.round(6)),supported=bool(len(g)>=4 and g.mean()>0 and (g>0).mean()>=2/3 and min(loo)>0))
    return r

if __name__=='__main__':
    steps,sha=data()
    results=dict(sha256=sha,steps=len(steps),sessions=len(set(p[1] for p in steps)),animals=len(set(p[0] for p in steps)))
    print('INPUT',json.dumps(results),flush=True)
    for name,kwargs in dict(primary={},tight=dict(h=10),wide=dict(h=50),unmatched=dict(h=np.inf),fine=dict(cell=2500),coarse=dict(cell=10000),positive=dict(filter_by='positive'),middle=dict(filter_by='middle'),local=dict(filter_by='local')).items():
        results[name]=score(steps,**kwargs)
        print('SCORE',name,json.dumps(results[name],allow_nan=False),flush=True)
    Path('V14_result.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')

    # Post hoc after primary readout: hold targets constant.
    for key,kwargs,base in [('ignore_height',{},dict(h=np.inf)),('ignore_radius',dict(filter_by='local'),{})]:
        ids=set()
        control=score(steps,keep=ids,**kwargs)
        assert control==results['primary' if key=='ignore_height' else 'local']
        v=score(steps,targets=ids,**base)
        assert [(b,t['n']) for b,t in v['individuals'].items()]==[(b,t['n']) for b,t in control['individuals'].items()]
        print('SCORE',key,json.dumps(v,allow_nan=False),flush=True)
        results[key]=v
    Path('V14_result.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
