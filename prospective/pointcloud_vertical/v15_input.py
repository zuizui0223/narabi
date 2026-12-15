# Same as v14_origin.data except final field retains original within-session index for gaps.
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
                steps.append((a,si,x,y,z,Z,dt,j))
    return steps,hashlib.sha256(b).hexdigest()

