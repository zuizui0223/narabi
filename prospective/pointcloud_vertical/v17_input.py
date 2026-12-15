import csv,io,hashlib,urllib.request,json,time
from datetime import datetime
from collections import defaultdict
from pathlib import Path
import numpy as np
from pyproj import Transformer

URL='https://datarepository.movebank.org/server/api/core/bitstreams/a6a6db33-0aca-4902-a58d-f32980c1a3e1/content'
def rows17():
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
    return rows,hashlib.sha256(b).hexdigest()

def save17(out,name):
    import json,zlib,base64
    b=(json.dumps(out,default=lambda x:x.tolist(),indent=2,allow_nan=False)+'\n').encode()
    Path(name).write_bytes(b)
    print('V17HASH',hashlib.sha256(b).hexdigest())
    st=base64.b64encode(zlib.compress(b)).decode()
    for i in range(0,len(st),3000):print('V17PART',i,st[i:i+3000])

if __name__=='__main__':
    rows,sha=rows17()
    print('FIELDS',list(rows[0]))
    for name in rows[0]:
        if not any(x in name.lower() for x in ('dop','satell','height','accur','error','quality','precision','elevation','speed','turn')):continue
        def num(s):
            try:return float(s)
            except:return np.nan
        v=np.array([num(r[name]) for r in rows])
        v=v[np.isfinite(v)]
        print('INPUT',name,len(v),np.quantile(v,[0,.1,.5,.9,1]).tolist() if len(v) else [])
