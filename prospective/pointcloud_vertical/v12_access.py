"""Exploratory extension to asymmetric profiles. Scan sign changes only."""
import numpy as np,hashlib,io,zipfile,json
from scipy.optimize import brentq
from scipy.ndimage import binary_erosion
from v11_capacity import PINS,H,Z,profiles
from v12_boundary import D,read,write
def prepare(a):
    weights=a.sum(1)/a.sum()
    def mean(b):
        w=a*np.exp(Z*b)
        n=w@H
        d=w.sum(1)
        return lambda r: (n+(n.sum()-n)*r)/(d+(d.sum()-d)*r)
    up,down=mean(2),mean(-2)
    return lambda r:np.sum(weights*(up(r)-down(r)),axis=-1)
def main():
    rows=[]
    for site,pin in PINS.items():
        raw=(D.parents[1]/'results/archives'/f'V8_{site}_RESULT.zip').read_bytes()
        assert hashlib.sha256(raw).hexdigest()==pin
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            data=json.loads(z.read('V8_RESULT.json'))
            masks=np.load(io.BytesIO(z.read('V8_MASKS.npz')))
        for w in data['windows']:
            t=next(x for x in read('V12_windows.csv') if x['site']==site and int(x['window'])==w['index'] and x['beta']=='2')
            m=binary_erosion(masks[w['dom_key']] & ~masks[w['arms']['full']['occ_key']])
            a=profiles(m,m)
            u=a*(abs(H-12)==1)
            old,new=prepare(a),prepare(a+.25*a.sum()*u/u.sum())
            effect=lambda r:new(r)-old(r)
            assert abs(effect(0)-float(t['original']))<1e-10 and abs(effect(1)-float(t['pooled']))<1e-10
            x=np.r_[0,np.geomspace(1e-10,1,4001)]
            y=effect(x[:,None])
            roots=[brentq(effect,x[i],x[i+1],xtol=1e-15) for i in np.where(y[:-1]*y[1:]<0)[0]]
            t.update(components=len(a),crossings=len(roots),r_values='|'.join(map(str,roots)),low=y.min(),high=y.max())
            if roots:print(site,w['index'],roots,t['qcrit'])
            rows.append(t)
    write('V12_access.csv',rows)
if __name__=='__main__':main()
