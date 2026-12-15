import numpy as np,hashlib,io,zipfile,json,itertools
from scipy.optimize import brentq
from scipy.ndimage import binary_erosion
from v11_capacity import PINS,H,Z,profiles
from v12_boundary import D,read,write
MODES=['flat','distance','up','down']
def model(a,mode):
    centre=a@H/a.sum(1)
    dz=centre[None,:]-centre[:,None]
    c={'flat':0,'distance':1,'up':1+(dz>0),'down':1+(dz<0)}[mode]
    power=1+c*abs(dz)/10
    np.fill_diagonal(power,0)
    u=a*(abs(H-12)==1)
    b=a+.25*a.sum()*u/u.sum()
    assert np.isclose(b.sum(),1.25*a.sum())
    weights=np.array([v.sum(1)/v.sum() for v in [a,b]])
    cols=[]
    for m in [a,b]:
        for t in [2,-2]:
            w=m*np.exp(t*Z)
            cols.extend([w@H,w.sum(1)])
    matrix=np.array(cols).T.copy()
    def score(r):
        v=np.asarray(r)[...,None,None]**power@matrix
        means=v[...,::2]/v[...,1::2]
        before=means[...,0]-means[...,1]
        after=means[...,2]-means[...,3]
        fixed=((after-before)*weights[0]).sum(-1)
        shift=(after*(weights[1]-weights[0])).sum(-1)
        return np.stack([fixed+shift,fixed],axis=-1)
    return score
def scan(a,mode,info):
    fn=model(a,mode)
    grid=np.unique(np.r_[0,np.geomspace(1e-10,1,401),np.linspace(0,1,401)])
    values=np.concatenate([fn(r) for r in np.array_split(grid,max(1,len(a)**2//2000))])
    rr=np.array([0,.01,.1,.5,1])
    z=fn(rr)
    mirror=model(a[:,::-1],{'up':'down','down':'up'}.get(mode,mode))(rr)
    assert np.max(abs(z-mirror))<1e-10 and abs(z[-1,0]-z[-1,1])<1e-10
    for k,rule in enumerate(['updated','fixed']):
        def find(x,y):
            indices=np.flatnonzero(abs(y)>1e-12)
            ii=indices[:-1][np.diff(np.sign(y[indices]))!=0]
            return [brentq(lambda r:fn(r)[k],x[i],x[indices[np.searchsorted(indices,i)+1]],xtol=1e-15) for i in ii]
        root=find(grid,values[:,k])
        sub=np.unique(np.r_[np.arange(0,len(grid),2),len(grid)-1])
        coarse=find(grid[sub],values[sub,k])
        assert len(root)==len(coarse) and np.allclose(root,coarse,atol=1e-10,rtol=0),(info,mode,root,coarse)
        row=dict(**info,mode=mode,origins=rule,roots=len(root),crossings='|'.join('%.12g'%v for v in root))
        row.update(dict(zip(['r0','r01','r10','r50','r100'],np.where(abs(z[:,k])<1e-12,0,z[:,k]))))
        yield row
def main():
    synthetic=[]
    for n in range(2,6):
        for cuts in itertools.combinations(range(1,10),n-1):
            if min(np.diff([0,*cuts,10]))<2:continue
            part=np.eye(n)[np.searchsorted(cuts,np.arange(10),side='right')].T
            for ratio in [.5,1.,2.]:
                a=part*np.where(H<12,ratio,1)
                for mode in MODES:
                    synthetic.extend(scan(a,mode,dict(n=n,cuts='-'.join(map(str,cuts)),split=int(5 in cuts),ratio=ratio)))
    write('V13_synthetic.csv',synthetic)
    old=read('V12_access.csv')
    windows=[]
    for site,pin in PINS.items():
        raw=(D.parents[1]/'results/archives'/f'V8_{site}_RESULT.zip').read_bytes()
        assert hashlib.sha256(raw).hexdigest()==pin
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            data=json.loads(z.read('V8_RESULT.json'))
            masks=np.load(io.BytesIO(z.read('V8_MASKS.npz')))
        for w in data['windows']:
            i=w['index']
            m=binary_erosion(masks[w['dom_key']] & ~masks[w['arms']['full']['occ_key']])
            a=profiles(m,m)
            prior=next(v for v in old if v['site']==site and int(v['window'])==i)
            for mode in MODES:
                rows=list(scan(a,mode,dict(site=site,window=i,n=len(a))))
                t=rows[0]
                assert abs(t['r0']-float(prior['original']))<1e-10 and abs(t['r100']-float(prior['pooled']))<1e-10
                if mode=='flat':
                    assert t['roots']==int(prior['crossings'])
                    if t['roots']:assert abs(float(t['crossings'])-float(prior['r_values']))<1e-10
                windows.extend(rows)
    write('V13_windows.csv',windows)
    print(len(synthetic),len(windows))
if __name__=='__main__':main()
