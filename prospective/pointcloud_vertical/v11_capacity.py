import numpy as np
from scipy import ndimage as nd
from pathlib import Path
import hashlib,io,json,zipfile,csv,itertools
D=Path(__file__).parent
H=np.arange(3,22,2)
Z=(H-2)/20
PINS={'SERC':'bcc2b84e1e7559dad3c2b9f9fc013d88295123605cebeb4bd98c3ac5e9fb88eb',
'SWALLOW':'11385273e9e2b9533b0bac87f65a7db361219df60ea4cf43adc38aaefd3a34bb'}
def write(name,rows):
    with (D/('V11_'+name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def score(a,b):
    def mu(k):
        q=a*np.exp(Z*k)
        return (q@H)/q.sum(1)
    return np.average(mu(b)-mu(-b),weights=a.sum(1))
def test(a,b,f):
    base=score(a,b)
    out={'base':base}
    for label,mask in [('uniform',H>0),('middle',abs(H-12)==1),('outer',abs(H-12)==9)]:
        u=a*mask
        if u.sum()==0:
            out[label]=None
            continue
        q=a+f*a.sum()*u/u.sum()
        assert np.isclose(q.sum(),a.sum()*(1+f))
        out[label]=score(q,b)-base
    assert abs(out['uniform'])<1e-10
    return out
def dif(x,y):
    return None if x is None or y is None else x-y
def synthetic():
    rows=[]
    for p,b,f in itertools.product([.5,.75,1],[1,2,4],[.1,.25,.5]):
        a=np.where(H<12,p,1-p)
        for t,m in [('split',np.stack([a,1-a])),('joined',np.ones((1,10)))]:
            rows.append(dict(share=p,beta=b,fraction=f,topology=t,**test(m,b,f)))
    write('synthetic',rows)
def profiles(m,orig):
    sl=np.s_[4:24,4:24,1:11]
    labels=nd.label(m)[0][sl]
    end=orig[sl]
    ids=labels[end]
    assert ids.min()>0
    a=np.bincount(10*ids+np.where(end)[2],minlength=10*(ids.max()+1)).reshape(-1,10)
    return a[a.sum(1)>0]
def main():
    synthetic()
    with (D/'V10_windows.csv').open() as fh:
        prior={(q['site'],int(q['window']),'thin'+q['pct']+'_r'+q['rep']):q for q in csv.DictReader(fh)}
    rows=[]
    errors=[]
    for site,pin in PINS.items():
        raw=(D.parents[1]/'results/archives'/f'V8_{site}_RESULT.zip').read_bytes()
        assert hashlib.sha256(raw).hexdigest()==pin
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            d=json.loads(z.read('V8_RESULT.json'))
            masks=np.load(io.BytesIO(z.read('V8_MASKS.npz')))
        for w in d['windows']:
            i=w['index']
            def paths(key):
                m=masks[w['dom_key']] & ~masks[w['arms'][key]['occ_key']]
                return (nd.binary_erosion(m),m)
            orig=paths('full')
            for t in ['full','joined']+[f'thin{p}_r{r}' for p in (50,25) for r in range(3)]:
                m=orig if t=='joined' else paths(t)
                a=[profiles(u,v) for u,v in zip(m,orig)]
                if t=='full': totals=[q.sum(0) for q in a]
                assert all(np.array_equal(q.sum(0),s) for q,s in zip(a,totals))
                if t=='joined':a=[q.sum(0,keepdims=True) for q in a]
                for b in [2,1,4]:
                    val=test(a[0],b,.25)
                    if b==2:
                        zero=test(a[1],b,.25)
                        val.update({'C_'+k:dif(val[k],zero[k]) for k in list(val)})
                        if t=='full':errors.append(abs(val['C_base']-w['arms']['full']['graph']['observed']['C_W']))
                    if b==2 and t=='full':base2=val.copy()
                    if b==2 and t.startswith('thin'):
                        prev=prior[site,i,t]
                        for k,col in [('base','strict_gap_change'),('C_base','merge')]:
                            errors.append(abs(val[k]-base2[k]-float(prev[col])))
                    if t=='full':
                        if b==2:refs={}
                        refs[b]=val.copy()
                    for k in list(val):
                        if 'uniform' not in k:val['diff_'+k]=dif(val[k],refs[b][k])
                    rows.append(dict(site=site,window=i,topology=t,beta=b,**val))
    assert max(errors)<1e-10 and len(rows)==576
    print('replay',len(errors),max(errors))
    write('windows',rows)
    groups=[]
    for key,g in itertools.groupby(sorted(rows,key=lambda r:(r['site'],r['topology'],r['beta'])),key=lambda r:(r['site'],r['topology'],r['beta'])):
        data=list(g)
        for metric in list(data[0])[4:]:
            vals=[r[metric] for r in data if r[metric] is not None]
            groups.append(dict(site=key[0],topology=key[1],beta=key[2],metric=metric,n=len(vals),median=np.median(vals) if vals else None,pos=sum(x>1e-10 for x in vals),neg=sum(x< -1e-10 for x in vals)))
    write('summary',groups)
if __name__=='__main__':main()
