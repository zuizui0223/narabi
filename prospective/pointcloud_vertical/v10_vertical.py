"""Run from the repository root. Requires numpy, scipy and the V9 files."""
import csv,hashlib,io,json,zipfile
import numpy as np
from scipy import ndimage as nd
from v9_bridges import HERE,CORE,PINS,strict
Z=np.arange(3,22,2)
DIST=abs(Z[:,None]-Z)
def profile(paths,end):
    assert not (end & ~paths).any()
    lab=nd.label(paths)[0][CORE]
    ids=lab[end[CORE]]
    z=np.nonzero(end[CORE])[2]
    h=np.bincount(10*ids+z,minlength=10*(ids.max()+1)).reshape(-1,10)
    return h[h.sum(1)>0]
def metrics(h):
    weights=h.sum(1)
    span=np.average(Z[9-np.argmax(h[:,::-1]>0,1)]-Z[np.argmax(h>0,1)],weights=weights)
    def mean(beta):
        w=h*np.exp(beta*(Z-2)/20)
        return (w@Z)/w.sum(1)
    gap=np.average(mean(2)-mean(-2),weights=weights)
    return span,gap
def between(h):
    return np.outer(h.sum(0),h.sum(0))-h.T@h
def write(name,rows):
    with (HERE/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def main():
    with (HERE/'V9_windows.csv').open() as f:
        prev={(r['site'],int(r['window']),int(r['pct']),int(r['rep'])):r for r in csv.DictReader(f)}
    rows=[]
    errors=[]
    for site,pin in PINS.items():
        raw=(HERE.parents[1]/'results/archives'/f'V8_{site}_RESULT.zip').read_bytes()
        assert hashlib.sha256(raw).hexdigest()==pin
        with zipfile.ZipFile(io.BytesIO(raw)) as archive:
            d=json.loads(archive.read('V8_RESULT.json'))
            masks=np.load(io.BytesIO(archive.read('V8_MASKS.npz')))
        for win in d['windows']:
            i=win['index']
            dom=masks[win['dom_key']]
            def get(key):
                arm=win['arms'][key]
                occ=masks[arm['occ_key']]
                return [dom & ~occ,strict(dom,occ)],arm['graph']['observed']['C_W']
            old,orig=get('full')
            for pct in (50,25):
                for rep in range(3):
                    new,final=get(f'thin{pct}_r{rep}')
                    a,b,c=[],[],[]
                    for x,y in zip(old,new):
                        f,m,t=profile(x,x),profile(y,x),profile(y,y)
                        assert np.array_equal(f.sum(0),m.sum(0))
                        a.append(metrics(f));b.append(metrics(m));c.append(metrics(t))
                    before,mid,after=[q[1][1]-q[0][1] for q in (a,b,c)]
                    errors.extend([abs(before-orig),abs(after-final)])
                    delta=b[1][0]-a[1][0]
                    assert delta>=-1e-10
                    row=dict(site=site,window=i,pct=pct,rep=rep,span_before=a[1][0],span_paths=b[1][0],span_gain=delta,
                             strict_gap_change=b[1][1]-a[1][1],zero_gap_change=b[0][1]-a[0][1],
                             merge=mid-before,addition=after-mid,total=after-before)
                    possible=between(f)
                    linked=possible-between(m)
                    v=prev[site,i,pct,rep]
                    assert (linked>=0).all() and linked.sum()==2*int(v['pairs_linked']) and possible.sum()==2*int(v['pairs_possible'])
                    for name,mask in [('far',DIST>=10),('same',DIST==0)]:
                        n=int(possible[mask].sum()//2)
                        k=int(linked[mask].sum()//2)
                        row[name+'_n']=n
                        row[name+'_linked']=k
                        row[name]=k/n if n else None
                    rows.append(row)
    assert len(rows)==144 and max(errors)<1e-10
    write('V10_windows.csv',rows)
    print('V8 max error',max(errors))
    summary=[]
    for site in PINS:
        for pct in (50,25):
            for rep in range(3):
                group=[r for r in rows if (r['site'],r['pct'],r['rep'])==(site,pct,rep)]
                out=dict(site=site,pct=pct,rep=rep)
                for k in ('span_before','span_paths','span_gain','far','same','strict_gap_change','zero_gap_change','merge','addition','total'):
                    vals=np.array([r[k] for r in group if r[k] is not None])
                    out[k]=np.median(vals) if len(vals) else None
                    out[k+'_n']=len(vals)
                    out[k+'_pos']=sum(vals>1e-10)
                    out[k+'_neg']=sum(vals< -1e-10)
                summary.append(out)
                print(site,pct,rep,*[round(out[k],3) for k in ('span_gain','far','same','strict_gap_change','zero_gap_change','merge','addition','total')],out['far_n'],out['same_n'],out['merge_pos'],out['merge_neg'])
    write('V10_summary.csv',summary)
if __name__=='__main__':main()
