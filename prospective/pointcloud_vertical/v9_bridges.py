"""Post hoc V8 decomposition. Run from repository root with Python, NumPy and SciPy."""
from pathlib import Path
import io,zipfile,json,hashlib,csv,statistics as st
import numpy as np
from scipy import ndimage as nd
HERE=Path(__file__).resolve().parent
CORE=np.s_[4:24,4:24,1:11]
PINS={'SERC':'bcc2b84e1e7559dad3c2b9f9fc013d88295123605cebeb4bd98c3ac5e9fb88eb',
      'SWALLOW':'11385273e9e2b9533b0bac87f65a7db361219df60ea4cf43adc38aaefd3a34bb'}
def strict(d,o):
    # Grid spacing equals the clearance radius. Exactly six face neighbours matter.
    return nd.binary_erosion(d & ~o,structure=nd.generate_binary_structure(3,1))
def sizes(l):
    a=np.bincount(l[CORE].ravel())
    a[0]=0
    return a
def merge(old,new):
    assert not np.any(old & ~new)
    x=nd.label(old)[0]
    y=nd.label(new)[0]
    a,b=sizes(x),sizes(y)
    ids=np.flatnonzero(a)
    assert len(ids)>0
    parent=np.zeros(int(x.max())+1,int)
    parent[x[old]]=y[old]
    assert np.array_equal(parent[x[old]],y[old])
    groups=parent[ids]
    weights=a[ids]
    pooled=np.bincount(groups,weights=weights,minlength=len(b)).astype(int)
    assert pooled.sum()==a.sum() and np.all(pooled<=b)
    pairs=lambda n:n*(n-1)//2
    linked=int(pairs(pooled).sum()-pairs(a).sum())
    possible=int(pairs(a.sum())-pairs(a).sum())
    # Independent cross products among originally distinct components.
    assert linked==sum(int(v)*(int(pooled[g])-int(v)) for g,v in zip(groups,weights))//2
    assert 0<=linked<=possible
    gain=int(b.max()-a.max())
    joined=int(pooled.max()-a.max())
    assert 0<=joined<=gain
    return dict(old=int(a.sum()),after=int(b.sum()),largest_old=int(a.max()),largest_after=int(b.max()),
                merged_any=int(linked>0),pairs_linked=linked,pairs_possible=possible,
                linked_fraction=linked/possible if possible else None,
                largest_gain=gain,old_reconnection_gain=joined,extra_capacity=gain-joined)
def support(arm,mode):
    g=arm['graph']
    obs='C_L' in g['observed']
    ok=sum('C_L' in d for d in g['refs'][mode]['draws'])>=80
    assert (obs and ok)==(g['refs'][mode]['summary']['C_L']['contrast'] is not None)
    return 'pass' if obs and ok else 'null' if obs else 'observed' if ok else 'both'
def main():
    rows=[]
    for site,pin in PINS.items():
        p=Path('results/archives')/f'V8_{site}_RESULT.zip'
        assert hashlib.sha256(p.read_bytes()).hexdigest()==pin
        with zipfile.ZipFile(p) as z:
            data=json.loads(z.read('V8_RESULT.json'))
            masks=np.load(io.BytesIO(z.read('V8_MASKS.npz')))
        assert data['complete'] and len(data['windows'])==12
        for w in data['windows']:
            dom=masks[w['dom_key']]
            def get(key):
                a=w['arms'][key]
                m=strict(dom,masks[a['occ_key']])
                s=sizes(nd.label(m)[0])
                assert s.sum()==a['counts']['eligible2'] and s.max()==sum(a['graph']['profiles']['2']['L'])
                return m,a
            base,f=get('full')
            for rep in range(3):
                prev=base
                for pct in (50,25):
                    m,a=get(f'thin{pct}_r{rep}')
                    assert not (prev & ~m).any()
                    prev=m
                    row=dict(site=site,window=w['index'],pct=pct,rep=rep,**merge(base,m))
                    # Freeze the eligible mask outside the scored box at full density.
                    hybrid=base.copy()
                    hybrid[CORE]=m[CORE]
                    inner=merge(base,hybrid)
                    assert inner['pairs_linked']<=row['pairs_linked']
                    row['outside_required']=row['pairs_linked']-inner['pairs_linked']
                    row['outside_share']=row['outside_required']/row['pairs_linked'] if row['pairs_linked'] else None
                    for k in ('nested','strict_only'):
                        row[k+'_full']=support(f,k)
                        row[k+'_thin']=support(a,k)
                    rows.append(row)
    assert len(rows)==144
    with (HERE/'V9_windows.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    summaries=[]
    for site in PINS:
        for pct in (50,25):
            for rep in range(3):
                r=[x for x in rows if (x['site'],x['pct'],x['rep'])==(site,pct,rep)]
                total=lambda k:sum(x[k] for x in r)
                frac=[x['linked_fraction'] for x in r if x['pairs_possible']]
                counts=[]
                for k in ('nested','strict_only'):
                    old=[x[k+'_full'] for x in r]
                    new=[x[k+'_thin'] for x in r]
                    counts.append([old.count('null'),old.count('both'),old.count('observed'),sum(o!='pass' and n=='pass' for o,n in zip(old,new)),sum(o=='pass' and n!='pass' for o,n in zip(old,new))])
                ratio=total('old_reconnection_gain')/total('largest_gain')
                outside=st.median(x['outside_share'] for x in r if x['pairs_linked'])
                rec=dict(site=site,pct=pct,rep=rep,merged_windows=total('merged_any'),defined=len(frac),
                         median_linked=st.median(frac),median_outside_share=outside,
                         growth_cells=total('largest_gain'),old_growth_cells=total('old_reconnection_gain'),
                         old_growth_fraction=ratio)
                for name,c in zip(('nested','strict'),counts):
                    for key,value in zip(('null_only','both_missing','observed_only','gained','lost'),c):
                        rec[name+'_'+key]=value
                summaries.append(rec)
                print(site,pct,rep,round(ratio,4),round(outside,4))
    with (HERE/'V9_summary.csv').open('w',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=list(summaries[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(summaries)
if __name__=='__main__':main()
