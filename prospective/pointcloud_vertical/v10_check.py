"""Direct endpoint enumeration with EDT, using saved V8 masks."""
import csv,io,zipfile,json
import numpy as np
from scipy import ndimage as nd
from v9_bridges import HERE
with (HERE/'V10_windows.csv').open() as f:
    rows=list(csv.DictReader(f))
for site in ['SERC','SWALLOW']:
    with zipfile.ZipFile(HERE.parents[1]/'results/archives'/f'V8_{site}_RESULT.zip') as z:
        data=json.loads(z.read('V8_RESULT.json'))
        masks=np.load(io.BytesIO(z.read('V8_MASKS.npz')))
    for w in data['windows']:
        def labels(key):
            comp=masks[w['dom_key']] & ~masks[w['arms'][key]['occ_key']]
            return nd.label(nd.distance_transform_edt(np.pad(comp,1))>1)[0][5:25,5:25,2:12]
        x=labels('full')
        take=x>0
        h=np.where(take)[2]*2+3
        a=x[take]
        i,j=np.triu_indices(len(a),1)
        diff=a[i]!=a[j]
        i,j=i[diff],j[diff]
        dz=abs(h[i]-h[j])
        for r in rows:
            if r['site']!=site or int(r['window'])!=w['index']:continue
            b=labels('thin'+r['pct']+'_r'+r['rep'])[take]
            assert b.min()>0
            for key,mask in [('far',dz>=10),('same',dz==0)]:
                assert mask.sum()==int(r[key+'_n'])
                assert (b[i[mask]]==b[j[mask]]).sum()==int(r[key+'_linked'])
            for lab,name in [(a,'span_before'),(b,'span_paths')]:
                value=sum(np.ptp(h[lab==k])*sum(lab==k) for k in np.unique(lab))/len(h)
                assert abs(value-float(r[name]))<1e-10
            assert abs(float(r['merge'])+float(r['addition'])-float(r['total']))<1e-10
print('Direct endpoint checks passed',len(rows))
