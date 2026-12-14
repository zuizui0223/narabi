"""V8 exact-source replay followed by prospectively frozen measurement sensitivity."""
import argparse, hashlib, json, os, pathlib as P, platform, subprocess, time, zipfile
import numpy as np
from pyproj import CRS, Transformer
from shapely.geometry import box
import ept_external as ept
import copc_external as copc
import copc_range_external as ranges

ROOT = P.Path(__file__).resolve().parents[2]
BASELINES = {
    'SERC': ('V6_SERC_SOURCE_RESULT.zip', '47bcb4b0799ee19a7eee7716e8e9d0f3852b1c2fc6bdaa68ef19163d19265e8a', '994ebd9ff8bbf7f3ab382ace3123e7360ba48c22bf49e97458ed4f64d500f529'),
    'SWALLOW': ('V6C_SWALLOW_SOURCE_RESULT.zip', 'f5fcac593d9085bd5009fc73cded7380c344644efe9a51e37f8bdcfc8af94675', 'cc7bdb4ed6514b4bad62d9f6a5ac3e84a8642a8494fd9e3ff87309d68ddcf831'),
}

def baseline(site):
    name, zsha, jsha = BASELINES[site]
    raw = (ROOT / 'results/archives' / name).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == zsha
    with zipfile.ZipFile(__import__('io').BytesIO(raw)) as z:
        assert z.testzip() is None
        members = [n for n in z.namelist() if n.endswith('_RESULT.json')]
        assert len(members) == 1
        jr = z.read(members[0])
    assert hashlib.sha256(jr).hexdigest() == jsha
    old = json.loads(jr)
    assert not old.get('stop') and len(old['windows']) == 12
    return old

def swallow(a):
    copc.START = time.monotonic()
    a.update(manifest=copc.MANIFEST, transfer_bytes=0, planned_points=0, tiles=[])
    lat, lon, _ = ept.SITES['SWALLOW']; utm = CRS.from_epsg(32617)
    e,n = Transformer.from_crs(4326,utm,always_xy=True).transform(lon,lat)
    q = box(*Transformer.from_crs(utm,4326,always_xy=True).transform_bounds(e-163,n-123,e+163,n+123,densify_pts=21))
    a.update(reference=[lat,lon],centre_utm=[e,n],bbox_wgs84=list(q.bounds),utm=utm.to_string())
    raw, rec = copc.get(copc.MANIFEST,a)
    a['manifest_receipt'] = rec
    assert rec['sha256'] == ranges.MANIFEST_HASH
    items = copc.select(json.loads(raw),q)
    assert [i for i,g,k,x in items] == ranges.IDS
    chunks=[]
    for i,g,k,x in items:
        uri=copc.asset_url(x['href']); t=dict(id=i,url=uri); a['tiles'].append(t)
        chunks.append(ranges.read_asset(uri,e,n,utm,a,t))
    v=np.concatenate(chunks)
    a['retained_points']=len(v)
    a['class_counts']={str(k):int((v[:,3]==k).sum()) for k in np.unique(v[:,3])}
    return v,e,n

def compare_source(site,a,old):
    b=old['audit']; checks=[]
    def eq(key,x,y):
        assert x==y, f'source replay mismatch: {key}'
        checks.append(key)
    for k in ('retained_points','class_counts','reference','centre_utm','utm'):
        eq(k,a[k],b[k])
    if site=='SERC':
        for k in ('metadata_sha256','planned_nodes','planned_points','transfer_bytes','nodes','hierarchy'):
            eq(k,a[k],b[k])
    else:
        for k in ('manifest_receipt','planned_points','transfer_bytes'):
            eq(k,a[k],b[k])
        eq('tile_count',len(a['tiles']),len(b['tiles']))
        for i,(x,y) in enumerate(zip(a['tiles'],b['tiles'])):
            for k in ('id','url','object_bytes','etag','ranges','planned_nodes','planned_points','header_points','query_points','accepted','range_count','range_bytes','vertical_basis'):
                eq(f'tile{i}.{k}',x[k],y[k])
            eq(f'tile{i}.crs_equivalent',CRS.from_wkt(x['crs']).equals(CRS.from_wkt(y['crs'])),True)
    return dict(pass_exact=True, checks=checks, scope='Archived source receipts/counts; normalized full-mask/metric replay is checked separately.')

def provenance():
    names=['measurement_external.py','measurement_sensitivity.py','halo_niche.py','cleared_connectivity.py','clearance_niche.py','metrics.py','ept_external.py','copc_external.py','copc_range_external.py','real_cloud.py','V8_PROTOCOL.md']
    import scipy, laspy, pyproj, shapely, requests
    from importlib.metadata import version
    return dict(commit=os.environ.get('GITHUB_SHA') or subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),python=platform.python_version(),versions={**{m.__name__:m.__version__ for m in (np,scipy,laspy,pyproj,shapely,requests)},'lazrs':version('lazrs')},code_sha256={n:hashlib.sha256((P.Path(__file__).parent/n).read_bytes()).hexdigest() for n in names})

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('site',choices=BASELINES); args=ap.parse_args()
    out=ROOT/'results/pointcloud_v8'/args.site; out.mkdir(parents=True,exist_ok=True)
    d=dict(site=args.site,status='running',provenance=provenance(),audit={},windows=[]); masks={}; failed=False
    def checkpoint(ans=None,new_masks=None):
        if ans is not None: d.update(ans)
        if new_masks is not None:
            masks.clear(); masks.update(new_masks)
        if masks:
            p=out/'V8_MASKS.npz'; temp=out/'V8_MASKS.checkpoint.npz'
            np.savez_compressed(temp,**masks); temp.replace(p)
            d['masks_file']=dict(name=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),entries=len(masks))
        q=out/'V8_RESULT.checkpoint.json'
        q.write_text(json.dumps(d,allow_nan=False,separators=(',',':'))+'\n')
        q.replace(out/'V8_RESULT.json')
    checkpoint()
    try:
        old=baseline(args.site)
        v,e,n=ept.acquire(args.site,d['audit']) if args.site=='SERC' else swallow(d['audit'])
        d['source_replay']=compare_source(args.site,d['audit'],old)
        checkpoint()
        print('V8_SOURCE '+json.dumps(dict(site=args.site,retained=len(v),source_match=True)),flush=True)
        from measurement_sensitivity import run_site
        ans,new_masks=run_site(v,e,n,args.site,old,checkpoint=checkpoint)
        d.update(ans); masks=new_masks; d['status']='complete'
    except Exception as ex:
        failed=True; d['status']='stop'; d['stop']=type(ex).__name__+': '+str(ex)
        d.pop('summary',None)
        print('V8_STOP '+args.site+' '+d['stop'],flush=True)
        import traceback; traceback.print_exc()
    finally:
        checkpoint()
    print('V8_RESULT '+args.site+' '+json.dumps({'stop':d.get('stop'),'summary':d.get('summary')},allow_nan=False),flush=True)
    if failed: raise SystemExit(1)
if __name__=='__main__': main()
