import urllib.request, pathlib, json, zipfile, io, hashlib, time
out=pathlib.Path('intake');out.mkdir(exist_ok=True)
def get(url):
    with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Research reproducibility intake'}),timeout=25) as r:return r.read()
def save_zip(label,url,required):
    try:
        b=get(url)
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            files=z.namelist()
            print('ZIP',label,url,len(b),hashlib.sha256(b).hexdigest(),files,flush=True)
            if not any(pathlib.PurePosixPath(x).name==required for x in files):return False
            p=out/label;p.mkdir(exist_ok=True)
            for f in files:
                if f.endswith(('.csv','.R','.r','.txt','.md')):
                    bb=z.read(f);(p/pathlib.PurePosixPath(f).name).write_bytes(bb)
                    if pathlib.PurePosixPath(f).name==required:
                        print('SOURCE',required,len(bb),hashlib.sha256(bb).hexdigest(),bb[:2200].decode('utf-8',errors='replace'),flush=True)
            return True
    except Exception as e: print('ERROR',label,url,repr(e),flush=True);return False
# Legacy public file links explicitly indexed by NDLI, not authenticated API requests.
for url in ['https://datadryad.org/stash/downloads/file_stream/2772319','https://datadryad.org/stash/downloads/file_stream/2772324']:
    if save_zip('leahy',url,'Leahy_etal_WFCA_Ant_Data.csv'):break
# Public dataset metadata only; discover canonical file links, no speculative authenticated downloads.
for doi in ['10.5061/dryad.59zw3r2fn','10.5061/dryad.9ghx3ffg3','10.5061/dryad.12jm63z1g']:
    try:
        d=json.loads(get('https://datadryad.org/api/v2/datasets/doi%3A'+doi.replace('/','%2F')))
        print('DATASET',doi,json.dumps(d.get('_links',{})),flush=True)
        v=d.get('_links',{}).get('stash:version',{}).get('href')
        if v:
            from urllib.parse import urljoin
            f=json.loads(get(urljoin('https://datadryad.org',v+'/files')))
            print('FILES',doi,json.dumps(f)[:12000],flush=True)
    except Exception as e:print('METADATA_ERROR',doi,repr(e),flush=True)
