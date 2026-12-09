import urllib.request,json,pathlib,hashlib,zipfile
def get(url):
    with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Research reproducibility intake'}),timeout=45) as r:return r.read()
root=pathlib.Path('intake');root.mkdir(exist_ok=True)
d=json.loads(get('https://zenodo.org/api/records/4971653'))
print('METADATA',d['metadata']['title'],d.get('doi'),flush=True)
assert 'arthropod distribution' in d['metadata']['title'].lower()
for f in d['files']:
    print('FILE_META',json.dumps(f),flush=True)
    b=get(f['links']['self'])
    assert f['checksum']=='md5:'+hashlib.md5(b).hexdigest()
    p=root/pathlib.PurePosixPath(f['key']).name
    p.write_bytes(b)
    print('FILE_SHA',p.name,len(b),hashlib.sha256(b).hexdigest(),flush=True)
    if p.suffix.lower() in ('.csv','.tsv','.txt','.md'):
        print('HEAD',p.name,b[:(12000 if 'readme' in p.name.lower() else 4500)].decode('utf-8',errors='replace'),flush=True)
