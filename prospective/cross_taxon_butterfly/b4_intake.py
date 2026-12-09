import urllib.request,json,pathlib,hashlib,zipfile,io,os,collections
import openpyxl
root=pathlib.Path('intake');root.mkdir(exist_ok=True)
def get(url):
    with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Research data reproducibility audit'}),timeout=60) as r:return r.read()
def inspect(p):
    if p.suffix.lower() in ('.csv','.tsv','.txt','.r','.md'):
        print('HEAD',p.name,p.read_bytes()[:4000].decode('utf-8',errors='replace'),flush=True)
    elif p.suffix.lower()=='.xlsx':
        w=openpyxl.load_workbook(p,read_only=True,data_only=True)
        for s in w:
            print('SHEET',p.name,s.title,s.max_row,s.max_column,flush=True)
            for r in s.iter_rows(min_row=1,max_row=min(4,s.max_row),values_only=True):print('ROW',repr(r[:35]),flush=True)
    elif p.suffix.lower()=='.zip':
        with zipfile.ZipFile(p) as z:
            for f in z.infolist():
                print('MEMBER',f.filename,f.file_size,flush=True)
                if f.is_dir() or f.file_size>50000000:continue
                q=p.parent/'members'/pathlib.PurePosixPath(f.filename).name
                if q.suffix.lower() in ('.csv','.txt','.tsv','.xlsx','.r','.md'):
                    q.parent.mkdir(exist_ok=True);q.write_bytes(z.read(f));inspect(q)
for rid in ('17039226','17294046'):
    try:
        d=json.loads(get('https://zenodo.org/api/records/'+rid))
        print('RECORD',rid,d['metadata']['title'],d.get('doi'),d['metadata'].get('license'),flush=True)
        for f in d['files']:
            print('META',rid,json.dumps(f),flush=True)
            if f['size']>50000000:continue
            try:
                p=root/rid/pathlib.PurePosixPath(f['key']).name;p.parent.mkdir(exist_ok=True)
                b=get(f['links']['self'])
                assert f['checksum']=='md5:'+hashlib.md5(b).hexdigest()
                p.write_bytes(b);print('FILE',rid,p.name,len(b),hashlib.sha256(b).hexdigest(),flush=True);inspect(p)
            except Exception as e:print('FILE_ERROR',rid,repr(e),flush=True)
    except Exception as e:print('RECORD_ERROR',rid,repr(e),flush=True)
