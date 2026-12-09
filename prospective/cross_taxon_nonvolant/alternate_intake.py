import urllib.request,json,pathlib,hashlib,zipfile,io
import openpyxl
root=pathlib.Path('intake');root.mkdir(exist_ok=True)
def get(url):
    with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Research reproducibility intake'}),timeout=50) as r:return r.read()
def inspect(p):
    if p.suffix.lower() in ('.csv','.txt','.tsv','.r','.md'):
        print('HEAD',p.name,p.read_bytes()[:2500].decode('utf-8',errors='replace'),flush=True)
    elif p.suffix.lower()=='.xlsx':
        w=openpyxl.load_workbook(p,read_only=True,data_only=True)
        for s in w:
            print('SHEET',p.name,s.title,s.max_row,s.max_column,flush=True)
            for row in s.iter_rows(min_row=1,max_row=min(3,s.max_row),values_only=True):print('ROW',repr(row[:40]),flush=True)
    elif p.suffix.lower()=='.zip':
        with zipfile.ZipFile(p) as z:
            for f in z.infolist():
                print('MEMBER',p.name,f.filename,f.file_size,flush=True)
                if f.is_dir() or f.file_size>20000000:continue
                q=p.parent/(p.stem+'_files')/pathlib.PurePosixPath(f.filename).name
                if q.suffix.lower() in ('.csv','.txt','.tsv','.xlsx','.r','.md'):
                    q.parent.mkdir(exist_ok=True);q.write_bytes(z.read(f));inspect(q)
for rid in ['4643701','4931699']:
    try:
        d=json.loads(get('https://zenodo.org/api/records/'+rid))
        print('RECORD',rid,d['metadata']['title'],d.get('doi'),flush=True)
        for f in d['files']:
            print('META',rid,json.dumps(f),flush=True)
            if f['size']>30000000:continue
            try:
                b=get(f['links']['self'])
                checksum=f.get('checksum','')
                if checksum.startswith('md5:'):assert hashlib.md5(b).hexdigest()==checksum[4:]
                p=root/rid/pathlib.PurePosixPath(f['key']).name;p.parent.mkdir(exist_ok=True)
                p.write_bytes(b);print('FILE',rid,p.name,len(b),hashlib.sha256(b).hexdigest(),flush=True);inspect(p)
            except Exception as e:print('FILE_ERROR',rid,repr(e),flush=True)
    except Exception as e:print('RECORD_ERROR',rid,repr(e),flush=True)
