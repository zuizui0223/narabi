import json, pathlib, urllib.request, zipfile, io, csv
root=pathlib.Path('intake'); root.mkdir(exist_ok=True)
def get(url):
    req=urllib.request.Request(url,headers={'User-Agent':'Research reproducibility intake (public repository)'})
    with urllib.request.urlopen(req,timeout=40) as r:
        return r.read()
def inspect(name,data):
    path=root/name
    path.parent.mkdir(parents=True,exist_ok=True); path.write_bytes(data)
    print('FILE',name,len(data),flush=True)
    suffix=path.suffix.lower()
    if suffix in ('.csv','.tsv','.txt','.r','.md'):
        print(data[:2200].decode('utf-8',errors='replace'),flush=True)
    elif suffix=='.xlsx':
        import openpyxl
        w=openpyxl.load_workbook(io.BytesIO(data),read_only=True,data_only=True)
        for s in w:
            print('SHEET',s.title,s.max_row,s.max_column,flush=True)
            for row in s.iter_rows(min_row=1,max_row=min(4,s.max_row),values_only=True):
                print(repr(row[:35]),flush=True)
    elif suffix=='.zip':
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            for entry in z.infolist():
                print('MEMBER',entry.filename,entry.file_size,flush=True)
                if not entry.is_dir() and pathlib.Path(entry.filename).suffix.lower() in ('.csv','.xlsx','.txt','.tsv','.r','.md'):
                    inspect(name+'_members/'+pathlib.Path(entry.filename).name,z.read(entry))
def figshare():
    d=json.loads(get('https://api.figshare.com/v2/articles/20360034'))
    print('FIGSHARE',d.get('title'),d.get('doi'),flush=True)
    for f in d['files']:
        print('METADATA',f,flush=True)
        if f['size']<30000000:
            try: inspect('figshare/'+f['name'],get(f['downloadUrl']))
            except Exception as e: print('FILE_ERROR',repr(e),flush=True)
def zenodo():
    d=json.loads(get('https://zenodo.org/api/records/5018280'))
    print('ZENODO',d.get('metadata',{}).get('title'),flush=True)
    for f in d['files']:
        print('METADATA',f,flush=True)
        if f['size']<30000000:
            try: inspect('zenodo/'+f['key'],get(f['links']['self']))
            except Exception as e: print('FILE_ERROR',repr(e),flush=True)
for fun in [figshare,zenodo]:
    try: fun()
    except Exception as e: print('SOURCE_ERROR',fun.__name__,repr(e),flush=True)
