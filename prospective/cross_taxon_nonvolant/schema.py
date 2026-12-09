import json,pathlib,urllib.request,hashlib,collections,re
import openpyxl
root=pathlib.Path('intake')
def download(url,p,md5):
    p.parent.mkdir(parents=True,exist_ok=True)
    if not p.exists():
        with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Research reproducibility intake'}),timeout=60) as r: p.write_bytes(r.read())
    b=p.read_bytes()
    assert hashlib.md5(b).hexdigest()==md5,(str(p),hashlib.md5(b).hexdigest())
    print('SOURCE',p,len(b),hashlib.sha256(b).hexdigest(),flush=True)
def schema(w, names=None):
    for s in w:
        if names and s.title not in names:continue
        print('SHEET',s.title,s.max_row,s.max_column,flush=True)
        for i,r in enumerate(s.iter_rows(min_row=1,max_row=min(10,s.max_row),values_only=True)):
            if s.title=='Locations' and i>0: continue
            rr=[str(x)[:140] if x is not None else None for x in r]
            print('ROW',i+1,json.dumps(rr,ensure_ascii=False),flush=True)
def mammal():
    p=root/'zenodo/Haysom_etal_2021_Frontiers.xlsx'
    download('https://zenodo.org/api/records/5018280/files/Haysom_etal_2021_Frontiers.xlsx/content',p,'f163f22b39d04cc468d37050b4cf031f')
    w=openpyxl.load_workbook(p,read_only=True,data_only=True)
    schema(w,{'Rarefaction_Input','Ordination_Input','Taxa'})
    for name in ['Rarefaction_Input','Ordination_Input']:
        s=w[name]
        h=None; panels={}; missed=collections.Counter(); nrows=0
        for r in s.iter_rows(values_only=True):
            if h is None:
                if any(str(x).strip().lower()=='location' for x in r) and not (str(r[0]).lower()=='field_type'):
                    h=list(r); print('HEADER',name,json.dumps(h,default=str),flush=True)
                continue
            locix=next(i for i,x in enumerate(h) if str(x).strip().lower()=='location')
            loc=str(r[locix]).strip()
            if not re.search(r'[_-][TC]$',loc,re.I):
                missed[loc[:30]]+=1; continue
            meta={'location','disturbance','camera','stratum','camera number','strata','date','day','forest type','habitat','day number','camera id'}
            j=[i for i,x in enumerate(h) if i>locix and x is not None and str(x).strip().lower() not in meta]
            if name=='Ordination_Input': j=[i for i in j if i>=locix+4]
            if not all(x is None or isinstance(x,(float,int)) for x in [r[i] for i in j]):
                missed['NON_NUMERIC']+=1;continue
            v=panels.setdefault(loc,{'n':0,'counts':[0]*len(j),'meta':[r[i] for i in range(locix+1,min(j))]})
            v['n']+=1; nrows+=1
            for k,i in enumerate(j):
                if r[i] is not None: v['counts'][k]+=r[i]
        if h is not None and panels:
            print('PANEL_HEADER',name,json.dumps([h[i] for i in j],default=str),flush=True)
            print('PANEL_SUMMARY',name,json.dumps({'nrows':nrows,'locations':len(panels),'missed':dict(missed),'events':sum(sum(v['counts']) for v in panels.values())}),flush=True)
            for k,v in sorted(panels.items()):print('PANEL',name,k,json.dumps(v,default=str),flush=True)
        else: print('PANEL_STOP',name,'header_or_rows',h,dict(missed),flush=True)
def ant():
    p=root/'figshare/Lasmar et al. Ecology - Data.xlsx'
    download('https://ndownloader.figshare.com/files/38658011',p,'662b3b8ffe81db11dc869996fc23a3d5')
    w=openpyxl.load_workbook(p,read_only=True,data_only=True)
    schema(w)
for f in (mammal,ant):
    try:f()
    except Exception as e:print('SOURCE_ERROR',f.__name__,repr(e),flush=True)
