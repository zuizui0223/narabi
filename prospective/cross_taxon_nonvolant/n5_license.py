import urllib.request,json,pathlib,hashlib
def get(url):
    with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Research reproducibility metadata audit'}),timeout=25) as r:return r.read()
for url in ['https://api.figshare.com/v2/articles/26197238','https://zenodo.org/api/records/16912015','https://zenodo.org/api/records/16912014']:
    try:
        d=json.loads(get(url));m=d.get('metadata',{})
        print('LICENSE_META',json.dumps(dict(url=url,title=d.get('title',m.get('title')),license=d.get('license',m.get('license')),rights=m.get('rights'),description=d.get('description',m.get('description')),files=d.get('files'),access_right=m.get('access_right')),ensure_ascii=False),flush=True)
    except Exception as e:print('LICENSE_ERROR',url,repr(e),flush=True)
