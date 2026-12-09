"""G6 source intake only. Public URLs, original checksums, no biological scoring."""
import hashlib,json,pathlib as P,requests,zipfile,io,csv,tarfile,re
from concurrent.futures import ThreadPoolExecutor
from bs4 import BeautifulSoup
out=P.Path("intake/g6");out.mkdir(parents=True,exist_ok=True)
def read(url):
    return requests.get(url,timeout=30,headers={"User-Agent":"narabi ecological research public data intake"})
def describe(name,b):
    a=dict(name=name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
    if name.lower().endswith((".csv",".txt",".tsv",".r",".md")):
        a["head"]=b[:2500].decode("utf-8",errors="replace")
    elif name.lower().endswith(".xlsx"):
        import openpyxl
        w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        a["sheets"]=[dict(name=s.title,rows=s.max_row,cols=s.max_column,first=[list(r[:25]) for r in s.iter_rows(min_row=1,max_row=min(4,s.max_row),values_only=True)]) for s in w]
    elif name.lower().endswith(".zip"):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            a["members"]=[dict(name=m.filename,bytes=m.file_size) for m in z.infolist()]
            a["small_tabular"]=[describe(m.filename,z.read(m)) for m in z.infolist() if m.filename.lower().endswith((".csv",".tsv",".txt",".r",".xlsx",".md")) and m.file_size<=10_000_000][:30]
    return a
def zenodo():
    r=read("https://zenodo.org/api/records/4588389");d=dict(source="Remes Australian forest observations",status=r.status_code)
    if r.status_code!=200:return d
    j=r.json();d.update(title=j["metadata"]["title"],license=j["metadata"].get("license"),doi=j.get("doi"),files=[])
    for f in j["files"]:
        a=dict(name=f["key"],size=f["size"],checksum=f["checksum"],url=f["links"]["self"])
        if f["size"]<=30_000_000:
            rr=read(a["url"]);a["status"]=rr.status_code
            if rr.status_code==200:
                b=rr.content;alg,digest=f["checksum"].split(":");assert hashlib.new(alg,b).hexdigest()==digest
                (out/P.Path(f["key"]).name).write_bytes(b)
                a["schema"]=describe(f["key"],b)
        d["files"].append(a)
    return d
def dryad(doi,key):
    import urllib.parse as U
    url="https://datadryad.org/dataset/doi%3A"+U.quote(doi,safe="")
    r=read(url);d=dict(source=key,doi=doi,status=r.status_code)
    if r.status_code!=200:return d
    soup=BeautifulSoup(r.content,"html.parser")
    links=[]
    for a in soup.find_all("a",href=True):
        u=a["href"];t=a.get_text(" ",strip=True)
        if re.search(r"(foraging|height|species.code|readme)",t,re.I) and ("download" in u.lower() or "files/" in u.lower()):
            links.append((t,U.urljoin(r.url,u)))
    d["links"]=links
    d["files"]=[]
    for label,u in links:
        if not re.search(r"\.(csv|xlsx|txt|zip|tsv)$",label,re.I):continue
        rr=read(u);a=dict(name=label,url=u,status=rr.status_code,bytes=len(rr.content))
        if rr.status_code==200 and "html" not in rr.headers.get("Content-Type","").lower():
            target=out/(key+"_"+P.Path(label).name);target.write_bytes(rr.content)
            a["schema"]=describe(label,rr.content)
        d["files"].append(a)
    return d
def uf():
    u="https://ufdc.ufl.edu/IR00010286/00001";r=read(u)
    d=dict(source="Florida winter foraging",url=r.url,status=r.status_code)
    if r.status_code==200:
        s=BeautifulSoup(r.content,"html.parser")
        d["links"]=[(a.get_text(" ",strip=True),a["href"]) for a in s.find_all("a",href=True) if re.search(r"\.(csv|xlsx|zip|txt|xls)(\?|$)|download",a["href"],re.I)]
    return d
def safe(x):
    try:return x()
    except Exception as e:return dict(source=x.__name__,error=str(e))
with ThreadPoolExecutor(4) as ex:
    results=list(ex.map(safe,[zenodo,lambda:dryad("10.5061/dryad.rr4xgxdd8","Amazon_Rutt"),lambda:dryad("10.5061/dryad.0k6djhb7h","Australian_flocks"),uf]))
(out/"RECEIPT.json").write_text(json.dumps(results,indent=2,default=str,ensure_ascii=False))
print("G6_INTAKE "+json.dumps(results,default=str,ensure_ascii=False))
