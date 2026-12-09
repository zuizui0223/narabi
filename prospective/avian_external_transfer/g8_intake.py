"""G8 public source admission; no ecological outcome scoring or bypass of denied downloads."""
import hashlib,io,json,pathlib as P,re,urllib.parse as U,zipfile,requests
from bs4 import BeautifulSoup
from concurrent.futures import ThreadPoolExecutor
out=P.Path("intake/g8");out.mkdir(parents=True,exist_ok=True)
def get(u):
    return requests.get(u,timeout=25,headers={"User-Agent":"narabi ecological research source audit"})
def save(key,name,r):
    d=dict(url=r.url,status=r.status_code,bytes=len(r.content),type=r.headers.get("Content-Type"))
    if r.status_code==200 and ("html" not in (d["type"] or "").lower()) and r.content:
        p=out/(key+"_"+P.Path(name).name);p.write_bytes(r.content)
        d.update(file=p.name,sha256=hashlib.sha256(r.content).hexdigest(),magic=r.content[:8].hex())
        if r.content[:2]==b"PK":
            with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                d["members"]=[{"name":n.filename,"size":n.file_size} for n in z.infolist()][:50]
    return d
def aus():
    q="Foraging behaviour of songbirds in woodlands and forests in eastern Australia"
    r=requests.post("https://api.figshare.com/v2/articles/search",json={"search_for":q,"limit":25},timeout=25)
    d=dict(key="Australia_2020",figshare_status=r.status_code,records=[],files=[])
    if r.status_code==200:
        for x in r.json():
            if "foraging behaviour of songbirds" not in x.get("title","").lower():continue
            z=get("https://api.figshare.com/v2/articles/"+str(x["id"]))
            if z.status_code!=200:continue
            j=z.json();d["records"].append({k:j.get(k) for k in ("id","title","doi","license","url_public_html","files")})
            for f in j.get("files",[]):
                if f.get("size",0)<30_000_000:
                    rr=get(f["downloadUrl"]);a=save("aus",f["name"],rr)
                    if "sha256" in a and f.get("computed_md5"):
                        assert hashlib.md5(rr.content).hexdigest()==f["computed_md5"]
                    d["files"].append(a)
    u="https://www.tandfonline.com/doi/suppl/10.1080/01584197.2019.1644183"
    r=get(u);d["publisher"]={"status":r.status_code,"url":r.url,"links":[]}
    if r.status_code==200:
        soup=BeautifulSoup(r.content,"html.parser")
        for a in soup.find_all("a",href=True):
            h=a["href"];label=a.get_text(" ",strip=True)
            if re.search(r"suppl|supplement",label+" "+h,re.I) and re.search(r"\.(pdf|xlsx|csv|docx|zip)(\?|$)",h,re.I):
                v=U.urljoin(r.url,h);d["publisher"]["links"].append(v)
                if not any(z.get("url")==v for z in d["files"]):
                    d["files"].append(save("aus",U.urlparse(v).path.split("/")[-1],get(v)))
    return d
def colombia():
    u="https://revistas.ornitologiacolombiana.com/index.php/roc/article/view/53/50"
    r=get(u);d=dict(key="Colombia_2005",landing=r.url,status=r.status_code,files=[])
    if r.content[:4]==b"%PDF":d["files"].append(save("col","Lentijo_Kattan_2005.pdf",r));return d
    if r.status_code==200:
        s=BeautifulSoup(r.content,"html.parser")
        links=[]
        for a in s.find_all(["a","iframe"],href=True)+s.find_all("iframe",src=True):
            h=a.get("href") or a.get("src") or "";v=U.urljoin(r.url,h)
            if ("download" in v.lower() or v.lower().endswith(".pdf")) and v not in links:
                links.append(v)
        d["links"]=links[:10]
        for v in links[:3]:
            rr=get(v)
            if rr.content[:4]==b"%PDF":d["files"].append(save("col","Lentijo_Kattan_2005.pdf",rr))
    return d
def safe(f):
    try:return f()
    except Exception as e:return dict(key=f.__name__,error=str(e))
with ThreadPoolExecutor(2) as ex:results=list(ex.map(safe,[aus,colombia]))
(out/"RECEIPT.json").write_text(json.dumps(results,indent=2,ensure_ascii=False))
print("G8_INTAKE "+json.dumps(results,ensure_ascii=False))
