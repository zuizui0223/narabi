"""Bounded public metadata/attachment intake; no ecological score."""
import json,pathlib as P,hashlib,re
from urllib.parse import quote,urljoin,urlparse
import requests
from bs4 import BeautifulSoup
ROOT=P.Path(__file__).resolve().parents[2];OUT=ROOT/"results/pointcloud_v4_sources";OUT.mkdir(parents=True,exist_ok=True)
S=requests.Session();S.headers["User-Agent"]="narabi public research archive audit"
CAP=10_000_000
def req(url):
    return S.get(url,timeout=(10,20))
def download(u,name):
    d=dict(url=u,name=name)
    try:
        with S.get(u,stream=True,timeout=(10,20)) as r:
            d.update(status=r.status_code,content_type=r.headers.get("Content-Type"))
            if r.status_code!=200 or "text/html" in (d["content_type"] or "").lower():return d
            b=bytearray()
            for x in r.iter_content(1<<20):
                b.extend(x)
                if len(b)>CAP:d["stop"]="size cap";return d
            d.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
            if name.lower().endswith((".txt",".csv",".tsv")):
                lines=b.decode("utf-8","replace").splitlines()
                d.update(rows=len(lines),header=lines[0] if lines else "")
            (OUT/P.Path(name).name).write_bytes(b)
    except Exception as e:d["stop"]=str(e)
    return d
def dryad():
    doi="10.5061/dryad.69p8cz905";u="https://datadryad.org/api/v2/datasets/"+quote("doi:"+doi,safe="")
    d=dict(doi=doi,files=[],api=u)
    try:
        r=req(u);d["api_status"]=r.status_code
        if r.status_code==200:
            links=r.json().get("_links",{});d["links"]=links
            v=links.get("stash:version",{}).get("href")
            if v:
                x=req(urljoin(u,v));d["version_status"]=x.status_code
                if x.status_code==200:
                    f=x.json().get("_links",{}).get("stash:files",{}).get("href")
                    if f:
                        y=req(urljoin(u,f));d["files_status"]=y.status_code
                        if y.status_code==200:
                            for z in y.json().get("_embedded",{}).get("stash:files",[]):
                                a=dict(path=z.get("path"),size=z.get("size"),links=z.get("_links"));d["files"].append(a)
                                url=z.get("_links",{}).get("stash:download",{}).get("href")
                                if url and a["path"] in ["iSSF.txt","Data_description_and_R_code.pdf"] and (a["size"] or 0)<CAP:a["download"]=download(urljoin(u,url),a["path"])
        page=req("https://datadryad.org/dataset/doi%3A"+quote(doi,safe=""));d["page_status"]=page.status_code
        if page.status_code==200:
            soup=BeautifulSoup(page.content,"html.parser");d["public_links"]=[]
            for a in soup.find_all("a",href=True):
                label=a.get_text(" ",strip=True);href=urljoin(page.url,a["href"])
                if label in ["iSSF.txt","Data_description_and_R_code.pdf"] and "download" in href:
                    d["public_links"].append(dict(label=label,href=href,receipt=download(href,label)))
    except Exception as e:d["stop"]=str(e)
    return d
def italy():
    u="https://www.sciencedirect.com/science/article/pii/S0378112726008807";d=dict(url=u,doi="10.1016/j.foreco.2026.124382",attachments=[])
    try:
        r=req(u);d["status"]=r.status_code
        if r.status_code==200:
            soup=BeautifulSoup(r.content,"html.parser")
            for a in soup.find_all("a",href=True):
                href=urljoin(r.url,a["href"]);label=a.get_text(" ",strip=True)
                if "mmc" in href and re.search(r"\.(xlsx?|csv|zip|docx?|pdf)(?:\?|$)",href,re.I):
                    name=P.Path(urlparse(href).path).name
                    if not any(q["url"]==href for q in d["attachments"]):d["attachments"].append(dict(url=href,label=label,receipt=download(href,name)))
    except Exception as e:d["stop"]=str(e)
    return d
def main():
    d={"bird_viewshed":dryad(),"beech_trophic":italy()}
    for k,v in d.items():print("V4_SOURCE "+k+" "+json.dumps(v,default=str),flush=True)
    (OUT/"RECEIPT.json").write_text(json.dumps(d,indent=2,default=str)+"\n")
if __name__=="__main__":main()
