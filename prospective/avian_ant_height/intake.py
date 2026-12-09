"""Source discovery only. Ordinary public downloads; stop on denied access."""
import requests,hashlib,json,pathlib,urllib.parse,re,zipfile,io
from bs4 import BeautifulSoup
from concurrent.futures import ThreadPoolExecutor
out=pathlib.Path("height_intake");out.mkdir(exist_ok=True)
def fetch(url):
 r=requests.get(url,timeout=18,headers={"User-Agent":"narabi ecological research public data intake"})
 return r
def save(r,folder,name,expected=None):
 name=pathlib.Path(name).name
 if r.status_code!=200: return {"url":r.url,"status":r.status_code,"bytes":len(r.content)}
 typ=r.headers.get("Content-Type","")
 if "html" in typ or len(r.content)==0: return {"url":r.url,"status":200,"type":typ,"error":"not file bytes"}
 if expected:
  algo,value=expected.split(":",1) if ":" in expected else ("sha256",expected)
  if hashlib.new(algo,r.content).hexdigest()!=value:return {"error":"checksum mismatch","name":name}
 folder.mkdir(exist_ok=True);(folder/name).write_bytes(r.content)
 return {"name":name,"url":r.url,"bytes":len(r.content),"sha256":hashlib.sha256(r.content).hexdigest(),"md5":hashlib.md5(r.content).hexdigest(),"type":typ}
def zenodo(key,id,names):
 d={"key":key,"record":id,"files":[]}
 r=fetch(f"https://zenodo.org/api/records/{id}");d["status"]=r.status_code
 if r.status_code!=200:return d
 j=r.json();d["title"]=j.get("metadata",{}).get("title");d["license"]=j.get("metadata",{}).get("license");d["listing"]=[{"name":f["key"],"size":f.get("size"),"checksum":f.get("checksum")} for f in j.get("files",[])]
 for f in j.get("files",[]):
  if any(re.search(n,f["key"],re.I) for n in names):
   if f.get("size",0)>10_000_000:continue
   d["files"].append(save(fetch(f["links"]["self"]),out/key,f["key"],f.get("checksum")))
 return d
def dryad(key,doi,names):
 d={"key":key,"doi":doi,"files":[]}
 base="https://datadryad.org"
 url=base+"/api/v2/datasets/doi%3A"+urllib.parse.quote(doi,safe="")
 r=fetch(url);d["api_status"]=r.status_code
 # Metadata discovery on the public API.
 if r.status_code==200:
  j=r.json();d["title"]=j.get("title");d["license"]=j.get("license");links=j.get("_links",{})
  d["related"]=links
  version=links.get("stash:version",{}).get("href")
  if version:
   v=fetch(urllib.parse.urljoin(base,version));d["version_status"]=v.status_code
   if v.status_code==200:
    vj=v.json();fl=vj.get("_links",{}).get("stash:files",{}).get("href")
    if fl:
     rr=fetch(urllib.parse.urljoin(base,fl));d["files_status"]=rr.status_code
     if rr.status_code==200:
      fs=rr.json().get("_embedded",{}).get("stash:files",[])
      d["listing"]=[{"path":f.get("path"),"size":f.get("size"),"links":f.get("_links",{}),"digest":f.get("digest"),"digestType":f.get("digestType")} for f in fs]
      for f in fs:
       if not any(re.search(n,f.get("path",""),re.I) for n in names):continue
       u=f.get("_links",{}).get("stash:download",{}).get("href")
       if not u:continue
       expected=(f["digestType"]+":"+f["digest"]) if f.get("digestType") and f.get("digest") else None
       d["files"].append(save(fetch(urllib.parse.urljoin(base,u)),out/key,f["path"],expected))
 # One ordinary landing-page download link attempt when API does not expose file bytes.
 if not any(f.get("sha256") for f in d["files"]):
  p=fetch(base+"/dataset/doi%3A"+urllib.parse.quote(doi,safe=""));d["landing_status"]=p.status_code
  if p.status_code==200:
   soup=BeautifulSoup(p.content,"html.parser")
   links=[]
   for a in soup.find_all("a",href=True):
    label=a.get_text(" ",strip=True)
    if any(re.search(n,label+" "+a["href"],re.I) for n in names):
     if "download" in a["href"].lower() or "files" in a["href"].lower():
      links.append([label,urllib.parse.urljoin(p.url,a["href"])])
   d["public_links"]=links
   for label,u in links:
    if not label or not any(re.search(n,label,re.I) for n in names):continue
    if not re.search(r"\.(csv|xlsx|zip|md|txt)",label,re.I):continue
    if u in [f.get("url") for f in d["files"]]:continue
    d["files"].append(save(fetch(u),out/key,label.strip()))
 return d
tasks=[
 ("hawaii",lambda:dryad("hawaii","10.6086/D1X675",[r"foraging.height\.xlsx",r"canopy\.xlsx"])),
 ("xing",lambda:dryad("xing","10.5061/dryad.12jm63z1g",[r"Xing_et_al\.csv",r"README\.txt"])),
 ("hoenle",lambda:zenodo("hoenle",7600168,[r"Ant_List",r"Ecuador.Plots",r"README",r"\.zip$"])),
 ("nectar",lambda:zenodo("nectar",10527420,[r"Diurnal_Nectarivores\.xlsx",r"Networkmatrix\.xlsx"])),
 ("hoenle_dryad",lambda:dryad("hoenle_dryad","10.5061/dryad.jsxksn0fc",[r"Ant_List\.csv",r"Ecuador.Plots\.csv",r"README\.md"]))
]
def task(t):
 try:return t[1]()
 except Exception as e:return {"key":t[0],"error":str(e)}
with ThreadPoolExecutor(max_workers=5) as ex: rec=list(ex.map(task,tasks))
(out/"RECEIPT.json").write_text(json.dumps(rec,indent=2,ensure_ascii=False,default=str))
print(json.dumps(rec,indent=2,ensure_ascii=False,default=str))
