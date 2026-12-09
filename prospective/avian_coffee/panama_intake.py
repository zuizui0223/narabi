import json,pathlib,requests,hashlib,re,urllib.parse
from bs4 import BeautifulSoup
from concurrent.futures import ThreadPoolExecutor
out=pathlib.Path("source_scout");out.mkdir(exist_ok=True)
def zen():
 r=requests.get("https://zenodo.org/api/records/5018190",timeout=20)
 d={"source":"Panama ants Leponce","status":r.status_code}
 if r.status_code!=200:return d
 j=r.json();d["title"]=j.get("metadata",{}).get("title");d["license"]=j.get("metadata",{}).get("license");d["files"]=[]
 for f in j.get("files",[]):
  v={k:f.get(k) for k in ("key","size","checksum","links")}
  if f.get("size",0)<=20000000:
   u=f["links"]["self"];rr=requests.get(u,timeout=30)
   v["status"]=rr.status_code;v["bytes"]=len(rr.content)
   if rr.status_code==200 and "html" not in rr.headers.get("Content-Type",""):
    a,b=f["checksum"].split(":");assert hashlib.new(a,rr.content).hexdigest()==b
    v["sha256"]=hashlib.sha256(rr.content).hexdigest()
    p=out/"ants";p.mkdir(exist_ok=True);(p/pathlib.Path(f["key"]).name).write_bytes(rr.content)
  d["files"].append(v)
 return d
def birds():
 u="https://datastorre.stir.ac.uk/handle/11667/107"
 r=requests.get(u,timeout=20);d={"source":"Panama birds Bradfer-Lawrence","status":r.status_code,"url":r.url}
 if r.status_code!=200:return d
 s=BeautifulSoup(r.content,"html.parser");d["title"]=s.title.get_text(strip=True) if s.title else None
 d["links"]=[]
 for a in s.find_all("a",href=True):
  h=a["href"]
  if re.search(r"bitstream|download|\.csv|\.xlsx|\.zip",h,re.I):
   d["links"].append({"label":a.get_text(" ",strip=True),"url":urllib.parse.urljoin(r.url,h)})
 (out/"bird_landing.html").write_bytes(r.content)
 return d
def safe(fn):
 try:return fn()
 except Exception as e:return {"source":fn.__name__,"error":str(e)}
with ThreadPoolExecutor(2) as ex:rr=list(ex.map(safe,[zen,birds]))
(out/"RECEIPT.json").write_text(json.dumps(rr,indent=2))
print("SCOUT "+json.dumps(rr))
