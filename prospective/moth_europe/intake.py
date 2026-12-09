import hashlib, json, pathlib, re, urllib.parse, requests
from bs4 import BeautifulSoup
from concurrent.futures import ThreadPoolExecutor
out=pathlib.Path("intake")
out.mkdir(exist_ok=True)
article="https://www.cambridge.org/core/journals/bulletin-of-entomological-research/article/moth-fauna-is-more-diverse-in-the-understorey-than-in-the-canopy-in-a-european-forest/680BB63D9B84DF3810AAFCD78FE6180E"
sources={"europe":article, "cameroon":"https://onlinelibrary.wiley.com/doi/abs/10.1111/aje.12877", "ant2021":"https://datadryad.org/dataset/doi:10.5061/dryad.9ghx3ffg3"}
receipt={}
def get_page(k,u):
 try:
  r=requests.get(u,timeout=25)
  soup=BeautifulSoup(r.content,"html.parser")
  links=[]
  for a in soup.find_all("a",href=True):
   h=a["href"]; label=a.get_text(" ",strip=True)
   if re.search(r"(suppl|supinfo|sup-000|supp-|\.xlsx|\.csv|\.zip|/download/)", h+" "+label,re.I):
    links.append([label,urllib.parse.urljoin(r.url,h)])
  receipt[k]={"status":r.status_code,"url":r.url,"bytes":len(r.content),"links":links,"title":soup.title.get_text(strip=True) if soup.title else None}
  (out/(k+".html")).write_bytes(r.content)
 except Exception as e:receipt[k]={"error":str(e)}
with ThreadPoolExecutor(max_workers=3) as ex:list(ex.map(lambda kv:get_page(*kv),sources.items()))
print(json.dumps(receipt,indent=2,ensure_ascii=False))
# Follow only published links for supplementary materials; no authentication or access workaround.
files=[]
for label,u in receipt.get("europe",{}).get("links",[]):
 if not re.search(r"(supp|suppl)",label+" "+u,re.I):continue
 if not re.search(r"680BB63D9B84DF3810AAFCD78FE6180E|S0007485324000816|s0007485324000816|static.cambridge.org",u,re.I):continue
 if u in [f["url"] for f in files]:continue
 if not re.search(r"\.(xlsx|xls|csv|zip|docx|pdf)(\?|$)|supplementary",u,re.I):continue
 try:
  r=requests.get(u,timeout=25)
  meta={"url":u,"final_url":r.url,"status":r.status_code,"type":r.headers.get("Content-Type"),"bytes":len(r.content),"sha256":hashlib.sha256(r.content).hexdigest(),"disposition":r.headers.get("Content-Disposition"),"label":label}
  if r.status_code==200 and not ("text/html" in (meta["type"] or "")) and len(r.content)>100:
   suffix=".xlsx" if "spreadsheet" in (meta["type"] or "") else ".pdf" if r.content.startswith(b"%PDF") else ".bin"
   filename=f"europe_{len(files)}{suffix}"
   (out/filename).write_bytes(r.content);meta["file"]=filename
  files.append(meta)
 except Exception as e:files.append({"url":u,"error":str(e)})
receipt["downloads"]=files
(out/"RECEIPT.json").write_text(json.dumps(receipt,indent=2,ensure_ascii=False))
print(json.dumps(files,indent=2))
