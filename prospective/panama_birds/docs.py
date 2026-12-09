"""Audit public original supplementary documentation; no ecological scoring."""
import requests, pathlib, json, hashlib, zipfile, io, re, urllib.parse, subprocess
from bs4 import BeautifulSoup
from concurrent.futures import ThreadPoolExecutor
out=pathlib.Path("bird_docs");out.mkdir(exist_ok=True)
urls={
"epmc_xml":"https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6010736/fullTextXML",
"epmc_supp":"https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6010736/supplementaryFiles",
"wiley_supp":"https://onlinelibrary.wiley.com/doi/suppl/10.1002/ece3.4086/supinfo/ece34086-sup-0001-SupInfo.pdf",
"thesis":"https://storre.stir.ac.uk/handle/1893/31214?mode=full",
"dataset":"https://datastorre.stir.ac.uk/handle/11667/107?mode=full"
}
def get(k,u):
 d={"key":k,"url":u}
 try:
  r=requests.get(u,timeout=30)
  d.update(status=r.status_code,final_url=r.url,bytes=len(r.content),type=r.headers.get("Content-Type"),sha256=hashlib.sha256(r.content).hexdigest())
  if r.status_code!=200:return d
  if r.content[:4]==b"%PDF":
   p=out/(k+".pdf");p.write_bytes(r.content);d["pdf"]=p.name
  elif r.content[:2]==b"PK":
   p=out/(k+".zip");p.write_bytes(r.content)
   with zipfile.ZipFile(io.BytesIO(r.content)) as z:
    d["members"]=z.namelist()
    for name in z.namelist():
     if name.lower().endswith(".pdf") and ("sup" in name.lower() or "s001" in name.lower()):
      raw=z.read(name)
      if raw[:4]==b"%PDF":(out/pathlib.Path(name).name).write_bytes(raw)
  else:
   p=out/(k+".html");p.write_bytes(r.content)
   s=BeautifulSoup(r.content,"html.parser")
   d["links"]=[{"label":a.get_text(" ",strip=True),"url":urllib.parse.urljoin(r.url,a["href"])} for a in s.find_all("a",href=True) if re.search(r"bitstream|download|\.pdf|\.csv|\.zip",a["href"],re.I)]
   d["supplement_links"]=[str(x)[:400] for x in s.find_all(["supplementary-material","media"])]
   if k=="thesis":
    links=[a for a in d["links"] if re.search(r"thesis.*\.pdf",a["url"],re.I)]
    if links:
     u2=links[0]["url"];rr=requests.get(u2,timeout=50)
     d["thesis_file"]={"url":u2,"status":rr.status_code,"bytes":len(rr.content),"sha256":hashlib.sha256(rr.content).hexdigest()}
     if rr.status_code==200 and rr.content[:4]==b"%PDF":(out/"thesis.pdf").write_bytes(rr.content)
 except Exception as e:d["error"]=str(e)
 return d
with ThreadPoolExecutor(max_workers=5) as ex: rec=list(ex.map(lambda kv:get(*kv),urls.items()))
for p in out.glob("*.pdf"):
 dest=p.with_suffix(".txt")
 subprocess.run(["pdftotext","-layout",str(p),str(dest)],check=False)
 if dest.exists():
  lines=dest.read_text(errors="replace").splitlines()
  matches=[]
  for i,l in enumerate(lines):
   if re.search(r"vertical distance|V Dist|five (?:forest )?(?:strata|layers|categories|bands)|ground to 3|forest stratum|emergent crowns|Table S2|species count for one survey",l,re.I):
    matches.append({"line":i+1,"context":"\n".join(lines[max(0,i-2):i+4])})
  rec.append({"pdf":p.name,"lines":len(lines),"matches":matches[:30]})
(out/"RECEIPT.json").write_text(json.dumps(rec,ensure_ascii=False,indent=2))
print("DOC_RECEIPT "+json.dumps(rec,ensure_ascii=False))
