"""Read the acquired ant workbook and download the exact public bird dataset link."""
import csv, hashlib, json, pathlib, requests, openpyxl
from bs4 import BeautifulSoup
from collections import Counter
out=pathlib.Path("panama");out.mkdir(exist_ok=True)
ant=pathlib.Path("source_scout/ants/AntData-20210623.xlsx")
assert hashlib.sha256(ant.read_bytes()).hexdigest()=="a8e42c5972a2ffd4239e9dbb5b8ecbbf9fad026f0f395dbfc13c2eb2166c3874"
w=openpyxl.load_workbook(ant,data_only=True,read_only=True)
meta={"ant":[]}
for s in w:
 rows=list(s.values)
 nonempty=[r for r in rows if any(x is not None for x in r)]
 meta["ant"].append({"sheet":s.title,"rows":s.max_row,"cols":s.max_column,"nonempty":len(nonempty),"first": [list(r[:45]) for r in nonempty[:5]]})
(out/"AntData-20210623.xlsx").write_bytes(ant.read_bytes())
html=pathlib.Path("source_scout/bird_landing.html").read_text(errors="replace")
soup=BeautifulSoup(html,"html.parser")
text=soup.get_text(" ",strip=True);meta["bird_landing"]=text[:12000]
url="https://datastorre.stir.ac.uk/bitstream/11667/107/3/Neotropical_Canopy_and_Understory_Bird_Assemblages-Dataset.csv"
r=requests.get(url,timeout=45);meta["bird_download"]={"status":r.status_code,"url":r.url,"type":r.headers.get("Content-Type"),"bytes":len(r.content)}
if r.status_code==200 and "html" not in r.headers.get("Content-Type","").lower():
 p=out/"birds.csv";p.write_bytes(r.content)
 meta["bird_download"]["sha256"]=hashlib.sha256(r.content).hexdigest()
 try: raw=r.content.decode("utf-8-sig")
 except UnicodeDecodeError: raw=r.content.decode("latin-1")
 rows=list(csv.reader(raw.splitlines()))
 meta["bird_download"].update({"rows":len(rows),"first":rows[:6],"width_counts":dict(Counter(map(len,rows)))})
(out/"SCHEMA.json").write_text(json.dumps(meta,default=str,ensure_ascii=False,indent=2))
print("PANAMA_SCHEMA "+json.dumps(meta,default=str,ensure_ascii=False))
