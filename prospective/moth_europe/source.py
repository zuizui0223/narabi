"""Retrieve the two exact publicly linked workbooks; schema audit only."""
import hashlib,json,pathlib,requests,openpyxl
out=pathlib.Path("m2source");out.mkdir(exist_ok=True)
base="https://static.cambridge.org/content/id/urn%3Acambridge.org%3Aid%3Aarticle%3AS0007485324000816/resource/name/"
meta=[]
for name in ("S0007485324000816sup002.xlsx","S0007485324000816sup003.xlsx"):
 r=requests.get(base+name,timeout=35)
 print("HTTP",r.status_code,len(r.content),r.headers.get("Content-Type"))
 r.raise_for_status()
 assert r.content.startswith(b"PK"),"not an XLSX"
 p=out/name;p.write_bytes(r.content)
 w=openpyxl.load_workbook(p,read_only=True,data_only=True)
 sheets=[]
 for s in w:
  rows=[]
  for i,row in enumerate(s.iter_rows(values_only=True)):
   if i>=5:break
   rows.append(list(row))
  sheets.append({"name":s.title,"nrow":s.max_row,"ncol":s.max_column,"first_rows":rows})
 meta.append({"name":name,"url":base+name,"sha256":hashlib.sha256(r.content).hexdigest(),"bytes":len(r.content),"sheets":sheets})
(out/"RECEIPT.json").write_text(json.dumps(meta,default=str,indent=2,ensure_ascii=False))
print(json.dumps(meta,default=str,indent=2,ensure_ascii=False))
