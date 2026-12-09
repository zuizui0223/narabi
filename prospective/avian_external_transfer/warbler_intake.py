"""Inspect independent warbler observation archive; no outcome scoring."""
import requests,pathlib as P,hashlib,json,zipfile,tarfile,io,re,csv
out=P.Path("intake/g6w");out.mkdir(parents=True,exist_ok=True)
def get(u):
    r=requests.get(u,timeout=40);r.raise_for_status();return r.content
def desc(n,b):
    v=dict(name=n,bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
    if n.lower().endswith((".csv",".tsv",".txt",".r",".rmd",".md")):v["head"]=b[:1800].decode("utf-8",errors="replace")
    return v
r=json.loads(get("https://zenodo.org/api/records/14925067"))
d=dict(title=r["metadata"]["title"],license=r["metadata"].get("license"),doi=r["doi"],files=[])
for f in r["files"]:
    v=dict(name=f["key"],size=f["size"],url=f["links"]["self"],checksum=f["checksum"])
    if f["size"]<=100_000_000:
        b=get(v["url"]);algo,digest=f["checksum"].split(":");assert hashlib.new(algo,b).hexdigest()==digest
        (out/P.Path(f["key"]).name).write_bytes(b);v["schema"]=desc(f["key"],b)
        if b[:2]==b"PK":
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                v["members"]=[dict(name=x.filename,bytes=x.file_size) for x in z.infolist()]
                v["schemas"]=[desc(x.filename,z.read(x)) for x in z.infolist() if re.search(r"forag|readme|metadata|species",x.filename,re.I) and x.filename.lower().endswith((".csv",".tsv",".txt",".r",".md",".rmd")) and x.file_size<10_000_000]
    d["files"].append(v)
(out/"RECEIPT.json").write_text(json.dumps(d,indent=2,ensure_ascii=False))
print("G6W_INTAKE "+json.dumps(d,ensure_ascii=False))
