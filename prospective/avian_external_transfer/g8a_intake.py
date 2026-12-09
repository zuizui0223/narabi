"""Resume G8 Australian source intake after metadata key failure; schema only."""
import hashlib,json,pathlib as P,requests,io,zipfile
from bs4 import BeautifulSoup
out=P.Path("intake/g8a");out.mkdir(parents=True,exist_ok=True)
query="Foraging behaviour of songbirds in woodlands and forests in eastern Australia"
r=requests.post("https://api.figshare.com/v2/articles/search",json={"search_for":query,"limit":25},timeout=25)
r.raise_for_status()
receipt={"query":query,"records":[]}
for x in r.json():
    if "foraging behaviour of songbirds" not in x.get("title","").lower():continue
    a=requests.get("https://api.figshare.com/v2/articles/"+str(x["id"]),timeout=25)
    a.raise_for_status();j=a.json()
    rec={k:j.get(k) for k in ("id","title","doi","license","url_public_html","description","references")}
    rec["files"]=[]
    for f in j.get("files",[]):
        d={k:f.get(k) for k in ("id","name","size","computed_md5","supplied_md5","downloadUrl","download_url")}
        u=f.get("downloadUrl") or f.get("download_url")
        if not u or f.get("size",0)>30_000_000:
            d["stop"]="no published URL or size exceeds limit";rec["files"].append(d);continue
        rr=requests.get(u,timeout=30)
        d.update(status=rr.status_code,bytes=len(rr.content),final_url=rr.url,type=rr.headers.get("Content-Type"))
        if rr.status_code==200 and "html" not in (d["type"] or "").lower():
            b=rr.content
            if f.get("computed_md5"):assert hashlib.md5(b).hexdigest()==f["computed_md5"]
            p=out/P.Path(f["name"]).name;p.write_bytes(b)
            d.update(sha256=hashlib.sha256(b).hexdigest(),file=p.name,magic=b[:8].hex())
            if b[:2]==b"PK":
                with zipfile.ZipFile(io.BytesIO(b)) as z:d["members"]=[{"name":a.filename,"size":a.file_size} for a in z.infolist()][:40]
        rec["files"].append(d)
    receipt["records"].append(rec)
(out/"RECEIPT.json").write_text(json.dumps(receipt,indent=2,ensure_ascii=False))
print("G8A_INTAKE "+json.dumps(receipt,ensure_ascii=False),flush=True)
