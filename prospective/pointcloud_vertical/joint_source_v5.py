"""V5B bounded public data receipt, no ecological pairing."""
import hashlib,json,pathlib as P,io,re
from urllib.parse import urljoin,urlparse
import pandas as pd,requests
from bs4 import BeautifulSoup
ROOT=P.Path(__file__).resolve().parents[2];OUT=ROOT/"results/pointcloud_v5b";OUT.mkdir(parents=True,exist_ok=True)
S=requests.Session();S.headers["User-Agent"]="narabi reproducible open archive audit"
BASE="https://data.ceda.ac.uk/neodc/forestscan/data/french_guiana/nourages/ALS-Nouragues-2019-PerPlot"
def bats():
    d=dict(record=4019867,files=[])
    try:
        r=S.get("https://zenodo.org/api/records/4019867",timeout=(10,30));r.raise_for_status();j=r.json()
        d.update(doi=j.get("doi"),title=j["metadata"].get("title"),license=j["metadata"].get("license"),access=j["metadata"].get("access_right"),version=j["metadata"].get("version"),links={k:v for k,v in j.get("links",{}).items() if "latest" in k})
        for f in j["files"]:
            name=f["key"];q=dict(name=name,size=f["size"],checksum=f["checksum"]);d["files"].append(q)
            if name not in ("Bats.csv","Hourly_Models.R") or f["size"]>5_000_000:continue
            try:
                r=S.get(f["links"]["self"],timeout=(10,30));r.raise_for_status();b=r.content
                alg,h=f["checksum"].split(":");assert len(b)==f["size"] and hashlib.new(alg,b).hexdigest()==h
                q.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest());(OUT/name).write_bytes(b)
                if name.endswith(".csv"):
                    x=pd.read_csv(io.BytesIO(b));q.update(rows=len(x),columns=list(x),types={k:str(v) for k,v in x.dtypes.items()},missing={k:int(v) for k,v in x.isna().sum().items()})
                    q["context_values"]={k:x[k].dropna().astype(str).unique()[:20].tolist() for k in x if re.search(r"tower|site|strat|height|position|location|mic|date|effort|night",k,re.I)}
                else:
                    lines=b.decode("utf-8","replace").splitlines();q["metadata_lines"]=[l[:400] for l in lines if re.search(r"tower|height|latitude|longitude|effort|location|parar",l,re.I)][:50]
            except Exception as e:q["stop"]=str(e)
    except Exception as e:d["stop"]=str(e)
    return d
def ceda():
    d=dict(base=BASE,dirs=[],files=[]);seen=set();queue=[(BASE,0)]
    while queue and len(seen)<13:
        u,depth=queue.pop(0)
        if u in seen:continue
        seen.add(u);q=dict(url=u,depth=depth);d["dirs"].append(q)
        try:
            r=S.get(u,timeout=(10,20));q["status"]=r.status_code
            if r.status_code!=200:continue
            soup=BeautifulSoup(r.content,"html.parser")
            for a in soup.find_all("a",href=True):
                href=urljoin(r.url.rstrip("/")+"/",a["href"]);label=a.get_text(" ",strip=True)
                p=urlparse(href);path=p.path
                if p.hostname!="data.ceda.ac.uk" or not path.startswith(urlparse(BASE).path.rstrip("/")+"/") or p.query or p.fragment:continue
                if re.search(r"\.(las|laz|txt|csv|xml|shp|zip|pdf|tif|prj|kml)$",path,re.I):d["files"].append(dict(name=path.split("/")[-1],url=href,label=label))
                elif depth<2 and href.rstrip("/")!=u.rstrip("/") and href not in seen and (path.endswith("/") or label.strip().endswith("/")):queue.append((href,depth+1))
        except Exception as e:q["stop"]=str(e)
    d["files"]=list({x["url"]:x for x in d["files"]}.values())
    d["n_files"]=len(d["files"]);d["n_clouds"]=sum(bool(re.search(r"\.la[sz]$",x["name"],re.I)) for x in d["files"])
    d["n_trajectory_candidates"]=sum(bool(re.search(r"traj|flight|sbet|\.txt$",x["name"],re.I)) for x in d["files"])
    return d
def main():
    d={"bats":bats(),"ceda":ceda(),"ecological_admitted":False}
    (OUT/"V5B_RECEIPT.json").write_text(json.dumps(d,indent=2,default=str)+"\n")
    print("V5B_BATS "+json.dumps(d["bats"],default=str),flush=True)
    c=d["ceda"];print("V5B_CEDA "+json.dumps({**{k:v for k,v in c.items() if k!="files"},"sample_files":c["files"][:15]},default=str),flush=True)
if __name__=="__main__":main()
