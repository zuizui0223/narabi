"""Audit exact publication-associated Zenodo v2. No ecology score."""
import json,hashlib,pathlib as P,io,re
import pandas as pd
import requests
ROOT=P.Path(__file__).resolve().parents[2];OUT=ROOT/"results/pointcloud_v5b_final";OUT.mkdir(parents=True,exist_ok=True)
RID=4265167
EXPECTED={"Bats.csv":"8c5b8fa181096759996b77f2ae17bed8","Bats_Unconsolidated.csv":"0243272c2ca4a4029c8c7c37ec1a4c2c","Headers.txt":"3df46e61fa3ef867b1d729fd4e69f55c","Headers_Unconsolidated.txt":"fd043d09dd669edc49a422129a325ac3","Hourly_Models.R":"d76f967e701c3bda3359baf0e517c193"}
def main():
    d=dict(record=RID,article="10.7717/peerj.10591",files={},ecological_admitted=False)
    try:
        r=requests.get("https://zenodo.org/api/records/"+str(RID),timeout=(10,30));r.raise_for_status();j=r.json()
        d.update(title=j["metadata"].get("title"),doi=j.get("doi"),version=j["metadata"].get("version"),license=j["metadata"].get("license"))
        for f in j["files"]:
            name=f["key"]
            if name not in EXPECTED:continue
            q=dict(size=f["size"],checksum=f["checksum"]);d["files"][name]=q
            try:
                if f["size"]>5_000_000 or f["checksum"]!="md5:"+EXPECTED[name]:raise ValueError("manifest mismatch")
                r=requests.get(f["links"]["self"],timeout=(10,30));r.raise_for_status();b=r.content
                assert len(b)==f["size"] and hashlib.md5(b).hexdigest()==EXPECTED[name]
                q.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest());(OUT/name).write_bytes(b)
                if name.endswith(".csv"):
                    x=pd.read_csv(io.BytesIO(b));q.update(rows=len(x),columns=list(x),missing={k:int(v) for k,v in x.isna().sum().items()},context_values={k:x[k].dropna().astype(str).unique()[:25].tolist() for k in x if re.search(r"tower|site|strat|height|position|location|mic|date|effort|night",k,re.I)})
                elif name.startswith("Headers"):q["definitions"]=b.decode("utf-8","replace")
                else:q["context_lines"]=[l[:400] for l in b.decode("utf-8","replace").splitlines() if re.search(r"tower|height|latitude|longitude|effort|location|parar",l,re.I)][:40]
            except Exception as e:q["stop"]=str(e)
    except Exception as e:d["stop"]=str(e)
    print("V5B_FINAL "+json.dumps(d,default=str),flush=True)
    (OUT/"V5B_FINAL_RECEIPT.json").write_text(json.dumps(d,indent=2,default=str)+"\n")
if __name__=="__main__":main()
