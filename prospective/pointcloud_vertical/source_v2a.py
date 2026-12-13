"""V2A source census only, exact byte validation and workbook schema, no outcomes."""
import json,pathlib as P,hashlib,io,re,sys
from urllib.parse import quote,urlparse
import requests,xlrd,openpyxl
ROOT=P.Path(__file__).resolve().parents[2]
OUT=ROOT/"results/pointcloud_v2a";OUT.mkdir(parents=True,exist_ok=True)
S=requests.Session();S.headers["User-Agent"]="narabi open ecological research source audit"
CAP=20_000_000
def get(url):
    r=S.get(url,timeout=(10,25));r.raise_for_status();return r
def fetch(url,maxbytes=CAP):
    with S.get(url,stream=True,timeout=(10,25)) as r:
        r.raise_for_status();b=bytearray()
        for c in r.iter_content(1<<20):
            b.extend(c)
            if len(b)>maxbytes:raise ValueError("size cap")
    return bytes(b)
def norm(v):
    if isinstance(v,(str,int,float,bool)) or v is None:return v
    return str(v)
def schema(name,b):
    out=[]
    if name.lower().endswith(".xls"):
        w=xlrd.open_workbook(file_contents=b)
        for s in w.sheets():
            # header/sample only, not scored. Include full first 8 rows up to 180 columns, row types, and last rows.
            out.append(dict(sheet=s.name,rows=s.nrows,columns=s.ncols,head=[[norm(v) for v in s.row_values(i)[:180]] for i in range(min(8,s.nrows))],tail=[[norm(v) for v in s.row_values(i)[:12]] for i in range(max(0,s.nrows-2),s.nrows)],column_types=[dict(index=j,types={str(k):sum(s.cell_type(i,j)==k for i in range(s.nrows)) for k in sorted(set(s.col_types(j)))}) for j in range(s.ncols)]))
    elif name.lower().endswith(".xlsx"):
        w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        for s in w:
            out.append(dict(sheet=s.title,rows=s.max_row,columns=s.max_column,head=[[norm(v) for v in row] for row in s.iter_rows(min_row=1,max_row=min(8,s.max_row),max_col=min(s.max_column,180),values_only=True)]))
    elif name.lower().endswith((".csv",".tsv",".txt",".md")):out=[dict(head=b[:4000].decode("utf-8","replace"))]
    return out
def zenodo(rid,expected=None):
    d=dict(record=rid,files=[])
    try:
        j=get("https://zenodo.org/api/records/"+str(rid)).json()
        m=j["metadata"];d.update(title=m.get("title"),doi=j.get("doi"),license=m.get("license"),access=m.get("access_right"))
        if m.get("access_right") not in (None,"open"):d["stop"]="not open";return d
        for f in j.get("files",[]):
            name=f["key"];entry=dict(name=name,size=f.get("size"),checksum=f.get("checksum"),url=f["links"].get("self"));d["files"].append(entry)
            if expected and name!=expected[0]:continue
            if not re.search(r"\.(xls|xlsx|csv|tsv|txt|md)$",name,re.I) or f.get("size",CAP+1)>CAP:continue
            try:
                data=fetch(entry["url"]);alg,chk=entry["checksum"].split(":")
                if hashlib.new(alg,data).hexdigest()!=chk:raise ValueError("metadata checksum mismatch")
                if expected and hashlib.md5(data).hexdigest()!=expected[1]:raise ValueError("fixed original checksum mismatch")
                entry.update(bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),schema=schema(name,data))
                (OUT/(str(rid)+"_"+P.Path(name).name)).write_bytes(data)
            except Exception as e:entry["stop"]=str(e)
    except Exception as e:d["stop"]=str(e)
    return d
def dataverse():
    u="https://dataverse.nl/api/datasets/:persistentId/?persistentId=doi:10.34894/CHW0HB"
    d=dict(url=u,metadata_only=True,article_access="request")
    try:
        j=get(u).json()["data"]["latestVersion"];d["version"]=j.get("versionNumber");d["files"]=[dict(label=x.get("label"),restricted=x.get("restricted"),size=x.get("dataFile",{}).get("filesize"),id=x.get("dataFile",{}).get("id")) for x in j.get("files",[])]
    except Exception as e:d["stop"]=str(e)
    return d
def main():
    a=zenodo(4931699,("FITBeetleData_CzechRepublic_2007+2008.xls","83f740353530b8f88b05260813704eab"))
    b=zenodo(17052845);c=dataverse();d={"beetles":a,"aquatic_insects":b,"bat_lidar":c}
    (OUT/"V2A_RECEIPT.json").write_text(json.dumps(d,indent=2,default=str,allow_nan=False)+"\n")
    # Print source/schema details without the full abundance matrix.
    for k,z in d.items():
        v={kk:vv for kk,vv in z.items() if kk!="files"}
        v["files"]=[]
        for f in z.get("files",[]):
            e={kk:vv for kk,vv in f.items() if kk!="schema"}
            e["schema"]=[{kk:vv for kk,vv in s.items() if kk not in ("column_types","tail")} for s in f.get("schema",[])]
            v["files"].append(e)
        print("V2A "+k+" "+json.dumps(v,default=str,allow_nan=False),flush=True)
if __name__=="__main__":main()
