"""Complete only the missing B2 arm; preserve all successful G1 outputs exactly."""
import hashlib,json,pathlib,zipfile
from g1 import b2,analyze,holm,receipts,OUT
p=pathlib.Path("intake/g1_original.zip");raw=p.read_bytes()
assert hashlib.sha256(raw).hexdigest()=="e4085e5fead5e6978a8f8acde94e1a6a62eaebbacc55cad6b05a8dfb994831f7"
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    names=[n for n in z.namelist() if n.rsplit("/",1)[-1]=="G1_RESULT.json"];assert len(names)==1
    b=z.read(names[0])
assert hashlib.sha256(b).hexdigest()=="b92e5b7c664aaa5b7a63db6b653181bd501d9caf2418696b00463452fc3161f3"
d=json.loads(b);assert set(d["errors"])=={"B2"} and d["errors"]["B2"].startswith("UnicodeDecodeError")
# All previous arm values except cross-dataset adjustment fields must remain identical.
old=json.loads(b)
c=b2()
for m in (5,10):
    k="B2_m"+str(m)
    d["arms"][k]=analyze(c,m,"standard",20261213+(m==10),.8905291 if m==5 else None,176 if m==5 else None)
    print("B2_COMPLETION "+json.dumps({k:v for k,v in d["arms"][k].items() if k not in ("counts","context_ledger","leave_unit")}),flush=True)
assert d["arms"]["B2_m5"]["scored"]
d["receipts"].update(receipts);d["errors"]={}
d["repair"]={"original_run":48294808701,"original_artifact":16280015422,"original_result_sha256":hashlib.sha256(b).hexdigest(),"cause":"B2 raw file is Latin-1; exact Git blob verified before decoding. No scored arm changed.","scope":"B2 only, all successful scores retained. Recompute only cross-dataset Holm families with B2 admitted.","B2_seed":20261213,"B2_min10_seed":20261214}
keys=[n+"_m5" for n in d["main_names"] if d["arms"].get(n+"_m5",{}).get("scored")]
adj=holm({k+"|"+n:v["p"] for k in keys for n,v in d["arms"][k]["references"].items()})
direct=holm({k:d["arms"][k]["within"]["direct_reference"]["p"] for k in keys if d["arms"][k]["direct_support"]})
d["admitted_main"]=keys
for k in keys:
    d["arms"][k]["main_holm"]={n:adj[k+"|"+n] for n in ("global","genus")}
    if k in direct:d["arms"][k]["direct_main_holm"]=direct[k]
ignore={"main_holm","direct_main_holm"}
for k,a in old["arms"].items():
    assert {x:y for x,y in a.items() if x not in ignore}=={x:y for x,y in d["arms"][k].items() if x not in ignore},k
d["repair"]["unchanged_existing_arms"]=len(old["arms"])
p=OUT/"G1_RESULT.json";p.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
s={**d,"arms":{k:{a:b for a,b in v.items() if a not in ("counts","context_ledger","leave_unit")} | {"leave_summary":[min((q["rank"] for q in v.get("leave_unit",[]) if q["scored"]),default=None),max((q["rank"] for q in v.get("leave_unit",[]) if q["scored"]),default=None)]} for k,v in d["arms"].items()}}
(OUT/"G1_SUMMARY.json").write_text(json.dumps(s,indent=2,allow_nan=False)+"\n")
print("G1_COMPLETE "+json.dumps({"repair":d["repair"],"main":{k:{x:v for x,v in d["arms"][k].items() if x in ("support","rank","genus_exact","residual","taxonomic_accounting","within","between","matched_context","references","main_holm","direct_main_holm","genus_movable_cells","non_tie","conditional_rank","readback")} for k in keys},"checks":sum(x.get("readback",{}).get("checks",0) for x in d["arms"].values())},allow_nan=False),flush=True)
print("G1_RESULT_SHA256 "+hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
