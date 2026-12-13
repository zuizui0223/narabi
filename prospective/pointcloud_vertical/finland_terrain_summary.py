"""Aggregate all six independent file receipts, no silent omission."""
import json,pathlib as P,sys
from finland_external import EXPECTED,KEYS,gate,stats
root=P.Path(sys.argv[1]);d={}
for path in root.rglob("V5D_FILE.json"):
    v=json.loads(path.read_text());assert v["name"] not in d;d[v["name"]]=v
assert set(d)==set(EXPECTED)
out=dict(files=d,summary={})
for arm in ("primary","half_m"):
    a=[v["arms"][arm] for v in d.values() if arm in v.get("arms",{}) and not v.get("stop")]
    s=dict(n=len(a),observed={k:stats(v["observed"].get(k) for v in a) for k in KEYS},refs={mode:{k:stats(v["refs"][mode][k]["contrast"] for v in a) for k in KEYS[1:]} for mode in ("nested","strict_only")})
    s["L_gate"]=all(gate(x["C_L"]) for x in s["refs"].values())
    if arm=="primary":
        s["raw"]={mode:stats(v["raw"][mode]["contrast"] for v in a) for mode in ("layer","both")};s["raw_both_gate"]=gate(s["raw"]["both"])
    out["summary"][arm]=s
print("V5D_SUMMARY "+json.dumps(out["summary"],allow_nan=False),flush=True)
p=P.Path("results/pointcloud_v5d_summary");p.mkdir(parents=True,exist_ok=True);(p/"V5D_RESULT.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
