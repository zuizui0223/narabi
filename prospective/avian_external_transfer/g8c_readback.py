"""Independent scalar readback of G8C archived summary metrics. No fit or permutation replay."""
import collections as C,hashlib,itertools as I,json,math,pathlib as P,zipfile
ROOT=P.Path(__file__).resolve().parents[2]
BASE=ROOT/"prospective/avian_external_transfer/results"
BASE.mkdir(parents=True,exist_ok=True)
p=ROOT/"results/archives/G8C_RESULT.zip"
raw=p.read_bytes();assert hashlib.sha256(raw).hexdigest()=="5641acc6808a9b8114db5e026ac65078d1a4a206065a0b65b3a0e8abe6bd3287"
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    def read(n):
        ns=[x for x in z.namelist() if x.rsplit("/",1)[-1]==n];assert len(ns)==1
        return z.read(ns[0])
    result_bytes=read("G8C_RESULT.json");summary_bytes=read("G8C_SUMMARY.json")
assert hashlib.sha256(result_bytes).hexdigest()=="83a62cbf89e4d34e0dd4d2f9cb6f6b2e231e9f2eb8e2f0b4a9f045ded20696a7"
d=json.loads(result_bytes);sm=json.loads(summary_bytes)
assert len(d["source_rows"])==201 and len({r["species"] for r in d["source_rows"]})==103
assert C.Counter(r["status"] for r in d["source_rows"])=={"ok":188,"merged_n":11,"sd_with_n1":2}
H=["regeneration","mature","ash"];checks=0;err=0.;pair_rows=0;out={}
def ck(a,b):
    global checks,err
    e=abs(a-b);assert e<1e-9,(a,b,e)
    checks+=1;err=max(err,e)
def aggregate(c):
    p={h:{r["species"]:r for r in c if r["habitat"]==h} for h in H}
    rows=[];contexts=[];pairs=set();taxa=set()
    for a,b in I.combinations(H,2):
        ss=sorted(set(p[a])&set(p[b]));pp=list(I.combinations(ss,2))
        if not pp:continue
        vv=[]
        for t,u in pp:
            x=p[a][t]["mean"]-p[a][u]["mean"];y=p[b][t]["mean"]-p[b][u]["mean"]
            vv.append((.5 if abs(x*y)<=1e-12 else int(x*y>0),(abs(x)-abs(y))**2,abs(abs(x)-abs(y)),(x-y)**2,int(abs(x*y)<=1e-12)))
            pairs.add((t,u));taxa.update((t,u))
        contexts.append(dict(a=a,b=b,shared=len(ss),pairs=len(pp),metrics=[math.fsum(v[k] for v in vv)/len(vv) for k in range(5)]))
        rows.extend(vv)
    mean=[math.fsum(z["metrics"][k] for z in contexts)/len(contexts) for k in range(5)] if contexts else None
    return p,contexts,pairs,taxa,mean,len(rows)
for k,z in d["arms"].items():
    c=[]
    for r in d["source_rows"]:
        q=dict(r)
        if q["status"]=="merged_n" and z["merged"]:q.update(q["merged_interpretation"])
        elif q["status"]!="ok":continue
        if q["n"] is not None and q["n"]>=z["cut"] and q["sd"] is not None:c.append(q)
    if z["common"]:
        n=C.Counter(q["species"] for q in c);c=[q for q in c if n[q["species"]]==3]
    p0,ctx,pairs,taxa,mean,n=aggregate(c)
    ck(len(c),z["support"]["cells"]);ck(len(pairs),z["support"]["distinct_pairs"]);ck(len(taxa),z["support"]["taxa"]);ck(n,z["support"]["pairs"])
    for h in H:ck(len(p0[h]),z["support"]["habitat_counts"][h])
    gate=all(len(set(p0[a])&set(p0[b]))>=5 for a,b in I.combinations(H,2))
    assert z["scored"]==gate
    if not gate:continue
    pair_rows+=n
    assert c==z["cells"]
    for a,b in zip(mean,[z["rank"]["global"]["obs"],z["gap"]["1"]["obs"],z["gap_mae"],z["signed_gap"],z["tie"]]):ck(a,b)
    for a,b in zip(ctx,z["context"]):
        assert (a["a"],a["b"])==(b["a"],b["b"]);ck(a["shared"],b["shared"])
        for x,y in zip(a["metrics"],[b["rank"],b["gap"],b["gap_mae"],b["signed_gap"],b["tie"]]):ck(x,y)
    for inflation,r in z["gap"].items():ck(r["ratio"],r["obs"]/r["mean"])
    for label,rr in z["deletions"].items():
        for x in rr:
            cc=[q for q in c if q[label]!=x["omit"]];p1,ctx1,ps1,t1,v1,n1=aggregate(cc)
            if v1 is not None:
                ck(v1[0],x["rank"]);ck(v1[1],x["gap"]);ck(v1[2],x["gap_mae"])
            assert x["main_gate"]==all(len(set(p1[a])&set(p1[b]))>=5 for a,b in I.combinations(H,2))
    ck(sm[k]["rank"]["global"]["obs"],mean[0]);ck(sm[k]["gap"]["1"]["obs"],mean[1])
    out[k]=dict(rank=mean[0],gap_mse=mean[1],pairs=n)
assert abs(d["arms"]["primary"]["rank"]["global"]["obs"]-.750140056022409)<1e-12
(BASE/"G8C_RESULT.json").write_bytes(result_bytes);(BASE/"G8C_SUMMARY.json").write_bytes(summary_bytes)
r=dict(status="verified",checks=checks,max_error=err,scored_comparisons=pair_rows,arms=out,scope="Independent source-row reaggregation, metric rank/gap and deletion readback; no model fits or null simulation replay.")
(BASE/"G8C_READBACK.json").write_text(json.dumps(r,indent=2)+"\n")
print("G8C_READBACK "+json.dumps(r),flush=True)
