"""Independently read back G9 archived predictions, without fitting models."""
import collections as C,hashlib,zipfile,json,pathlib as P,math,itertools as I
ROOT=P.Path(__file__).resolve().parents[2];BASE=ROOT/"prospective/avian_external_transfer/results"
raw=(ROOT/"results/archives/G9_RESULT.zip").read_bytes()
assert hashlib.sha256(raw).hexdigest()=="6f63deb79ded28aee972a4a9ff94197cfc4e920343890f9ff02ebc5d32b3ad70"
with zipfile.ZipFile(ROOT/"results/archives/G9_RESULT.zip") as z:
    assert z.testzip() is None
    result=z.read("G9_RESULT.json");summary=z.read("G9_SUMMARY.json")
assert hashlib.sha256(result).hexdigest()=="7a177e6b999e46990273412fbe6ab01e72adc28eb23a78435ee6303d439359ae"
d=json.loads(result);checks=0;err=0.;rows=0;pair_rows=0
def ck(a,b):
    global checks,err
    e=abs(a-b);assert e<1e-8*max(1,abs(a),abs(b)),(a,b,e);checks+=1;err=max(err,e)
def groups(rr,key):
    z=C.defaultdict(list)
    for r in rr:z[key(r)].append(r)
    return z
def sup(rr):return dict(events=len(rr),sites=len({r["site"] for r in rr}),species=len({r["species"] for r in rr}),cells=len({(r["site"],r["species"]) for r in rr}))
def gate(rr):
    s=sup(rr);return s["sites"]>=5 and s["species"]>=10 and s["cells"]>=20 and s["events"]>=100
def weights(rr):
    g=groups(rr,lambda r:r["site"]);w={}
    for ss in g.values():
        p=groups(ss,lambda r:r["species"])
        for v in p.values():
            for r in v:w[id(r)]=1/len(g)/len(p)/len(v)
    return w
def avg(rr,fun):
    w=weights(rr);return math.fsum(w[id(r)]*fun(r) for r in rr)
def rank(a,b):return .5 if abs(a*b)<=1e-12 else float(a*b>0)
for name,a in d["arms"].items():
    if not a["scored"]:continue
    rr=a["ledger"];rows+=len(rr);assert sup(rr)==a["support"]
    assert len(rr)==len({r["observation"] for r in rr})
    w=weights(rr)
    for r in rr:
        ck(r["weight"],w[id(r)]);assert r["donor_sites"]>=2 and r["donor_records"]>=5
    keys=a["scores"]
    for k,v in keys.items():
        e=lambda r:r["pred"][k]-r["h"]
        ck(avg(rr,lambda r:e(r)**2),v["mse"]);ck(avg(rr,lambda r:abs(e(r))),v["mae"])
        ck(avg(rr,lambda r:(e(r)/r["canopy"])**2),v["relative_mse"]);ck(avg(rr,e),v["bias"])
    for k,v in a["relative_refit"].items():
        e=lambda r:r["relative_pred"][k]-r["h"]/r["canopy"]
        ck(avg(rr,lambda r:e(r)**2),v["mse"]);ck(avg(rr,lambda r:abs(e(r))),v["mae"])
    for k,v in a["comparisons"].items():
        x,y=k.split("_vs_")
        dif=lambda r:(r["pred"][y]-r["h"])**2-(r["pred"][x]-r["h"])**2
        gain=avg(rr,dif);ck(gain,v["gain"]);ck(gain/keys[y]["mse"],v["relative_gain"])
        g=groups(rr,lambda r:r["site"]);sg={s:avg(z,dif) for s,z in g.items()}
        wins=sum(x>1e-12 for x in sg.values());ck(wins,v["site_wins"]);ck(wins/len(g),v["site_fraction"])
        for z in v["site_ledger"]:ck(z["gain"],sg[z["site"]])
        mins={}
        for label,ll in v["deletions"].items():
            vals=[]
            for z in ll:
                sub=[r for r in rr if r[label]!=z["omit"]];assert sup(sub)==z["support"]
                if gate(sub):
                    val=avg(sub,dif);ck(val,z["gain"]);vals.append(val)
                else:assert z["gain"] is None
            mins[label]=min(vals) if vals else None
            dest=v["minimum_"+label+"_deletion"]
            if dest is None:assert mins[label] is None
            else:ck(dest,mins[label])
        positive=bool(gate(rr) and gain>0 and wins/len(g)>=.6 and all(x is not None and x>0 for x in mins.values()))
        assert positive==v["positive_gate"]
    g=groups(rr,lambda r:r["site"]);pp=[];pairset=set();tax=set();ns=0
    for site,rows0 in g.items():
        sp=groups(rows0,lambda r:r["species"])
        if len(sp)<2:continue
        ns+=1
        for s,t in I.combinations(sorted(sp),2):
            pairset.add((s,t));tax.update((s,t))
            mean=lambda name,f:math.fsum(f(r) for r in sp[name])/len(sp[name])
            p=dict(site=site,a=s,b=t,obs_gap=mean(s,lambda r:r["h"])-mean(t,lambda r:r["h"]),relative_gap=mean(s,lambda r:r["h"]/r["canopy"])-mean(t,lambda r:r["h"]/r["canopy"]),pred_gap={k:mean(s,lambda r:r["pred"][k])-mean(t,lambda r:r["pred"][k]) for k in keys})
            pp.append(p)
    p=a["pair_forecast"];assert p["support"]==dict(sites=ns,pairs=len(pp),distinct_pairs=len(pairset),species=len(tax))
    if not pp:continue
    pair_rows+=len(pp)
    old={(r["site"],r["a"],r["b"]):r for r in p["ledger"]}
    for r in pp:
        z=old[r["site"],r["a"],r["b"]];ck(r["obs_gap"],z["obs_gap"]);ck(r["relative_gap"],z["relative_gap"])
        for k in keys:ck(r["pred_gap"][k],z["pred_gap"][k])
    gg=groups(pp,lambda r:r["site"])
    def avp(fn):return math.fsum(math.fsum(fn(r) for r in v)/len(v) for v in gg.values())/len(gg)
    ck(avp(lambda r:rank(r["obs_gap"],r["relative_gap"])),p["observed_metric_relative_rank"])
    for k,z in p["models"].items():
        ck(avp(lambda r:rank(r["obs_gap"],r["pred_gap"][k])),z["rank"])
        ck(avp(lambda r:abs(abs(r["obs_gap"])-abs(r["pred_gap"][k]))),z["gap_mae"])
        ck(avp(lambda r:abs(r["obs_gap"]-r["pred_gap"][k])),z["signed_gap_mae"])
assert d["arms"]["USA_primary"]["comparisons"]["R_vs_A"]["positive_gate"]
assert not d["arms"]["USA_primary"]["comparisons"]["R_vs_C1"]["positive_gate"]
assert not d["arms"]["Ecuador_primary"]["gate"]
BASE.mkdir(parents=True,exist_ok=True)
(BASE/"G9_RESULT.json").write_bytes(result);(BASE/"G9_SUMMARY.json").write_bytes(summary)
r=dict(status="verified",checks=checks,max_error=err,prediction_rows=rows,pair_rows=pair_rows,scope="Independent scalar score, weight, deletion and pair aggregation; no fit replay.")
(BASE/"G9_READBACK.json").write_text(json.dumps(r,indent=2)+"\n")
print("G9_READBACK "+json.dumps(r),flush=True)
