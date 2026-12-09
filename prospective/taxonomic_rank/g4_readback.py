"""Readback of saved G4 predictions; post-outcome diagnostic only, no refit."""
import hashlib,json,math,pathlib as P,collections as C,zipfile
from statistics import mean
ROOT=P.Path(__file__).resolve().parents[2];base=ROOT/"prospective/taxonomic_rank";p=ROOT/"results/archives/G4_RESULT.zip"
raw=p.read_bytes();assert hashlib.sha256(raw).hexdigest()=="ea6a15d9dcd8cbf95b9bb6dd05eb8053a3e4d8ac4917adee5a7c76d3aa530b71"
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    def get(n):
        files=[x for x in z.namelist() if x.rsplit("/",1)[-1]==n];assert len(files)==1
        return z.read(files[0])
    b=get("G4_RESULT.json");s=get("G4_SUMMARY.json");t=get("G4_TRAITS.json")
assert hashlib.sha256(b).hexdigest()=="fba1f6c7706959a445eee07f09f4563135758b3f8161c32eeed6f3688196545c"
d=json.loads(b);summary=json.loads(s);traits=json.loads(t)
assert d["protocol"]=="G4" and len(d["cohorts"])==4
checks=0;err=0.;nrows=0;out={}
def ck(a,b):
    global checks,err
    diff=abs(a-b);assert diff<1e-10,(a,b,diff);err=max(err,diff);checks+=1
def wavg(rows,fn):return sum(r["weight"]*fn(r) for r in rows)/sum(r["weight"] for r in rows)
def pair(r):return tuple(sorted((r["ga"],r["gb"])))
def sign(x):return (x>0)-(x<0)
for cohort,v in d["cohorts"].items():
    ck(v["audit"]["g1_rank"],summary["cohorts"][cohort]["audit"]["g1_rank"])
    for arm,a in v["arms"].items():
        for fold,x in a.get("fits",{}).items():
            if not x["scored"]:continue
            rows=x["ledger"];nrows+=len(rows);assert len(rows)==x["support"]["rows"]
            ck(sum(r["weight"] for r in rows),1)
            gr=C.defaultdict(list)
            for r in rows:
                assert r["ga"]!=r["gb"] and abs(r["y"])<=r["q"]+1e-10 and 0<=r["q"]<=1+1e-10
                assert all(-1<=v<=1 for v in r["pred"].values())
                gr[pair(r)].append(r)
            ck(len(gr),x["support"]["genus_pairs"])
            for g in gr.values():ck(sum(r["weight"] for r in g),1/len(gr))
            report={}
            for k,m in x["models"].items():
                if k=="incremental":
                    delta=lambda r:(r["y"]-r["pred"]["diet"])**2-(r["y"]-r["pred"]["combined"])**2
                    ck(wavg(rows,delta),m["improvement"])
                    ck(mean(wavg(g,delta)>0 for g in gr.values()),m["genus_pair_positive_fraction"])
                    continue
                base_mse=wavg(rows,lambda r:r["y"]**2);mse=wavg(rows,lambda r:(r["y"]-r["pred"][k])**2)
                delta=lambda r:r["y"]**2-(r["y"]-r["pred"][k])**2
                ck(base_mse,m["baseline_mse"]);ck(mse,m["mse"]);ck(base_mse-mse,m["improvement"])
                ck((base_mse-mse)/base_mse,m["relative_improvement"])
                ck(mean(wavg(g,delta)>0 for g in gr.values()),m["genus_pair_positive_fraction"])
                ck(wavg(rows,lambda r:r["q"]),m["non_tie_mass"])
                ck(.5+.5*wavg(rows,lambda r:sign(r["pred"][k])*r["y"])/wavg(rows,lambda r:r["q"]),m["direction_given_non_tie"])
                # A group can be indistinguishable at this sample count, or have non-ties
                # but zero mean signed direction in every observed panel.
                categories={"zero_non_tie":[],"non_tie_zero_direction":[],"informative_direction":[]}
                for gg,g in gr.items():
                    cat="zero_non_tie" if max(r["q"] for r in g)<=1e-12 else "non_tie_zero_direction" if max(abs(r["y"]) for r in g)<=1e-12 else "informative_direction"
                    categories[cat].append((gg,g))
                if fold=="strict_0.1":
                    detail={}
                    for cat,items in categories.items():
                        if not items:continue
                        sub=[r for _,g in items for r in g]
                        detail[cat]=dict(groups=len(items),rows=len(sub),weight=sum(r["weight"] for r in sub),mean_improvement=wavg(sub,delta),positive_groups=sum(wavg(g,delta)>0 for _,g in items),baseline_mse=wavg(sub,lambda r:r["y"]**2),mse=wavg(sub,lambda r:(r["y"]-r["pred"][k])**2))
                    ck(sum(x["groups"] for x in detail.values()),len(gr))
                    ck(sum(x["weight"]*x["mean_improvement"] for x in detail.values()),m["improvement"])
                    report[k]=detail
            if fold=="strict_0.1":out[cohort+"/"+arm]=report
for n,b0 in [("G4_RESULT.json",b),("G4_SUMMARY.json",s),("G4_TRAITS.json",t)]:(base/n).write_bytes(b0)
res=dict(status="verified",scope="post-outcome decomposition; no changes to frozen support, weights, gate or predictions",checks=checks,max_error=err,prediction_rows_checked=nrows,diagnostic=out)
(base/"G4_READBACK.json").write_text(json.dumps(res,indent=2,allow_nan=False)+"\n")
print("G4_READBACK "+json.dumps(res,allow_nan=False),flush=True)
