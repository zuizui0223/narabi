"""Independent pure-Python score readback, without fitting any model."""
import hashlib,json,math,pathlib as P,collections as C,zipfile
ROOT=P.Path(__file__).resolve().parents[2];base=ROOT/"prospective/taxonomic_rank";p=ROOT/"results/archives/G5_RESULT.zip"
raw=p.read_bytes();assert hashlib.sha256(raw).hexdigest()=="ac7a69ca10a9baa8e50b6fea0972d58c945c09b1f2a1b5b87bc861abb52cbef7"
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    def get(n):
        names=[x for x in z.namelist() if x.rsplit("/",1)[-1]==n];assert len(names)==1
        return z.read(names[0])
    b=get("G5_RESULT.json");s=get("G5_SUMMARY.json")
assert hashlib.sha256(b).hexdigest()=="d3a35caaa6abe82ec0d7e5bf7bbd04a08d5a075076dc61914031ffdcbcd92298"
d=json.loads(b);summary=json.loads(s)
assert d["protocol"]=="G5" and len(d["cohorts"])==4
g4raw=(base/"G4_RESULT.json").read_bytes()
assert hashlib.sha256(g4raw).hexdigest()=="fba1f6c7706959a445eee07f09f4563135758b3f8161c32eeed6f3688196545c"
old=json.loads(g4raw)
checks=0;maxerr=0.;rows_checked=0;fits_checked=0
def ck(a,b):
    global checks,maxerr
    e=abs(a-b);assert e<1e-9,(a,b,e)
    checks+=1;maxerr=max(maxerr,e)
def gp(r):return tuple(sorted((r["ga"],r["gb"])))
def sp(r):return (r["a"],r["b"])
def unit(r):return r["unit"]
def grouped(rows,key):
    out=C.defaultdict(list)
    for r in rows:out[key(r)].append(r)
    return out
def weights(rows):
    g=grouped(rows,gp);out={}
    for v in g.values():
        pp=grouped(v,sp)
        for z in pp.values():
            total=sum(r["w_original"] for r in z)
            for r in z:out[id(r)]=r["w_original"]/total/len(pp)/len(g)
    return out
def meets(rows):
    return len({t for r in rows for t in (r["ga"],r["gb"])})>=10 and len({sp(r) for r in rows})>=30 and len({unit(r) for r in rows})>=3
def avg(rows,fun,w=None):
    if w is None:w=weights(rows)
    return sum(w[id(r)]*fun(r) for r in rows)
def probs(q,d):return (q*(1-d),1-q,q*d)
def logloss(t,p):return -sum(a*math.log(b) for a,b in zip(t,p))
def brier(t,p):return 1+sum(v*v for v in p)-2*sum(a*b for a,b in zip(t,p))
def sign(x):return int(x>0)-int(x<0)
for name,c in d["cohorts"].items():
    strict0=old["cohorts"][name]["arms"]["morph"].get("fits",{}).get("strict_0.1",{})
    if strict0.get("scored"):
        frozen={(r["panel"],r["a"],r["b"]):r for r in strict0["ledger"]}
    else:frozen=None
    for fold,x in c.get("fits",{}).items():
        if not x["scored"]:continue
        fits_checked+=1;rr=x["ledger"];rows_checked+=len(rr)
        assert len(rr)==x["support"]["rows"]
        assert len({(r["panel"],r["a"],r["b"]) for r in rr})==len(rr)
        w=weights(rr);ck(sum(w.values()),1)
        ls={k:{} for k in x["scores"]};bs={k:{} for k in ls};ql={k:{} for k in ls};dl={k:{} for k in ls};eb={k:{} for k in ls};qb={k:{} for k in ls};db={k:{} for k in ls};dirs={k:{} for k in ls}
        for r in rr:
            ck(r["weight"],w[id(r)]);assert r["ga"]!=r["gb"] and r["q"]>=0 and r["q"]<=1 and abs(r["y"])<=r["q"]+1e-10
            if frozen is not None:
                z=frozen[r["panel"],r["a"],r["b"]]
                ck(r["q"],z["q"]);ck(r["y"],z["y"]);ck(r["weight"],z["weight"])
            t=((r["q"]-r["y"])/2,1-r["q"],(r["q"]+r["y"])/2)
            assert min(t)>=-1e-12
            for a,b0 in zip(t,r["truth"]):ck(a,b0)
            qp=r["pred"];ck(qp["B0"][0],qp["Bd"][0]);ck(qp["Bq"][0],qp["Bqd"][0]);ck(qp["Bd"][1],qp["Bqd"][1]);ck(qp["Bd"][1],qp["Bqd_mid"][1]);ck(qp["B0"][1],.5);ck(qp["Bq"][1],.5)
            cond=t[2]/r["q"] if r["q"]>0 else .5
            for k,(q0,p0) in qp.items():
                assert 0<q0<1 and 0<p0<1
                pred=probs(q0,p0);ck(sum(pred),1)
                ll=logloss(t,pred);lq=logloss((1-r["q"],r["q"]),(1-q0,q0));ld=r["q"]*logloss((1-cond,cond),(1-p0,p0))
                ck(ll,lq+ld)
                ls[k][id(r)]=ll;bs[k][id(r)]=brier(t,pred);ql[k][id(r)]=lq;dl[k][id(r)]=ld
                eb[k][id(r)]=sum((a-b)**2 for a,b in zip(t,pred));qb[k][id(r)]=(1-r["q"])*q0*q0+r["q"]*(1-q0)**2;db[k][id(r)]=r["q"]*((1-cond)*p0*p0+cond*(1-p0)**2);dirs[k][id(r)]=sign(p0-.5)*r["y"]
        mass=avg(rr,lambda r:r["q"],w);ck(mass,x["mean_q"])
        for k,sc in x["scores"].items():
            for field,values,den in (("log",ls,1),("brier",bs,1),("excess_brier",eb,1),("q_log",ql,1),("q_brier",qb,1),("conditional_direction_log",dl,mass),("conditional_direction_brier",db,mass)):
                ck(avg(rr,lambda r:values[k][id(r)],w)/den,sc[field])
            ck(.5+.5*avg(rr,lambda r:dirs[k][id(r)],w)/mass,sc["expected_direction_given_non_tie"])
            ck(avg(rr,lambda r:r["pred"][k][0],w),sc["predicted_mean_q"])
        gr=grouped(rr,gp)
        for key,z in x["comparisons"].items():
            k,j=key.split("_vs_")
            diff=lambda r:ls[j][id(r)]-ls[k][id(r)]
            gain=avg(rr,diff,w);bg=avg(rr,lambda r:bs[j][id(r)]-bs[k][id(r)],w)
            ck(gain,z["log_gain"]);ck(bg,z["brier_gain"]);ck(gain/x["scores"][j]["log"],z["relative_log_gain"])
            gg={g:avg(v,diff) for g,v in gr.items()}
            ck(sum(v>1e-12 for v in gg.values()),z["genus_pairs_improved"]);ck(sum(v>1e-12 for v in gg.values())/len(gg),z["positive_fraction"])
            for row in z["genus_pair_ledger"]:ck(gg[tuple(row["genera"])],row["gain"])
            ds=[]
            for field,fn in (("leave_unit",lambda r,u:r["unit"]!=u),("leave_genus",lambda r,g:g not in (r["ga"],r["gb"]))):
                for v in z[field]:
                    sub=[r for r in rr if fn(r,v["omit"])]
                    if not meets(sub):assert v["gain"] is None
                    else:
                        val=avg(sub,diff);ck(val,v["gain"]);ds.append(val)
            if ds:ck(min(ds),z["minimum_supported_deletion"])
            else:assert z["minimum_supported_deletion"] is None
            robust=bool(gain>0 and z["positive_fraction"]>=.6 and ds and min(ds)>0)
            assert robust==z["log_robust"]
            if fold=="strict_0.1":
                positive=bool(robust and bg>0 and c["fits"]["genus_0.1"]["comparisons"][key]["log_gain"]>0)
                assert z["positive_gate"]==positive
        for k,z in summary["cohorts"][name]["fits"][fold]["scores"].items():ck(z["log"],x["scores"][k]["log"])
assert d["cohorts"]["P1"]["fits"]["strict_0.1"]["comparisons"]["Bqd_vs_B0"]["positive_gate"]
assert not d["cohorts"]["bat_capture"]["fits"]["strict_0.1"]["comparisons"]["Bqd_vs_B0"]["positive_gate"]
assert not d["cohorts"]["P1"]["fits"]["strict_0.1"]["comparisons"]["Bqd_vs_Bd"]["positive_gate"]
# No resampling or refitting in the readback. Original artifact retained.
(base/"G5_RESULT.json").write_bytes(b);(base/"G5_SUMMARY.json").write_bytes(s)
r=dict(status="verified",checks=checks,max_error=maxerr,prediction_rows_checked=rows_checked,scored_fits_checked=fits_checked,scope="independent scalar proper-score and weighting readback, original G4 input match, no model refit")
(base/"G5_READBACK.json").write_text(json.dumps(r,indent=2)+"\n")
print("G5_READBACK "+json.dumps(r),flush=True)
