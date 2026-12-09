"""Independent scalar G7 arithmetic verification and post-outcome constant-Q audit.
No refit, no target labels used to estimate the fixed mathematical Qmax.
"""
import collections as C,hashlib,json,math,pathlib as P,zipfile
ROOT=P.Path(__file__).resolve().parents[2]
BASE=ROOT/"prospective/avian_external_transfer"
OUT=BASE/"results"
ARCH=ROOT/"results/archives/G7_RESULT.zip"
def sha(b):return hashlib.sha256(b).hexdigest()
raw=ARCH.read_bytes();assert sha(raw)=="6af272420da6f9802eb8f4613c095da4f8e5a293b30d448dbcc2f072419ce46e"
with zipfile.ZipFile(ARCH) as z:
    assert z.testzip() is None
    b=z.read("G7_RESULT.json");s=z.read("G7_SUMMARY.json")
assert sha(b)=="9d0f7e7e001baa1ba01b1bbd87eef78049183c0cdfe721a3c054ebdfacbabf5d"
d=json.loads(b);sm=json.loads(s)
def read(path,digest):
    x=path.read_bytes();assert sha(x)==digest;return json.loads(x)
g1=read(ROOT/"prospective/taxonomic_rank/G1_RESULT.json","2898f9454c40e8cd4c11c2ded5d779c3123f1770c602f2687da0c1275cbae3ee")
g5=read(ROOT/"prospective/taxonomic_rank/G5_RESULT.json","d3a35caaa6abe82ec0d7e5bf7bbd04a08d5a075076dc61914031ffdcbcd92298")
g6=read(OUT/"G6_RESULT.json","93ad108f3213fae06aa46c5d90d3edf10ab83fc1d0f01df89e053711e037bdc6")
checks=0;maxerr=0.;rowcount=0;armcount=0
def ck(a,b):
    global checks,maxerr
    e=abs(a-b);assert e<1e-9,(a,b,e);checks+=1;maxerr=max(maxerr,e)
def clip(p):return min(1-1e-6,max(1e-6,p))
def binpmf(p):
    p=clip(p);return [math.comb(5,k)*p**k*(1-p)**(5-k) for k in range(6)]
def hyper(n,h):
    return [math.comb(h,k)*math.comb(n-h,5-k)/math.comb(n,5) for k in range(6)]
def pairtruth(a,b):
    out=[0.,0.,0.]
    for n,h,m,k in zip(a["n"],a["upper"],b["n"],b["upper"]):
        for i,p in enumerate(hyper(n,h)):
            for j,q in enumerate(hyper(m,k)):
                out[(i>j)-(i<j)+1]+=p*q/len(a["n"])
    return out
def kern(a,b):
    lo=hi=0.
    for i,p in enumerate(binpmf(a)):
        for j,q in enumerate(binpmf(b)):
            if i<j:lo+=p*q
            if i>j:hi+=p*q
    return [clip(lo+hi),clip(hi/(lo+hi))]
def gp(r):return tuple(sorted((r["ga"],r["gb"])))
def sp(r):return (r["a"],r["b"])
def group(rows,fun):
    z=C.defaultdict(list)
    for r in rows:z[fun(r)].append(r)
    return z
def weights(rows):
    z=group(rows,gp);w={}
    for a in z.values():
        q=group(a,sp)
        for v in q.values():
            tot=sum(r["w"] for r in v)
            for r in v:w[id(r)]=r["w"]/tot/len(q)/len(z)
    return w
def avg(rows,fn,w=None):
    if w is None:w=weights(rows)
    return sum(w[id(r)]*fn(r) for r in rows)
def probs(q,d):return (q*(1-d),1-q,q*d)
def ll(t,p):return -sum(x*math.log(y) for x,y in zip(t,p))
def br(t,p):return 1+sum(x*x for x in p)-2*sum(x*y for x,y in zip(t,p))
def rowkey(r):return (r["panel"],r["a"],r["b"])
def sign(x):return int(x>0)-int(x<0)
def check_arm(name,a,counts,old,external,groupname):
    global rowcount,armcount
    rows=a["ledger"];rowcount+=len(rows);armcount+=1;w=weights(rows);ck(sum(w.values()),1)
    oldrows={rowkey(r):r for r in old["ledger"]}
    assert len(rows)==len(oldrows)
    for r in rows:
        ca,cb=counts[r["panel"],r["a"]],counts[r["panel"],r["b"]]
        t=pairtruth(ca,cb)
        for x,y in zip(t,r["truth"]):ck(x,y)
        ck(r["fa"],sum(h/n for h,n in zip(ca["upper"],ca["n"]))/len(ca["n"]))
        ck(r["fb"],sum(h/n for h,n in zip(cb["upper"],cb["n"]))/len(cb["n"]))
        ck(r["weight"],w[id(r)]);ck(r["weight"],oldrows[rowkey(r)]["weight"])
        for k,pr in oldrows[rowkey(r)]["pred"].items():
            for x,y in zip(pr,r["pred"][k]):ck(x,y)
        pa,pb=r["p_linear"];na,nb=r["p_nonlinear"];pbar=(pa+pb)/2
        for k,pr in (("L_joint",kern(pa,pb)),("N_joint",kern(na,nb)),("L_equal",[kern(pbar,pbar)[0],r["pred"]["Bd"][1]]),("L_sep",[kern(pa,pb)[0],r["pred"]["Bd"][1]]),("N_sep",[kern(na,nb)[0],r["pred"]["Bd"][1]])):
            for x,y in zip(pr,r["pred"][k]):ck(x,y)
        ck(r["oracle_observed_fraction_equal_q"],kern((r["fa"]+r["fb"])/2,(r["fa"]+r["fb"])/2)[0])
        ck(r["oracle_observed_fraction_sep_q"],kern(r["fa"],r["fb"])[0])
    qobs=avg(rows,lambda r:r["truth"][0]+r["truth"][2],w)
    losses={};briers={}
    for k,score in a["scores"].items():
        losses[k]={};briers[k]={};qll={};dll={}
        for r in rows:
            q,di=r["pred"][k];t=r["truth"];p=probs(q,di)
            assert all(v>0 for v in p)
            ck(sum(p),1)
            q0=t[0]+t[2];c=t[2]/q0 if q0>0 else .5
            losses[k][id(r)]=ll(t,p);briers[k][id(r)]=br(t,p)
            qll[id(r)]=ll((1-q0,q0),(1-q,q));dll[id(r)]=q0*ll((1-c,c),(1-di,di))
            ck(losses[k][id(r)],qll[id(r)]+dll[id(r)])
        for f,v,den in (("log",losses[k],1),("brier",briers[k],1),("q_log",qll,1),("direction_log",dll,qobs)):
            ck(avg(rows,lambda r:v[id(r)],w)/den,score[f])
    gp_groups=group(rows,gp)
    def meets(rr):
        return len({g for r in rr for g in (r["ga"],r["gb"])})>=10 and len({sp(r) for r in rr})>=30 and len({r["unit"] for r in rr})>=3 and (not external or len({r["site"] for r in rr})>=3)
    for key,c in a["comparisons"].items():
        k,j=key.split("_vs_")
        gain=lambda r:losses[j][id(r)]-losses[k][id(r)]
        gg=avg(rows,gain,w);bg=avg(rows,lambda r:briers[j][id(r)]-briers[k][id(r)],w)
        ck(gg,c["log_gain"]);ck(bg,c["brier_gain"])
        ggp={gp:avg(rr,gain) for gp,rr in gp_groups.items()}
        for v in c["genus_pair_ledger"]:ck(ggp[tuple(v["genera"])],v["gain"])
        frac=sum(v>1e-12 for v in ggp.values())/len(ggp);ck(frac,c["positive_fraction"])
        vs=[];vg=[]
        for field,arr,fn in (("site_deletions",vs,lambda r,k:r["site"]!=k),("genus_deletions",vg,lambda r,k:k not in (r["ga"],r["gb"]))):
            for v in c[field]:
                rr=[r for r in rows if fn(r,v["omit"])]
                if not meets(rr):assert v["gain"] is None
                else:
                    val=avg(rr,gain);ck(val,v["gain"]);arr.append(val)
        positive=bool(a["broad_support"] and gg>0 and bg>0 and frac>=.6 and vs and vg and min(vs+vg)>0)
        if name.startswith("P1/strict_"):
            positive=positive and d["P1"]["genus_"+name.split("_")[-1]]["comparisons"][key]["log_gain"]>0
        assert positive==c["gate"],(name,key)
    # Post-outcome diagnostic. Keep saved Bd conditional direction fixed for every model.
    qmax=1-math.comb(10,5)/4**5
    qe=avg(rows,lambda r:r["pred"]["L_equal"][0],w)
    qm=avg(rows,lambda r:r["pred"]["Bqd_mid"][0],w)
    constants={"Qmax":qmax,"mean_L_equal_prediction":qe,"mean_Bqd_mid_prediction":qm,"oracle_observed_mean":clip(qobs)}
    results={}
    for k,q in constants.items():
        fun=lambda r:ll(r["truth"],probs(q,r["pred"]["Bd"][1]))
        bf=lambda r:br(r["truth"],probs(q,r["pred"]["Bd"][1]))
        results[k]={"q":q,"log":avg(rows,fun,w),"brier":avg(rows,bf,w)}
    pairgain=lambda r:ll(r["truth"],probs(qmax,r["pred"]["Bd"][1]))-losses["L_equal"][id(r)]
    gp_gains=[avg(z,pairgain) for z in gp_groups.values()]
    results["L_equal_vs_Qmax"]={"gain":avg(rows,pairgain,w),"positive_fraction":sum(x>1e-12 for x in gp_gains)/len(gp_gains)}
    den=a["scores"]["Bd"]["log"]-a["scores"]["L_equal"]["log"]
    results["Qmax_fraction_of_L_equal_gain_vs_Bd"]=(a["scores"]["Bd"]["log"]-results["Qmax"]["log"])/den if den>0 else None
    return {"observed_q":qobs,"Bd_log":a["scores"]["Bd"]["log"],"L_equal_log":a["scores"]["L_equal"]["log"],"Bqd_mid_log":a["scores"]["Bqd_mid"]["log"],"constant_models":results,"scope":"Post-outcome descriptive only; Qmax fixed mathematically; averaged predictions transductive across held folds, oracle mean uses labels. Not a new prospective gate."}
pc={(r["panel"],r["taxon"]):r for r in g1["arms"]["P1_m5"]["counts"]}
audit={}
for k,a in d["P1"].items():audit["P1/"+k]=check_arm("P1/"+k,a,pc,g5["cohorts"]["P1"]["fits"][k],False,k)
for key,arms in d["external"].items():
    gc=g6["arms"][key];counts={(r["unit"],r["taxon"]):{"n":[r["n"]],"upper":[r["upper"]]} for r in gc["cell_ledger"]}
    for lam,a in arms.items():
        if not a.get("scored"):continue
        name=key+"/"+lam;audit[name]=check_arm(name,a,counts,gc["fits"][lam],True,key)
assert rowcount==4456 and armcount==20
OUT.mkdir(parents=True,exist_ok=True)
(OUT/"G7_RESULT.json").write_bytes(b);(OUT/"G7_SUMMARY.json").write_bytes(s)
res={"status":"verified","checks":checks,"max_error":maxerr,"rows":rowcount,"arms":armcount,"diagnostics":audit}
(OUT/"G7_READBACK.json").write_text(json.dumps(res,indent=2,allow_nan=False)+"\n")
print("G7_READBACK "+json.dumps({k:v for k,v in res.items() if k!="diagnostics"}))
for name in ("P1/strict_0.1","Ecuador_site_year_extremes/0.1"):
    print("G7_DIAGNOSTIC "+name+" "+json.dumps(audit[name],allow_nan=False))
