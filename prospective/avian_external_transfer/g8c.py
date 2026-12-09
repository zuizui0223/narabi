"""G8C published appendix: literal extraction and exact matched metric rank/gap reference."""
import argparse,collections as C,hashlib,io,itertools as I,json,math,pathlib as P,re,zipfile
import numpy as np
import pdfplumber
ROOT=P.Path(__file__).resolve().parents[2];OUT=ROOT/"results/g8c";OUT.mkdir(parents=True,exist_ok=True)
N=4999;HABS=["regeneration","mature","ash"]
SOURCE="ceacc0b7a289046dc525388965537576d1835c7b0a33145ad62462ce66716260"
def read(path):
    raw=path.read_bytes()
    assert hashlib.sha256(raw).hexdigest()=="ef99d5875d451eaa98745136feae9d96c6ead0ed960fc10d2d33b7f3c8631481"
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None;b=z.read("col_Lentijo_Kattan_2005.pdf")
    assert hashlib.sha256(b).hexdigest()==SOURCE
    rows=[];fam=None
    with pdfplumber.open(io.BytesIO(b)) as doc:
        assert len(doc.pages)==11
        for ix in [8,9,10]:
            tables=doc.pages[ix].extract_tables();assert len(tables)==1
            table=tables[0];assert table[0][0]=="Especie" and len(table[0])==10
            for r in table[2:]:
                s=(r[0] or "").replace("\uf001","fi").replace("\uf002","fl").replace("\n"," ")
                if s.isupper():fam=s;continue
                assert " " in s and fam
                for j,hab in zip([2,4,6],HABS):
                    a,n=r[j],r[j+1]
                    if not a and not n:continue
                    assert a
                    status="ok";sd=None;alt=None
                    if not n:
                        m=re.fullmatch(r"([0-9.]+)\s*±\s*([0-9.]+)\s+([0-9]+)",a)
                        assert m,(s,a,n)
                        mu=float(m[1]);status="merged_n";alt=dict(sd=float(m[2]),n=int(m[3]));nn=None
                    else:
                        vals=a.split("±");mu=float(vals[0]);sd=float(vals[1]) if len(vals)==2 else None;nn=int(n)
                        if nn==1 and sd is not None:status="sd_with_n1"
                        if nn>1 and sd is None:status="missing_sd"
                    rows.append(dict(species=s,genus=s.split()[0],family=fam,guild=(r[1] or "").replace("\n",""),habitat=hab,mean=mu,sd=sd,n=nn,status=status,merged_interpretation=alt,raw_mean_sd=a,raw_n=n,page=ix+51))
    assert len(rows)==201 and len({r["species"] for r in rows})==103
    assert len({(r["species"],r["habitat"]) for r in rows})==len(rows)
    assert C.Counter(r["status"] for r in rows)=={"ok":188,"merged_n":11,"sd_with_n1":2}
    return rows
def build(rows,cut,merged=False,common=False):
    cells=[]
    for r in rows:
        r=dict(r)
        if r["status"]=="merged_n" and merged:r.update(r["merged_interpretation"])
        elif r["status"]!="ok":continue
        if r["n"] is None or r["n"]<cut or r["sd"] is None:continue
        assert r["mean"]>=0 and r["sd"]>=0
        cells.append(r)
    if common:
        by=C.Counter(r["species"] for r in cells);cells=[r for r in cells if by[r["species"]]==3]
    return cells
def index(cells):
    by=C.defaultdict(dict)
    for i,r in enumerate(cells):by[r["habitat"]][r["species"]]=i
    comp=[];support=[];ix=[];w=[];pairset=set();tax=set()
    for a,b in I.combinations(HABS,2):
        ss=sorted(set(by[a])&set(by[b]));p=list(I.combinations(ss,2))
        support.append(dict(a=a,b=b,shared=len(ss),pairs=len(p)))
        if not p:continue
        start=len(ix)
        for s,t in p:
            ix.append((by[a][s],by[a][t],by[b][s],by[b][t]));pairset.add((s,t));tax.update((s,t))
        comp.append(dict(a=a,b=b,start=start,end=len(ix),shared=len(ss)))
    for c in comp:w.extend([1/len(comp)/(c["end"]-c["start"])]*(c["end"]-c["start"]))
    return np.array(ix,dtype=int).reshape(-1,4),np.asarray(w),comp,dict(cells=len(cells),habitat_counts={h:len(by[h]) for h in HABS},comparisons=support,pairs=len(ix),distinct_pairs=len(pairset),taxa=len(tax))
def gate(s):return all(v["shared"]>=5 for v in s["comparisons"])
def stats(y,ix,w):
    a=y[...,ix[:,0]]-y[...,ix[:,1]];b=y[...,ix[:,2]]-y[...,ix[:,3]];z=a*b
    return (np.sum(np.where(np.abs(z)<=1e-12,.5,z>0)*w,axis=-1),np.sum((np.abs(a)-np.abs(b))**2*w,axis=-1),np.sum(np.abs(np.abs(a)-np.abs(b))*w,axis=-1),np.sum((a-b)**2*w,axis=-1),np.sum((np.abs(z)<=1e-12)*w,axis=-1))
def ref(o,v):
    return dict(obs=float(o),mean=float(v.mean()),p=float((1+np.sum(v>=o-1e-12))/(len(v)+1)),central95=np.quantile(v,[.025,.975]).tolist())
def holm(d):
    ans={};last=0
    for i,k in enumerate(sorted(d,key=d.get)):
        last=max(last,min(1,(len(d)-i)*d[k]));ans[k]=last
    return ans
def fit(rows,cut,merged,common,seed):
    c=build(rows,cut,merged,common);ix,w,co,sup=index(c)
    out=dict(cut=cut,merged=merged,common=common,support=sup,scored=gate(sup))
    if not gate(sup):return out
    y=np.array([r["mean"] for r in c]);v=np.array([r["sd"]**2/r["n"]+.25**2 for r in c]);o,g,ga,signed,tie=stats(y,ix,w)
    rng=np.random.default_rng(seed);refs={}
    for label in ("global","family","genus"):
        gr=C.defaultdict(list)
        for i,r in enumerate(c):gr[r["habitat"] if label=="global" else (r["habitat"],r[label])].append(i)
        perm=np.tile(y,(N,1))
        for ids in gr.values():
            if len(ids)>1:perm[:,ids]=y[np.asarray(ids)[np.argsort(rng.random((N,len(ids))),axis=1)]]
        refs[label]=ref(o,stats(perm,ix,w)[0]);refs[label]["movable_cells"]=sum(len(ids) for ids in gr.values() if len(ids)>1)
    ss=sorted({r["species"] for r in c})
    X=np.array([[int(r["species"]==s) for s in ss]+[int(r["habitat"]==h) for h in HABS] for r in c],float)
    beta=np.linalg.lstsq(X/np.sqrt(v)[:,None],y/np.sqrt(v),rcond=None)[0];mu=X@beta
    res=float(np.max(np.abs(X.T@((y-mu)/v))));assert res<1e-8
    gap={}
    for inflation in (1,2,4):
        sim=mu+np.sqrt(inflation*v)*rng.normal(size=(N,len(c)))
        q=ref(g,stats(sim,ix,w)[1]);q["ratio"]=q["obs"]/q["mean"];gap[str(inflation)]=q
    context=[]
    for z in co:
        j=ix[z["start"]:z["end"]];ww=np.ones(len(j))/len(j)
        a,b,d,e,t=stats(y,j,ww)
        context.append({k:z[k] for k in ("a","b","shared")}|dict(rank=float(a),gap=float(b),gap_mae=float(d),signed_gap=float(e),tie=float(t)))
    # Independent scalar pair-count/score verification.
    vals=np.zeros(5)
    for (a,b,d,e),ww in zip(ix,w):
        p=c[a]["mean"]-c[b]["mean"];q=c[d]["mean"]-c[e]["mean"];z=p*q
        vals+=ww*np.array([.5 if abs(z)<=1e-12 else int(z>0),(abs(p)-abs(q))**2,abs(abs(p)-abs(q)),(p-q)**2,int(abs(z)<=1e-12)])
    err=float(np.max(np.abs(vals-np.array([o,g,ga,signed,tie]))));assert err<1e-10
    diag={}
    for label in ("genus","family"):
        m=np.array([c[a][label]==c[b][label] for a,b,d,e in ix])
        diag[label]={}
        for key,mm in (("same",m),("different",~m)):
            if mm.any():
                a,b,_,_,_=stats(y,ix[mm],w[mm]/w[mm].sum())
                diag[label][key]=dict(rank=float(a),gap=float(b),comparisons=int(mm.sum()),weight=float(w[mm].sum()),distinct_pairs=len({(c[i]["species"],c[j]["species"]) for i,j,_,_ in ix[mm]}))
    deletions={}
    for label in ("species","family","habitat"):
        d=[]
        for omit in sorted({r[label] for r in c}):
            sub=[r for r in c if r[label]!=omit];ii,ww,_,s=index(sub)
            a=dict(omit=omit,support=s,main_gate=gate(s))
            if len(ii):
                x,z,h,_,_=stats(np.array([r["mean"] for r in sub]),ii,ww);a.update(rank=float(x),gap=float(z),gap_mae=float(h))
            d.append(a)
        deletions[label]=d
    out.update(rank=refs,gap=gap,holm=holm(dict(rank=refs["global"]["p"],family=refs["family"]["p"],gap=gap["1"]["p"])),gap_mae=float(ga),signed_gap=float(signed),tie=float(tie),context=context,diagnostics=diag,deletions=deletions,readback=dict(checks=len(ix)*5,max_error=err,wls_residual=res),cells=c)
    return out
def main():
    p=argparse.ArgumentParser();p.add_argument("source",type=P.Path);args=p.parse_args();rows=read(args.source)
    cfg=[("primary",5,False,False),("min3",3,False,False),("min10",10,False,False),("merged_sensitivity",5,True,False),("all_three",5,False,True)]
    arms={k:fit(rows,cut,m,c,20261209+i) for i,(k,cut,m,c) in enumerate(cfg)}
    assert [x["shared"] for x in arms["primary"]["support"]["comparisons"]]==[10,18,8]
    d=dict(protocol="G8C",source_sha256=SOURCE,census=dict(species=103,cells=len(rows),status=dict(C.Counter(r["status"] for r in rows))),source_rows=rows,arms=arms)
    p=OUT/"G8C_RESULT.json";p.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
    summary={k:{a:b for a,b in v.items() if a not in ("cells","deletions")} | {"deletion_ranges":{label:{"supported":sum(r["main_gate"] for r in rr),"rank_range":[min([r["rank"] for r in rr if r["main_gate"]],default=None),max([r["rank"] for r in rr if r["main_gate"]],default=None)]} for label,rr in v.get("deletions",{}).items()}} for k,v in arms.items()}
    (OUT/"G8C_SUMMARY.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    print("G8C_SUMMARY "+json.dumps(summary,allow_nan=False),flush=True)
    print("G8C_SHA256 "+hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=="__main__":main()
