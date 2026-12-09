"""G1: count-standardised relative vertical allocation, taxonomic nulls. No ecological refits."""
import collections as C, csv, functools, hashlib, importlib.util, io, itertools as I, json, math, pathlib as P, tarfile
import numpy as np
import openpyxl, requests
from scipy.stats import hypergeom
ROOT=P.Path(__file__).resolve().parents[2]
OUT=ROOT/"results/g1"; OUT.mkdir(parents=True,exist_ok=True)
N=4999
receipts={}
def verify(raw,digest,kind="sha256"):
    actual=hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest() if kind=="git" else hashlib.sha256(raw).hexdigest()
    if actual!=digest:raise ValueError((kind,actual,digest))
    return raw
def local(p,digest=None,kind="sha256"):
    raw=(ROOT/p).read_bytes()
    if digest:verify(raw,digest,kind)
    receipts[str(p)]=dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
    return raw
def remote(url,digest,kind="sha256"):
    r=requests.get(url,timeout=35);r.raise_for_status()
    raw=verify(r.content,digest,kind);receipts[url]=dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),digest=digest,kind=kind)
    return raw
def genus(s):return s.replace("_"," ").split()[0]
def cell(panel,sp,lo,hi,g=None,unit=None):
    l=[int(x) for x in lo] if isinstance(lo,(list,tuple)) else [int(lo)]
    h=[int(x) for x in hi] if isinstance(hi,(list,tuple)) else [int(hi)]
    assert len(l)==len(h) and all(x>=0 for x in l+h)
    return dict(panel=str(panel),unit=str(unit if unit is not None else panel),taxon=str(sp),genus=str(g or genus(sp)),low=l,upper=h,n=[a+b for a,b in zip(l,h)])
def table(path,digest):
    return list(csv.DictReader(io.StringIO(local(path,digest,"git").decode("utf-8-sig"))))
def bat(method):
    d=table("prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv","e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d")
    assert len(d)==594 and len({(r["forest"],r["condition"],r["species"],r["method"]) for r in d})==594
    exclude={"PedrasGrandes","Makiling","Palanan"} if method=="capture" else set()
    c=[]
    for r in d:
        if r["method"]!=method or r["forest"] in exclude or r["tree_match"]!="True" or not r["low"] or not r["high"]:continue
        lo,hi=int(r["low"]),int(r["high"]);assert lo+hi==int(r["records"])
        c.append(cell(r["forest"]+"|"+r["condition"],r["species"],lo,hi,unit=r["forest"]))
    return c
def ledger(path,sha,arm,sitekey,taxonkey):
    raw=local(path,sha);a=json.loads(raw)["arms"][arm]
    assert a["scored"]
    return [cell(r[sitekey],r[taxonkey],r["low"],r["upper"],r.get("genus")) for r in a["cell_ledger"]]
def b2():
    base="https://raw.githubusercontent.com/richterbine/Vertical_Stratification_bfly/d85f840c84e8a39b810eb16ab1710e8554e288e8/"
    a=list(csv.reader(io.StringIO(remote(base+"data/Processed/data_bfly.csv","3f0e49673b005c58e9fd7f256b9849751d4f778c","git").decode("utf-8-sig")),delimiter=";"))
    b=list(csv.reader(io.StringIO(remote(base+"data/Raw/Dados_2016a2018.csv","51a0e10a665718126c6d4c1a871be5b62e89fd18","git").decode("utf-8-sig")),delimiter=";"))
    sp=a[0][3:];assert len(a)==133 and len(b)==1348 and len(sp)==38
    raw=C.Counter()
    for r in b[1:]:
        assert len(r)==15
        raw[r[7],r[11],r[6].replace("MN","NF"),r[3]]+=int(r[5])
    cnt=C.Counter()
    for r in a[1:]:
        assert r[0] in ("Canopy","Understory","Understorey")
        for t,v in zip(sp,r[3:]):
            assert int(v)==raw[r[0],r[1],r[2],t]
            cnt[r[2],t,r[0]]+=int(v)
    assert sum(cnt.values())==1347
    return [cell(s,t,sum(cnt[s,t,l] for l in ("Understory","Understorey")),cnt[s,t,"Canopy"]) for s,t in sorted({k[:2] for k in cnt})]
def b4():
    raw=remote("https://zenodo.org/api/records/17294047/files/Zelondo.xlsx/content","9c7ed71c8eb1b3aef9ccf967f52b963bb8272f6cecdf1d92c80519a499b6852e")
    rows=list(openpyxl.load_workbook(io.BytesIO(raw),data_only=True,read_only=True)["Total"].iter_rows(min_col=1,max_col=18,values_only=True))
    assert rows[0]==('Código','Family','SubFamily','Complete_Name','Género','Especie','Subespecie','Parcela','PosicionParcela','Estrato','DiaDeColeccion','MesColeccion','AñoDeColeccion','Numero mes coleccion','Season','Modo de colección','Cebo','Localidad')
    norm=lambda x:" ".join(str(x).strip().split()) if x is not None else ""
    tax=C.defaultdict(set);rr=[]
    for r in rows[1:]:
        code,f,sf,sp,g,e,ss,plot,pos,layer,day,month,year,mnum,season,method,bait,site=map(norm,r)
        if not sp or not site:continue
        tax[sp].add((g,e,f,sf));rr.append((sp,g,layer.lower(),method.lower(),bait.lower(),site))
    assert len(rr)==7046 and len(tax)==212 and all(len(v)==1 for v in tax.values())
    out={}
    for name,baits in [("B4_banana",["banana"]),("B4_shrimp",["shrimp"]),("B4_pooled",["banana","shrimp"])]:
        cnt=C.Counter();valid=C.defaultdict(set);eligible=[]
        for sp,g,z,method,bait,s in rr:
            if method!="trampa" or bait not in baits or z not in ("dosel","sotobosque","understory","canopy"):continue
            layer="hi" if z in ("dosel","canopy") else "lo"
            eligible.append((s,bait,sp,layer));valid[s,bait].add(layer)
        for s,bait,sp,z in eligible:
            if valid[s,bait]=={"hi","lo"}:cnt[s,sp,z]+=1
        out[name]=[cell(s,sp,cnt[s,sp,"lo"],cnt[s,sp,"hi"],next(iter(tax[sp]))[0]) for s,sp in sorted({k[:2] for k in cnt})]
    return out
def m2():
    raw=local("prospective/moth_europe/M2_ANALYSIS.tar.xz","ceee41242e2bc72f8c6a4b1560860f50fafc5efb361aaac58c5a6a420c7853db")
    with tarfile.open(fileobj=io.BytesIO(raw),mode="r:xz") as z:
        names=[n for n in z.getnames() if n.rsplit("/",1)[-1]=="analyze.py"];assert len(names)==1
        p=OUT/"m2_original_loader.py";p.write_bytes(z.extractfile(names[0]).read())
    spec=importlib.util.spec_from_file_location("m2_source",p);mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    src=ROOT/"intake/m2.zip";verify(src.read_bytes(),"9411bae036b51a10e7d587265c7c60fb4f6fe679edbf8ef2c8f446863c378c86")
    rows,tax,audit=mod.load(src);cnt=C.Counter((site,phase,sp,layer) for phase,date,site,layer,code,fam,sp,num in rows)
    return [cell(f"{site}|{phase}",sp,cnt[site,phase,sp,"Understorey"],cnt[site,phase,sp,"Canopy"],unit=str(phase)) for site,phase,sp in sorted({k[:3] for k in cnt})]
def single_tables():
    b1=table("prospective/cross_taxon_butterfly/TABLE1.csv","03ef6679af5300bea34a85dfb21a2db8322e6d46")
    b3=table("prospective/cross_taxon_butterfly/B3_COSTA_RICA_TABLE2.csv","3579709eb3a29b37998feea07e001f1381e4bbf1")
    k1=table("prospective/avian_coffee/K1_TABLE2.csv",None)
    assert len(b1)==10 and len(b3)==41 and len(k1)==19
    return {"B1":[cell(p,r["species"],int(r[f"{p}_low_f"])+int(r[f"{p}_low_m"]),int(r[f"{p}_high_f"])+int(r[f"{p}_high_m"])) for r in b1 for p in ("dry","rain")],
      "B3":[cell(p,r["species"],int(r[l]),int(r[h])) for r in b3 for p,l,h in (("edge","EU","EC"),("interior","FU","FC"))],
      "K1":[cell(p,r["species"],int(r[p+"_lower"]),int(r[p+"_upper"])) for r in k1 for p in ("cordia","grevillea")]}
def build(c,m,mode):
    c=[z for z in c if min(z["n"])>=m]
    tax={}
    for z in c:assert tax.setdefault(z["taxon"],z["genus"])==z["genus"]
    p=C.defaultdict(dict);unit={}
    for z in c:
        assert z["taxon"] not in p[z["panel"]]
        p[z["panel"]][z["taxon"]]=z
        assert unit.setdefault(z["panel"],z["unit"])==z["unit"]
    if mode=="bat":
        p={k:v for k,v in p.items() if len(v)>=2}
    led=[]
    for a,b in I.combinations(sorted(p),2):
        ua,ub=unit[a],unit[b]
        if mode=="bat" and ua==ub:continue
        if mode=="moth" and (ua!=ub or a.split("|")[0]==b.split("|")[0]):continue
        ss=sorted(set(p[a])&set(p[b]))
        if len(ss)<(5 if mode=="moth" else 2):continue
        group=tuple(sorted((ua,ub))) if mode=="bat" else (ua,) if mode=="moth" else (a,b)
        led.append((group,a,b,ss))
    if mode=="moth":
        # M2 original support: at least two eligible phase blocks.
        if len(led)<2:led=[]
        panels={x for _,a,b,_ in led for x in (a,b)}
        p={k:v for k,v in p.items() if k in panels}
    c=[z for k in sorted(p) for _,z in sorted(p[k].items())];ids={(z["panel"],z["taxon"]):i for i,z in enumerate(c)}
    blocks=C.Counter(g for g,a,b,ss in led)
    ix=[];w=[];block=[];groups=[];unique=set();taxa=set()
    for g,a,b,ss in led:
        pp=list(I.combinations(ss,2));start=len(ix)
        for s,t in pp:
            ix.append([ids[a,s],ids[a,t],ids[b,s],ids[b,t]]);w.append(1/len(blocks)/blocks[g]/len(pp));block.append(len(groups));unique.add((s,t));taxa.update((s,t))
        groups.append(dict(group=list(g),a=a,b=b,units=[unit[a],unit[b]],start=start,end=len(ix),pairs=len(pp),shared=len(ss)))
    ix=np.asarray(ix,int).reshape(-1,4);w=np.asarray(w,float);block=np.asarray(block,int)
    if len(ix):assert abs(w.sum()-1)<1e-12
    sup=dict(cells=len(c),panels=len(p),contexts=len(groups),context_units=len(blocks),participating_taxa=len(taxa),distinct_pairs=len(unique),comparisons=len(ix))
    return c,ix,w,block,groups,sup
@functools.lru_cache(None)
def pmf(n,h,m):
    p=hypergeom.pmf(np.arange(m+1),n,h,m);assert abs(p.sum()-1)<1e-12
    return p
def ref(obs,arr):
    a=np.asarray(arr,float)
    return dict(obs=float(obs),mean=float(a.mean()),sd=float(a.std()),central95=np.quantile(a,[.025,.975]).tolist(),p=float((1+np.sum(a>=obs-1e-12))/(len(a)+1)))
def holm(d):
    out={};prev=0
    for i,k in enumerate(sorted(d,key=d.get)):
        prev=max(prev,min(1,(len(d)-i)*d[k]));out[k]=prev
    return out
def rankprod(d,ix):
    a,b,c,e=ix.T;return (d[:,a,b]*d[:,c,e]).mean(axis=0)
def analyze(c,m,mode,seed,expect=None,expected_n=None):
    c,ix,w,blocks,groups,sup=build(c,m,mode);res=dict(m=m,mode=mode,support=sup,scored=False)
    nctx=sup["context_units"]
    gate=(1 if mode=="single" else 2 if mode=="moth" else 3)
    if nctx<gate or sup["participating_taxa"]<5:return res
    nobs=len(c[0]["n"]);assert all(len(z["n"])==nobs for z in c)
    n=np.array([z["n"] for z in c]).T;h=np.array([z["upper"] for z in c]).T;f=np.minimum(n,30)/n
    y=np.log((h*f+.5)/((n-h)*f+.5))
    old=float(.5+.5*(np.sign(y[:,:,None]-y[:,None,:])[:,ix[:,0],ix[:,1]]*np.sign(y[:,:,None]-y[:,None,:])[:,ix[:,2],ix[:,3]]).mean(axis=0)@w)
    # original product tie tolerance, independent of sign matrix.
    a,b,j,k=ix.T
    prod=(y[:,a]-y[:,b])*(y[:,j]-y[:,k])
    old=float(np.mean(np.where(np.abs(prod)<=1e-12,.5,prod>0)@w))
    if expect is not None:assert abs(old-expect)<1e-6,(old,expect)
    if expected_n is not None:assert len(ix)==expected_n,(len(ix),expected_n)
    Pm=np.array([[pmf(int(n[o,i]),int(h[o,i]),m) for i in range(len(c))] for o in range(nobs)])
    delta=np.sign(np.arange(m+1)[:,None]-np.arange(m+1)[None,:])
    D=Pm@delta@Pm.transpose(0,2,1);Q=Pm@np.abs(delta)@Pm.transpose(0,2,1)
    assert np.max(np.abs(D+D.transpose(0,2,1)))<1e-12
    p=rankprod(D,ix);q=rankprod(Q,ix);obs=float(.5+.5*(p@w));nt=float(q@w)
    # Group expectation: sign is zero for same-genus distinct identities, exact mean otherwise.
    panels=C.defaultdict(list);genus_groups=C.defaultdict(list)
    for i,z in enumerate(c):
        panels[z["panel"]].append(i);genus_groups[z["panel"],z["genus"]].append(i)
    Dg=np.zeros_like(D)
    for panel,ids in panels.items():
        gs=[v for (s,g),v in genus_groups.items() if s==panel]
        for ga,gb in I.combinations(gs,2):
            d=D[:,ga,:][:,:,gb].mean(axis=(1,2))
            Dg[:,np.asarray(ga)[:,None],np.asarray(gb)[None,:]]=d[:,None,None]
            Dg[:,np.asarray(gb)[:,None],np.asarray(ga)[None,:]]=-d[:,None,None]
    pgen=rankprod(Dg,ix);G=float(.5+.5*pgen@w)
    same=np.array([c[i]["genus"]==c[j]["genus"] for i,j,_,_ in ix])
    def sub(mask,ww=w):
        if not mask.any():return None
        w2=ww[mask]/ww[mask].sum();s=float(p[mask]@w2);t=float(q[mask]@w2)
        ids=ix[mask]
        return dict(rank=.5+.5*s,non_tie=t,conditional_rank=.5+.5*s/t if t>1e-15 else None,weight=float(w[mask].sum()),comparisons=int(mask.sum()),distinct_pairs=len({tuple(sorted((c[i]["taxon"],c[j]["taxon"]))) for i,j,_,_ in ids}),genera=len({c[i]["genus"] for i,j,_,_ in ids}|{c[j]["genus"] for i,j,_,_ in ids}),contexts=len(set(blocks[mask])))
    within=sub(same);between=sub(~same)
    direct=bool(within and within["distinct_pairs"]>=5 and within["genera"]>=3 and within["contexts"]>=3)
    # Match subset contrasts on precisely the same context blocks, keeping block weights.
    keep=[i for i in range(len(groups)) if np.any(same&(blocks==i)) and np.any((~same)&(blocks==i))]
    matched=None
    if keep:
        totals=np.array([w[blocks==i].sum() for i in keep]);totals/=totals.sum()
        estimates=[]
        for s in (same,~same):
            a1=a2=0.
            for i,v in zip(keep,totals):
                z=(blocks==i)&s
                a1+=v*float(p[z].mean());a2+=v*float(q[z].mean())
            estimates.append(dict(rank=.5+.5*a1,non_tie=a2,conditional_rank=.5+.5*a1/a2 if a2>1e-15 else None))
        matched=dict(contexts=len(keep),same=estimates[0],different=estimates[1],different_minus_same=estimates[1]["rank"]-estimates[0]["rank"])
    rng=np.random.default_rng(seed);null={"global":[],"genus":[]};within_null=[]
    for name,gr in [("global",panels),("genus",genus_groups)]:
        for start in range(0,N,64):
            size=min(64,N-start);ii=np.tile(np.arange(len(c)),(size,1))
            for ids in gr.values():
                if len(ids)>1:ii[:,ids]=np.array(ids)[np.argsort(rng.random((size,len(ids))),axis=1)]
            val=(D[:,ii[:,ix[:,0]],ii[:,ix[:,1]]]*D[:,ii[:,ix[:,2]],ii[:,ix[:,3]]]).mean(axis=0)
            null[name].extend((.5+.5*(val@w)).tolist())
            if name=="genus" and direct:within_null.extend((.5+.5*(val[:,same]@(w[same]/w[same].sum()))).tolist())
    references={k:ref(obs,a) for k,a in null.items()}
    for key,exact in [("global",.5),("genus",G)]:
        r=references[key];assert abs(r["mean"]-exact)<=6*r["sd"]/math.sqrt(N)+1e-10,(key,r,exact)
    if direct:within["direct_reference"]=ref(within["rank"],within_null)
    # Scalar expected-sign calculation checked for each observer and the first pair of each block.
    checks=0;err=0.
    for z in groups:
        i,j,k,l=ix[z["start"]]
        for o in range(nobs):
            for u,v in ((i,j),(k,l)):
                direct_sign=sum(Pm[o,u,r]*Pm[o,v,s]*int(np.sign(r-s)) for r in range(m+1) for s in range(m+1))
                err=max(err,abs(direct_sign-D[o,u,v]));checks+=1
    assert err<1e-12
    deletes=[]
    units=sorted({u for z in groups for u in z["units"]})
    for u in units:
        keep=np.ones(len(ix),bool)
        for z in groups:
            if u in z["units"]:keep[z["start"]:z["end"]]=False
        if not keep.any():continue
        # For bat nested groups, dropping one forest drops whole groups; M2 unit=phase.
        taxa={c[i]["taxon"] for ids in ix[keep] for i in ids};gb={tuple(z["group"]) for z in groups if u not in z["units"]}
        if len(gb)<gate or len(taxa)<5:deletes.append(dict(omit=u,scored=False));continue
        ww=w[keep]/w[keep].sum();deletes.append(dict(omit=u,scored=True,rank=float(.5+.5*p[keep]@ww),genus_exact=float(.5+.5*pgen[keep]@ww)))
    res.update(scored=True,original_smoothed_rank=old,rank=obs,non_tie=nt,conditional_rank=.5+.5*(p@w)/nt if nt>1e-15 else None,genus_exact=G,residual=obs-G,taxonomic_accounting=(G-.5)/(obs-.5) if obs-.5>=.05 else None,genus_movable_cells=sum(len(v) for v in genus_groups.values() if len(v)>1),references=references,holm=holm({k:v["p"] for k,v in references.items()}),within=within,between=between,matched_context=matched,direct_support=direct,leave_unit=deletes,readback=dict(checks=checks,max_error=err),counts=c,context_ledger=groups)
    return res
def main():
    source={}
    def add(name,fun):
        try:source[name]=fun()
        except Exception as e:errors[name]=repr(e)
    errors={}
    add("bat_capture",lambda:bat("capture"));add("bat_acoustic",lambda:bat("acoustic"))
    add("B2",b2)
    try:source.update(b4())
    except Exception as e:errors["B4"]=repr(e)
    add("M2",m2)
    for name,path,sha,arm,site,taxon in [
     ("N6","prospective/panama_ants/N6_RESULT.json","9d1e7bc5e9cb6b8fe744c7a885bdcf993c3ab65b3ef0d21ea25e5811e0c48386","primary","site","taxon"),
     ("N6_above","prospective/panama_ants/N6_RESULT.json","9d1e7bc5e9cb6b8fe744c7a885bdcf993c3ab65b3ef0d21ea25e5811e0c48386","above_ground","site","taxon"),
     ("P1","prospective/panama_birds/P1_RESULT.json","e46fe525c75362c485cc2f5767bc8d27bb30a691e4be8eb638955dda6b0b738e","primary","site","taxon"),
     ("P1_middle_upper","prospective/panama_birds/P1_RESULT.json","e46fe525c75362c485cc2f5767bc8d27bb30a691e4be8eb638955dda6b0b738e","middle_upper","site","taxon"),
     ("P1_middle_lower","prospective/panama_birds/P1_RESULT.json","e46fe525c75362c485cc2f5767bc8d27bb30a691e4be8eb638955dda6b0b738e","middle_lower","site","taxon"),
     ("H1","prospective/avian_ant_height/H1_RESULT.json","4cd01f14f702ae6081786c35e37351b262ae5631690f27b86859bb684fc8ad78","primary","p","s")]:
        add(name,lambda p=path,s=sha,a=arm,k=site,t=taxon:ledger(p,s,a,k,t))
    try:source.update(single_tables())
    except Exception as e:errors["single_tables"]=repr(e)
    expected={"bat_capture":(.674224,1430),"bat_acoustic":(.759259,98),"B2":(.8905291,176),"B4_banana":(.765079365,46),"B4_shrimp":(.827777778,49),"B4_pooled":(.820562771,167),"M2":(.7964387464,201),"N6":(.7574675324675324,234),"N6_above":(.7459126984126984,335),"P1":(.8605823679687188,2623),"P1_middle_upper":(.8305549640909103,11993),"P1_middle_lower":(.8761592594594303,11993),"H1":(.4,60),"B1":(.8333333333,36),"B3":(.8333333333,45),"K1":(.45454545454545453,66)}
    main_names=["bat_capture","bat_acoustic","B2","B4_banana","M2","N6","P1","H1"]
    arms={}
    for i,(name,c) in enumerate(source.items()):
        mode="bat" if name.startswith("bat_") else "moth" if name=="M2" else "single" if name in ("B1","B3","K1") else "standard"
        for m in (5,10):
            k=name+"_m"+str(m)
            try:
                ex,en=expected[name] if m==5 else (None,None)
                arms[k]=analyze(c,m,mode,20261209+2*i+(m==10),ex,en)
                print("G1_ARM",k,json.dumps({a:b for a,b in arms[k].items() if a not in ("counts","context_ledger","leave_unit")}),flush=True)
            except Exception as e:errors[k]=repr(e);print("G1_ERROR",k,repr(e),flush=True)
    main_keys=[n+"_m5" for n in main_names if arms.get(n+"_m5",{}).get("scored")]
    adj=holm({k+"|"+n:v["p"] for k in main_keys for n,v in arms[k]["references"].items()})
    direct=holm({k:arms[k]["within"]["direct_reference"]["p"] for k in main_keys if arms[k]["direct_support"]})
    for k in main_keys:
        arms[k]["main_holm"]={n:adj[k+"|"+n] for n in ("global","genus")}
        if k in direct:arms[k]["direct_main_holm"]=direct[k]
    d=dict(protocol="G1",simulations=N,main_names=main_names,admitted_main=main_keys,errors=errors,receipts=receipts,arms=arms)
    p=OUT/"G1_RESULT.json";p.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
    summary={**d,"arms":{k:{a:b for a,b in z.items() if a not in ("counts","context_ledger","leave_unit")} | {"leave_summary": [min((q["rank"] for q in z.get("leave_unit",[]) if q["scored"]),default=None),max((q["rank"] for q in z.get("leave_unit",[]) if q["scored"]),default=None)]} for k,z in arms.items()}}
    (OUT/"G1_SUMMARY.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    print("G1_SUMMARY "+json.dumps(summary,allow_nan=False),flush=True)
    print("G1_RESULT_SHA256 "+hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=="__main__":main()
