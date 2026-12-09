"""N6 fixed same-method Panama ant rank/gap. All observations are recorded occurrences."""
import argparse, collections, hashlib, itertools, json, math, pathlib, zipfile, io
import numpy as np
import openpyxl
SOURCE_HASH="a8e42c5972a2ffd4239e9dbb5b8ecbbf9fad026f0f395dbfc13c2eb2166c3874"
N=4999
def read(path):
    raw=path.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==SOURCE_HASH
    wb=openpyxl.load_workbook(io.BytesIO(raw),data_only=True,read_only=True)
    rows=list(wb["Samples With Ants"].values)
    assert rows[0]==("Sample","Method","TaxaCode","Genus","Species","Subfamily","Occurrence","Site","Height(m)","Habitat-3strata"),rows[0]
    out=[]; ids=set(); taxonomy={}; methods=set(); sites=set()
    for sample,method,code,genus,species,subfamily,n,site,height,stratum in rows[1:]:
        assert sample not in ids and n==1 and stratum in ("Ground","Understorey","Canopy")
        ids.add(sample);methods.add(method);sites.add(site)
        assert all(isinstance(x,str) and x.strip() for x in (code,genus,species,subfamily))
        assert taxonomy.setdefault(code,(genus,species,subfamily))==(genus,species,subfamily)
        out.append((method,site,code,stratum))
    assert len(out)==7274 and len(taxonomy)==405 and len(methods)==11 and len(sites)==12
    return out,taxonomy
def make_cells(rows,tax,method,low,upper,cut,cap):
    included=set([low]+upper)
    groups=collections.defaultdict(collections.Counter);support=collections.defaultdict(set);counts=collections.Counter()
    for m,s,t,z in rows:
        if m==method and z in included:
            support[s].add(z);groups[s,t][z]+=1;counts[z]+=1
    eligible={s for s,levels in support.items() if levels==included}
    cells=[]
    for (s,t),c in sorted(groups.items()):
        if s not in eligible:continue
        l=c[low];h=sum(c[z] for z in upper);n=l+h
        if n<cut:continue
        f=min(n,cap)/n;H=h*f+.5;L=l*f+.5
        cells.append(dict(site=s,taxon=t,genus=tax[t][0],subfamily=tax[t][2],low=l,upper=h,n=n,y=math.log(H/L),v=1/H+1/L,raw=h/n,q=H/(H+L)))
    return cells,sorted(eligible),dict(counts)
def build(cells,omit=None):
    panels=collections.defaultdict(dict)
    for i,r in enumerate(cells):
        if r["site"]!=omit:panels[r["site"]][r["taxon"]]=i
    ids=[];weights=[];ledger=[];taxa=set();pairs=set()
    for s,t in itertools.combinations(sorted(panels),2):
        a,b=panels[s],panels[t];ss=sorted(set(a)&set(b))
        if len(ss)<2:continue
        pr=list(itertools.combinations(ss,2));start=len(ids)
        for x,y in pr:
            ids.append((a[x],a[y],b[x],b[y]));weights.append(1/len(pr));taxa.update((x,y));pairs.add((x,y))
        ledger.append(dict(a=s,b=t,start=start,end=len(ids),shared=len(ss),n=len(pr)))
    idx=np.asarray(ids,dtype=int).reshape(-1,4);w=np.asarray(weights,dtype=float)
    if ledger:w/=len(ledger)
    return idx,w,ledger,dict(context_pairs=len(ledger),comparisons=len(ids),unique_species_pairs=len(pairs),participating_taxa=len(taxa),contributing_sites=len({d[k] for d in ledger for k in ("a","b")}))
def valid(s):return s["context_pairs"]>=3 and s["participating_taxa"]>=5
def metrics(y,idx,w):
    d=y[...,idx[:,0]]-y[...,idx[:,1]];e=y[...,idx[:,2]]-y[...,idx[:,3]];p=d*e
    rank=np.sum(np.where(np.abs(p)<=1e-12,.5,(p>0).astype(float))*w,axis=-1)
    gap=np.sum((np.abs(d)-np.abs(e))**2*w,axis=-1)
    signed=np.sum((d-e)**2*w,axis=-1)
    ties=np.sum((np.abs(p)<=1e-12)*w,axis=-1)
    return rank,gap,signed,ties
def ref(o,z):
    return dict(obs=float(o),mean=float(np.mean(z)),p=float((1+np.sum(z>=o-1e-12))/(len(z)+1)),central95=[float(x) for x in np.quantile(z,[.025,.975])])
def holm(d):
    last=0;out={}
    for i,k in enumerate(sorted(d,key=d.get)):
        last=max(last,min(1,(len(d)-i)*d[k]));out[k]=last
    return out
def arm(rows,tax,method,low,upper,cut,cap,seed):
    cells,sites,counts=make_cells(rows,tax,method,low,upper,cut,cap)
    idx,w,led,support=build(cells)
    result=dict(method=method,low=low,upper=upper,cut=cut,cap=None if math.isinf(cap) else cap,eligible_sites=sites,counts=counts,cells=len(cells),support=support,scored=valid(support))
    if not valid(support):return result
    y=np.array([r["y"] for r in cells]);v=np.array([r["v"] for r in cells])
    raw=np.array([r["raw"] for r in cells]);q=np.array([r["q"] for r in cells])
    r,g,s,t=metrics(y,idx,w);raw_r,_,_,raw_t=metrics(raw,idx,w)
    spp=sorted({r["taxon"] for r in cells});st=sorted({r["site"] for r in cells})
    X=np.asarray([[int(c["taxon"]==x) for x in spp]+[int(c["site"]==x) for x in st] for c in cells],float)
    coef=np.linalg.lstsq(X/np.sqrt(v)[:,None],y/np.sqrt(v),rcond=None)[0];mu=X@coef
    wlsres=float(np.max(np.abs(X.T@((y-mu)/v))))
    assert wlsres<1e-8
    rng=np.random.default_rng(seed);perms={}
    for k in ("global","genus","subfamily"):
        groups=collections.defaultdict(list)
        for i,c in enumerate(cells):
            groups[c["site"] if k=="global" else (c["site"],c[k])].append(i)
        mat=np.tile(y,(N,1))
        for ids in groups.values():
            if len(ids)>1:
                perm=np.argsort(rng.random((N,len(ids))),axis=1)
                mat[:,ids]=y[np.array(ids)[perm]]
        perms[k]=ref(r,metrics(mat,idx,w)[0])
        perms[k]["movable_cells"]=sum(len(ids) for ids in groups.values() if len(ids)>1)
    sim=mu+np.sqrt(v)*rng.normal(size=(N,len(cells)))
    sm=metrics(sim,idx,w);gap=ref(g,sm[1]);gap["ratio"]=float(g/gap["mean"])
    signed=ref(s,sm[2]);signed["ratio"]=float(s/signed["mean"])
    adj=holm(dict(rank=perms["global"]["p"],genus=perms["genus"]["p"],gap=gap["p"]))
    groupdiag={}
    for k in ("genus","subfamily"):
        same=np.array([cells[a][k]==cells[b][k] for a,b,c,d in idx])
        groupdiag[k]={}
        for name,mask in (("same",same),("different",~same)):
            if np.any(mask):groupdiag[k][name]=dict(n=int(mask.sum()),weight=float(w[mask].sum()),rank=float(metrics(y,idx[mask],w[mask]/w[mask].sum())[0]))
    context=[]
    for a in led:
        m=idx[a["start"]:a["end"]];ww=np.ones(len(m))/len(m)
        rr,gg,ss,tt=metrics(y,m,ww)
        context.append({k:a[k] for k in ("a","b","n","shared")}|dict(rank=float(rr),gap=float(gg),signed=float(ss),ties=float(tt)))
    # Direct scalar count readback and independent aggregation, not independent field validation.
    vals=np.zeros(3);checks=0
    for ids,weight in zip(idx,w):
        ys=[]
        for i in ids:
            c=cells[i];f=min(c["n"],cap)/c["n"];ys.append(math.log((c["upper"]*f+.5)/(c["low"]*f+.5)))
        d=ys[0]-ys[1];e=ys[2]-ys[3]
        vals+=weight*np.array([.5 if abs(d*e)<=1e-12 else float(d*e>0),(abs(d)-abs(e))**2,(d-e)**2]);checks+=3
    errs=np.abs(vals-np.array([r,g,s]));assert max(errs)<1e-10
    for key,obs in [("rank",r),("gap",g),("signed",s)]:
        assert abs(np.mean([c[key] for c in context])-obs)<1e-10;checks+=1
    deletions=[]
    for site in st:
        ii,ww,_,sp=build(cells,site);ok=valid(sp)
        entry=dict(site=site,scored=ok,**sp)
        if ok:
            rr,gg,ss,tt=metrics(y,ii,ww);entry.update(rank=float(rr),gap=float(gg))
        deletions.append(entry)
    result.update(rank=perms["global"],genus=perms["genus"],subfamily=perms["subfamily"],gap=gap,signed_gap=signed,holm=adj,raw_rank=float(raw_r),ties=float(t),raw_ties=float(raw_t),mean_abs_probability_gap_change=float(np.sum(np.abs(np.abs(q[idx[:,0]]-q[idx[:,1]])-np.abs(q[idx[:,2]]-q[idx[:,3]]))*w)),groupdiag=groupdiag,deletions=deletions,wls_residual=wlsres,readback=dict(checks=checks,max_error=float(max(errs))),cell_ledger=cells,context_ledger=context)
    return result
def main():
    p=argparse.ArgumentParser();p.add_argument("source",type=pathlib.Path);p.add_argument("output",type=pathlib.Path);args=p.parse_args()
    rows,tax=read(args.source)
    cfg=[("primary","Flight-intercept trap","Ground",["Canopy"],5,30),("min10","Flight-intercept trap","Ground",["Canopy"],10,30),("uncapped","Flight-intercept trap","Ground",["Canopy"],5,math.inf),("above_ground","Flight-intercept trap","Ground",["Understorey","Canopy"],5,30),("above_ground_min10","Flight-intercept trap","Ground",["Understorey","Canopy"],10,30),("berlese","Berlese","Ground",["Canopy"],5,30),("berlese_min10","Berlese","Ground",["Canopy"],10,30),("beating","Beating","Understorey",["Canopy"],5,30)]
    arms={name:arm(rows,tax,method,low,upper,cut,cap,20261209+i) for i,(name,method,low,upper,cut,cap) in enumerate(cfg)}
    a=arms["primary"];assert a["cells"]==67 and a["support"]["comparisons"]==234 and a["support"]["participating_taxa"]==16
    out=dict(source_sha256=SOURCE_HASH,rows=len(rows),taxa=len(tax),simulations=N,arms=arms)
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    summary={k:{x:y for x,y in v.items() if x not in ("cell_ledger","context_ledger")} for k,v in arms.items()}
    print("N6_SUMMARY "+json.dumps(summary,allow_nan=False))
    print("N6_RESULT_SHA256 "+hashlib.sha256(args.output.read_bytes()).hexdigest())
if __name__=="__main__":main()
