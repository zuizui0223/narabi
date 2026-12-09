"""H1 frozen same-resource analysis; exact source member checks, no ecological refit of predecessors."""
import argparse, hashlib, io, itertools, json, math, pathlib, zipfile
import numpy as np
import openpyxl

SHA={"Diurnal_Nectarivores.xlsx":"ab3e6a4e16a7477b9cbf4bb9f50fe84eef449e6d3545f98e01b5cd52d317f606",
     "Diurnal_Nectarivores_Networkmatrix.xlsx":"f3a12251702c0949dea8fb085be38e5bf7238072d879684619170cbff8b2d1b9"}
LEVEL=["Low","Middle","High"]
N=4999
def read(root):
    if root.is_file():
        with zipfile.ZipFile(root) as z:
            files={n:z.read("nectar/"+n) for n in SHA}
    else:
        files={n:(root/"nectar"/n).read_bytes() for n in SHA}
    for n,raw in files.items():
        assert hashlib.sha256(raw).hexdigest()==SHA[n],n
    def sheet(n,s):
        return list(openpyxl.load_workbook(io.BytesIO(files[n]),read_only=True,data_only=True)[s].values)
    data=sheet("Diurnal_Nectarivores.xlsx","Hummingbirds")
    assert data[0]==("ML_ID","Species","Subfamily","Stratum","Abundance","Hours","Inflorescences")
    rows={};fam={};eff={};flow={};tot={}
    missing=positive_missing=0
    for p,s,f,z,c,e,a in data[1:]:
        assert z in LEVEL and c>=0 and int(c)==c and e>0
        assert (p,s,z) not in rows
        assert fam.setdefault(s,f)==f
        assert eff.setdefault((p,z),e)==e
        a=None if a in (None,"NA") else float(a)
        assert a is None or a>=0
        assert flow.setdefault((p,z),a)==a
        missing+=a is None;positive_missing+=a is None and c>0
        rows[p,s,z]=int(c);tot[s.replace("_"," "),z]=tot.get((s.replace("_"," "),z),0)+c
    assert len(rows)==288 and len(fam)==12 and sum(rows.values())==1569
    plants=sorted({p for p,s,z in rows})
    assert len(plants)==25 and missing==45 and positive_missing==8
    for p,s in {(p,s) for p,s,z in rows}:
        assert all((p,s,z) in rows for z in LEVEL)
    m=sheet("Diurnal_Nectarivores_Networkmatrix.xlsx","Network")
    assert m[0]==("Species","Low","Middle","High","Total")
    checks=0
    for s,l,mid,hi,t in m[1:]:
        assert t==l+mid+hi
        for z,c in zip(LEVEL,(l,mid,hi)):
            assert tot[s,z]==c
            checks+=1
    return rows,fam,eff,flow,plants,{"source_rows":len(rows),"plants":len(plants),"taxa":len(fam),"visits":sum(rows.values()),"matrix_checks":checks,"missing_resource_rows":missing,"positive_visits_missing_resource_rows":positive_missing}
def build(rows,fam,eff,flow,plants,bands,cut,cap):
    cells=[];groups={};eligible=[]
    for p in plants:
        if not all(flow.get((p,z),0) is not None and flow.get((p,z),0)>0 for z in bands):continue
        if len({eff[p,z] for z in bands})!=1:continue
        eligible.append(p)
        for s in sorted(fam):
            if not all((p,s,z) in rows for z in bands):continue
            lo=rows[p,s,bands[0]];up=sum(rows[p,s,z] for z in bands[1:]);n=lo+up
            if n<cut:continue
            scale=min(n,cap)/n;l=.5+lo*scale;h=.5+up*scale
            i=len(cells);groups.setdefault(p,[]).append(i)
            cells.append({"p":p,"s":s,"family":fam[s],"low":lo,"upper":up,"n":n,"y":math.log(h/l),"v":1/h+1/l,"raw":up/n})
    return cells,eligible
def comparisons(cells,exclude=None):
    panels={}
    for i,r in enumerate(cells):
        if r["p"]!=exclude:panels.setdefault(r["p"],{})[r["s"]]=i
    contexts=[];indices=[];weights=[];taxa=set();speciespairs=set()
    for a,b in itertools.combinations(sorted(panels),2):
        pa,pb=panels[a],panels[b];ss=sorted(set(pa)&set(pb))
        if len(ss)<2:continue
        prs=list(itertools.combinations(ss,2));start=len(indices)
        for s,t in prs:
            indices.append((pa[s],pa[t],pb[s],pb[t]));weights.append(1/len(prs));speciespairs.add((s,t));taxa.update((s,t))
        contexts.append({"a":a,"b":b,"n":len(prs),"start":start,"end":len(indices),"shared":len(ss)})
    idx=np.asarray(indices,dtype=int).reshape(-1,4);w=np.asarray(weights,dtype=float)
    if contexts:w/=len(contexts)
    return idx,w,contexts,{"context_pairs":len(contexts),"comparisons":len(indices),"unique_species_pairs":len(speciespairs),"participating_taxa":len(taxa),"contributing_plants":len({c[k] for c in contexts for k in ("a","b")})}
def signs(d,e):
    p=d*e
    return np.where(np.abs(p)<=1e-12,.5,(p>0).astype(float))
def score(y,idx,w):
    d=y[...,idx[:,0]]-y[...,idx[:,1]];e=y[...,idx[:,2]]-y[...,idx[:,3]]
    return (np.sum(signs(d,e)*w,axis=-1),np.sum((np.abs(d)-np.abs(e))**2*w,axis=-1),
            np.sum((np.abs(d*e)<=1e-12)*w,axis=-1))
def valid(s):
    return s["context_pairs"]>=3 and s["participating_taxa"]>=5
def ref(o,z):
    return {"obs":float(o),"mean":float(z.mean()),"p":float((1+np.sum(z>=o-1e-12))/(len(z)+1)),"central95":[float(x) for x in np.quantile(z,[.025,.975])]}
def holm(d):
    ordered=sorted(d,key=d.get);last=0;out={}
    for i,k in enumerate(ordered):
        last=max(last,min(1,(len(ordered)-i)*d[k]));out[k]=last
    return out
def arm(rows,fam,eff,flow,plants,bands,cut,cap,seed):
    cells,eligible=build(rows,fam,eff,flow,plants,bands,cut,cap)
    idx,w,ctx,support=comparisons(cells)
    result={"bands":bands,"cut":cut,"cap":None if math.isinf(cap) else cap,"eligible_plants":eligible,"cells":len(cells),"support":support,"scored":valid(support)}
    if not valid(support):return result
    y=np.array([r["y"] for r in cells]);v=np.array([r["v"] for r in cells]);raw=np.array([r["raw"] for r in cells])
    observed,gap,ties=score(y,idx,w);raw_rank,_,raw_ties=score(raw,idx,w)
    ps=sorted({r["p"] for r in cells});ss=sorted({r["s"] for r in cells})
    X=np.array([[int(r["s"]==s) for s in ss]+[int(r["p"]==p) for p in ps] for r in cells],dtype=float)
    coef=np.linalg.lstsq(X/np.sqrt(v)[:,None],y/np.sqrt(v),rcond=None)[0];mu=X@coef
    residual=float(np.max(np.abs(X.T@((y-mu)/v))))
    assert residual<1e-8
    rng=np.random.default_rng(seed);groups={};sub={}
    for i,r in enumerate(cells):
        groups.setdefault(r["p"],[]).append(i);sub.setdefault((r["p"],r["family"]),[]).append(i)
    perm=np.tile(y,(N,1));cond=perm.copy()
    for gg,mat in [(groups,perm),(sub,cond)]:
        for g in gg.values():
            if len(g)>1:
                order=np.argsort(rng.random((N,len(g))),axis=1)
                mat[:,g]=y[np.array(g)[order]]
    null=mu+np.sqrt(v)*rng.normal(size=(N,len(y)))
    glob=ref(observed,score(perm,idx,w)[0]);subf=ref(observed,score(cond,idx,w)[0]);gref=ref(gap,score(null,idx,w)[1]);gref["ratio"]=float(gap/gref["mean"])
    adj=holm({"rank":glob["p"],"subfamily":subf["p"],"gap":gref["p"]})
    within=np.array([cells[a]["family"]==cells[b]["family"] for a,b,c,d in idx])
    rel={}
    for label,m in [("within",within),("between",~within)]:
        if np.any(m):rel[label]={"weight":float(w[m].sum()),"n":int(m.sum()),"rank":float(score(y,idx[m],w[m]/w[m].sum())[0])}
    q=1/(1+np.exp(-y))
    d=y[idx[:,0]]-y[idx[:,1]];e=y[idx[:,2]]-y[idx[:,3]]
    dq=q[idx[:,0]]-q[idx[:,1]];eq=q[idx[:,2]]-q[idx[:,3]]
    ledger=[]
    for c in ctx:
        sl=slice(c["start"],c["end"]);i=idx[sl];ww=np.ones(len(i))/len(i);r,g,t=score(y,i,ww)
        ledger.append({k:c[k] for k in ("a","b","n","shared")}|{"rank":float(r),"gap":float(g),"tie":float(t)})
    checks=0
    assert abs(np.mean([r["rank"] for r in ledger])-observed)<1e-12;checks+=1
    assert abs(np.mean([r["gap"] for r in ledger])-gap)<1e-12;checks+=1
    # Independent scalar readback from saved count cells (not a new field replication).
    a1=a2=0
    for (a,b,c,d0),weight in zip(idx,w):
        vals=[]
        for i in (a,b,c,d0):
            r=cells[i];f=min(r["n"],cap)/r["n"];vals.append(math.log((.5+r["upper"]*f)/(.5+r["low"]*f)))
        u=vals[0]-vals[1];vv=vals[2]-vals[3];a1+=weight*(.5 if abs(u*vv)<=1e-12 else int(u*vv>0));a2+=weight*(abs(u)-abs(vv))**2;checks+=2
    assert abs(a1-observed)<1e-12 and abs(a2-gap)<1e-10
    deletions=[]
    for p in ps:
        i,ww,_,s=comparisons(cells,p)
        rr={"plant":p,**s,"scored":valid(s)}
        if rr["scored"]:
            r,g,t=score(y,i,ww);rr.update(rank=float(r),gap=float(g))
        deletions.append(rr)
    result.update(rank=glob,subfamily=subf,gap=gref,holm=adj,raw_rank=float(raw_rank),ties=float(ties),raw_ties=float(raw_ties),movable_cells=sum(len(g) for g in sub.values() if len(g)>1),subfamily_pair_diagnostics=rel,signed_gap=float(np.sum((d-e)**2*w)),mean_abs_probability_gap_change=float(np.sum(np.abs(np.abs(dq)-np.abs(eq))*w)),wls_residual_max=residual,readback={"checks":checks,"rank_error":abs(a1-observed),"gap_error":abs(a2-gap)},deletions=deletions,cell_ledger=cells,context_ledger=ledger)
    return result
def main():
    p=argparse.ArgumentParser();p.add_argument("source",type=pathlib.Path);p.add_argument("output",type=pathlib.Path);args=p.parse_args()
    rows,fam,eff,flow,plants,audit=read(args.source)
    arms={}
    for i,(name,bands,cut,cap) in enumerate([
        ("primary",LEVEL,5,30),("min10",LEVEL,10,30),("uncapped",LEVEL,5,math.inf),
        ("low_middle",LEVEL[:2],5,30),("low_middle_min10",LEVEL[:2],10,30),("low_middle_uncapped",LEVEL[:2],5,math.inf)]):
        arms[name]=arm(rows,fam,eff,flow,plants,bands,cut,cap,20261209+i)
    out={"audit":audit,"arms":arms,"source_sha256":SHA,"simulations":N}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    short={k:{a:b for a,b in v.items() if a not in ("cell_ledger","context_ledger","deletions")} | {"deletion_range":([min(q["rank"] for q in v["deletions"] if q["scored"]),max(q["rank"] for q in v["deletions"] if q["scored"])] if any(q["scored"] for q in v.get("deletions",[])) else None),"deletions_all_supported":all(q["scored"] for q in v.get("deletions",[]))} for k,v in arms.items()}
    print("H1_SUMMARY "+json.dumps({"audit":audit,"arms":short},allow_nan=False))
    print("H1_RESULT_SHA256 "+hashlib.sha256(args.output.read_bytes()).hexdigest())
if __name__=="__main__":main()
