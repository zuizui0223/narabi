import pathlib, hashlib, json, collections, itertools, math
import numpy as np, openpyxl, xlrd
ROOT=pathlib.Path('intake')
N=4999
def ck(x,msg):
    if not x:raise ValueError(msg)
def norm(x):return str(x).strip() if x is not None else ''
def ident(x):
    if isinstance(x,(int,float)) and x==int(x):return str(int(x))
    return norm(x)
def verify(p,sha):ck(hashlib.sha256(p.read_bytes()).hexdigest()==sha,'source hash')
def read():
    p=ROOT/'4643701/Mottl_mosaic_2020_Oikos.xlsx'
    verify(p,'524ffa464bd85efac88ec64afe94c239df4480bbefbb3532007d6a936582df3d')
    w=openpyxl.load_workbook(p,read_only=True,data_only=True)
    tree={}
    for r in w['TreeData'].iter_rows(min_row=2,values_only=True):
        if not ident(r[0]):continue
        key=ident(r[0]);v=(r[8],r[9])
        ck(key not in tree or tree[key]==v,'duplicate tree coordinates')
        tree[key]=v
    taxa={}
    for r in w['AntSpeciesTable'].iter_rows(min_row=2,values_only=True):
        if norm(r[0]):taxa[norm(r[0])]=(r[1],r[2],r[3],r[4])
    baits={};duplicates=[];other=collections.Counter()
    for r in w['Baits_summary'].iter_rows(min_row=2,values_only=True):
        if not norm(r[1]):
            if any(x is not None for x in r[:6]):other['no_bait']+=1
            continue
        t,b,h,s=ident(r[0]),norm(r[1]),r[2],norm(r[3])
        ck(t in tree and isinstance(h,(int,float)) and np.isfinite(h),'invalid tree/height '+str(r[:4]))
        ck(b not in baits or baits[b][:2]==(t,h),'bait metadata conflict')
        if b not in baits:baits[b]=(t,h,set())
        if s in taxa:
            if s in baits[b][2]:duplicates.append((b,s))
            baits[b][2].add(s)
        else:other[s]+=1
    trees={x[0] for x in baits.values()}
    seen={s for _,_,ss in baits.values() for s in ss}
    counts=collections.Counter(s for _,_,ss in baits.values() for s in ss)
    diff=[(s,counts[s],taxa[s][0]) for s in taxa if counts[s]!=taxa[s][0]]
    audit=dict(baits=len(baits),trees=len(trees),species=len(seen),taxa=len(taxa),occupied=sum(bool(s) for _,_,s in baits.values()),duplicate=len(duplicates),unknown=other,heights=sorted(set(x[1] for x in baits.values())),count_mismatch=diff,coord_range=[[min(tree[t][j] for t in trees),max(tree[t][j] for t in trees)] for j in (0,1)])
    print('AUDIT',json.dumps(audit,default=str),flush=True)
    ck((len(baits),len(trees),len(seen))==(1127,225,57),'census gate')
    dupcounts=collections.Counter(s for b,s in duplicates)
    ck(all(counts[s]+dupcounts[s]==taxa[s][0] for s in taxa),'raw record totals not reconciled')
    ck(set(other)<= {'zeroprotocol','ANTxxxx'},'unrecognized status codes')
    ck(len(duplicates)==4,'unexpected duplicate count')
    audit['raw_tally_reconciled']=True
    audit['duplicate_keys']=duplicates
    audit['scope']='unique known species-bait detections; ANTxxxx unknown taxon retained only as bait effort'
    print('AUDIT_RECONCILED',json.dumps(audit,default=str),flush=True)
    ck(all(all(isinstance(v,(int,float)) and np.isfinite(v) and 0<=v<=300 for v in tree[t]) for t in trees),'focal coordinate gate')
    return baits,tree,taxa,audit
def analyze(baits,tree,taxa,lo,hi,block,cut,weight=True,drop=False,seed=1208,bootstrap=False):
    # Construct all baits including zeros, and fixed 5m availability bins.
    groups=collections.defaultdict(list)
    for b,(t,h,ss) in sorted(baits.items()):
        if not lo<=h<=hi:continue
        x,y=tree[t];a=(min(int(x//block),int(math.ceil(300/block))-1),min(int(y//block),int(math.ceil(300/block))-1))
        groups[a].append((t,h,ss))
    rows=[];eff={};rng=np.random.default_rng(seed)
    for a,bb in sorted(groups.items()):
        bins=collections.Counter(math.floor(h/5) for t,h,ss in bb)
        eff[str(a)]=dict(baits=len(bb),trees=len(set(t for t,_,_ in bb)),bins=dict(bins))
        sp=collections.defaultdict(list)
        for t,h,ss in bb:
            for s in sorted(ss):
                if drop and taxa[s][2] in (True,1,'TRUE','True','Yes'):continue
                sp[s].append((t,h,1/bins[math.floor(h/5)] if weight else 1.0))
        trees=sorted(set(t for t,h,ss in bb))
        tix={t:i for i,t in enumerate(trees)}
        bs=np.zeros((0,len(trees)))
        if bootstrap:
            bs=rng.multinomial(len(trees),np.ones(len(trees))/len(trees),size=1999)
        for s,v in sorted(sp.items()):
            if len(v)<cut:continue
            W=sum(w for t,h,w in v);center=sum(h*w for t,h,w in v)/W
            var=None;missing=None
            if bootstrap:
                wi=np.zeros(len(trees));hi0=wi.copy()
                for t,h,w in v:wi[tix[t]]+=w;hi0[tix[t]]+=w*h
                den=bs@wi;ok=den>0;missing=float(1-ok.mean())
                if ok.sum()>=100 and np.count_nonzero(wi)>=2:
                    var=float(np.var((bs@hi0)[ok]/den[ok],ddof=1))
            rows.append(dict(block=str(a),species=s,n=len(v),trees=len(set(t for t,h,w in v)),center=center,var=var,boot_missing=missing))
    by=collections.defaultdict(dict)
    for i,r in enumerate(rows):by[r['block']][r['species']]=i
    ii=[];led=[];repeated=set();pairs=set()
    for a,b in itertools.combinations(sorted(by),2):
        ss=sorted(by[a].keys()&by[b].keys())
        if len(ss)<2:continue
        start=len(ii)
        for s,t in itertools.combinations(ss,2):
            ii.append((by[a][s],by[a][t],by[b][s],by[b][t]));pairs.add((s,t))
        led.append((a,b,len(ss),start,len(ii)));repeated.update(ss)
    out=dict(lo=lo,hi=hi,block_m=block,cut=cut,effort_corrected=weight,drop_dominant=drop,effort=eff,rows=len(rows),species=len({r['species'] for r in rows}),repeated_species=len(repeated),contexts=len(led),pair_comparisons=len(ii),unique_pairs=len(pairs))
    if len(led)<3 or len(repeated)<5:
        out['stop']='insufficient matched support';return out
    i,j,k,l=np.asarray(ii).T
    W=np.concatenate([np.repeat(1/(end-start)/len(led),end-start) for a,b,n,start,end in led])
    y=np.array([r['center'] for r in rows])
    def m(z):
        x=z[:,i]-z[:,j];v=z[:,k]-z[:,l];prod=x*v
        rank=np.where(np.abs(prod)<1e-10,.5,prod>0)
        gap=(np.abs(x)-np.abs(v))**2
        return rank@W,gap@W
    r,g=m(y[None,:]);obs=float(r[0]);og=float(g[0])
    details=[]
    for a,b,n,start,end in led:
        x=y[i[start:end]]-y[j[start:end]];z=y[k[start:end]]-y[l[start:end]]
        details.append(dict(a=a,b=b,shared=n,pairs=end-start,rank=float(np.mean(np.where(np.abs(x*z)<1e-10,.5,x*z>0))),gap=float(np.mean((np.abs(x)-np.abs(z))**2))))
    r0=[];rg=[]
    idx=[np.array(list(d.values())) for d in by.values()]
    genus=collections.defaultdict(list)
    for n,row in enumerate(rows):genus[row['block'],row['species'].split()[0]].append(n)
    for a in range(0,N,64):
        n=min(64,N-a);z=np.tile(y,(n,1));q=z.copy()
        for ids in idx:z[:,ids]=y[ids][np.argsort(rng.random((n,len(ids))),axis=1)]
        for ids0 in genus.values():
            ids=np.array(ids0);q[:,ids]=y[ids][np.argsort(rng.random((n,len(ids))),axis=1)]
        r0.extend(m(z)[0]);rg.extend(m(q)[0])
    def stat(o,z):
        z=np.asarray(z);return dict(obs=o,null=float(z.mean()),p=float((1+(z>=o-1e-12).sum())/(len(z)+1)),null95=np.quantile(z,[.025,.975]).tolist())
    out.update(rank=stat(obs,r0),genus_rank=stat(obs,rg),gap_m2=og,mean_absolute_gap_change_m=float(np.sum(W*np.abs(np.abs(y[i]-y[j])-np.abs(y[k]-y[l])))),ledger=details,centers=rows,leave_block={a:float(np.mean([d['rank'] for d in details if a not in (d['a'],d['b'])])) for a in by if any(a not in (d['a'],d['b']) for d in details)})
    # Gap inference only if every used cell has >=2 occupied trees, finite positive variance and <=10% bootstrap missing.
    used=set(np.asarray(ii).ravel().tolist())
    ok=bootstrap and all(rows[x]['var'] is not None and rows[x]['var']>1e-10 and rows[x]['boot_missing']<=.1 for x in used)
    if ok:
        # Restrict additive fit to rows actually used; unused rows can have undefined variance.
        sel=sorted(used);v=np.array([rows[x]['var'] for x in sel]);zz=y[sel]
        sp=sorted({rows[x]['species'] for x in sel});blocks=sorted({rows[x]['block'] for x in sel})
        X=np.column_stack([[rows[x]['species']==s for x in sel] for s in sp]+[[rows[x]['block']==b for x in sel] for b in blocks]).astype(float)
        sw=1/np.sqrt(v);mu=X@np.linalg.lstsq(X*sw[:,None],zz*sw,rcond=None)[0]
        sim=[]
        for a in range(0,N,64):
            n=min(64,N-a);z=np.tile(y,(n,1));z[:,sel]=mu+rng.normal(size=(n,len(sel)))*np.sqrt(v);sim.extend(m(z)[1])
        out['gap_null']=stat(og,sim);out['gap_null']['ratio']=og/out['gap_null']['null']
    elif bootstrap:out['gap_stop']='cluster variance gate failed'
    return out
def beetle_schema():
    p=ROOT/'4931699/FITBeetleData_CzechRepublic_2007+2008.xls'
    verify(p,'200dc330ed3c135670b6fcff6d800ad468f4ec4b9acae3ff0791dd7e04ebc902')
    w=xlrd.open_workbook(p)
    for s in w.sheets():
        print('BEETLE_SHEET',s.name,s.nrows,s.ncols,flush=True)
        for i in range(min(4,s.nrows)):print('BEETLE_ROW',json.dumps(s.row_values(i)[:40],default=str),flush=True)
if __name__=='__main__':
    beetle_schema()
    baits,tree,taxa,audit=read()
    specs=[('primary',0,20,150,5,True,False,True),('canopy',10,20,150,5,True,False,True),('uncorrected',0,20,150,5,False,False,False),('canopy_uncorrected',10,20,150,5,False,False,False),('min10',0,20,150,10,True,False,False),('canopy_min10',10,20,150,10,True,False,False),('full',0,35,150,5,True,False,False),('canopy_full',10,35,150,5,True,False,False),('100m',0,20,100,5,True,False,False),('canopy_100m',10,20,100,5,True,False,False),('no_dominant',0,20,150,5,True,True,False),('canopy_no_dominant',10,20,150,5,True,True,False)]
    out={'audit':audit}
    for n,(name,lo,hi,block,cut,weight,drop,bs) in enumerate(specs):
        out[name]=analyze(baits,tree,taxa,lo,hi,block,cut,weight,drop,seed=120812+n,bootstrap=bs)
    if all('rank' in out[x] for x in ('primary','canopy')):
        order=sorted(('primary','canopy'),key=lambda x:out[x]['rank']['p']);prev=0
        for k,x in enumerate(order):
            prev=max(prev,min(1,out[x]['rank']['p']*(2-k)));out[x]['rank']['holm']=prev
    for name,*_ in specs:print('RESULT',name,json.dumps({k:v for k,v in out[name].items() if k not in ('ledger','centers','effort','leave_block')},default=str),flush=True)
    pathlib.Path('n3_results.json').write_text(json.dumps(out,indent=2,default=str,allow_nan=False))
