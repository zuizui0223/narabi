import csv, hashlib, io, itertools, json, re, sys
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
N=4999
def require(x,msg):
    if not x: raise ValueError(msg)
def norm(s): return re.sub(r'[^a-z0-9]','',s.strip().lower())
def read(path):
    b=Path(path).read_bytes()
    s=b.decode('utf-8-sig')
    dialect=csv.Sniffer().sniff(s[:32768],delimiters=',;\t')
    rr=csv.DictReader(io.StringIO(s),dialect=dialect)
    keys={norm(k):k for k in rr.fieldnames}
    required=['sampleid','speciesnrfamilies','family','plot','plottype','stratum','samplecode','date']
    require(all(k in keys for k in required),f'columns {rr.fieldnames}')
    r=[{k:(x[keys[k]] or '').strip() for k in required} for x in rr]
    require(all(all(x.values()) for x in r),'blank required field')
    require(len(r)==12472 and len({x['sampleid'] for x in r})==len(r),'unexpected individual census')
    species={x['speciesnrfamilies'] for x in r}
    require(len(species)==676,f'species census {len(species)}')
    plots=sorted({x['plot'] for x in r})
    require(len(plots)==8,f'plot census {plots}')
    fam=defaultdict(set); hab=defaultdict(set); events=defaultdict(set); samplemap=defaultdict(set)
    counts=defaultdict(Counter)
    for x in r:
        p,sp,st=x['plot'],x['speciesnrfamilies'],x['stratum'].lower()
        require(st in ['canopy','understory'],f'bad layer {st}')
        fam[sp].add(x['family']); hab[p].add(x['plottype'])
        events[p,st].add((x['samplecode'],x['date']))
        samplemap[x['samplecode']].add((p,st,x['date']))
        counts[p,sp][st]+=1
    require(all(len(v)==1 for v in fam.values()) and all(len(v)==1 for v in hab.values()),'inconsistent taxonomy or plot type')
    fam={s:next(iter(v)) for s,v in fam.items()};hab={p:next(iter(v)) for p,v in hab.items()}
    require(sorted(Counter(hab.values()).values())==[2,2,2,2],f'habitat census {hab}')
    require(len(samplemap)==48 and all(len(v)==1 for v in samplemap.values()),'sample code mismatch')
    for p in plots:
        a,b=events[p,'canopy'],events[p,'understory']
        require(len(a)==len(b)==3 and {d for _,d in a}=={d for _,d in b},f'unpaired dates {p}: {a} {b}')
    audit=dict(sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),individuals=len(r),species=len(species),plots=plots,habitats=hab,samples=len(samplemap),layer_counts=dict(Counter(x['stratum'].lower() for x in r)),family_counts=dict(Counter(fam.values())))
    return counts,fam,hab,audit
def holm(ps):
    a=np.array(ps); order=np.argsort(a); b=np.empty(len(a)); b[order]=np.minimum(1,np.maximum.accumulate((len(a)-np.arange(len(a)))*a[order]));return b.tolist()
def fit(counts,fam,hab,cut,cap,seed):
    rows=[]
    for (p,s),c in sorted(counts.items()):
        l,h=c['understory'],c['canopy'];n=l+h
        if n<cut: continue
        t=min(n,cap)/n
        lo,hi=l*t+.5,h*t+.5
        rows.append((p,s,l,h,np.log(hi/lo),1/lo+1/hi))
    plots=sorted({r[0] for r in rows}); species=sorted({r[1] for r in rows})
    pi={p:np.array([i for i,r in enumerate(rows) if r[0]==p]) for p in plots}
    groups=[np.array([i for i in ix if fam[rows[i][1]]==f]) for ix in pi.values() for f in sorted({fam[rows[i][1]] for i in ix})]
    y=np.array([r[4] for r in rows]); v=np.array([r[5] for r in rows])
    def logistic(x): return 1/(1+np.exp(-x))
    cs=[]
    for p,t in itertools.combinations(plots,2):
        a={rows[i][1]:i for i in pi[p]}; b={rows[i][1]:i for i in pi[t]}
        shared=sorted(a.keys() & b.keys())
        pp=list(itertools.combinations(shared,2))
        if not pp: continue
        ix=np.array([[a[s],a[z],b[s],b[z]] for s,z in pp])
        within=np.array([fam[s]==fam[z] for s,z in pp])
        cs.append((p,t,ix,within,len(shared)))
    require(len(cs)>0,'no matched plot pairs')
    def m(y):
        out=[]
        for p,t,ix,w,ns in cs:
            a,b,c,d=ix.T
            u=y[:,a]-y[:,b]; z=y[:,c]-y[:,d]
            prod=u*z
            rank=np.mean(np.where(np.abs(prod)<=1e-12,.5,prod>0),axis=1)
            gap=np.mean((np.abs(u)-np.abs(z))**2,axis=1)
            signed=np.mean((u-z)**2,axis=1)
            out.append(np.stack([rank,gap,signed],axis=1))
        return np.mean(out,axis=0)
    obs=m(y[None,:])[0]
    # additive species + plot fixed effects (rank-deficiency harmless; fitted values unique)
    design=np.column_stack([np.array([r[1]==s for r in rows]) for s in species]+[np.array([r[0]==p for r in rows]) for p in plots]).astype(float)
    sw=1/np.sqrt(v); coef=np.linalg.lstsq(design*sw[:,None],y*sw,rcond=None)[0];mu=design@coef
    rng=np.random.default_rng(seed)
    sims=np.empty((N,3)); nullrank=np.empty((N,2))
    for k in range(0,N,64):
        n=min(64,N-k)
        rand=np.tile(y,(n,1)); within=np.tile(y,(n,1))
        for ix in pi.values():
            rand[:,ix]=y[ix][np.argsort(rng.random((n,len(ix))),axis=1)]
        for ix in groups:
            within[:,ix]=y[ix][np.argsort(rng.random((n,len(ix))),axis=1)]
        nullrank[k:k+n,0]=m(rand)[:,0]
        nullrank[k:k+n,1]=m(within)[:,0]
        sims[k:k+n]=m(mu+rng.normal(size=(n,len(y)))*np.sqrt(v))
    def summary(x,z):
        return dict(observed=float(x),null_mean=float(z.mean()),null95=np.quantile(z,[.025,.975]).tolist(),p=float((1+np.sum(z>=x-1e-12))/(N+1)))
    q=logistic(y); ledger=[]
    for p,t,ix,w,ns in cs:
        a,b,c,d=ix.T;u=y[a]-y[b];z=y[c]-y[d]
        rank=np.where(np.abs(u*z)<=1e-12,.5,u*z>0); gap=(np.abs(u)-np.abs(z))**2
        qgap=np.abs(np.abs(q[a]-q[b])-np.abs(q[c]-q[d]))
        def sub(mask):
            return dict(n=int(mask.sum()),rank=float(rank[mask].mean()),gap=float(gap[mask].mean())) if mask.any() else None
        ledger.append(dict(plot1=p,plot2=t,same_habitat=hab[p]==hab[t],shared_species=ns,pairs=len(ix),rank=float(rank.mean()),gap=float(gap.mean()),q_gap_change=float(qgap.mean()),within_family=sub(w),between_family=sub(~w)))
    s=[summary(obs[0],nullrank[:,0]),summary(obs[0],nullrank[:,1]),summary(obs[1],sims[:,1])]
    return dict(cutoff=cut,cap=None if np.isinf(cap) else cap,rows=len(rows),species=len(species),repeat_species=sum(n>1 for n in Counter(r[1] for r in rows).values()),plot_pairs=len(cs),pair_comparisons=sum(x['pairs'] for x in ledger),rank=s[0],rank_family=s[1],absolute_logodds_gap=s[2],gap_ratio=float(obs[1]/sims[:,1].mean()),signed_gap=summary(obs[2],sims[:,2]),holm_primary_family=holm([x['p'] for x in s]),q_gap_change=float(np.mean([x['q_gap_change'] for x in ledger])),leave_plot={p:float(np.mean([x['rank'] for x in ledger if p not in (x['plot1'],x['plot2'])])) for p in plots if any(p not in (x['plot1'],x['plot2']) for x in ledger)},ledger=ledger)
def main():
    counts,fam,hab,audit=read(sys.argv[1])
    print('AUDIT',json.dumps(audit),flush=True)
    res=[]
    for cut,cap,seed in [(5,30,120801),(10,30,120802),(5,np.inf,120803)]:
        s=fit(counts,fam,hab,cut,cap,seed);res.append(s)
        print('RESULT',json.dumps({k:v for k,v in s.items() if k!='ledger'}),flush=True)
    Path('moth_results.json').write_text(json.dumps(dict(audit=audit,results=res),indent=2))
if __name__=='__main__': main()
