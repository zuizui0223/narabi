import pathlib,hashlib,json,collections,itertools,sys
import openpyxl,numpy as np
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'cross_taxon_nonvolant'))
from n1 import build
p=pathlib.Path('intake/17294046/Zelondo.xlsx')
assert hashlib.sha256(p.read_bytes()).hexdigest()=='9c7ed71c8eb1b3aef9ccf967f52b963bb8272f6cecdf1d92c80519a499b6852e'
w=openpyxl.load_workbook(p,read_only=True,data_only=True)
it=w['Total'].iter_rows(min_col=1,max_col=18,values_only=True);header=next(it)
def norm(x):return ' '.join(str(x).strip().split()) if x is not None else ''
rows=[tuple(norm(x) for x in r) for r in it if any(x is not None for x in r)]
assert len(rows)==7046 and all(r[15].lower()=='trampa' for r in rows)
assert all(r[9].lower() in ('dosel','sotobosque') and r[16].lower() in ('banana','shrimp') for r in rows)
assert all(r[3] and r[17] and r[7] and r[8] and r[10] and r[11] and r[12] for r in rows)
# Exact capture rows vs one species detection per occupied trap-day; no inference of empty trap effort.
full=set(rows);idmap=collections.defaultdict(list)
for r in rows:idmap[r[0]].append(r)
dupids=[v for v in idmap.values() if len(v)>1]
tax={}
for r in rows:
    k=r[3];z=(r[4],r[2],r[1])
    assert k not in tax or tax[k]==z
    tax[k]=z
def event(r):return (r[17],r[7],r[8],r[9].lower(),r[10],r[11],r[12],r[16].lower(),r[3])
ev=set(event(r) for r in rows)
print('AUDIT',json.dumps(dict(records=len(rows),exact_unique=len(full),duplicate_code_groups=len(dupids),duplicate_codes_across_species=sum(len({r[3] for r in v})>1 for v in dupids),duplicate_codes_across_localities=sum(len({r[17] for r in v})>1 for v in dupids),duplicate_codes_across_years=sum(len({r[12] for r in v})>1 for v in dupids),unique_species_trap_days=len(ev),site_years={a:sorted({r[12] for r in rows if r[17]==a}) for a in sorted({r[17] for r in rows})}),ensure_ascii=False),flush=True)
def getcounts(bait,unit,season=None):
    rr=[r for r in rows if (bait=='pooled' or r[16].lower()==bait) and (season is None or r[14].lower()==season)]
    if unit=='dedup':rr=list(set(rr))
    if unit=='incidence':rr=list(set(event(r) for r in rr));counts=collections.Counter((r[0],r[8],r[3]) for r in rr)
    else:counts=collections.Counter((r[17],r[3],r[9].lower()) for r in rr)
    return [(a,s,counts[a,s,'sotobosque'],counts[a,s,'dosel'],1,1) for a,s in sorted({(a,s) for a,s,l in counts})]
def analyze(rr,seed,cut=5):
    r,by,ix,ledger=build(rr,cut,30)
    rpt=set()
    for a,b,n,c,d in ledger:rpt.update(by[a].keys()&by[b].keys())
    if len(ledger)<3 or len(rpt)<5:return dict(stop='support',contexts=len(ledger),shared_species=len(rpt),comparisons=len(ix))
    y=np.array([x[6] for x in r]);q=np.array([x[8] for x in r]);i,j,k,l=ix.T
    W=np.concatenate([np.repeat(1/(d-c)/len(ledger),d-c) for a,b,n,c,d in ledger])
    def stat(z):
        prod=(z[:,i]-z[:,j])*(z[:,k]-z[:,l])
        return np.where(abs(prod)<=1e-12,.5,prod>0)@W
    obs=float(stat(y[None,:])[0]);raw=float(stat(q[None,:])[0])
    output={'rank':obs,'raw_rank':raw,'contexts':len(ledger),'shared_species':len(rpt),'comparisons':len(ix),'site_cells':len(r),'conditional':{}}
    rng=np.random.default_rng(seed)
    for level in ('all','subfamily','genus'):
        gg=collections.defaultdict(list)
        for z,row in enumerate(r):
            a,s=row[:2];key='' if level=='all' else tax[s][1 if level=='subfamily' else 0]
            # Unknown taxon labels not pooled into artificial groups.
            if level!='all' and not key:key='missing|'+s
            gg[a,key].append(z)
        groups=[np.array(v) for v in gg.values() if len(v)>1]
        null=[];rn=[]
        for start in range(0,4999,64):
            n=min(64,4999-start);v=np.tile(y,(n,1));u=np.tile(q,(n,1))
            for ids in groups:
                perm=np.argsort(rng.random((n,len(ids))),axis=1);v[:,ids]=y[ids][perm];u[:,ids]=q[ids][perm]
            null.extend(stat(v));rn.extend(stat(u))
        output['conditional'][level]={'null':float(np.mean(null)),'p':float((1+sum(v>=obs-1e-12 for v in null))/5000),'raw_null':float(np.mean(rn)),'raw_p':float((1+sum(v>=raw-1e-12 for v in rn))/5000),'movable_cells':sum(map(len,groups)),'groups':len(groups)}
    return output
out={}
for n,(bait,unit,season) in enumerate(itertools.product(('banana','shrimp','pooled'),('capture','dedup','incidence'),(None,))):
    key=f'{bait}_{unit}';out[key]=analyze(getcounts(bait,unit,season),120900+n)
    print('RESULT',key,json.dumps(out[key]),flush=True)
for n,season in enumerate(('wet','dry')):
    key='pooled_'+season;out[key]=analyze(getcounts('pooled','capture',season),120930+n)
    print('RESULT',key,json.dumps(out[key]),flush=True)
pathlib.Path('b4a_readback.json').write_text(json.dumps(out,indent=2,allow_nan=False))
