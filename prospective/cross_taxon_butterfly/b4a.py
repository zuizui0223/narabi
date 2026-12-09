import pathlib,hashlib,json,collections,re,itertools,sys
import openpyxl,numpy as np
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'cross_taxon_nonvolant'))
from n1 import analyze,build
p=pathlib.Path('intake/17294046/Zelondo.xlsx')
assert hashlib.sha256(p.read_bytes()).hexdigest()=='9c7ed71c8eb1b3aef9ccf967f52b963bb8272f6cecdf1d92c80519a499b6852e'
w=openpyxl.load_workbook(p,read_only=True,data_only=True)
s=w['Total'];it=s.iter_rows(min_col=1,max_col=18,values_only=True)
h=list(next(it))
assert h[:18]==['Código','Family','SubFamily','Complete_Name','Género','Especie','Subespecie','Parcela','PosicionParcela','Estrato','DiaDeColeccion','MesColeccion','AñoDeColeccion','Numero mes coleccion','Season','Modo de colección','Cebo','Localidad'],h
def norm(x):return ' '.join(str(x).strip().split()) if x is not None else ''
def low(x):return norm(x).lower()
raw=[];excluded=collections.Counter();tax=collections.defaultdict(set);ids=collections.Counter()
for r in it:
    if not any(x is not None for x in r):excluded['empty']+=1;continue
    code,f,sf,sp,g,e,ss,plot,pos,layer,day,month,year,mnum,season,method,bait,site=r
    if not norm(sp) or not norm(site):excluded['missing species/site']+=1;continue
    raw.append((norm(code),norm(sp),norm(g),norm(e),norm(f),norm(sf),norm(plot),norm(pos),low(layer),norm(day),norm(month),norm(year),low(season),low(method),low(bait),norm(site)))
    if code is not None:ids[norm(code)]+=1
    tax[norm(sp)].add((norm(g),norm(e),norm(f),norm(sf)))
print('SOURCE_AUDIT',json.dumps(dict(rows=len(raw),exclusions=excluded,duplicate_id=sum(v-1 for v in ids.values() if v>1),id_examples=[k for k,v in ids.items() if v>1][:10],methods=collections.Counter(r[13] for r in raw),strata=collections.Counter(r[8] for r in raw),bait=collections.Counter(r[14] for r in raw),seasons=collections.Counter(r[12] for r in raw),sites=collections.Counter(r[15] for r in raw),years={a:sorted({r[11] for r in raw if r[15]==a}) for a in sorted({r[15] for r in raw})},taxa=len(tax),taxonomy_conflicts={k:sorted(v) for k,v in tax.items() if len(v)>1}),ensure_ascii=False),flush=True)
allowed={'dosel':'hi','sotobosque':'lo','sotobosque ':'lo','understory':'lo','canopy':'hi','subdosel':'lo'}
# subdosel is not automatically equivalent to understory; exclude if present.
allowed.pop('subdosel')
rows=[r for r in raw if r[13]=='trampa' and r[8] in allowed and r[14] in ('banana','shrimp') and len(tax[r[1]])==1]
assert rows,'no eligible trap observations'
sites=sorted({r[15] for r in rows})
def records(baits):
    counts=collections.Counter(); avail=collections.Counter((r[15],r[14],allowed[r[8]]) for r in rows)
    valid={(a,b) for a in sites for b in baits if avail[a,b,'lo'] and avail[a,b,'hi']}
    for r in rows:
        a,b=r[15],r[14]
        if (a,b) in valid:counts[a,r[1],allowed[r[8]]]+=1
    rr=[]
    for a,s in sorted({(a,s) for a,s,l in counts}):rr.append((a,s,counts[a,s,'lo'],counts[a,s,'hi'],1,1))
    return rr,sorted(valid)
def run(rr,cut,cap,seed):
    r,by,ix,led=build(rr,cut,cap)
    repeated=set();pairs=set()
    for a,b,n,c,d in led:
        shared=sorted(by[a].keys()&by[b].keys());repeated.update(shared);pairs.update(itertools.combinations(shared,2))
    support=dict(contexts=len(led),taxa_in_pairs=len(repeated),unique_pairs=len(pairs),comparisons=len(ix),localities=len(by),shared_by_pair=[dict(a=a,b=b,shared=n) for a,b,n,c,d in led])
    if len(led)<3 or len(repeated)<5:return dict(stop='insufficient matched support',support=support)
    z=analyze(rr,{},cut,cap,seed);z['support']=support;return z
out={'scope':'same-method released workbook; no measured effort offsets','source':{'rows':len(raw),'eligible':len(rows),'sites':sites,'taxonomy_conflicts':sum(len(v)>1 for v in tax.values())},'results':{}}
for name,baits,cut,cap,seed in [('banana',['banana'],5,30,120811),('shrimp',['shrimp'],5,30,120812),('pooled',['banana','shrimp'],5,30,120813),('banana_min10',['banana'],10,30,120814),('banana_uncapped',['banana'],5,np.inf,120815)]:
    rr,valid=records(baits);z=run(rr,cut,cap,seed);z['valid_site_baits']=valid;z['eligible_records']=sum(r[2]+r[3] for r in rr);out['results'][name]=z
    print('RESULT',name,json.dumps({k:v for k,v in z.items() if k!='ledger'},ensure_ascii=False),flush=True)
pathlib.Path('b4a_results.json').write_text(json.dumps(out,indent=2,ensure_ascii=False,allow_nan=False))
