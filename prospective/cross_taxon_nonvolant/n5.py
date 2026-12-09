import urllib.request,pathlib,hashlib,zipfile,io,json,collections,itertools,re
import numpy as np,openpyxl
N=4999
url='https://zenodo.org/api/records/16912015/files/KatkaSam-CATEX_BABE-CATEX_BABE.zip/content'
z=None
for u in [url,'https://zenodo.org/records/16912015/files/KatkaSam-CATEX_BABE-CATEX_BABE.zip?download=1','https://github.com/KatkaSam/CATEX_BABE/archive/refs/tags/CATEX_BABE.zip']:
    try:
        with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Research reproducibility audit'}),timeout=30) as r: v=r.read()
        md5=hashlib.md5(v).hexdigest()
        print('ARCHIVE',u,len(v),md5,flush=True)
        if md5=='997a0092543ed5141d7c4e1cc68cbf39':
            z=v;break
    except Exception as e:print('ARCHIVE_ERROR',u,repr(e),flush=True)
assert z is not None,'No byte-identical CC BY archive verified'
with zipfile.ZipFile(io.BytesIO(z)) as a:
    fn=[f for f in a.namelist() if f.endswith('/data/input/CATEX_birds_Raw.xlsx')]
    assert len(fn)==1,fn
    b=a.read(fn[0])
assert hashlib.sha256(b).hexdigest()=='e4720d390b3df9d72e3a8a2dce2190346ac5e486e034deb553ed21f94c79e829'
w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
s=w['Sheet1']
h=list(next(s.iter_rows(min_row=1,max_row=1,values_only=True)))
assert h==['Sample','Strata','Day','Time','Method','Species','Mean weight given in literature','Feeding_notes','GuildAnal_Ingleaners'],h
def norm(x):return ' '.join(str(x).strip().split()) if x is not None else ''
rows=[];raw=collections.Counter();bad=collections.Counter();guilds=collections.defaultdict(set)
for rr in s.iter_rows(min_row=2,values_only=True):
    if all(x is None for x in rr):bad['blank row']+=1;continue
    site,layer,day,time,method,sp,weight,food,guild=rr
    site,layer,method,sp,food=map(norm,(site,layer,method,sp,food))
    raw[site,method,layer,str(day)]+=1
    if method.lower()!='pointcounts':bad['not pointcounts']+=1;continue
    if layer.lower() not in ('canopy','understory'):bad['not two strata']+=1;continue
    try:
        d=int(day)
        if float(day)!=d:raise ValueError()
    except:bad['invalid day']+=1;continue
    if not site or not sp or re.search(r'\b(unknown|unidentified|unid|sp\.?|spp\.?)\b',sp,re.I):bad['unknown species/site']+=1;continue
    rows.append((site,d,layer.lower(),sp))
    if food:guilds[site,sp].add(food)
audit={'source_sha256':hashlib.sha256(b).hexdigest(),'archive_sha256':hashlib.sha256(z).hexdigest(),'raw_rows':sum(raw.values()),'raw_methods':dict(collections.Counter({k:sum(v for a,v in raw.items() if a[1]==k) for k in {a[1] for a in raw}})),'raw_site_day_layer_method':[list(k)+[v] for k,v in sorted(raw.items())],'exclusions':dict(bad),'retained':len(rows),'sites':{}}
sites=sorted({r[0] for r in rows})
for a in sites:
    rr=[r for r in rows if r[0]==a];audit['sites'][a]={'n':len(rr),'species':len({r[3] for r in rr}),'days':sorted({r[1] for r in rr}),'strata':dict(collections.Counter(r[2] for r in rr))}
print('AUDIT',json.dumps({k:v for k,v in audit.items() if k!='raw_site_day_layer_method'}),flush=True)
def panels(split='firstlast',cut=5,cap=30,conditional=False):
    p=[];stops={}
    for a in sites:
        rr=[r for r in rows if r[0]==a]
        if set(r[1] for r in rr)!=set(range(1,7)):stops[a]='not six day labels 1..6';continue
        cn=collections.Counter()
        for _,day,l,sp in rr:
            t=int(day>3) if split=='firstlast' else int(day%2==0)
            cn[t,sp,l]+=1
        if any(not sum(v for (t,s,l),v in cn.items() if t==i and l==j) for i in (0,1) for j in ('canopy','understory')):
            stops[a]='stratum absent in period';continue
        sp=[]
        for s in sorted({r[3] for r in rr}):
            vals=[[cn[t,s,l] for l in ('understory','canopy')] for t in (0,1)]
            if any(sum(v)<cut for v in vals):continue
            g=guilds[a,s]
            if conditional and len(g)!=1:continue
            sp.append((s,vals,next(iter(g)) if len(g)==1 else None))
        if len(sp)<5:stops[a]={'matched_species':len(sp)};continue
        vals=np.array([x[1] for x in sp],dtype=float)
        n=vals.sum(axis=2);vv=vals*np.minimum(n,cap)[:,:,None]/n[:,:,None]+.5
        y=np.log(vv[:,:,1]/vv[:,:,0]);v=(1/vv).sum(axis=2);q=vals[:,:,1]/n
        p.append({'site':a,'sp':[x[0] for x in sp],'guild':[x[2] for x in sp],'y':y,'v':v,'q':q,'count':int(vals.sum())})
    return p,stops
def analyze(p,seed,conditional=False,gap=True):
    rng=np.random.default_rng(seed);ledger=[];null=[];gn=[]
    for r in p:
        y,v,q=r['y'],r['v'],r['q'];n=len(y);i,j=np.triu_indices(n,k=1)
        def stat(a,b):
            d=a[:,i]-a[:,j];e=b[:,i]-b[:,j]
            return np.where(abs(d*e)<=1e-12,.5,d*e>0).mean(axis=1),((abs(d)-abs(e))**2).mean(axis=1)
        ob,og=stat(y[:,0][None,:],y[:,1][None,:]);raw,_=stat(q[:,0][None,:],q[:,1][None,:])
        tie=np.abs((q[i,0]-q[j,0])*(q[i,1]-q[j,1]))<=1e-12
        groups=collections.defaultdict(list)
        for k,g in enumerate(r['guild']):groups[g].append(k)
        idx=[np.array(x) for x in groups.values() if len(x)>1]
        # fixed additive site-specific species + period fit; WLS
        X=np.column_stack([np.repeat(np.eye(n),2,axis=0),np.tile([0,1],n)]);sv=1/np.sqrt(v.ravel());mu=(X@np.linalg.lstsq(X*sv[:,None],y.ravel()*sv,rcond=None)[0]).reshape(n,2)
        rn=[];g0=[]
        for start in range(0,N,128):
            k=min(128,N-start);a=np.tile(y[:,0],(k,1));b=np.tile(y[:,1],(k,1))
            if conditional:
                for ids in idx:b[:,ids]=y[ids,1][np.argsort(rng.random((k,len(ids))),axis=1)]
            else:b=y[:,1][np.argsort(rng.random((k,n)),axis=1)]
            rn.extend(stat(a,b)[0])
            if gap:
                sim=mu[None,:,:]+rng.normal(size=(k,n,2))*np.sqrt(v)[None,:,:]
                g0.extend(stat(sim[:,:,0],sim[:,:,1])[1])
        null.append(rn)
        if gap:gn.append(g0)
        ledger.append(dict(site=r['site'],species=n,pairs=len(i),detections=r['count'],rank=float(ob[0]),raw_rank=float(raw[0]),raw_tie=float(tie.mean()),null=float(np.mean(rn)),p=float((1+sum(x>=ob[0]-1e-12 for x in rn))/(N+1)),gap=float(og[0]),gap_null=float(np.mean(g0)) if gap else None,gap_p=float((1+sum(x>=og[0]-1e-12 for x in g0))/(N+1)) if gap else None,movable_species=sum(len(a) for a in idx),guilds=len(groups)))
    if len(p)<3:return {'stop':'fewer than 3 site panels','sites':len(p),'ledger':ledger}
    obs=np.mean([r['rank'] for r in ledger]);nn=np.mean(null,axis=0)
    ret=dict(sites=len(p),species_site=sum(r['species'] for r in ledger),pairs=sum(r['pairs'] for r in ledger),rank=float(obs),raw_rank=float(np.mean([r['raw_rank'] for r in ledger])),raw_tie=float(np.mean([r['raw_tie'] for r in ledger])),null=float(nn.mean()),p=float((1+sum(nn>=obs-1e-12))/(N+1)),ledger=ledger,leave_site={r['site']:float(np.mean([s['rank'] for s in ledger if s['site']!=r['site']])) for r in ledger})
    if gap:
        ob=np.mean([r['gap'] for r in ledger]);gnn=np.mean(gn,axis=0)
        ret.update(gap_ratio=float(ob/gnn.mean()),gap_p=float((1+sum(gnn>=ob-1e-12))/(N+1)))
    return ret
out={'audit':audit}
for k,(split,cut,cap,conditional) in enumerate([('firstlast',5,30,False),('firstlast',5,30,True),('oddeven',5,30,False),('firstlast',10,30,False),('firstlast',5,np.inf,False)]):
    name=['primary','guild_conditioned','odd_even','min10','uncapped'][k]
    p,stop=panels(split,cut,cap,conditional)
    out[name]=analyze(p,120815+k,conditional,not conditional);out[name]['stops']=stop
    print('RESULT',name,json.dumps(out[name]),flush=True)
if 'p' in out['primary'] and 'p' in out['guild_conditioned']:
    order=sorted(['primary','guild_conditioned'],key=lambda k:out[k]['p']);last=0
    for i,k in enumerate(order):last=max(last,min(1,(2-i)*out[k]['p']));out[k]['holm']=last
    print('HOLM',json.dumps({k:out[k]['holm'] for k in order}),flush=True)
# Exact common-name support only, no biological cross-site identity certification.
z=collections.Counter((a,s) for a,d,l,s in rows);cross=[]
for a,b in itertools.combinations(sites,2):
    common=sorted(s for x,s in z if x==a and z[a,s]>=5 and z[b,s]>=5)
    cross.append(dict(a=a,b=b,n=len(common),labels=common))
out['cross_site_support']=cross
print('CROSS_SUPPORT',json.dumps(cross),flush=True)
# Save only aggregate site results / no source data redistribution.
out['audit'].pop('raw_site_day_layer_method')
pathlib.Path('n5_results.json').write_text(json.dumps(out,indent=2,allow_nan=False))
