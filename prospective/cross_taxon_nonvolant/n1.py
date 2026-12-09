import pathlib,hashlib,zipfile,xml.etree.ElementTree as ET,collections,re,json,sys
import numpy as np
import openpyxl
from itertools import combinations
root=pathlib.Path('intake')
N=4999
def req(x,m):
    if not x: raise ValueError(m)
def verify(p,sha):
    req(hashlib.sha256(p.read_bytes()).hexdigest()==sha,'source SHA mismatch')
def label(x):return re.sub(r'[^A-Z0-9]','',str(x).strip().upper())
def camera(x):
    s=label(x)
    if not re.fullmatch(r'[A-Z0-9]+[TC]',s): return None
    return s[:-1],s[-1]
def source():
    p=root/'zenodo/Haysom_etal_2021_Frontiers.xlsx'
    verify(p,'7c356be1ecae1a4a6a0a118fe2ca508c2afb7277eaf93a1e771df76234084c2a')
    w=openpyxl.load_workbook(p,read_only=True,data_only=True)
    rr=w['Rarefaction_Input']
    h=list(next(rr.iter_rows(min_row=10,max_row=10,values_only=True)))
    req(h[0]=='field_name' and h[1]=='Site','unexpected header')
    sp=h[2:];req(len(sp)==55 and len(set(sp))==55 and all(isinstance(x,str) for x in sp),'species columns')
    loc={};invalid=[];all_missing=0;empty=0
    for row in rr.iter_rows(min_row=11,values_only=True):
        if all(x is None for x in row):empty+=1;continue
        k=camera(row[1]);v=row[2:]
        if not k:
            invalid.append(('camera',str(row[1])[:50]));continue
        if all(x is None or str(x).strip().upper() in ('NA','NAN','') for x in v):
            all_missing+=1;continue
        if not all(isinstance(x,(int,float)) and np.isfinite(x) and x>=0 and x==int(x) for x in v):
            invalid.append(('counts',str(row[1])[:50],str(v[:8])));continue
        n,c=loc.setdefault(k,[0,np.zeros(len(sp),dtype=int)])
        loc[k]=[n+1,c+np.asarray(v,dtype=int)]
    print('SOURCE_AUDIT',json.dumps({'cameras':len(loc),'rows':sum(x[0] for x in loc.values()),'events':int(sum(x[1].sum() for x in loc.values())),'invalid_n':len(invalid),'invalid_examples':invalid[:8],'all_missing':all_missing,'empty':empty,'strata':{s:[sum(v[0] for k,v in loc.items() if k[1]==s),int(sum(v[1].sum() for k,v in loc.items() if k[1]==s))] for s in ('T','C')},'camera_ids':list(sorted(loc))}),flush=True)
    req(not invalid,'invalid camera labels or partly missing counts')
    totals=(sum(x[0] for x in loc.values()),sum(x[1].sum() for x in loc.values()))
    req(totals==(16013,7999),f'released workbook census discrepancy {totals}')
    habitats={}
    for r in w['Ordination_Input'].iter_rows(min_row=11,values_only=True):
        k=camera(r[1])
        if k and str(r[2]).strip().lower() in ('logged','unlogged'):
            hab=str(r[2]).strip().lower()
            req(k[0] not in habitats or habitats[k[0]]==hab,'habitat mismatch')
            habitats[k[0]]=hab
    sites=sorted(set(k[0] for k in loc if (k[0],'T') in loc and (k[0],'C') in loc))
    global_counts={s:[int(sum(loc[(a,t)][1][i] for a in sites)) for t in ('T','C')] for i,s in enumerate(sp)}
    records=[]
    for a in sites:
        el,l=loc[a,'T'];eh,h=loc[a,'C']
        for i,s in enumerate(sp):
            if l[i]+h[i]>0:records.append((a,s,int(l[i]),int(h[i]),el,eh))
    audit=dict(scope='released workbook, not exact article reconstruction',published_totals=[15817,8008],totals=[int(x) for x in totals],species=len(sp),sites=len(sites),habitats=dict(collections.Counter(habitats.get(a,'unknown') for a in sites)),unpaired=[k for k in loc if k[0] not in sites],global_counts=global_counts)
    return records,habitats,audit
def build(records,cut,cap):
    rr=[]
    for a,s,l,h,el,eh in records:
        n=l+h
        if n<cut:continue
        k=min(n,cap)/n
        L=l*k+.5;H=h*k+.5
        y=np.log(H/L)-np.log(eh/el)
        q=(h/eh)/(h/eh+l/el)
        rr.append((a,s,l,h,el,eh,y,1/H+1/L,q))
    by=collections.defaultdict(dict)
    for i,r in enumerate(rr):by[r[0]][r[1]]=i
    ixs=[]; ledger=[]; start=0
    for a,b in combinations(sorted(by),2):
        ss=sorted(by[a].keys() & by[b].keys())
        pp=list(combinations(ss,2))
        if not pp:continue
        ixs.extend((by[a][s],by[a][t],by[b][s],by[b][t]) for s,t in pp)
        ledger.append((a,b,len(ss),start,start+len(pp)))
        start+=len(pp)
    return rr,by,np.array(ixs,dtype=int).reshape(-1,4),ledger
def analyze(records,hab,cut,cap,seed,full=True):
    rr,by,ix,ledger=build(records,cut,cap)
    if len(ledger)<3: return {'cut':cut,'cap':cap if np.isfinite(cap) else None,'contexts':len(ledger),'stop':'insufficient matched contexts'}
    y=np.array([r[6] for r in rr]);v=np.array([r[7] for r in rr]);raw=np.array([r[8] for r in rr]);i,j,k,l=ix.T
    weights=np.concatenate([np.repeat(1/(d-c)/len(ledger),d-c) for a,b,n,c,d in ledger])
    def scores(vals):
        x=vals[:,i]-vals[:,j];z=vals[:,k]-vals[:,l];prod=x*z
        rank=np.where(np.abs(prod)<=1e-12,.5,prod>0)
        gap=(np.abs(x)-np.abs(z))**2
        return rank@weights,gap@weights
    obs,og=scores(y[None,:]);rawobs,_=scores(raw[None,:])
    rawd=(raw[i]-raw[j])*(raw[k]-raw[l]);nonties=np.abs(rawd)>1e-12
    rr_rank=np.where(np.abs(rawd)<=1e-12,.5,rawd>0)
    yy=(y[i]-y[j])*(y[k]-y[l])
    rrank=np.where(np.abs(yy)<=1e-12,.5,yy>0)
    gaps=(np.abs(y[i]-y[j])-np.abs(y[k]-y[l]))**2
    q=1/(1+np.exp(-y));qgap=np.abs(np.abs(q[i]-q[j])-np.abs(q[k]-q[l]))
    details=[dict(a=a,b=b,shared=n,pairs=d-c,rank=float(rrank[c:d].mean()),raw_rank=float(rr_rank[c:d].mean()),raw_informative=int(nonties[c:d].sum()),gap=float(gaps[c:d].mean()),qgap=float(qgap[c:d].mean()),habitat='unknown' if a not in hab or b not in hab else 'same' if hab[a]==hab[b] else 'different') for a,b,n,c,d in ledger]
    sps=sorted({r[1] for r in rr});sites=sorted(by)
    rpt=sum(sum(s in by[a] for a in sites)>1 for s in sps)
    X=np.column_stack([[r[1]==s for r in rr] for s in sps]+[[r[0]==a for r in rr] for a in sites]).astype(float)
    sw=1/np.sqrt(v);mu=X@np.linalg.lstsq(X*sw[:,None],y*sw,rcond=None)[0]
    rg=np.random.default_rng(seed);n0=[];n1=[];ng=[]
    for p in range(0,N,32):
        n=min(32,N-p);yy0=np.tile(y,(n,1));q0=np.tile(raw,(n,1))
        for a,g in by.items():
            ids=np.array(list(g.values()));pp=np.argsort(rg.random((n,len(ids))),axis=1)
            yy0[:,ids]=y[ids][pp];q0[:,ids]=raw[ids][pp]
        n0.extend(scores(yy0)[0]);n1.extend(scores(q0)[0])
        ng.extend(scores(mu+rg.normal(size=(n,len(y)))*np.sqrt(v))[1])
    def st(x,z):
        z=np.asarray(z);return dict(obs=float(x),null=float(z.mean()),ratio=float(x/z.mean()) if z.mean()>0 else None,p=float((1+(z>=x-1e-12).sum())/(N+1)),null95=np.quantile(z,[.025,.975]).tolist())
    stats={'rank':st(obs[0],n0),'raw_rank':st(rawobs[0],n1),'gap':st(og[0],ng)}
    ps=sorted(stats,key=lambda x:stats[x]['p']);prev=0
    for j2,key in enumerate(ps):
        prev=max(prev,min(1,stats[key]['p']*(len(ps)-j2)));stats[key]['holm']=prev
    def summarize(d):
        return dict(contexts=len(d),rank=float(np.mean([x['rank'] for x in d])),raw_rank=float(np.mean([x['raw_rank'] for x in d]))) if d else None
    return dict(cut=cut,cap=cap if np.isfinite(cap) else None,rows=len(rr),species=len(sps),repeat_species=rpt,sites=len(sites),contexts=len(ledger),comparisons=len(ix),stats=stats,raw_tie_weight=float(weights[~nonties].sum()),raw_informative_agreement=float((weights[nonties]*rr_rank[nonties]).sum()/weights[nonties].sum()) if nonties.any() else None,qgap=float(qgap@weights),pair_weighted_rank=float(rrank.mean()),min4=summarize([d for d in details if d['shared']>=4]),habitat={key:summarize([d for d in details if d['habitat']==key]) for key in ('same','different','unknown')},leave_site={a:summarize([d for d in details if a not in (d['a'],d['b'])]) for a in sites},ledger=details)
def ant_xml():
    p=root/'figshare/Lasmar et al. Ecology - Data.xlsx'
    verify(p,'6cd7fb6c719c545c682811385e21dd48ad7a87d986adcb15f32c579d62165af8')
    ns={'m':'http://purl.oclc.org/ooxml/spreadsheetml/main'}
    with zipfile.ZipFile(p) as z:
        print('ANT_XML_MEMBERS',json.dumps(z.namelist()[:50]),flush=True)
        print('ANT_WORKBOOK',z.read('xl/workbook.xml').decode()[:5000],flush=True)
        strings=[]
        if 'xl/sharedStrings.xml' in z.namelist():
            t=ET.fromstring(z.read('xl/sharedStrings.xml'));strings=[''.join(x.itertext()) for x in t.findall('m:si',ns)]
        for f in z.namelist():
            if not re.fullmatch(r'xl/worksheets/sheet\d+\.xml',f):continue
            t=ET.fromstring(z.read(f));rows=t.findall('m:sheetData/m:row',ns)
            print('ANT_SHEET',f,'rows',len(rows),flush=True)
            for row in rows[:12]:
                vals={}
                for c in row.findall('m:c',ns):
                    v=c.find('m:v',ns)
                    if v is not None:
                        val=v.text;vals[c.get('r')]=strings[int(val)] if c.get('t')=='s' else val
                    elif c.get('t')=='inlineStr': vals[c.get('r')]=''.join(c.find('m:is',ns).itertext())
                print('ANT_ROW',json.dumps(vals,ensure_ascii=False)[:3500],flush=True)
if __name__=='__main__':
    try:ant_xml()
    except Exception as e:print('ANT_SCHEMA_ERROR',repr(e),flush=True)
    records,hab,audit=source()
    print('AUDIT',json.dumps(audit),flush=True)
    result={'audit':audit}
    for name,rs,cut,cap,seed in [('primary',records,5,30,120801),('min10',records,10,30,120802),('uncapped',records,5,np.inf,120803),('mixed_global',[r for r in records if min(audit['global_counts'][r[1]])>=5],5,30,120804)]:
        result[name]=analyze(rs,hab,cut,cap,seed)
        print('RESULT',name,json.dumps({k:v for k,v in result[name].items() if k not in ('ledger','leave_site')}),flush=True)
    pathlib.Path('n1_results.json').write_text(json.dumps(result,indent=2,allow_nan=False))
