import zipfile,xml.etree.ElementTree as ET,collections,re,json,pathlib,numpy as np
from n1 import analyze,verify
p=pathlib.Path('intake/figshare/Lasmar et al. Ecology - Data.xlsx')
verify(p,'6cd7fb6c719c545c682811385e21dd48ad7a87d986adcb15f32c579d62165af8')
ns={'m':'http://purl.oclc.org/ooxml/spreadsheetml/main'}
def norm(x):return ' '.join(str(x or '').strip().split())
def biome(x):
    s=re.sub('[^a-z]','',norm(x).lower())
    return {'amamzon':'amazon','amazonia':'amazon','atlanticrainforest':'atlanticforest','atlanticforest':'atlanticforest','atlanticrainfor':'atlanticforest','atlanticrf':'atlanticforest','amazonforest':'amazon'}.get(s,s)
def named(s):
    parts=s.split()
    return len(parts)>=2 and re.fullmatch('[A-Z][a-z]+',parts[0]) is not None and re.fullmatch('[a-z][a-z-]+',parts[1]) is not None and parts[1] not in ('sp','spp','aff','cf','nr','indet','morphospecies') and not re.search(r'\b(?:sp|spp|aff|cf|nr|indet)\.?\b',s,re.I)
def canonical(s):
    return ' '.join(s.split()[:2]) if named(s) else s

def integer(x):
    if norm(x)=='':return 0
    v=float(x)
    assert v==int(v) and v>=0,x
    return int(v)
with zipfile.ZipFile(p) as z:
    st=ET.fromstring(z.read('xl/sharedStrings.xml'))
    ss=[''.join(x.itertext()) for x in st.findall('m:si',ns)]
    def sheet(n):
        t=ET.fromstring(z.read(f'xl/worksheets/sheet{n}.xml'))
        result=[]
        for r in t.findall('m:sheetData/m:row',ns):
            vals={}
            for c in r.findall('m:c',ns):
                v=c.find('m:v',ns)
                if v is not None and v.text is not None:val=ss[int(v.text)] if c.get('t')=='s' else v.text
                elif c.get('t')=='inlineStr':val=''.join(c.find('m:is',ns).itertext())
                else:continue
                vals[re.sub(r'\d+$','',c.get('r'))]=norm(val)
            result.append(vals)
        return result
    a,s,v=sheet(2),sheet(4),sheet(6)
assert a[0]['C']=='Biome' and a[0]['D']=='Transect' and a[0]['E']=='Sampling_point'
assert s[1]['A']=='Biome' and s[1]['B']=='Species'
assert v[0]['H']=='Biome' and v[0]['K']=='Transect' and v[0]['L']=='Bait number' and v[0]['M']=='Species'
bait={};eff=collections.Counter();raw_biomes=collections.Counter();resources=collections.Counter()
for r in a[1:]:
    b=biome(r['C']);tr=int(re.search(r'\d+$',r['D']).group());ba=integer(r['E']);layer=r['F'].lower();key=(b,tr,ba)
    assert key not in bait and layer in ('arboreal','epigaeic','subterranean'),key
    bait[key]=layer;eff[b,tr,layer]+=1;raw_biomes[r['C']]+=1;resources[r['G']]+=1
assert len(bait)==4500 and len(set(k[:2] for k in bait))==60
effb=collections.Counter()
for (b,t,l),e in eff.items():effb[b,l]+=e
aggreg={};skipped=[];ambiguous=set();source_names=collections.defaultdict(set)
for i,r in enumerate(s[3:],4):
    b=biome(r.get('A',''));sp=norm(r.get('B',''))
    if not b or not sp:skipped.append([i,b,sp]);continue
    if b not in {k[0] for k in bait}:skipped.append([i,b,sp]);continue
    key=(b,canonical(sp));source_names[key].add(sp)
    if key in aggreg:
        ambiguous.add(key)
        continue
    aggreg[key]=[integer(r.get(c,'')) for c in ('F','G','H')]
vv=collections.Counter();seen=set();unmatched=[];dups=[]
for r in v[1:]:
    if not norm(r.get('M')):continue
    try:key=(biome(r['H']),integer(r['K']),integer(r['L']))
    except Exception:unmatched.append(['bad key',norm(r.get('H')),norm(r.get('K')),norm(r.get('L'))]);continue
    sp=canonical(norm(r['M']))
    if key not in bait:unmatched.append([*key,sp]);continue
    akey=(*key,sp)
    if akey in seen:dups.append(akey);continue
    seen.add(akey);vv[key[0],key[1],sp,bait[key]]+=1
reb=collections.Counter()
for (b,t,sp,l),n in vv.items():reb[b,sp,l]+=n
layers=('arboreal','epigaeic','subterranean')
diff=[]
for b,sp in set(aggreg)|{(b,sp) for b,sp,l in reb}:
    ag=aggreg.get((b,sp),[0,0,0]);rr=[reb[b,sp,l] for l in layers]
    if ag!=rr:diff.append([b,sp,ag,rr])
verified={k for k,ag in aggreg.items() if k not in ambiguous and ag==[reb[k[0],k[1],l] for l in layers] and k not in {(x[0],x[-1]) for x in unmatched if len(x)==4} and k not in {(x[0],x[-1]) for x in dups}}
audit=dict(scope='named binomial normalization; verified species-biome cells only in transect analysis',verified_cells=len(verified),verified_visits=sum(sum(aggreg[k]) for k in verified),ambiguous=[list(k) for k in sorted(ambiguous)],baits=len(bait),transects=len(set(k[:2] for k in bait)),raw_biomes=dict(raw_biomes),effort={str(k):x for k,x in effb.items()},aggregate_rows=len(aggreg),unique_labels=len({sp for b,sp in aggreg}),named_labels=len({sp for b,sp in aggreg if named(sp)}),aggregate_visits=sum(sum(x) for x in aggreg.values()),voucher_rows=len(v)-1,matched_unique_voucher_visits=len(seen),unmatched_count=len(unmatched),duplicate_count=len(dups),mismatches=len(diff),mismatch_examples=diff[:15],unmatched_examples=unmatched[:8],skipped=skipped[:15],resources=dict(resources))
print('ANT_AUDIT',json.dumps(audit),flush=True)
def makebiome(combine=False):
    out=[]
    for (b,sp),(h,l,d) in aggreg.items():
        if not named(sp) or (b,sp) in ambiguous:continue
        el=effb[b,'epigaeic']
        if combine:l+=d;el+=effb[b,'subterranean']
        if h+l>0:out.append((b,sp,l,h,el,effb[b,'arboreal']))
    return out
def maketransect(local=False):
    out=[]
    for b,t,sp in sorted(set((b,t,sp) for b,t,sp,l in vv)):
        if (b,sp) not in verified or (not local and not named(sp)):continue
        h,l=vv[b,t,sp,'arboreal'],vv[b,t,sp,'epigaeic']
        if l+h>0:out.append((f'{b}:{t}',b+'|'+sp if local else sp,l,h,eff[b,t,'epigaeic'],eff[b,t,'arboreal']))
    return out
out={'audit':audit}
tasks=[('biome',makebiome(),{},5,30,120901),('biome_min10',makebiome(),{},10,30,120902),('biome_uncapped',makebiome(),{},5,np.inf,120903),('biome_lower_pooled',makebiome(True),{},5,30,120904)]
if verified and not skipped:
    for local in (False,True):
        rr=maketransect(local);hab={r[0]:r[0].split(':')[0] for r in rr}
        label='verified_local' if local else 'verified_named'
        tasks.extend([(f'transect_{label}',rr,hab,5,30,120911+int(local)),(f'transect_{label}_min10',rr,hab,10,30,120921+int(local))])
else:
    print('TRANSECT_STOP','no verified subset or unresolved aggregate row scope',flush=True)
for name,rows,hab,cut,cap,seed in tasks:
    out[name]=analyze(rows,hab,cut,cap,seed)
    print('ANT_RESULT',name,json.dumps({k:x for k,x in out[name].items() if k not in ('ledger','leave_site')}),flush=True)
pathlib.Path('n2_results.json').write_text(json.dumps(out,indent=2,allow_nan=False))
