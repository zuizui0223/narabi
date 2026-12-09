/* G2: integer-combination rarefaction, fixed G1 pair ledger, equal-genus/unique-pair weights. */
function g2(d){
 const N=4999,sum=a=>a.reduce((s,v)=>s+v,0),mean=a=>sum(a)/a.length,uniq=a=>[...new Set(a)],key=a=>JSON.stringify(a),group=(a,fn)=>{const m=new Map;for(const x of a){const k=fn(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m},assert=(v,m)=>{if(!v)throw Error(m)};
 const close=(a,b,tol=1e-10)=>Math.abs(a-b)<tol;
 function choose(n,k){if(k<0||k>n)return 0;let v=1;for(let i=1;i<=k;i++)v*=((n-i+1)/i);return v}
 function pmf(n,h,m){assert(n>=m&&h>=0&&h<=n,"count");const p=Array.from({length:m+1},(_,k)=>choose(h,k)*choose(n-h,m-k)/choose(n,m));assert(close(sum(p),1),"pmf");return p}
 function probs(a,b){let s=0,q=0;for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++){const z=a[i]*b[j];s+=Math.sign(i-j)*z;if(i!==j)q+=z;}return [s,q]}
 function rng(seed){return ()=>{seed=(seed+0x6D2B79F5)>>>0;let t=seed;t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);return ((t^(t>>>14))>>>0)/4294967296}}
 function holm(p){const a=Object.entries(p).sort((a,b)=>a[1]-b[1]);let last=0;return Object.fromEntries(a.map(([k,v],i)=>[k,last=Math.max(last,Math.min(1,v*(a.length-i)))]))}
 function arm(k,a,m,seed,doPerm){
  if(!a?.scored)return {scored:false,reason:"G1 support stop",support:a?.support??null};
  const c=a.counts, obs=c[0].n.length;
  const id=new Map(c.map((r,i)=>[key([r.panel,r.taxon]),i]));
  const panels=group(c.map((r,i)=>({...r,i})),r=>r.panel);
  const pools=group(c.map((r,i)=>({...r,i})),r=>key([r.panel,r.genus]));
  const gm=group(a.context_ledger,r=>key(r.group));
  const P=c.map(r=>r.n.map((n,o)=>pmf(n,r.upper[o],m)));
  const D=Array.from({length:obs},()=>Array.from({length:c.length},()=>new Float64Array(c.length)));
  const Q=Array.from({length:obs},()=>Array.from({length:c.length},()=>new Float64Array(c.length)));
  let checks=0,err=0;
  for(const z of panels.values())for(let u=0;u<z.length;u++)for(let v=u+1;v<z.length;v++){
   const i=z[u].i,j=z[v].i;
   for(let o=0;o<obs;o++){const [s,q]=probs(P[i][o],P[j][o]);D[o][i][j]=s;D[o][j][i]=-s;Q[o][i][j]=Q[o][j][i]=q;assert(Math.abs(s)<=q+1e-10&&q<=1+1e-10,"sign mass");checks++}
  }
  const rec=[];let total=0,globalW=0,globalRank=0,globalNT=0;
  for(const b of a.context_ledger){
   const x=panels.get(b.a),y=panels.get(b.b);assert(x&&y,"panel lookup");
   const yy=new Set(y.map(r=>r.taxon));const ss=x.map(r=>r.taxon).filter(t=>yy.has(t)).sort();
   assert(ss.length===b.shared&&ss.length*(ss.length-1)/2===b.pairs,"context pair census");
   const w=1/gm.size/gm.get(key(b.group)).length/b.pairs;
   for(let i=0;i<ss.length;i++)for(let j=i+1;j<ss.length;j++){
    const ix=[id.get(key([b.a,ss[i]])),id.get(key([b.a,ss[j]])),id.get(key([b.b,ss[i]])),id.get(key([b.b,ss[j]]))];
    const [p,q,r,s]=ix;assert(ix.every(Number.isInteger),"missing cell");
    let pr=0,nt=0,raw=0,rawnt=0,inside=true;
    for(let o=0;o<obs;o++){
     pr+=D[o][p][q]*D[o][r][s]/obs;nt+=Q[o][p][q]*Q[o][r][s]/obs;
     const z1=c[p].upper[o]*c[q].n[o]-c[q].upper[o]*c[p].n[o],z2=c[r].upper[o]*c[s].n[o]-c[s].upper[o]*c[r].n[o];
     raw+=Math.sign(z1)*Math.sign(z2)/obs;rawnt+=+(z1!==0&&z2!==0)/obs;
     if(ix.some(t=>c[t].upper[o]===0||c[t].low[o]===0))inside=false;
    }
    const rank=.5+.5*pr;globalW+=w;globalRank+=w*rank;globalNT+=w*nt;total++;
    if(c[p].genus!==c[q].genus)continue;
    assert(c[p].genus===c[r].genus&&c[q].genus===c[s].genus,"genus consistency");
    rec.push({ix,pair:key([ss[i],ss[j]]),taxa:[ss[i],ss[j]],genus:c[p].genus,context:key([b.a,b.b]),group:key(b.group),units:b.units,w,rank,nt,raw:.5+.5*raw,rawnt,inside})
   }
  }
  assert(total===a.support.comparisons&&close(globalW,1),"original comparison count/weight");
  // Same-m readback against frozen G1, except m5-on-m10 uses a different rarefaction.
  if(m===a.m){err=Math.max(err,Math.abs(globalRank-a.rank),Math.abs(globalNT-a.non_tie));checks+=2;assert(err<1e-9,"G1 all-pair readback")}
  function support(z){return {comparisons:z.length,pairs:uniq(z.map(r=>r.pair)).length,genera:uniq(z.map(r=>r.genus)).length,blocks:uniq(z.map(r=>r.context)).length,units:uniq(z.flatMap(r=>r.units)).length}}
  function gate(s){return s.pairs>=5&&s.genera>=3&&s.blocks>=3}
  function weights(z,mode){
   if(!z.length)return [];
   const g=group(z,r=>r.genus);let a=new Map;
   if(mode==="original"){const s=sum(z.map(r=>r.w));return z.map(r=>r.w/s)}
   for(const rr of g.values()){
    if(mode==="genus"){
      const s=sum(rr.map(r=>r.w));for(const r of rr)a.set(r,r.w/s/g.size)
    }else{
      const pp=group(rr,r=>r.pair);
      for(const v of pp.values()){const s=sum(v.map(r=>r.w));for(const r of v)a.set(r,r.w/s/g.size/pp.size)}
    }
   }
   return z.map(r=>a.get(r))
  }
  function stat(z,mode){if(!z.length)return null;const w=weights(z,mode);const agg=k=>sum(z.map((r,i)=>r[k]*w[i]));const rank=agg("rank"),nt=agg("nt"),raw=agg("raw"),rawnt=agg("rawnt");assert(close(sum(w),1),"weight sum");return {rank,nt,conditional:nt>1e-15?.5+(rank-.5)/nt:null,raw,raw_nt:rawnt,raw_conditional:rawnt>1e-15?.5+(raw-.5)/rawnt:null}}
  const sup=support(rec),inform=support(rec.filter(r=>r.nt>1e-12));
  const direct=gate(sup)&&gate(inform);
  const orig=stat(rec,"original");
  if(a.within&&m===a.m){err=Math.max(err,Math.abs(orig.rank-a.within.rank),Math.abs(orig.nt-a.within.non_tie),Math.abs(sum(rec.map(r=>r.w))-a.within.weight));checks+=6;assert(err<1e-9&&sup.pairs===a.within.distinct_pairs&&sup.comparisons===a.within.comparisons&&sup.genera===a.within.genera&&sup.blocks===a.within.contexts,"G1 congeneric readback")}
  const genusStats=[...group(rec,r=>r.genus)].map(([genus,z])=>({genus,support:support(z),informative:support(z.filter(r=>r.nt>1e-12)),original_mass:sum(z.map(r=>r.w))/sum(rec.map(r=>r.w)),...stat(z,"original"),pairs:[...group(z,r=>r.pair)].map(([pair,v])=>({taxa:JSON.parse(pair),contexts:v.length,...stat(v,"original")}))}));
  const out={m,old_m:a.m,scored:direct,support:sup,informative:inform,original:orig,equal_genus:stat(rec,"genus"),equal_pair:stat(rec,"pair"),genus_ledger:genusStats,readback:{checks,max_error:err},reason:direct?null:"insufficient distinct pairs/genera/context blocks or informative support"};
  if(!direct)return out;
  function subset(z){let s=support(z),inf=support(z.filter(r=>r.nt>1e-12));let ok=gate(s)&&gate(inf);return {supported:ok,support:s,informative:inf,equal_genus:ok?stat(z,"genus"):null,equal_pair:ok?stat(z,"pair"):null}}
  out.leave_genus=genusStats.map(g=>({omit:g.genus,...subset(rec.filter(r=>r.genus!==g.genus))}));
  out.leave_unit=uniq(rec.flatMap(r=>r.units)).sort().map(u=>({omit:u,...subset(rec.filter(r=>!r.units.includes(u)))}));
  out.interior=subset(rec.filter(r=>r.inside));
  out.interior_mass=sum(rec.filter(r=>r.inside).map(r=>r.w))/sum(rec.map(r=>r.w));
  if(doPerm){
    const ww=[weights(rec,"genus"),weights(rec,"pair")], rr=[out.equal_genus.rank,out.equal_pair.rank],rand=rng(seed),nulls=[[],[]],identity=Int32Array.from(c.map((_,i)=>i)),blocks=[...pools.values()].filter(g=>g.length>1).map(g=>g.map(x=>x.i));
    for(let b=0;b<N;b++){
      const ix=identity.slice();
      for(const ids of blocks){for(let j=ids.length-1;j>0;j--){const l=Math.floor(rand()*(j+1));const x=ids[j],y=ids[l];[ix[x],ix[y]]=[ix[y],ix[x]]}}
      let v0=0,v1=0;
      for(let i=0;i<rec.length;i++){const [p,q,r,s]=rec[i].ix.map(t=>ix[t]);let t=0;for(let o=0;o<obs;o++)t+=D[o][p][q]*D[o][r][s]/obs;v0+=ww[0][i]*t;v1+=ww[1][i]*t}
      nulls[0].push(.5+.5*v0);nulls[1].push(.5+.5*v1);
    }
    out.reference={};
    for(let i=0;i<2;i++){const n=nulls[i],mu=mean(n),sd=Math.sqrt(mean(n.map(x=>(x-mu)**2))),v=n.slice().sort((a,b)=>a-b);assert(Math.abs(mu-.5)<=6*sd/Math.sqrt(N)+1e-10,"null mean");out.reference[i===0?"equal_genus":"equal_pair"]={obs:rr[i],mean:mu,sd,p:(1+n.filter(x=>x>=rr[i]-1e-12).length)/(N+1),central95:[v[Math.floor(.025*(N-1))],v[Math.floor(.975*(N-1))]],exact_mean:.5}}
  }
  return out
 }
 const main=["bat_capture","bat_acoustic","B2","B4_banana","M2","N6","P1","H1"],arms={},sens={};
 for(let i=0;i<main.length;i++){
  const k=main[i];arms[k]=arm(k,d.arms[k+"_m5"],5,2026120901+i,true);
  // Verify original G1 gate has not been relaxed.
  if(arms[k].scored)assert(d.arms[k+"_m5"].direct_support,"G1 gate");
  const a=d.arms[k+"_m10"];
  if(a?.scored){sens[k]={m5_on_m10:arm(k,a,5,2026121001+i,false),m10_on_m10:arm(k,a,10,2026121101+i,false)}}
  else sens[k]={scored:false,reason:"G1 m10 support stop",support:a?.support??null};
 }
 const eligible=main.filter(k=>arms[k].reference);
 const p0=holm(Object.fromEntries(eligible.map(k=>[k,arms[k].reference.equal_genus.p]))),p1=holm(Object.fromEntries(eligible.map(k=>[k,arms[k].reference.equal_pair.p])));
 for(const k of eligible)arms[k].holm={equal_genus:p0[k],equal_pair:p1[k]};
 return {protocol:"G2",simulations:N,main,eligible,arms,same_roster_sensitivities:sens,checks:sum(Object.values(arms).map(x=>x.readback?.checks||0))+sum(Object.values(sens).flatMap(x=>[x.m5_on_m10?.readback?.checks||0,x.m10_on_m10?.readback?.checks||0])),max_error:Math.max(...Object.values(arms).map(x=>x.readback?.max_error||0),...Object.values(sens).flatMap(x=>[x.m5_on_m10?.readback?.max_error||0,x.m10_on_m10?.readback?.max_error||0]))}
}
if(require.main===module){const fs=require('node:fs'),crypto=require('node:crypto');const raw=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha256').update(raw).digest('hex')!=='2898f9454c40e8cd4c11c2ded5d779c3123f1770c602f2687da0c1275cbae3ee')throw Error('G1 digest mismatch');fs.writeFileSync(process.argv[3],JSON.stringify(g2(JSON.parse(raw)),null,2)+'\n');}
module.exports=g2;
