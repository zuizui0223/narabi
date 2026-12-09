// K1 frozen protocol. Node CLI. Original table from Kammerichs-Berke et al. 2022 CC BY4.0.
function analyze(csv){
 const rows=csv.trim().split(/\r?\n/).slice(1).map(l=>{let [species,...a]=l.split(",");if(a.length!==4||a.some(x=>!Number.isInteger(+x)||+x<0))throw Error("counts");return {species,counts:a.map(Number)}});
 const assert=(c,m)=>{if(!c)throw Error(m)},sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>sum(a)/a.length;
 assert(rows.length===19&&new Set(rows.map(r=>r.species)).size===19,"roster");
 const totals=[0,1,2,3].map(i=>sum(rows.map(r=>r.counts[i])));assert(totals.join()==="94,155,38,123","census");
 const N=49999;
 function arm(cut,cap,positive,seed){
   let state=seed>>>0;function rand(){state=(state+0x6D2B79F5)>>>0;let t=state;t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);return ((t^(t>>>14))>>>0)/4294967296;}
   function normal(){return Math.sqrt(-2*Math.log(Math.max(rand(),1e-15)))*Math.cos(2*Math.PI*rand())}
   const r=rows.filter(({counts:c})=>c[0]+c[1]>=cut&&c[2]+c[3]>=cut&&(!positive||c.every(x=>x>0)));
   const n=r.length;if(n<5)return {cut,cap:isFinite(cap)?cap:null,positive,n,scored:false};
   const calc=(h,l)=>{const n=h+l,f=Math.min(n,cap)/n,H=.5+h*f,L=.5+l*f;return {y:Math.log(H/L),v:1/H+1/L,q:H/(H+L),raw:h/n,odds:H/L}};
   const a=r.map(z=>calc(z.counts[0],z.counts[1])),b=r.map(z=>calc(z.counts[2],z.counts[3])),x=a.map(z=>z.y),y=b.map(z=>z.y);
   const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
   const score=(a,b,p=pairs)=>{let rank=0,gap=0,signed=0,ties=0;for(const [i,j] of p){const d=a[i]-a[j],e=b[i]-b[j],z=d*e;rank+=Math.abs(z)<=1e-12?.5:+(z>0);ties+=+(Math.abs(z)<=1e-12);gap+=(Math.abs(d)-Math.abs(e))**2;signed+=(d-e)**2;}return {rank:rank/p.length,gap:gap/p.length,signed:signed/p.length,ties:ties/p.length}};
   const obs=score(x,y),raw=score(a.map(z=>z.raw),b.map(z=>z.raw)),qchange=mean(pairs.map(([i,j])=>Math.abs(Math.abs(a[i].q-a[j].q)-Math.abs(b[i].q-b[j].q))));
   const w=a.map((z,i)=>1/(z.v+b[i].v)),delta=sum(w.map((z,i)=>z*(y[i]-x[i])))/sum(w);
   const mux=x.map((z,i)=>z+a[i].v*w[i]*(y[i]-z-delta)),muy=mux.map(z=>z+delta);
   const R=[],G=[],S=[];for(let k=0;k<N;k++){const p=y.slice();for(let i=n-1;i>0;i--){const j=Math.floor(rand()*(i+1));[p[i],p[j]]=[p[j],p[i]];}R.push(score(x,p).rank);const z=score(mux.map((z,i)=>z+Math.sqrt(a[i].v)*normal()),muy.map((z,i)=>z+Math.sqrt(b[i].v)*normal()));G.push(z.gap);S.push(z.signed);}
   const ref=(o,z)=>{const v=z.slice().sort((a,b)=>a-b);return {obs:o,mean:mean(z),ratio:o/mean(z),p:(1+z.filter(x=>x>=o-1e-12).length)/(N+1),central95:[v[Math.floor(.025*(N-1))],v[Math.floor(.975*(N-1))]]}};
   const rank=ref(obs.rank,R),gap=ref(obs.gap,G),signed=ref(obs.signed,S),pvals=[["rank",rank.p],["gap",gap.p]].sort((a,b)=>a[1]-b[1]),holm={};let last=0;for(let i=0;i<pvals.length;i++){last=Math.max(last,Math.min(1,pvals[i][1]*(pvals.length-i)));holm[pvals[i][0]]=last;}
   const deletions=r.map((z,i)=>{let p=pairs.filter(([j,k])=>j!==i&&k!==i);return {species:z.species,...score(x,y,p)}});
   const genus=r.map(z=>z.species.split(" ")[0]);const gn=genus.map(g=>genus.filter(h=>h===g).length);const movable=gn.filter(x=>x>1).length;
   // Independent direct readback using transformed odds ratios instead of row log-odds differences.
   const rr=pairs.map(([i,j])=>{const d=Math.log(a[i].odds/a[j].odds),e=Math.log(b[i].odds/b[j].odds),z=d*e;return [Math.abs(z)<=1e-12?.5:+(z>0),(Math.abs(d)-Math.abs(e))**2,(d-e)**2]});
   const errors=[Math.abs(mean(rr.map(z=>z[0]))-obs.rank),Math.abs(mean(rr.map(z=>z[1]))-obs.gap),Math.abs(mean(rr.map(z=>z[2]))-obs.signed)];assert(Math.max(...errors)<1e-12,"readback");
   return {cut,cap:isFinite(cap)?cap:null,positive,n,scored:true,pairs:pairs.length,rank,gap,signed_gap:signed,holm,raw_rank:raw.rank,ties:obs.ties,raw_ties:raw.ties,mean_abs_probability_gap_change:qchange,common_context_logodds_shift:delta,genus_movable_taxa:movable,deletions,readback:{checks:rr.length*3,max_error:Math.max(...errors)},cells:r.map((z,i)=>({...z,cordia:a[i],grevillea:b[i]}))};
 }
 return {audit:{taxa:rows.length,totals,table_records:sum(totals),contexts:2,context_pairs:1,main_support_pass:false},simulations:N,arms:{primary:arm(5,30,false,20261209),min10:arm(10,30,false,20261210),uncapped:arm(5,Infinity,false,20261211),all_positive:arm(5,30,true,20261212)}};
}
if(require.main===module){const fs=require('fs');const x=analyze(fs.readFileSync(process.argv[2],'utf8'));fs.writeFileSync(process.argv[3],JSON.stringify(x,null,2)+'\n');}
