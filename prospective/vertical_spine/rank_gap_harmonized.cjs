// Frozen input blob e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d
function analyzeArchive(csv){
 const assert=(x,m)=>{if(!x)throw Error(m)}, mean=a=>a.reduce((s,x)=>s+x,0)/a.length;
 const lines=csv.trim().split(/\r?\n/),header=lines.shift();assert(header==="forest,method,condition,species,low,high,effort_ratio,source,source_species,records,tree_match","header");
 let seen=new Set(),missing=0,rows=[];for(const l of lines){let a=l.split(",");assert(a.length===11,"columns");let [forest,method,condition,sp,low,high,effort,source,original,records,tree]=a,k=a.slice(0,4).join("|");assert(!seen.has(k),"duplicate");seen.add(k);if(low===""||high===""){missing++;continue}let lo=+low,hi=+high,n=+records;assert(Number.isInteger(lo)&&lo>=0&&Number.isInteger(hi)&&hi>=0&&n===lo+hi,"bad counts "+k);rows.push({forest,method,condition,sp,lo,hi,n,tree,effort:+effort})}
 const grouped=(a,f)=>{let m=new Map();for(let x of a){let k=f(x);if(!m.has(k))m.set(k,[]);m.get(k).push(x)}return m};
 function arm(name,method,cut,cap,exclude){
 let r=rows.filter(x=>x.method===method&&x.tree==="True"&&x.n>=cut&&!exclude.includes(x.forest)).map(x=>{let fac=Math.min(x.n,cap)/x.n,H=x.hi*fac+.5,L=x.lo*fac+.5;return {...x,panel:x.forest+"|"+x.condition,genus:x.sp.split("_")[0],y:Math.log(H/L),v:1/H+1/L}});
 let gr=grouped(r,x=>x.panel);r=r.filter(x=>gr.get(x.panel).length>=2);r.sort((a,b)=>a.panel.localeCompare(b.panel)||a.sp.localeCompare(b.sp));r.forEach((x,i)=>x.i=i);
 let panels=Array.from(grouped(r,x=>x.panel).entries()),pairs=[],unique=new Set(),contributors=new Set();let y=r.map(x=>x.y),panelgroups=new Map();
 for(let i=0;i<panels.length;i++)for(let j=i+1;j<panels.length;j++){
  let [a,aa]=panels[i],[b,bb]=panels[j];let fa=aa[0].forest,fb=bb[0].forest;if(fa===fb)continue;let m=new Map(bb.map(x=>[x.sp,x.i])),s=aa.filter(x=>m.has(x.sp));if(s.length<2)continue;
  let p=[];for(let k=0;k<s.length;k++)for(let l=k+1;l<s.length;l++){let x=s[k],z=s[l];p.push(x.i,z.i,m.get(x.sp),m.get(z.sp));unique.add([x.sp,z.sp].sort().join("|"));contributors.add(x.sp);contributors.add(z.sp)}
  let key=[fa,fb].sort().join("|");let ob={panels:[a,b],forests:[fa,fb],shared:s.length,n:p.length/4,p:new Int32Array(p)};pairs.push(ob);if(!panelgroups.has(key))panelgroups.set(key,[]);panelgroups.get(key).push(ob)
 }
 let summary={name,method,cut,cap:Number.isFinite(cap)?cap:null,excluded:exclude,rows:r.length,taxa:new Set(r.map(x=>x.sp)).size,forests:new Set(r.map(x=>x.forest)).size,panels:panels.length,forest_pairs:panelgroups.size,panel_pairs:pairs.length,pair_comparisons:pairs.reduce((a,b)=>a+b.n,0),unique_species_pairs:unique.size,contributing_taxa:contributors.size};
 if(panelgroups.size<3||contributors.size<5)return {...summary,stop:true};
 for(let p of pairs){let k=p.forests.slice().sort().join("|");p.w=1/panelgroups.size/panelgroups.get(k).length/p.n}
 let flat=[],w=[];for(let p of pairs)for(let i=0;i<p.p.length;i+=4){flat.push(p.p[i],p.p[i+1],p.p[i+2],p.p[i+3]);w.push(p.w)}let pp=new Int32Array(flat),ww=new Float64Array(w);
 assert(Math.abs(ww.reduce((s,x)=>s+x,0)-1)<1e-10,"weights");
 function rank(z){let val=0;for(let i=0,j=0;i<pp.length;i+=4,j++){let d=(z[pp[i]]-z[pp[i+1]])*(z[pp[i+2]]-z[pp[i+3]]);val+=ww[j]*(Math.abs(d)<=1e-12?.5:+(d>0))}return val}
 function gap(z){let val=0,sg=0;for(let i=0,j=0;i<pp.length;i+=4,j++){let d=z[pp[i]]-z[pp[i+1]],e=z[pp[i+2]]-z[pp[i+3]];val+=ww[j]*(Math.abs(d)-Math.abs(e))**2;sg+=ww[j]*(d-e)**2}return [val,sg]}
 let obsR=rank(y),[obsG,obsS]=gap(y),ties=0,agree=0,qgap=0;let logistic=x=>1/(1+Math.exp(-x)),q=y.map(logistic);for(let i=0,j=0;i<pp.length;i+=4,j++){let d=(y[pp[i]]-y[pp[i+1]])*(y[pp[i+2]]-y[pp[i+3]]);ties+=ww[j]*+(Math.abs(d)<=1e-12);agree+=ww[j]*+(d>1e-12);qgap+=ww[j]*Math.abs(Math.abs(q[pp[i]]-q[pp[i+1]])-Math.abs(q[pp[i+2]]-q[pp[i+3]]))}
 let ledger=pairs.map(p=>{let R=0,G=0,S=0,T=0;for(let i=0;i<p.p.length;i+=4){let d=y[p.p[i]]-y[p.p[i+1]],e=y[p.p[i+2]]-y[p.p[i+3]],t=Math.abs(d*e)<=1e-12;R+=t?.5:+(d*e>0);G+=(Math.abs(d)-Math.abs(e))**2;S+=(d-e)**2;T+=+t}return {forests:p.forests,panels:p.panels,shared:p.shared,n:p.n,rank:R/p.n,gap:G/p.n,signed:S/p.n,ties:T/p.n}});
 let forestLedger=Array.from(grouped(ledger,p=>p.forests.slice().sort().join("|")).values()).map(l=>({forests:l[0].forests,rank:mean(l.map(x=>x.rank)),gap:mean(l.map(x=>x.gap)),n:l.reduce((s,x)=>s+x.n,0)}));assert(Math.abs(mean(forestLedger.map(x=>x.rank))-obsR)<1e-10,"rank ledger");assert(Math.abs(mean(forestLedger.map(x=>x.gap))-obsG)<1e-10,"gap ledger");
 let sg=grouped(r,x=>x.sp),tg=grouped(r,x=>x.panel),A=new Map(Array.from(sg.keys(),s=>[s,0])),B=new Map(Array.from(tg.keys(),s=>[s,0]));
 for(let it=0;it<500;it++){for(let [s,g] of sg){let a=0,b=0;for(let x of g){a+=(x.y-B.get(x.panel))/x.v;b+=1/x.v}A.set(s,a/b)}for(let [s,g] of tg){let a=0,b=0;for(let x of g){a+=(x.y-A.get(x.sp))/x.v;b+=1/x.v}B.set(s,a/b)}}
 let mu=r.map(x=>A.get(x.sp)+B.get(x.panel)),maxEq=0;for(let g of [...sg.values(),...tg.values()]){let a=0,b=0;for(let x of g){a+=(x.y-mu[x.i])/x.v;b+=1/x.v}maxEq=Math.max(maxEq,Math.abs(a/b))}assert(maxEq<1e-7,"WLS eq "+maxEq);
 let seed=620812;function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed+.5)/4294967296}function normal(){return Math.sqrt(-2*Math.log(rand()))*Math.cos(2*Math.PI*rand())}
 let globalG=panels.map(([s,g])=>g.map(x=>x.i)),genusG=Array.from(grouped(r,x=>x.panel+"|"+x.genus).values(),g=>g.map(x=>x.i)),sd=r.map(x=>Math.sqrt(x.v));
 function perm(groups){let z=y.slice();for(let g of groups)for(let i=g.length-1;i>0;i--){let j=Math.floor(rand()*(i+1)),a=g[i],b=g[j],t=z[a];z[a]=z[b];z[b]=t}return z}
 let nulls=[[],[],[],[]];for(let j=0;j<4999;j++){nulls[0].push(rank(perm(globalG)));nulls[1].push(rank(perm(genusG)));let [g,s]=gap(mu.map((v,i)=>v+sd[i]*normal()));nulls[2].push(g);nulls[3].push(s)}
 function stat(o,v){let a=v.slice().sort((a,b)=>a-b);let m=mean(v);return {obs:o,null:m,ratio:o/m,p:(1+v.filter(x=>x>=o-1e-12).length)/5000,lo:a[Math.floor((a.length-1)*.025)],hi:a[Math.floor((a.length-1)*.975)]}}
 let stats={rank:stat(obsR,nulls[0]),genus:stat(obsR,nulls[1]),gap:stat(obsG,nulls[2]),signed:stat(obsS,nulls[3])};let pkeys=["rank","genus","gap"].sort((a,b)=>stats[a].p-stats[b].p),last=0;for(let i=0;i<3;i++){let s=stats[pkeys[i]];last=Math.max(last,Math.min(1,s.p*(3-i)));s.holm=last}
 let omit={};for(let f of new Set(r.map(x=>x.forest))){let g=forestLedger.filter(x=>!x.forests.includes(f));if(g.length)omit[f]={rank:mean(g.map(x=>x.rank)),gap:mean(g.map(x=>x.gap)),forest_pairs:g.length}}
 return {...summary,stats,tie_weight:ties,conditional_rank:ties<1?agree/(1-ties):null,qgap,wls_max_normal_eq:maxEq,leave_forest:omit,ledger,forest_ledger:forestLedger};
 }
 let neo=["PedrasGrandes","Makiling","Palanan"],full=["PedrasGrandes"];
 return {audit:{rows:lines.length,missing,unique:seen.size},arms:[arm("capture_neo","capture",5,30,neo),arm("capture_neo_min10","capture",10,30,neo),arm("capture_neo_uncapped","capture",5,Infinity,neo),arm("capture_all","capture",5,30,full),arm("acoustic_all","acoustic",5,30,[]),arm("acoustic_min10","acoustic",10,30,[]),arm("acoustic_uncapped","acoustic",5,Infinity,[]),arm("acoustic_no_Greensboro","acoustic",5,30,["Greensboro"]),arm("acoustic_neo","acoustic",5,30,["Greensboro","Aargau","Apennines","Bavarian","Belarus_E1","Thayatal"])]};
}
if(require.main===module)console.log(JSON.stringify(analyzeArchive(require('node:fs').readFileSync(process.argv[2],'utf8')),null,2));
module.exports=analyzeArchive;
