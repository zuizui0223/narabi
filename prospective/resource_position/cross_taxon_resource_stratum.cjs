function analyze(interaction,node){
 const assert=(x,m)=>{if(!x)throw Error(m)},sum=x=>x.reduce((a,b)=>a+b,0),mean=x=>x.length?sum(x)/x.length:null,uniq=x=>[...new Set(x)],tol=1e-12;
 function parse(s){let o=new Map();for(let line of s.trim().split(/\r?\n/).slice(1)){let m=line.match(/^(\d+),"?([^",]+)"?,(.*)$/);assert(m,"CSV");let k=m[1],a=m[2],v=m[3].replace(/^"|"$/g,"").replace(/""/g,'"');if(!o.has(k))o.set(k,{});assert(!(a in o.get(k)),"duplicate attr");o.get(k)[a]=v}return Array.from(o.values())}
 let ns=parse(node),es=parse(interaction),plants=ns.filter(x=>x.type==="plant"),animals=ns.filter(x=>x.type==="frugivore"),by=Object.fromEntries(ns.map(x=>[x.node_name,x]));assert(ns.length===121&&plants.length===33&&animals.length===88&&Object.keys(by).length===121,"source count");
 assert(uniq(plants.map(p=>p.scientific_name)).length===33&&uniq(animals.map(p=>p.scientific_name)).length===88,"unique names");
 let layer=["understory","midstory","canopy"],hab=["primary","secondary"],layers={},habitat={},seen=new Set(),totals={},checks=0;
 for(let e of es){let a=by[e.node_from],b=by[e.node_to],z=e.layer_from,w=Number(e.weight);assert(a?.type==="plant"&&b?.type==="frugivore"&&e.layer_to===z&&Number.isInteger(w)&&w>0&&e.type==="frugivory"&&e.method==="observation","edge schema");let key=[e.node_from,e.node_to,z].join("|");assert(!seen.has(key),"dup edge");seen.add(key);let k=[e.node_from,e.node_to].join("|");assert(layer.includes(z)||hab.includes(z),"layer label");if(layer.includes(z)){assert(a.forest_stratum===z,"stratum");layers[k]=(layers[k]??0)+w}else{assert(a.forest_type===z,"forest type");habitat[k]=(habitat[k]??0)+w}totals[z]=(totals[z]??0)+w}
 for(let k of uniq([...Object.keys(layers),...Object.keys(habitat)])){assert(layers[k]===habitat[k],"marginal reconciliation "+k);checks++}
 assert(sum(layer.map(z=>totals[z]))===3447&&sum(hab.map(z=>totals[z]))===3447,"source total");
 const mammals=["Cercopithecus_mitis","Colobus_guereza","Papio_anubis","Heliosciurus_rufobrachium","Cercopithecus_ascanius"];
 assert(mammals.every(s=>animals.some(a=>a.scientific_name===s)),"mammals");
 // Source names explicitly include five non-avian vertebrates; no fuzzy synonym corrections.
 const configs=[["primary",10,false,false,false],["min5",5,false,false,false],["min20",20,false,false,false],["literal",10,true,false,false],["two_band",10,false,true,false],["birds_only",10,false,false,true]];
 let arms=[];
 for(let [name,cut,literal,two,birdsOnly] of configs){
  let resource=p=>literal?p.scientific_name:p.scientific_name.split("_")[0],foods=uniq(plants.map(resource)).sort(),nf=foods.length,nl=two?2:3,zid=z=>two?+(z!=="understory"):layer.indexOf(z),support=Array.from({length:nl*nf},()=>false);
  for(let p of plants)support[zid(p.forest_stratum)*nf+foods.indexOf(resource(p))]=true;
  let tables=Object.fromEntries(animals.filter(a=>!birdsOnly||!mammals.includes(a.scientific_name)).map(a=>[a.node_name,Array(nl*nf).fill(0)]));
  for(let e of es){if(!layer.includes(e.layer_from)||!(e.node_to in tables))continue;let k=zid(e.layer_from)*nf+foods.indexOf(resource(by[e.node_from]));assert(support[k],"support");tables[e.node_to][k]+=+e.weight}
  const marg=x=>{let N=sum(x),p=x.map(v=>v/N),r=Array(nf).fill(0),q=Array(nl).fill(0);for(let i=0;i<nl;i++)for(let j=0;j<nf;j++){r[j]+=p[i*nf+j];q[i]+=p[i*nf+j]}return {N,p,r,q,S:q.flatMap(v=>r.map(u=>u*v))}}
  let spp=Object.keys(tables).filter(k=>sum(tables[k])>=cut&&Array.from({length:nl},(_,i)=>sum(tables[k].slice(i*nf,(i+1)*nf))).filter(v=>v>0).length>=2).sort(),m={};
  for(let s of spp){let u=marg(tables[s]),c=support.map((v,i)=>v?u.S[i]:0),err=Infinity,iterations=0;
   // I-projection of uniform/product on source-defined support, with zero marginals retained.
   while(iterations<20000&&err>1e-10){for(let j=0;j<nf;j++){let v=0;for(let i=0;i<nl;i++)v+=c[i*nf+j];if(v>0){let k=u.r[j]/v;for(let i=0;i<nl;i++)c[i*nf+j]*=k}else assert(u.r[j]<tol,"column feasibility")}
   for(let i=0;i<nl;i++){let v=sum(c.slice(i*nf,(i+1)*nf));if(v>0){let k=u.q[i]/v;for(let j=0;j<nf;j++)c[i*nf+j]*=k}else assert(u.q[i]<tol,"row feasibility")}
   err=0;for(let j=0;j<nf;j++){let v=0;for(let i=0;i<nl;i++)v+=c[i*nf+j];err=Math.max(err,Math.abs(v-u.r[j]))}for(let i=0;i<nl;i++)err=Math.max(err,Math.abs(sum(c.slice(i*nf,(i+1)*nf))-u.q[i]));iterations++}
   assert(err<=1e-10,"IPF");m[s]={...u,C:c,impossible:sum(u.S.filter((_,i)=>!support[i])),IPF_error:err,iterations};
  }
  let ov=(x,y)=>sum(x.map((v,i)=>Math.min(v,y[i]))),pairs=[];
  for(let i=0;i<spp.length;i++)for(let j=i+1;j<spp.length;j++){let a=spp[i],b=spp[j],x=m[a],y=m[b],H=ov(x.r,y.r),Z=ov(x.q,y.q),S=ov(x.S,y.S),J=ov(x.p,y.p),C=ov(x.C,y.C);assert(J<=H+tol&&J<=Z+tol&&S<=H+tol&&C<=H+tol,"overlap");pairs.push({a,b,H,Z,S,J,C,product:H*Z,d:J-S,dc:J-C})}
  let agg=p=>{let o={pairs:p.length};for(let k of ["H","Z","S","J","C","product","d","dc"])o[k]=mean(p.map(x=>x[k]));if(p.length){o.lossJ=1-o.J/o.H;o.lossS=1-o.S/o.H;o.lossC=1-o.C/o.H;o.mean_abs_JS=mean(p.map(x=>Math.abs(x.d)));o.mean_abs_JC=mean(p.map(x=>Math.abs(x.dc)))}return o};
  let best=spp.map(a=>{let ps=pairs.filter(p=>p.a===a||p.b===a),set=k=>{let max=Math.max(...ps.map(p=>p[k]));return ps.filter(p=>p[k]>=max-tol).map(p=>p.a===a?p.b:p.a)};let H=set("H"),S=set("S"),J=set("J"),C=set("C");return {a,H,S,J,C,S_J_change:!S.some(b=>J.includes(b)),H_J_change:!H.some(b=>J.includes(b)),C_J_change:!C.some(b=>J.includes(b))}});
  let multi=foods.filter((f,j)=>sum(Array.from({length:nl},(_,i)=>+support[i*nf+j]))>=2);let summary=agg(pairs);
  arms.push({name,cut,literal,two,birdsOnly,foods:foods.length,multi,eligible:spp.length,incidences:sum(spp.map(s=>m[s].N)),summary,mean_impossible:mean(spp.map(s=>m[s].impossible)),best,leave:Object.fromEntries(spp.map(s=>[s,agg(pairs.filter(p=>p.a!==s&&p.b!==s))])),pairs,animals:spp.map(s=>({name:s,species:by[s].scientific_name,N:m[s].N,q:m[s].q,impossible:m[s].impossible,ipf_error:m[s].IPF_error,iterations:m[s].iterations}))})
 }
 return {audit:{nodes:ns.length,plants:plants.length,animals:animals.length,edges:es.length,unique_vertical_pairs:Object.keys(layers).length,checks,totals,nonavian_source_names:mammals},arms}
}
if(require.main===module){const fs=require('node:fs');console.log(JSON.stringify(analyze(fs.readFileSync(process.argv[2],'utf8'),fs.readFileSync(process.argv[3],'utf8')),null,2));}
module.exports=analyze;
