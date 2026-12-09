/* G3: fixed trait-distance transfer on G1 count ledgers, no earlier ecological refit. */
const fs=require("node:fs"),crypto=require("node:crypto");
const sum=a=>a.reduce((s,x)=>s+x,0),uniq=a=>[...new Set(a)],key=JSON.stringify;
const group=(a,f)=>{let m=new Map;for(const r of a){const k=f(r);if(!m.has(k))m.set(k,[]);m.get(k).push(r)}return m};
const req=(v,m)=>{if(!v)throw Error(m)};
let checks=0,maxerr=0;
function close(a,b,t=1e-10){const e=Math.abs(a-b);checks++;maxerr=Math.max(maxerr,e);req(e<t,"readback "+a+" vs "+b)}
function choose(n,k){if(k<0||k>n)return 0;let z=1;for(let i=1;i<=k;i++)z*=((n-i+1)/i);return z}
function pmf(n,h){req(Number.isInteger(n)&&n>=5&&Number.isInteger(h)&&h>=0&&h<=n,"counts");let p=Array.from({length:6},(_,i)=>choose(h,i)*choose(n-h,5-i)/choose(n,5));close(sum(p),1);return p}
function prob(a,b){let s=0,q=0;for(let i=0;i<6;i++)for(let j=0;j<6;j++){const z=a[i]*b[j];s+=Math.sign(i-j)*z;if(i!==j)q+=z}return [s,q]}
function records(a){
 const c=a.counts,pan=group(c,r=>r.panel),gr=group(a.context_ledger,r=>key(r.group)),id=new Map(c.map((r,i)=>[key([r.panel,r.taxon]),i])),P=c.map(r=>r.n.map((n,o)=>pmf(n,r.upper[o])));
 let out=[],allW=0,allRank=0,allQ=0,allN=0;
 for(let b of a.context_ledger){
  let u=pan.get(b.a),v=pan.get(b.b);const set=new Set(v.map(r=>r.taxon)),ss=u.map(r=>r.taxon).filter(s=>set.has(s)).sort();
  req(ss.length===b.shared&&ss.length*(ss.length-1)/2===b.pairs,"pair census");
  const w=1/gr.size/gr.get(key(b.group)).length/b.pairs;
  for(let i=0;i<ss.length;i++)for(let j=i+1;j<ss.length;j++){
   const taxa=[ss[i],ss[j]],ix=[id.get(key([b.a,taxa[0]])),id.get(key([b.a,taxa[1]])),id.get(key([b.b,taxa[0]])),id.get(key([b.b,taxa[1]]))];
   req(ix.every(Number.isInteger),"cell lookup");
   const [p,q,r,s]=ix;let e=0,nt=0;
   for(let o=0;o<P[p].length;o++){let [a,b]=prob(P[p][o],P[q][o]),[c,d]=prob(P[r][o],P[s][o]);e+=a*c/P[p].length;nt+=b*d/P[p].length}
   let R=.5+.5*e,Q=nt,A=Q>1e-12?.5+.5*e/Q:null;
   req(R>=-1e-10&&R<=1+1e-10&&Q>=-1e-10&&Q<=1+1e-10&&Math.abs(e)<=Q+1e-10,"probability");
   allW+=w;allRank+=w*R;allQ+=w*Q;allN++;
   if(c[p].genus!==c[q].genus)continue;
   req(c[p].genus===c[r].genus&&c[q].genus===c[s].genus,"taxonomy");
   out.push({genus:c[p].genus,pair:key(taxa),taxa,units:uniq(b.units).sort(),context:[b.a,b.b],w,R,Q,A});
  }
 }
 close(allW,1);close(allRank,a.rank);close(allQ,a.non_tie);req(allN===a.support.comparisons,"G1 comparison count");
 let sw=sum(out.map(z=>z.w));close(sum(out.map(z=>z.w*z.R))/sw,a.within.rank);close(sum(out.map(z=>z.w*z.Q))/sw,a.within.non_tie);
 req(out.length===a.within.comparisons&&uniq(out.map(z=>z.pair)).length===a.within.distinct_pairs,"G1 congeneric support");
 return out;
}
function support(z){return {comparisons:z.length,pairs:uniq(z.map(r=>r.pair)).length,genera:uniq(z.map(r=>r.genus)).length,distinct_distances:uniq(z.map(r=>r.x.toPrecision(12))).length,positive_genera:uniq(z.filter(r=>r.x>1e-12).map(r=>r.genus)).length}}
function distance(t,kind,s,u){
 if(kind==="forewing"){const a=t.moth[s],b=t.moth[u];return a>0&&b>0?Math.abs(Math.log(a/b)):null}
 const a=t.bat[s],b=t.bat[u];if(!a||!b||a[kind]==null||b[kind]==null)return null;
 if(kind==="diet"){req(a.diet.length===10&&b.diet.length===10&&sum(a.diet)===100&&sum(b.diet)===100,"diet");return sum(a.diet.map((v,i)=>Math.abs(v-b.diet[i])))/200}
 req(a[kind]>0&&b[kind]>0,"positive trait");return Math.abs(Math.log(a[kind]/b[kind]));
}
function weights(z,endpoint="R"){
 if(!z.length)return null;
 const G=group(z,r=>r.genus),out=new Map;
 for(const v of G.values()){
  const pp=group(v,r=>r.pair);
  for(const rr of pp.values()){const s=sum(rr.map(r=>r.w));for(const r of rr)out.set(r,r.w/s/G.size/pp.size)}
 }
 let w=z.map(r=>out.get(r)*(endpoint==="A"?r.Q:1)),s=sum(w);if(!(s>0))return null;
 w=w.map(x=>x/s);close(sum(w),1);return w;
}
function stat(z,endpoint,mode,lambda,clamp,keepLedger){
 const pred=[],fail=[];let cache=new Map;
 const complete=z.filter(r=>r[endpoint]!=null&&Number.isFinite(r[endpoint]));
 const w0=weights(complete,endpoint);
 if(!w0)return {scored:false,reason:"no informative mass",support:support(complete)};
 const wBy=new Map(complete.map((r,i)=>[r,w0[i]]));
 function fit(target){
  const k=key([target.genus,mode==="strict"?target.units:[]]);if(cache.has(k))return cache.get(k);
  const train=complete.filter(r=>r.genus!==target.genus&&(mode!=="strict"||!r.units.some(u=>target.units.includes(u))));
  const sp=support(train);let res={ok:false,reason:"train support",support:sp};
  if(sp.genera>=3&&sp.pairs>=5){
   const w=weights(train,endpoint);
   if(w){
    const mx=sum(train.map((r,i)=>w[i]*r.x)),my=sum(train.map((r,i)=>w[i]*r[endpoint]));
    const sd=Math.sqrt(sum(train.map((r,i)=>w[i]*(r.x-mx)**2)));
    if(sd>1e-12){
     const beta=sum(train.map((r,i)=>w[i]*(r.x-mx)/sd*(r[endpoint]-my)))/(1+lambda);
     res={ok:true,support:sp,mx,my,sd,beta,train_genera:uniq(train.map(r=>r.genus)).sort(),train_units:uniq(train.flatMap(r=>r.units)).sort()};
     req(!res.train_genera.includes(target.genus),"genus leakage");if(mode==="strict")req(!target.units.some(x=>res.train_units.includes(x)),"unit leakage");
    }else res.reason="constant training distance";
   }else res.reason="train weight";
  }
  cache.set(k,res);return res;
 }
 for(const r of complete){
  const f=fit(r);
  if(!f.ok){fail.push({genus:r.genus,pair:r.pair,context:r.context,reason:f.reason,support:f.support,weight:wBy.get(r)});continue}
  const p0=f.my,p1=f.my+f.beta*(r.x-f.mx)/f.sd,yhat=clamp?Math.max(0,Math.min(1,p1)):p1;
  pred.push({...r,endpoint,y:r[endpoint],baseline:p0,pred:yhat,beta:f.beta,training:f.support,b0:(r[endpoint]-p0)**2,b1:(r[endpoint]-yhat)**2,original_weight:wBy.get(r)});
 }
 const cov=sum(pred.map(r=>r.original_weight)),sp=support(pred),gate=sp.genera>=3&&sp.pairs>=5&&cov>=.5-1e-12;
 const out={scored:gate,endpoint,mode,lambda,clamp,support:sp,coverage:cov,folds:cache.size,failed_count:fail.length,reason:gate?null:"held-out test support/coverage stop"};
 if(keepLedger){out.failed=fail;out.predictions=pred}
 if(!pred.length)return out;
 function scores(p){
  const w=weights(p,endpoint);if(!w)return null;
  const b0=sum(p.map((r,i)=>w[i]*r.b0)),b1=sum(p.map((r,i)=>w[i]*r.b1));
  return {baseline_mse:b0,trait_mse:b1,improvement:b0-b1,relative_improvement:b0>0?(b0-b1)/b0:null,positive_slope_weight:sum(p.map((r,i)=>w[i]*+(r.beta>0)))};
 }
 const sc=scores(pred),genera=[...group(pred,r=>r.genus)].map(([genus,z])=>({genus,support:support(z),...scores(z)}));
 const deletions=genera.map(g=>({omit:g.genus,...scores(pred.filter(r=>r.genus!==g.genus))}));
 const signs=[...cache.values()].filter(r=>r.ok).map(r=>r.beta);
 return {...out,...sc,positive_transfer:gate&&sc.improvement>1e-12&&genera.filter(g=>g.improvement>1e-12).length>=3&&deletions.every(g=>g.improvement!=null&&g.improvement>=-1e-12),positive_genera:genera.filter(g=>g.improvement>1e-12).length,genera,deletions,slopes:{positive:signs.filter(x=>x>0).length,negative:signs.filter(x=>x<0).length,min:Math.min(...signs),max:Math.max(...signs)}};
}
function run(d,t){
 const result={protocol:"G3",arms:{},source_readback:{}};
 for(const cohort of ["bat_capture_m5","bat_acoustic_m5","M2_m5"]){
  const rr=records(d.arms[cohort]);result.source_readback[cohort]={comparisons:rr.length,pairs:uniq(rr.map(r=>r.pair)).length,genera:uniq(rr.map(r=>r.genus)).length};
  for(const kind of cohort==="M2_m5"?["forewing"]:["mass","AR","PF","diet"]){
   const z=rr.map(r=>({...r,x:distance(t,kind,...r.taxa)})).filter(r=>r.x!==null);
   const s=support(z),gate=s.pairs>=8&&s.genera>=4&&s.distinct_distances>=3&&s.positive_genera>=3,k=cohort+"_"+kind;
   const a={cohort,trait:kind,admitted:gate,support:s,excluded:rr.length-z.length,reason:gate?null:"trait completeness/variation support stop"};
   if(gate){
    a.pairs=[...group(z,r=>r.pair)].map(([p,v])=>{const w=weights(v),R=sum(v.map((r,i)=>r.R*w[i])),Q=sum(v.map((r,i)=>r.Q*w[i]));return {taxa:v[0].taxa,genus:v[0].genus,distance:v[0].x,comparisons:v.length,R,Q,A:Q>1e-12?.5+(R-.5)/Q:null}});
    a.models={};
    for(const mode of ["genus","strict"]){
     a.models[mode]={};
     for(const end of ["R","Q","A"])a.models[mode][end]=stat(z,end,mode,.1,true,true);
     a.models[mode].lambda1_R=stat(z,"R",mode,1,true,false);
     a.models[mode].unclamped_R=stat(z,"R",mode,.1,false,false);
    }
   }
   result.arms[k]=a;
  }
 }
 result.checks=checks;result.max_error=maxerr;return result;
}
const raw=fs.readFileSync(process.argv[2]);req(crypto.createHash("sha256").update(raw).digest("hex")==="2898f9454c40e8cd4c11c2ded5d779c3123f1770c602f2687da0c1275cbae3ee","G1 hash");
const result=run(JSON.parse(raw),JSON.parse(fs.readFileSync(process.argv[3],"utf8")));
const dst=process.argv[4];fs.mkdirSync(require("node:path").dirname(dst),{recursive:true});fs.writeFileSync(dst,JSON.stringify(result,null,2)+"\n");
const summary={...result,arms:Object.fromEntries(Object.entries(result.arms).map(([k,v])=>[k,{...v,models:v.models?Object.fromEntries(Object.entries(v.models).map(([mode,z])=>[mode,Object.fromEntries(Object.entries(z).map(([end,r])=>[end,Object.fromEntries(Object.entries(r).filter(([k])=>!["predictions","failed"].includes(k)))]))])):null}]))};
fs.writeFileSync(dst.replace("RESULT","SUMMARY"),JSON.stringify(summary,null,2)+"\n");
const concise={checks:result.checks,max_error:result.max_error,arms:Object.fromEntries(Object.entries(result.arms).map(([k,a])=>[k,{admitted:a.admitted,support:a.support,models:a.models?Object.fromEntries(Object.entries(a.models).map(([mode,z])=>[mode,Object.fromEntries(Object.entries(z).map(([end,r])=>[end,{scored:r.scored,support:r.support,coverage:r.coverage,baseline_mse:r.baseline_mse,trait_mse:r.trait_mse,improvement:r.improvement,relative_improvement:r.relative_improvement,positive_transfer:r.positive_transfer,positive_genera:r.positive_genera,slopes:r.slopes,genera:end==="R"?r.genera:undefined,deletions:end==="R"?r.deletions:undefined}]))])):null}]))};
console.log("G3_SUMMARY "+JSON.stringify(concise));
console.log("G3_RESULT_SHA256 "+crypto.createHash("sha256").update(fs.readFileSync(dst)).digest("hex"));
