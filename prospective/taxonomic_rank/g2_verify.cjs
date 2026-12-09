const fs=require('fs'),assert=require('assert'),crypto=require('crypto');
const a=JSON.parse(fs.readFileSync(process.argv[2],'utf8')),b=JSON.parse(fs.readFileSync(process.argv[3],'utf8'));
let n=0,max=0;
function eq(x,y,k='root'){
 if(typeof x==='number'){assert(typeof y==='number'&&Number.isFinite(y),k);const e=Math.abs(x-y);max=Math.max(max,e);assert(e<=1e-10*Math.max(1,Math.abs(x)),k);n++;return;}
 if(x===null||typeof x!=='object'){assert.strictEqual(x,y,k);n++;return;}
 assert(y!==null&&typeof y==='object',k);assert.deepStrictEqual(Object.keys(x).sort(),Object.keys(y).sort(),k);
 for(const z of Object.keys(x))eq(x[z],y[z],k+'.'+z);
}
eq(a,b);assert.deepStrictEqual(a.eligible,['bat_capture','bat_acoustic','M2','N6']);assert(a.arms.bat_capture.leave_genus.find(x=>x.omit==='phyllostomus').equal_genus.rank<.5);
console.log('G2_VERIFY '+JSON.stringify({checks:n,max_error:max,saved_sha256:crypto.createHash('sha256').update(fs.readFileSync(process.argv[2])).digest('hex'),eligible:a.eligible}));
