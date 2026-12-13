"""V4C: fixed core, measured return halo, fixed-margin matrix reference."""
import argparse,hashlib,zipfile,json,pathlib as P,random
import numpy as np
from scipy import ndimage as ndi
from metrics import normalize
from real_cloud import SOURCES,read,get
from clearance_niche import profiles as original_profiles,evaluate
ROOT=P.Path(__file__).resolve().parents[2];OUT=ROOT/"results/pointcloud_v4c";OUT.mkdir(parents=True,exist_ok=True)
STRUCT=ndi.generate_binary_structure(3,1);KEYS=("C_A","C_L","C_K","D","cross_A","cross_L")
def stats(v):
    a=[float(x) for x in v if x is not None];return dict(n=len(a),min=min(a,default=None),median=float(np.median(a)) if a else None,max=max(a,default=None),positive=sum(x>1e-10 for x in a),negative=sum(x< -1e-10 for x in a),ties=sum(abs(x)<=1e-10 for x in a))
def core_slice(halo,res):
    q=int(halo/res);return (slice(q,q+int(40/res)),slice(q,q+int(40/res)),slice(int(2/res),int(22/res)))
def labelpick(lab,mask):
    ids=lab[mask];counts=np.bincount(ids,minlength=int(lab.max())+1);counts[0]=0
    big=int(counts.max(initial=0))
    return int(np.flatnonzero(counts==big)[0]) if big else 0
def calc(occ,dom,res,halo):
    sl=core_slice(halo,res);comp=dom&~occ
    ed=ndi.distance_transform_edt(np.pad(comp,1,constant_values=False),sampling=res)[1:-1,1:-1,1:-1]
    # Distance to numerical outer XY/upper Z face centres (not missing columns).
    idx=np.indices(dom.shape,sparse=True)
    edge=np.minimum(np.minimum((idx[0]+1)*res,(dom.shape[0]-idx[0])*res),np.minimum((idx[1]+1)*res,(dom.shape[1]-idx[1])*res))
    edge=np.minimum(edge,(dom.shape[2]-idx[2])*res)
    pr={};aux={}
    for r in (0,2,4):
        a=comp&(ed>r);core=a[sl];lab,n=ndi.label(a,structure=STRUCT)
        lc=lab[sl];chosen=labelpick(lc,core)
        l=(lc==chosen) if chosen else np.zeros_like(core)
        klab,kn=ndi.label(core,structure=STRUCT);kc=labelpick(klab,core);k=(klab==kc) if kc else np.zeros_like(core)
        assert l.sum()>=k.sum()
        pr[str(r)]=dict(A=core.sum((0,1)).tolist(),L=l.sum((0,1)).tolist(),K=k.sum((0,1)).tolist())
        aux[str(r)]=dict(A=int(core.sum()),L=int(l.sum()),K=int(k.sum()),outer_collar=bool(chosen and np.any((lab==chosen)&(edge<=r+res+1e-10))),external_reconnection=int(l.sum()-k.sum()))
    def evalpair(kind):
        x=evaluate({r:dict(A=v["A"],L=v[kind],ties=0) for r,v in pr.items()},res)
        return x
    al=evalpair("L");ak=evalpair("K")
    scores={}
    for key,ans in [("A",al["A"]),("L",al["L"]),("K",ak["L"])]:
        if "common_gap_change" in ans:
            scores["C_"+key]=ans["common_gap_change"]["-2:2"]
            if key!="K":scores["cross_"+key]=ans["cross_gaps"]["0@0:2@2"]
    if "C_A" in scores and "C_L" in scores:scores["D"]=scores["C_L"]-scores["C_A"]
    return dict(scores=scores,profiles=pr,aux=aux)
def make_masks(xy,z,c,ret,start,halo,res,first=False):
    u=xy-start;target=np.flatnonzero(np.all((u>=-halo)&(u<40+halo),axis=1))
    h=normalize(xy,z,c==2,target);valid=np.isfinite(h)&(h>=-1)
    vxy=u[target][valid]+halo;vh=np.maximum(h[valid],0);vc=c[target][valid];vr=ret[target][valid]
    n=int((40+2*halo)/2);m=np.zeros((n,n),bool)
    col=np.floor(vxy/2).astype(int);m[tuple(col.T)]=True
    q=int(halo/2);outer=np.ones_like(m);outer[q:q+20,q:q+20]=False
    ring=np.zeros_like(m);ring[[0,-1],:]=True;ring[:,[0,-1]]=True
    upper=np.zeros_like(m);upper[tuple(col[vh>=22].T)]=True
    audit=dict(halo_columns=float(m[outer].mean()),ring_columns=float(m[ring].mean()),ground_support=float(np.isfinite(h).mean()) if len(h) else 0,valid=int(valid.sum()),columns_with_return_above22=float(upper[m].mean()) if m.any() else None,source_xy_encompasses=bool(np.all(start-halo>=xy.min(0)) and np.all(start+40+halo<=xy.max(0))))
    if not(audit["source_xy_encompasses"] and audit["halo_columns"]>=.8 and audit["ring_columns"]>=.8 and audit["ground_support"]>=.8 and audit["valid"]>=100):return None,None,audit
    if res==1:m=np.repeat(np.repeat(m,2,axis=0),2,axis=1)
    dom=np.repeat(m[:,:,None],int((22+halo)/res),axis=2)
    keep=np.isin(vc,[1,3,4,5,6])&((vr==1) if first else np.ones(len(vc),bool))
    idx=np.floor(np.column_stack((vxy[keep],vh[keep]))/res).astype(int)
    idx=idx[np.all((idx>=0)&(idx<np.array(dom.shape)),axis=1)]
    occ=np.zeros_like(dom);occ[tuple(idx.T)]=True;occ&=dom
    audit["upper_candidate_points"]=int(np.sum(keep&(vh>=22)&(vh<22+halo)))
    return occ,dom,audit
def matrix(occ,dom,sl):
    o=occ[sl];d=dom[sl];m=d[:,:,0]
    assert np.all(d==m[:,:,None]);return o[m].copy(),m
def inject(occ,sl,m,mat):
    v=occ.copy();v[sl][m]=mat;return v
def layer_draw(m,rng):
    a=np.zeros_like(m)
    for j in range(m.shape[1]):a[rng.choice(len(m),int(m[:,j].sum()),replace=False),j]=True
    return a
def bits(m):
    return [sum(1<<j for j,v in enumerate(row) if v) for row in m]
def unpack(rows,k):
    return ((np.array(rows,dtype=np.int64)[:,None]>>np.arange(k))&1).astype(bool)
def trades(rows,rng,n):
    changed=0
    for _ in range(n):
        a,b=rng.sample(range(len(rows)),2);u,v=rows[a],rows[b];shared=u&v;d=u^v
        take=(u&d).bit_count();pool=[j for j in range(d.bit_length()) if d&(1<<j)]
        if take==0 or take==len(pool):continue
        x=sum(1<<j for j in rng.sample(pool,take))
        new=shared|x
        if new!=u:changed+=1
        rows[a]=new;rows[b]=shared|(d^x)
    return changed
def reference(occ,dom,halo,seed):
    sl=core_slice(halo,2);m,mask=matrix(occ,dom,sl)
    rng=np.random.default_rng(seed);ref={"layer":[],"both":[]};diagnostics=[]
    for _ in range(99):
        a=layer_draw(m,rng);assert np.array_equal(a.sum(0),m.sum(0))
        ref["layer"].append(calc(inject(occ,sl,mask,a),dom,2,halo)["scores"])
    for ch in range(3):
        rr=random.Random(seed+98731*(ch+1));rows=bits(m);n=len(rows)
        changed=trades(rows,rr,10*n);h=[];chain=[]
        for i in range(33):
            changed+=trades(rows,rr,n);a=unpack(rows,m.shape[1])
            assert np.array_equal(a.sum(0),m.sum(0)) and np.array_equal(a.sum(1),m.sum(1))
            h.append(float(np.mean(a!=m)));chain.append(calc(inject(occ,sl,mask,a),dom,2,halo)["scores"])
        ref["both"].extend(chain)
        diagnostics.append(dict(hamming=stats(h),trade_fraction=changed/(43*n),C_A=stats(x.get("C_A") for x in chain)))
    mix=all(q["hamming"]["max"]>0 for q in diagnostics) and np.median([q["hamming"]["median"] for q in diagnostics])>0
    return ref,diagnostics,bool(mix)
def tests():
    r=np.random.default_rng(3);m=r.random((20,10))<.4;rows=bits(m);trades(rows,random.Random(3),1000);a=unpack(rows,10)
    assert np.array_equal(m.sum(0),a.sum(0)) and np.array_equal(m.sum(1),a.sum(1))
    dom=np.ones((28,28,15),bool);occ=np.zeros_like(dom)
    s=calc(occ,dom,2,8)
    assert abs(s["scores"]["C_A"])<1e-10 and abs(s["scores"]["C_L"])<1e-10
    assert s["aux"]["2"]["A"]==4000
    # fixed barrier in core, path via halo remains.
    occ[14,4:24,:]=True
    s=calc(occ,dom,2,8)
    assert s["aux"]["0"]["L"]>s["aux"]["0"]["K"]
    print("V4C_TEST_PASS",flush=True)
def run(f,old,name):
    xy,z,c,ret,meta=read(f);lo=xy.min(0)+15;windows=[]
    for w in old["windows"]:
        ix,iy=w["window"];start=lo+40*np.array([ix,iy])
        ent=dict(window=[ix,iy],arms={});windows.append(ent)
        # Rebuild original core independently, not just halo slice, validate all profiles.
        u=xy-start;target=np.flatnonzero(np.all((u>=0)&(u<40),axis=1));h=normalize(xy,z,c==2,target);v=np.isfinite(h)&(h>=-1);x=u[target][v];y=np.maximum(h[v],0);cls=c[target][v]
        from topology import volume
        m=np.zeros((20,20),bool);m[tuple(np.floor(x/2).astype(int).T)]=True
        d0=np.repeat(m[:,:,None],10,axis=2);ca=np.isin(cls,[1,3,4,5,6]);o0=volume(x[ca],y[ca],d0,2)
        assert original_profiles(o0,d0,2)==w["profile"]["primary"]
        for key,halo,res,first in [("h4",4,2,False),("h8",8,2,False),("h12",12,2,False),("h8_first",8,2,True),("h8_1m",8,1,False)]:
            occ,dom,audit=make_masks(xy,z,c,ret,start,halo,res,first);a=dict(audit=audit);ent["arms"][key]=a
            if occ is None:a["stop"]="halo coverage/support";continue
            sl=core_slice(halo,res)
            if res==2:
                assert np.array_equal(dom[sl],d0)
                if not first:assert np.array_equal(occ[sl],o0)
                else:assert original_profiles(occ[sl],dom[sl],2)==w["profile"]["first"]
            else:assert original_profiles(occ[sl],dom[sl],1)==w["profile"]["one_m"]
            a["observed"]=calc(occ,dom,res,halo);a["empty"]=calc(np.zeros_like(occ),dom,res,halo)
            if key=="h8":
                ref,di,mix=reference(occ,dom,halo,20261213+ix*1009+iy*37+(0 if name=="Megaplot" else 100000))
                a["null_draws"]=ref;a["chain_diagnostics"]=di;a["mix_basic"]=mix;a["reference"]={}
                for k,vs in ref.items():
                    a["reference"][k]={}
                    for j in KEYS:
                        s=stats(q.get(j) for q in vs);o=a["observed"]["scores"].get(j)
                        a["reference"][k][j]=dict(null=s,contrast=o-s["median"] if o is not None and s["n"]>=80 and (k!="both" or mix) else None)
    return windows
def summary(ws):
    out={}
    for k in ["h4","h8","h12","h8_first","h8_1m"]:
        allv=[w["arms"][k] for w in ws];v=[a for a in allv if "observed" in a]
        s=dict(attempted=len(allv),admitted=len(v),halo_coverage=stats(a["audit"]["halo_columns"] for a in allv),upper_support=stats(a["audit"]["columns_with_return_above22"] for a in allv),observed={j:stats(a["observed"]["scores"].get(j) for a in v) for j in KEYS},empty={j:stats(a["empty"]["scores"].get(j) for a in v) for j in KEYS},reconnected2=stats(a["observed"]["aux"]["2"]["external_reconnection"] for a in v),boundary_collar2=sum(a["observed"]["aux"]["2"]["outer_collar"] for a in v))
        if k=="h8":
            s["reference"]={}
            for typ in ["layer","both"]:
                s["reference"][typ]={j:dict(contrast=stats(a["reference"][typ][j]["contrast"] for a in v),valid_draws=stats(a["reference"][typ][j]["null"]["n"] for a in v)) for j in KEYS}
                q=s["reference"][typ]["C_A"]["contrast"];s["reference"][typ]["C_A"]["engineering_direction_gate"]=bool(q["n"]>=10 and q["positive"]/q["n"]>=.75)
            s["mix_basic_pass"]=sum(a["mix_basic"] for a in v);s["chain_hamming_medians"]=stats(d["hamming"]["median"] for a in v for d in a["chain_diagnostics"]);s["chain_trade_fraction"]=stats(d["trade_fraction"] for a in v for d in a["chain_diagnostics"])
        out[k]=s
    return out
def main():
    tests();ap=argparse.ArgumentParser();ap.add_argument("archive",type=P.Path);args=ap.parse_args()
    sha=hashlib.sha256(args.archive.read_bytes()).hexdigest();assert sha=="1af1e0bd73cd3918168f333c6caecdff720827dedd25658b4a6bb2314953403b"
    with zipfile.ZipFile(args.archive) as z:
        assert z.testzip() is None;name=next(n for n in z.namelist() if P.PurePosixPath(n).name=="V4A_RESULT.json");raw=z.read(name)
    assert hashlib.sha256(raw).hexdigest()=="d3ee7c31bd9a6097f5b1308d0fd7e2b158ed7479cd6a294f2e5a08adea7cb1f6"
    old=json.loads(raw);out=dict(archive_sha256=sha,sources={})
    for name,url,kind,sha in SOURCES[:2]:
        f,receipt=get(name,url,kind,sha)
        try:ws=run(f,old["sources"][name],name)
        finally:f.unlink(missing_ok=True)
        s=summary(ws);out["sources"][name]=dict(source=receipt,windows=ws,summary=s)
        for k,v in s.items():print("V4C "+name+" "+k+" "+json.dumps(v,allow_nan=False),flush=True)
    (OUT/"V4C_RESULT.json").write_text(json.dumps(out,allow_nan=False,separators=(",",":"))+"\n")
if __name__=="__main__":main()
