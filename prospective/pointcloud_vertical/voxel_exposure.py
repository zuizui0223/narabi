"""V3C: existing TLS voxel summary; sampled/no-echo does not imply empty."""
import hashlib,io,json,re,pathlib as P
import numpy as np
import pandas as pd
import requests
from scipy import ndimage as ndi
ROOT=P.Path(__file__).resolve().parents[2];OUT=ROOT/"results/pointcloud_v3c";OUT.mkdir(parents=True,exist_ok=True)
URL="https://raw.githubusercontent.com/cran/AMAPVox/master/inst/extdata/tls_sample.vox"
SHA="765469dd0ee749a5ff202a419462ac4b57412f51"
def largest(mask):
    labels,n=ndi.label(mask,structure=ndi.generate_binary_structure(mask.ndim,1))
    return int(np.bincount(labels[mask],minlength=n+1)[1:].max(initial=0))
def topology(mask,res):
    edt=ndi.distance_transform_edt(np.pad(mask,1,constant_values=False),sampling=res)[1:-1,1:-1,1:-1]
    ans={}
    for d in (0,.5,1):
        m=mask&(edt>d);ans[str(d)]={"eligible":int(m.sum()),"largest":largest(m),"largest_fraction":largest(m)/mask.size}
    return ans
def stats(a):
    a=np.asarray(a,float);return dict(n=len(a),min=float(a.min()) if len(a) else None,median=float(np.median(a)) if len(a) else None,max=float(a.max()) if len(a) else None)
def arm(e,n,l,minpulse,minlength,res):
    o=e>0;s=(e==0)&(n>=minpulse)&(l>0)&(l>=minlength);u=~(o|s);c=~o
    assert not (o&s).any() and np.array_equal(c,s|u)
    a=topology(s,res);b=topology(c,res)
    for k in a:
        assert a[k]["eligible"]<=b[k]["eligible"] and a[k]["largest"]<=b[k]["largest"]
    layers=[dict(k=k,occupied=int(o[:,:,k].sum()),sampled_no_echo=int(s[:,:,k].sum()),unknown=int(u[:,:,k].sum()),no_echo_largest=largest(c[:,:,k]),sampled_largest=largest(s[:,:,k])) for k in range(e.shape[2])]
    return dict(minpulse=minpulse,minlength=minlength,occupied=int(o.sum()),sampled_no_echo=int(s.sum()),unknown=int(u.sum()),total=e.size,sampled_topology=a,complement_topology=b,layers=layers)
def test():
    e=np.zeros((3,3,3),int);e[1,:,:]=1;n=np.ones_like(e)*10;l=n*.25
    n[0,0,0]=0;l[0,0,0]=0
    a=arm(e,n,l,1,0,(.5,.5,.5));b=arm(e,n,l,100,0,(.5,.5,.5))
    assert (a["occupied"],a["sampled_no_echo"],a["unknown"])==(9,17,1)
    assert a["sampled_topology"]["0"]["largest"]==9 and b["sampled_no_echo"]==0
    print("V3C_TEST_PASS",flush=True)
def main():
    test()
    rr=requests.get(URL,timeout=(10,25));rr.raise_for_status();raw=rr.content
    assert len(raw)==86092 and hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()==SHA
    s=raw.decode("utf-8");lines=s.splitlines();assert lines[0]=="VOXEL SPACE"
    meta={}
    i=1
    while lines[i].startswith("#"):
        k,v=lines[i][1:].split(":",1);meta[k]=v;i+=1
    def vec(k,typ):return tuple(typ(v) for v in meta[k].strip("()").split(","))
    shape=vec("split",int);res=vec("res",float)
    assert shape==(7,6,10) and res==(.5,.5,.5) and meta["type"]=="TLS"
    assert np.allclose(np.array(vec("max_corner",float))-vec("min_corner",float),np.array(shape)*res)
    d=pd.read_csv(io.StringIO("\n".join(lines[i:])),sep=r"\s+")
    cols=["i","j","k","ground_distance","nbEchos","nbSampling","lgTotal"]
    assert set(cols)<=set(d) and len(d)==np.prod(shape)
    assert not d.duplicated(["i","j","k"]).any()
    assert np.isfinite(d[cols]).all().all()
    for j,k in enumerate(["i","j","k"]):assert ((d[k]==np.floor(d[k]))&(d[k]>=0)&(d[k]<shape[j])).all()
    for k in ["nbEchos","nbSampling"]:assert ((d[k]>=0)&(d[k]==np.floor(d[k]))).all()
    assert (d.lgTotal>=0).all()
    d=d.sort_values(["i","j","k"])
    e=d.nbEchos.to_numpy().reshape(shape);n=d.nbSampling.to_numpy().reshape(shape);l=d.lgTotal.to_numpy().reshape(shape)
    audit=dict(source=URL,sha256=hashlib.sha256(raw).hexdigest(),git_sha=SHA,metadata=meta,rows=len(d),counts=dict(echo_sum=int(e.sum()),pulse_voxel_sum=int(n.sum()),zero_pulse=int((n==0).sum()),zero_path=int((l==0).sum()),echo_without_pulse=int(((e>0)&(n==0)).sum()),echo_without_path=int(((e>0)&(l==0)).sum()),positive_pulse_zero_path=int(((n>0)&(l==0)).sum()),zero_pulse_positive_path=int(((n==0)&(l>0)).sum()),echo_gt_pulses=int((e>n).sum())),ground_distance=stats(d.ground_distance),sampling=stats(n.ravel()),path_length=stats(l.ravel()))
    z=(e==0)&(n>0)&(l>0)
    audit["illustrative_poisson_zero_echo_rate_upper_per_unit_path"]=stats(-np.log(.05)/l[z])
    out=dict(audit=audit,arms={})
    print("V3C_AUDIT "+json.dumps(audit,allow_nan=False),flush=True)
    for name,settings in [("pulses",[(i,0) for i in [1,10,100,1000]]),("path",[(1,i) for i in [1,10,100]])]:
        prev=None
        for pulse,length in settings:
            a=arm(e,n,l,pulse,length,res);key=f"{name}_{pulse}_{length}";out["arms"][key]=a
            if prev:
                assert a["sampled_no_echo"]<=prev["sampled_no_echo"]
                for k in a["sampled_topology"]:
                    for m in ["eligible","largest"]:assert a["sampled_topology"][k][m]<=prev["sampled_topology"][k][m]
            prev=a
            print("V3C "+key+" "+json.dumps(a,allow_nan=False),flush=True)
    (OUT/"V3C_RESULT.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
