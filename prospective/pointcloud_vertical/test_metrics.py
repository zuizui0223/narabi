import numpy as np
from metrics import normalize,profile

def run():
    xx,yy=np.meshgrid(np.arange(-40,41,2),np.arange(-40,41,2))
    g=np.column_stack((xx.ravel(),yy.ravel())).astype(float); gz=.15*g[:,0]+.07*g[:,1]+100
    xy=np.vstack((g,g,g)); z=np.r_[gz,gz+25,gz+4]; n=len(g)
    cls=np.r_[np.full(n,2),np.full(2*n,5)]; ret=np.r_[np.full(n,2),np.ones(2*n)]
    h=normalize(xy,z,cls==2,np.arange(len(xy)))
    np.testing.assert_allclose(h,np.r_[np.zeros(n),np.full(n,25),np.full(n,4)],atol=1e-10)
    p=profile(xy,h,cls,ret,25)
    h2=h.copy();h2[2*n:]=12
    q=profile(xy,h2,cls,ret,25)
    assert p["geometry_gate"] and q["geometry_gate"]
    assert p["profiles"]["all"]["h95_m"]==q["profiles"]["all"]["h95_m"]==25
    assert p["profiles"]["all"]["band_counts"]!=q["profiles"]["all"]["band_counts"]
    assert p["profiles"]["first"]["denominator"]<p["profiles"]["all"]["denominator"]
    assert p["profiles"]["all"]["occupied_voxels_2m"]<=25*p["profiles"]["all"]["observed_columns_2m"]
    assert np.isnan(normalize(xy,z,np.arange(len(xy))<2,np.arange(len(xy)))).all()
    bare=profile(g,np.zeros(n),np.full(n,2),np.ones(n),25)
    assert bare["profiles"]["all"]["h95_m"] is None and bare["profiles"]["all"]["upper_return_fraction"]==0
    assert bare["profiles"]["all"]["band_fraction"] is None
    print("V1_SYNTHETIC_PASS: ground, same canopy/different profiles, return mode, missing ground, bare ground")
if __name__=="__main__":run()
