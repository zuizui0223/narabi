"""V1 ground-normalized return structure. Engineering proxies, not habitat volume."""
import numpy as np
from scipy.spatial import cKDTree

EDGES=np.array([0,2,5,10,20,30,50,np.inf])
def normalize(xy,z,ground,target):
    gxy,inv=np.unique(xy[ground],axis=0,return_inverse=True)
    if len(gxy)<3:
        return np.full(len(target),np.nan)
    gz=z[ground]; order=np.argsort(inv,kind="stable")
    splits=np.split(order,np.flatnonzero(np.diff(inv[order]))+1)
    med=np.array([np.median(gz[j]) for j in splits])
    k=min(4,len(gxy)); dist,ix=cKDTree(gxy).query(xy[target],k=k,distance_upper_bound=15)
    good=np.isfinite(dist); safe=np.minimum(ix,len(gxy)-1)
    w=np.where(good,1/np.maximum(dist,.05)**2,0)
    val=np.divide((w*med[safe]).sum(1),w.sum(1),out=np.full(len(target),np.nan),where=w.sum(1)>0)
    val=np.where(dist[:,0]<1e-8,med[safe[:,0]],val)
    val[(good.sum(1)<3)&(dist[:,0]>=1e-8)]=np.nan
    return z[target]-val

def profile(xy,h,cls,ret,radius):
    inroi=np.linalg.norm(xy,axis=1)<=radius
    valid=inroi&np.isfinite(h)&(h>=-1)
    u=np.maximum(h,0)
    # Coverage is an approximation on fixed 10 m grid, not a guarantee of complete observation.
    a=np.arange(-radius,radius,10)+5
    i,j=np.meshgrid(a,a)
    expected=set(map(tuple,np.floor(np.column_stack((i.ravel(),j.ravel()))/10).astype(int)[(i*i+j*j).ravel()<=radius**2]))
    covered=set(map(tuple,np.floor(xy[valid]/10).astype(int)))
    coverage=len(expected&covered)/len(expected)
    out=dict(radius_m=radius,raw_returns=int(inroi.sum()),ground_supported=int((inroi&np.isfinite(h)).sum()),
             negative_below_minus1=int((inroi&(h< -1)).sum()),valid_returns=int(valid.sum()),
             coverage=coverage,return_density=float(valid.sum()/(np.pi*radius**2)),
             classified_counts={str(int(c)):int((valid&(cls==c)).sum()) for c in np.unique(cls[valid])},profiles={})
    for mode,select in (("all",valid),("first",valid&(ret==1))):
        den=select&np.isin(cls,[1,2,3,4,5])
        veg=select&np.isin(cls,[1,3,4,5])
        upper=veg&(u>2)
        counts=np.histogram(u[veg],bins=EDGES)[0]
        frac=counts/counts.sum() if counts.sum() else None
        ent=float(np.exp(-(frac[frac>0]*np.log(frac[frac>0])).sum())) if frac is not None else None
        col=np.floor(xy[den]/2).astype(int)
        ncol=len(np.unique(col,axis=0))
        vox=veg&(u<50)
        xyz=np.column_stack((np.floor(xy[vox]/2).astype(int),np.floor(u[vox]/2).astype(int)))
        nv=len(np.unique(xyz,axis=0))
        out["profiles"][mode]=dict(denominator=int(den.sum()),candidate_returns=int(veg.sum()),
            upper_returns=int(upper.sum()),h95_m=float(np.quantile(u[upper],.95)) if upper.any() else None,
            band_counts=counts.tolist(),band_fraction=frac.tolist() if frac is not None else None,effective_layers=ent,
            upper_return_fraction=float(upper.sum()/den.sum()) if den.any() else None,
            occupied_voxels_2m=nv,observed_columns_2m=ncol,voxel_fraction=nv/(25*ncol) if ncol else None)
    out["geometry_gate"]=bool(coverage>=.8 and valid.sum()>=100 and out["ground_supported"]>=.8*out["raw_returns"])
    return out
