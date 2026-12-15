"""Scalar replication with integer copies of symmetric synthetic profiles."""
import csv,math
from pathlib import Path
rows=list(csv.DictReader((Path(__file__).parent/'V11_synthetic.csv').open()))
def gap(pts,b):
    def m(k):
        w=[math.exp(k*h/20) for h in pts]
        return math.fsum(h*v for h,v in zip(pts,w))/math.fsum(w)
    return m(b)-m(-b)
errs=[]
for r in rows:
    p=float(r['share'])
    b=int(r['beta'])
    pts=[h for h in range(3,22,2) for _ in range(20 if r['topology']=='joined' else int(40*(p if h<12 else 1-p)))]
    base=gap(pts,b)
    for k,target in [('middle',[11,13]),('outer',[3,21])]:
        new=[h for h in pts if h in target]
        ext=new*round(20*float(r['fraction']))
        assert len(ext)==len(pts)*4*float(r['fraction'])
        errs.append(abs(gap(pts*4+ext,b)-base-float(r[k])))
print(len(errs),max(errs))
assert max(errs)<1e-10
