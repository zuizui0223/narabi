from pathlib import Path
import numpy as np
from numpy.polynomial import Polynomial as P
import csv,itertools
D=Path(__file__).parent
def read(file):
    with (D/file).open() as f:return list(csv.DictReader(f))
def write(file,rows):
    with (D/file).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def terms(b,f):
    h=np.arange(1,10,2)
    c=np.cosh(b*h/20)
    s=np.sinh(b*h/20)
    def moment(a):return a.sum()+5*f*a[0]
    C,S,U,V=map(moment,[c,s,h*s,h*c])
    return P([2*C*U,-2*S*V]),P([C*C,-S*S])
def delta(b,f,p,r):
    x=((2*p-1)*(1-r)/(1+r))**2
    def w(g):
        n,d=terms(b,g)
        return n(x)/d(x)
    return w(f)-w(0)
def direct(b,f,p,r):
    h=np.arange(3,22,2)
    a=np.where(h<12,p,1-p).astype(float)
    a=a+r*(1-a)
    a[4:6]*=1+5*f
    def mu(k):return np.average(h,weights=a*np.exp(k*(h-2)/20))
    return mu(b)-mu(-b)
def critical_mass(b):
    h=np.arange(3,12,2)
    def pair(k):
        w=np.exp(k*(h-11)/20)
        return w.sum(),11-np.average(h,weights=w)
    A,u=pair(b)
    B,v=pair(-b)
    return (u*B-v*A)/(5*(v-u))
def main():
    errs=[]
    for row in read('V11_synthetic.csv'):
        b,f,p=map(float,[row['beta'],row['fraction'],row['share']])
        r=int(row['topology']=='joined')
        errs.append(abs(delta(b,f,p,r)-float(row['middle'])))
    results=[]
    for b,f in itertools.product([1,2,4],[.1,.25,.5]):
        n,d=terms(b,0)
        m,e=terms(b,f)
        poly=m*d-n*e
        roots=[float(z.real) for z in poly.roots() if abs(z.imag)<1e-10 and 0<z.real<1]
        assert poly(0)<0<poly(1) and len(roots)==1
        k=np.sqrt(roots[0])
        p=(1+k)/2
        r=(1-k)/(1+k)
        g=critical_mass(b)
        for t,u,v in [(f,p,0),(f,1,r),(g,1,0)]:
            errs.append(abs(direct(b,t,u,v)-direct(b,0,u,v)))
        assert delta(b,g*.99,1,0)>0>delta(b,g*1.01,1,0)
        for u,v in itertools.product(np.linspace(.5,1,11),np.linspace(0,1,11)):
            errs.append(abs(delta(b,f,u,v)-(direct(b,f,u,v)-direct(b,0,u,v))))
        a,c=delta(b,f,1,0),delta(b,f,1,1)
        results.append(dict(beta=b,f=f,k=k,pcrit=p,rcrit_at_p1=r,qcrit_at_p1=a/(a-c),masscrit_at_p1_r0=g,split=a,pooled=c))
        print(b,f,*[round(z,6) for z in (k,p,r,a/(a-c),g)])
    assert max(errs)<1e-10
    print(len(errs),max(errs))
    write('V12_thresholds.csv',results)
    records=read('V11_windows.csv')
    out=[]
    for site,b in itertools.product(['SERC','SWALLOW'],[1,2,4]):
        for i in range(12):
            v={t['topology']:float(t['middle']) for t in records if t['site']==site and int(t['window'])==i and int(t['beta'])==b}
            a,c=v['full'],v['joined']
            assert len(v)==8 and min(abs(a),abs(c))>1e-10
            q=a/(a-c) if a*c<0 else None
            if q is not None:assert abs((1-q)*a+q*c)<1e-10
            signs=lambda p:sum(v[f'thin{p}_r{j}']<0 for j in range(3))
            out.append(dict(site=site,beta=b,window=i,original=a,pooled=c,qcrit=q,negative50=signs(50),negative25=signs(25)))
        g=out[-12:]
        print(site,b,[(sum((t['original']>0)==x and (t['pooled']>0)==y for t in g)) for x,y in [(True,False),(False,False),(True,True),(False,True)]])
        if b==2:print([(t['window'],round(t['qcrit'],4),t['negative50'],t['negative25']) for t in g if t['qcrit']])
    write('V12_windows.csv',out)
if __name__=='__main__':main()
