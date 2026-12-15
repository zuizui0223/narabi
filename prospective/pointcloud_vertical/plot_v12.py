from v12_boundary import read,D
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
fig,(a,b)=plt.subplots(1,2,figsize=(10,4.6))
p=np.linspace(.95,1,501)
for beta,color in zip([1,2,4],['#a75a1f','#17568f','#007a67']):
    k=next(float(t['k']) for t in read('V12_thresholds.csv') if float(t['f'])==.25 and int(t['beta'])==beta)
    r=(2*p-1-k)/(2*p-1+k)
    a.plot(p,r,label=f'β = {beta}',color=color,lw=2)
    if beta==2:a.fill_between(p,0,r,where=r>0,color=color,alpha=.15)
a.set(xlim=(.95,1),ylim=(0,.036),xlabel='Lower-half allocation to region 1 (p)',ylabel='Relative weight of other region (r)')
a.xaxis.set_major_formatter(PercentFormatter(1,0))
a.legend(frameon=False)
a.set_title('A   Boundary in two regions',loc='left')
g=[t for t in read('V12_access.csv') if t['qcrit']]
for j,(field,col,label) in enumerate([('r_values','#17568f','Other-region weight r'),('qcrit','#a75a1f','Pooled decisions q')]):
    b.scatter([float(t[field]) for t in g],np.arange(6)+.14*(2*j-1),color=col,label=label)
b.set_yticks(range(6),[t['site'].replace('SWALLOW','Swallow')+' '+t['window'] for t in g])
b.set(xscale='log',xlabel='Model parameter at sign change',ylim=(7.4,-.7))
b.legend(frameon=False,loc='lower left',fontsize=9)
b.set_title('B   Six windows with reversals',loc='left')
for ax in (a,b):
    ax.spines[['top','right']].set_visible(False)
    ax.grid(alpha=.2)
fig.suptitle('When does adding middle-layer capacity widen the gap?',fontsize=15,weight='bold')
fig.text(.06,.035,'25% addition. Shading in A shows widening for β = 2. In B, r and q refer to different access assumptions (β = 2).',fontsize=9)
fig.subplots_adjust(left=.09,right=.98,top=.80,bottom=.22,wspace=.46)
fig.savefig(D/'V12_boundary.png',dpi=130)
