import csv
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
d=Path(__file__).parent
with (d/'V11_windows.csv').open() as f:
    rows=[r for r in csv.DictReader(f) if r['beta']=='2']
fig,axes=plt.subplots(1,2,figsize=(9,4.9),sharey=True)
colors=['#11648c','#b45725']
for ax,k,title in zip(axes,['middle','outer'],['Middle layers (11 and 13 m)','Outer layers (3 and 21 m)']):
    for j,site in enumerate(['SERC','SWALLOW']):
        a=np.array([[float(r[k]) for r in rows if r['site']==site and r['topology']==t] for t in ['full','joined']])
        x=np.array([0,1])+(-.04 if j==0 else .04)
        ax.plot(x,a,color=colors[j],lw=.85,alpha=.34)
        ax.plot(x,np.median(a,axis=1),'-o',lw=3,color=colors[j])
    ax.set_xticks([0,1],['Original paths','All connected'])
    ax.set_xlim(-.15,1.15)
    ax.set_title(title,fontsize=12)
    ax.axhline(0,lw=.9,color='#333333',ls='--')
    ax.spines[['top','right']].set_visible(False)
axes[0].set_ylabel('Change in modelled height gap W (m)')
fig.suptitle('Adding 25% capacity at different heights',weight='bold',fontsize=16)
fig.legend([Line2D([],[],color=c,lw=3) for c in colors],['SERC','Swallow Falls'],ncol=2,loc='lower center',bbox_to_anchor=(.5,.05),frameon=False)
fig.text(.5,.027,'Thin lines show paired windows. Thick lines show site medians. All-connected paths are hypothetical.',ha='center',fontsize=9)
fig.subplots_adjust(top=.81,bottom=.22,left=.10,right=.98,wspace=.12)
fig.savefig(d/'V11_paths.png',dpi=140)
