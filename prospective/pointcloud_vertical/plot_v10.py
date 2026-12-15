import matplotlib.pyplot as plt
import csv
from pathlib import Path
d=Path(__file__).parent
with (d/'V10_summary.csv').open() as f:
    rows=list(csv.DictReader(f))
fig,axs=plt.subplots(1,2,figsize=(9,4.4))
for ax,k,title in zip(axs,['span_gain','merge'],['Connected height span (m)','Modelled gap change, C_W (m)']):
    for i,(site,pct) in enumerate([('SERC',50),('SERC',25),('SWALLOW',50),('SWALLOW',25)]):
        a=[r for r in rows if r['site']==site and int(r['pct'])==pct]
        for key,j,color in ([(k,0,'#156187')] if k=='span_gain' else [(k,-.10,'#156187'),('addition',.10,'#b74d24')]):
            ax.scatter([i+j+t*.055 for t in [-1,0,1]],[float(r[key]) for r in a],color=color,s=32,zorder=4)
    ax.set_xticks(range(4),['SERC\n50%','SERC\n25%','Swallow\n50%','Swallow\n25%'])
    ax.set_title(title,fontsize=12)
    ax.axhline(0,color='#455461',lw=.8)
    ax.grid(axis='y',alpha=.2)
    ax.spines[['top','right']].set_visible(False)
    ax.set_xlim(-.45,3.45)
fig.suptitle('How return removal changes vertical connectivity',weight='bold',fontsize=15)
fig.text(.10,.088,'●  New paths among original endpoints',color='#156187')
fig.text(.55,.088,'●  Additional endpoints (right panel)',color='#b74d24')
fig.text(.10,.026,'Each dot is the median of 12 windows for one draw. Percentages show returns retained.',fontsize=9)
fig.subplots_adjust(left=.08,bottom=.27,top=.79,wspace=.25)
fig.savefig(d/'V10_vertical.png',dpi=130)
