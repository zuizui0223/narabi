from pathlib import Path
import csv,statistics as st
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
d=Path(__file__).parent
rows=list(csv.DictReader((d/'V9_windows.csv').open()))
fig,axes=plt.subplots(1,2,figsize=(8,4.5),sharey=True)
for ax,site,title,color in zip(axes,['SERC','SWALLOW'],['SERC','Swallow Falls'],['#1769a6','#b65520']):
    vals={}
    for i in range(12):
        vals[i]=[st.median(float(r['linked_fraction']) for r in rows if r['site']==site and int(r['window'])==i and int(r['pct'])==p) for p in [50,25]]
        assert vals[i][1]>=vals[i][0]
        ax.plot([0,1],vals[i],'-o',color=color,lw=1.15,ms=4,alpha=.6)
    ax.set(ylim=(-.03,1.04),xlim=(-.15,1.15),xticks=[0,1],xticklabels=['50% retained','25% retained'])
    ax.set_title(title,color=color,weight='bold')
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.2)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    print(site,sum(a<b for a,b in vals.values()))
axes[0].set_ylabel('Initially separate cell pairs now connected')
fig.suptitle('Removing recorded returns joins previously separate regions',weight='bold',fontsize=13)
fig.text(.5,.035,'Each line follows one 40 m window. Points show medians across three nested draws.',ha='center',fontsize=9)
fig.subplots_adjust(top=.80,bottom=.17,left=.11,right=.97,wspace=.12)
fig.savefig(d/'V9_pairs.png',dpi=155)
