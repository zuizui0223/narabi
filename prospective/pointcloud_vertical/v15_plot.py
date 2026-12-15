import json
from pathlib import Path
import numpy as np
from matplotlib import pyplot as plt
from matplotlib import font_manager
base=Path(__file__).resolve().parent
r=json.loads((base/'V15_result.json').read_text())
plt.rcParams.update({'font.family':'Noto Sans CJK JP','font.size':11,'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.edgecolor':'#c4ccd3','text.color':'#192d40','ytick.color':'#192d40','xtick.color':'#192d40'})
fig,ax=plt.subplots(1,2,figsize=(12.8,5.0),layout='constrained',gridspec_kw={'width_ratios':[1.1,1]})
def gain(scores):
    return scores['M1']['crps']-scores['M3']['crps']
x=r['primary']
names=[*x['individuals'],'個体平均']
g=[gain(v['scores']) for v in x['individuals'].values()]+[gain(x['means'])]
a=ax[0]
a.axvline(0,color='#a9b8c4',lw=1)
for i,v in enumerate(g):
    c='#613f8a' if i==len(g)-1 else '#057468' if v>0 else '#c45029'
    a.plot([0,v],[i,i],lw=2.5,c=c)
    a.scatter(v,i,s=52,c=c)
    a.annotate(f'{v:+.2f}',(v,i),xytext=(8 if v>0 else -8,0),ha='left' if v>0 else 'right',va='center',textcoords='offset points',color=c)
a.margins(x=.25,y=.12)
a.set_yticks(range(len(g)),names);a.invert_yaxis()
a.set_title('A   別セッションの予測で個体情報は役立つか',loc='left',pad=14,fontweight='bold')
a.set_xlabel('予測分布のスコア差（m）   正なら個体別モデルが優位')
a=ax[1]
obs=r['sims']['observed']
emp=json.loads((base/'V15_empirical.json').read_text())
a.axvline(0,color='#a9b8c4',lw=1)
for i,k in enumerate(['B','W','T']):
    lo,mid,hi=emp['1'][k]
    a.plot([lo,hi],[i+.04]*2,color='#41729b',lw=3,zorder=2)
    a.scatter(mid,i+.04,color='#41729b',s=55,label='1回ずつ' if not i else None)
    l,m,h=emp['30'][k]
    a.plot([l,h],[i+.26]*2,color='#057468',lw=3,zorder=2)
    a.scatter(m,i+.26,color='#057468',s=55,label='最大30回連続' if not i else None)
    a.scatter(obs[k],i-.16,color='#c45029',marker='D',label='観測値' if not i else None)
    a.annotate(f'{obs[k]:.1f}',(obs[k],i-.16),xytext=(0,7),textcoords='offset points',ha='center',color='#a34120')
a.set_yticks([0,1,2],['異なる個体間 B','同じ個体内 W','差 B − W']);a.set_ylim(2.96,-.58)
a.margins(x=.16)
a.set_title('B   他個体の移動をつないで高度分布を再現できるか',loc='left',pad=14,fontweight='bold')
a.legend(frameon=False,fontsize=9,loc='lower center',ncol=3)
a.set_xlabel('分布間の距離とその差（m）   点と線は中央値と95%範囲')
for a in ax:
    a.tick_params(axis='y',length=0)
    a.grid(axis='x',alpha=.14)
fig.savefig(base/'V15_transfer.png',dpi=150)
