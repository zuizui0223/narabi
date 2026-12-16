from v17_check import read
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Noto Sans CJK JP','font.size':11,'text.color':'#1e3447',
   'axes.labelcolor':'#1e3447','xtick.color':'#1e3447','ytick.color':'#1e3447',
   'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#bccbd3'})
sh,sw,dx,sc=[read(k) for k in ('shuffle','swaps','diagnostics','scale')]
teal='#007566';blue='#284f83';orange='#c25127'
fig=plt.figure(figsize=(12.3,7.7),layout='constrained')
gs=fig.add_gridspec(2,2,height_ratios=[1,1.03],wspace=.08,hspace=.10)
a=fig.add_subplot(gs[0,0]);b=fig.add_subplot(gs[0,1]);c=fig.add_subplot(gs[1,:])
for ax in (a,b,c):
    ax.tick_params(axis='y',length=0)
    ax.set_axisbelow(True)
a.set_title('A   直近の変化幅を加えた予測の改善率',loc='left',fontweight='bold',pad=15)
labels=['地上高','海抜高度','地形標高','地上高（移動・HDOP調整）','地上高（地形履歴も調整）']
for j,k in enumerate(['agl','msl','terrain','agl_route_quality','agl_after_terrain_history']):
    v=dx['scores'][k]['pct']
    color=teal if j in (0,3,4) else blue if j==1 else '#858ea1'
    a.barh(j,v,height=.55,color=color,zorder=2)
    a.text(v+.18,j,f'{v:.2f}%',va='center',fontsize=10)
a.set_yticks(range(5),labels);a.invert_yaxis();a.set_xlim(0,10.75);a.set_xticks(np.arange(0,11,2))
a.set_xlabel('対数変化幅の平均二乗誤差の減少率（%）')
a.grid(axis='x',alpha=.2)
b.set_title('B   海抜高度と地形標高の変化の相関',loc='left',fontweight='bold',pad=15)
vals=np.array([[v[0] for v in sc[str(g)]['by'].values()] for g in [1,2,4]])
for y in vals.T:b.plot([0,1,2],y,'o-',color='#adc1cf',lw=1.2,ms=4)
b.plot([0,1,2],vals.mean(1),'o-',color=blue,lw=2.8,ms=8,label='7個体の平均')
for j,v in enumerate(vals.mean(1)):
    b.annotate(f'{v:.3f}',(j,v),xytext=(1,12),textcoords='offset points',ha='center',fontweight='bold',color=blue,bbox=dict(fc='white',ec='none',pad=1))
b.set_xticks([0,1,2],['30秒','1分','2分']);b.set_xlim(-.24,2.24)
b.set_ylim(-.02,.62);b.set_ylabel('セッション内順位相関');b.grid(axis='y',alpha=.2)
b.set_xlabel('同じ1,913時点からの経過時間（概算）')
b.legend(loc='upper left',frameon=False)
c.set_title('C   変化幅の順序を入れ替えた後の個体間距離と個体内距離の差',loc='left',fontweight='bold',pad=14)
v0=sh['observed']['T']
c.axvline(v0,lw=1.8,ls='--',color=orange)
c.text(v0+.35,-.56,f'観測  {v0:.2f} m',color=orange,ha='left',va='center',fontweight='bold')
labels=['10移動以内','20移動以内（主解析）','40移動以内','連続区間内・ずれ50 m以内','連続区間内・同一5 km区画']
for j,v in enumerate([sh['bounded10'],sh['bounded20'],sh['bounded40'],sw['local'],sw['long']]):
    lo,mid,hi=v['T'];color=teal if j==1 else blue
    c.hlines(j,lo,hi,color=color,lw=2.8)
    c.scatter(mid,j,s=56,color=color,zorder=3)
    c.text(hi+.38,j,f'{mid:.2f}',ha='left',va='center',color=color,fontsize=10)
c.set_yticks(range(5),labels)
c.set_ylim(4.55,-.97);c.set_xlim(0,31.4);c.grid(axis='x',alpha=.18)
c.set_xlabel('高度分布の距離の差 B − W（m）   点は1,000回の中央値、線は中央95%範囲')
fig.savefig(Path(__file__).with_name('V17_mechanism.png'),dpi=140)
