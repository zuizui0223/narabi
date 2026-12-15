from pathlib import Path
import json
import numpy as np
import matplotlib.pyplot as plt
base=Path(__file__).resolve().parent
lags=json.loads((base/'V16_lags.json').read_text())
his=json.loads((base/'V16_history.json').read_text())
plt.rcParams.update({'font.family':'Noto Sans CJK JP','font.size':11,'text.color':'#173653',
                     'axes.labelcolor':'#173653','xtick.color':'#173653','ytick.color':'#173653',
                     'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
                     'axes.edgecolor':'#b3c4d4'})
fig,(a,b)=plt.subplots(1,2,figsize=(12.5,4.6),layout='constrained')
green='#00786d';orange='#c25429'
ts=np.array([1,2,3,5,10,20])
x=np.arange(len(ts))
a.axhline(0,lw=1,color='#91a7b8')
for dim,c,lab,shape in [(1,green,'変化の大きさ（順位相関）','o'),(0,orange,'変化の方向（符号の相関）','s')]:
    ys=np.array([[v['mean'][dim] for v in lags[str(t)]['by'].values()] for t in ts])
    a.plot(x,ys.mean(1),color=c,label=lab,lw=2.3,marker=shape,ms=6)
    a.scatter(np.repeat(x,ys.shape[1])+np.tile(np.linspace(-.1,.1,7),len(x)),ys.ravel(),s=12,alpha=.29,color=c,edgecolor='none')
a.set_xticks(x,['0.5','1','1.5','2.5','5','10'])
a.set_title('A   地上高の変化はどれだけ続くか',fontweight='bold',loc='left',pad=14)
a.set_xlabel('移動どうしの時間差（分、概算）')
a.set_ylabel('セッション内の相関')
a.set_ylim(-.17,.32);a.grid(axis='y',alpha=.18)
a.legend(frameon=False,loc='upper right',fontsize=10)
v=his['all']
def gain(loss):
    return 100*(1-loss[1][0]/loss[0][0])
g=[gain(t['loss']) for t in v['individuals'].values()]+[gain(v['means'])]
b.axvline(0,color='#91a7b8',lw=1)
for j,r in enumerate(g):
    c='#254777' if j==len(g)-1 else green if r>0 else orange
    b.plot([0,r],[j,j],c=c,lw=3)
    b.scatter(r,j,c=c,s=48)
    b.annotate(f'{r:+.2f}%',(r,j),xytext=(8 if r>0 else -8,0),textcoords='offset points',ha='left' if r>0 else 'right',va='center',color=c)
b.set_yticks(range(len(g)),[*v['individuals'],'全体'])
b.set_title('B   直近の変化幅を使うと別個体でも予測が改善するか',fontweight='bold',loc='left',pad=14,fontsize=12.6)
b.set_xlabel('対数変化幅の平均二乗誤差の減少率（%）')
b.invert_yaxis();b.grid(axis='x',alpha=.15);b.margins(x=.24,y=.09)
for ax in (a,b):ax.tick_params(axis='y',length=0)
fig.savefig(base/'V16_history.png',dpi=155)
