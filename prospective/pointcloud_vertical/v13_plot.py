from v13_direction import *
from scipy.optimize import minimize_scalar
import matplotlib.pyplot as plt
fig,axes=plt.subplots(1,3,figsize=(12,3.9),layout='constrained')
peaks=[]
for ax,(site,i,k,lim) in zip(axes,[('SERC',9,0,1),('SWALLOW',7,0,.011),('SWALLOW',4,1,.011)]):
    with zipfile.ZipFile(D.parents[1]/'results/archives'/f'V8_{site}_RESULT.zip') as z:
        w=next(t for t in json.loads(z.read('V8_RESULT.json'))['windows'] if t['index']==i)
        masks=np.load(io.BytesIO(z.read('V8_MASKS.npz')))
        m=binary_erosion(masks[w['dom_key']] & ~masks[w['arms']['full']['occ_key']])
    a=profiles(m,m)
    rule=['updated','fixed'][k]
    x=np.linspace(0,lim,501)
    ax.axhline(0,color='0.3',lw=.8)
    for mode,label,color in zip(MODES,['Uniform','Distance','Uphill penalty','Downhill penalty'],['#777777','#287357','#3854ac','#ca491f']):
        if lim<1 and mode!='down':continue
        fn=model(a,mode)
        y=np.concatenate([fn(xx)[:,k] for xx in np.array_split(x,10)])
        ax.plot(x,y*(1000 if lim<1 else 1),label=label,color=color,lw=2)
        row=next(v for v in read('V13_windows.csv') if v['site']==site and int(v['window'])==i and v['mode']==mode and v['origins']==rule)
        roots=list(map(float,row['crossings'].split('|')))
        ax.scatter(roots,np.zeros(len(roots)),s=23,c=color,zorder=4)
        if lim<1:
            p=minimize_scalar(lambda r:-fn(r)[k],bounds=roots,method='bounded',options={'xatol':1e-13})
            assert p.success and -p.fun>0
            peaks.append(dict(site=site,window=i,origins=rule,mode=mode,r=p.x,peak_mm=-p.fun*1000))
            ax.fill_between(x,0,y*1000,where=y>0,alpha=.22,color=color)
    ax.set(xlim=(0,lim),xlabel='Access parameter r',ylabel='Change in W (mm)' if lim<1 else 'Change in W (m)',title=f'{site} {i}  /  {rule} origins')
    ax.legend(frameon=False,fontsize=8,loc='lower left')
    ax.spines[['top','right']].set_visible(False)
write('V13_peaks.csv',peaks)
print(peaks)
fig.savefig('V13_access.png',dpi=130)
