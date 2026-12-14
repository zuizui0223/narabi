"""Display all frozen V8 thinning arms; ranges are repeats, not confidence intervals."""
import argparse, json, pathlib as P
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=P.Path(__file__).resolve().parents[2]
COLORS={'SERC':'#2563A6','SWALLOW':'#CF6A31'}

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--input',type=P.Path,default=ROOT/'results/pointcloud_v8_ci');args=ap.parse_args()
    ds={s:json.loads((args.input/s/'V8_RESULT.json').read_text()) for s in COLORS}
    assert all(d.get('status')=='complete' and d.get('complete') for d in ds.values())
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold'})
    fig,axes=plt.subplots(1,2,figsize=(10.8,4.9))
    for ax in axes:
        ax.set_xticks([0,1,2],['100%','50%','25%']);ax.set_xlabel('Candidate returns retained')
        ax.grid(axis='y',color='#E4E8EC',linewidth=.7);ax.set_axisbelow(True)
    for si,(site,d) in enumerate(ds.items()):
        a=d['summary']['arms'];col=COLORS[site];offset=(-.06 if si==0 else .06)
        for rep in range(3):
            keys=['full',f'thin50_r{rep}',f'thin25_r{rep}'];xs=np.array([0,1,2])+offset+(rep-1)*.022
            vals=[a[k]['occupied']['both']['median'] for k in keys]
            axes[0].plot(xs,vals,color=col,alpha=.45,lw=1.1)
            support=[min(a[k]['graph']['refs'][m]['C_L']['n'] for m in ('nested','strict_only')) for k in keys]
            axes[1].plot(xs,support,color=col,alpha=.45,lw=1.1)
            for j,k in enumerate(keys):
                if j==0 and rep!=1:continue
                axes[0].scatter(xs[j],vals[j],s=43,color=col,facecolors=col if a[k]['occupied_gate'] else 'white',linewidth=1.3,zorder=4)
                axes[1].scatter(xs[j],support[j],s=43,color=col,facecolors=col if a[k]['graph']['L_gate'] else 'white',linewidth=1.3,zorder=4)
        axes[0].plot([],[],color=col,marker='o',label=site.replace('SWALLOW','Swallow Falls'))
    axes[0].axhline(0,color='#4B5563',lw=1,ls='--');axes[0].set_ylabel('Median observed − two-margin reference (m)')
    axes[0].set_title('A  Raw arrangement: C_A',loc='left',pad=11)
    axes[0].legend(frameon=False,loc='best')
    axes[1].axhline(10,color='#4B5563',lw=1,ls='--');axes[1].set_ylim(0,12.9);axes[1].set_yticks([0,4,8,10,12])
    axes[1].set_ylabel('Supported windows: minimum of both graph nulls')
    axes[1].set_title('B  Largest-component endpoint: C_L',loc='left',pad=11)
    fig.suptitle('Sensitivity to loss of recorded obstacle returns',x=.08,ha='left',fontsize=16,fontweight='bold',y=.98)
    fig.text(.08,.905,'Original terrain and observed domain held fixed · 12 clustered windows per site',fontsize=10,color='#4B5563')
    fig.text(.08,.075,'Three preassigned nested thinnings per fraction. Lines are repeats, not confidence intervals.',fontsize=9,color='#4B5563')
    fig.text(.08,.035,'Filled points meet the frozen site criterion; open points fail. Sensitivity passes do not replace the original endpoint.',fontsize=9,color='#4B5563')
    fig.subplots_adjust(left=.08,right=.98,bottom=.22,top=.81,wspace=.3)
    out=P.Path(__file__).parent/'figures';out.mkdir(exist_ok=True)
    fig.savefig(out/'V8_measurement_sensitivity.png',dpi=220,facecolor='white')
    fig.savefig(out/'V8_measurement_sensitivity.pdf',facecolor='white')
    plt.close(fig)
if __name__=='__main__':main()
