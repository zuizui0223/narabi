"""Render saved V7 prediction results; never fit or select models."""
import argparse,json,pathlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

p=argparse.ArgumentParser();p.add_argument('result',type=pathlib.Path);p.add_argument('output',type=pathlib.Path);a=p.parse_args()
x=json.loads(a.result.read_text());arm=next(v for v in x['arms'] if v['primary_penalty'])
lo=arm['strategies']['leave_one_night_out']['summary'];ch=arm['strategies']['chronological']['summary']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,axs=plt.subplots(1,2,figsize=(11.6,4.8),gridspec_kw={'width_ratios':[1,1.25]})
col=['#475569','#258499','#b26c2c'];offset=np.arange(2);width=.23
for i,m in enumerate(['M0','M1','M2']):
 vals=[lo['score']['loss'][m],ch['score']['loss'][m]]
 bars=axs[0].bar(offset+(i-1)*width,vals,width,color=col[i],label=['Constant by label and tower','Common diel shift','Label-specific diel slopes'][i])
 axs[0].bar_label(bars,labels=[f'{v:.3f}' for v in vals],padding=3,fontsize=9)
axs[0].set_xticks(offset,['Leave one night out\n300 rows','Final 3 nights withheld\n94 rows'])
axs[0].set_ylim(0,.48);axs[0].set_ylabel('Fractional cross-entropy (lower is better)');axs[0].set_title('A. Fixed comparison: no added predictive gain',loc='left',fontsize=11,pad=14)
axs[0].legend(frameon=False,loc='upper left',bbox_to_anchor=(-.03,-.22),fontsize=9)
dates=sorted(lo['per_night']);g=np.array([lo['per_night'][d]['gain_M1_minus_M2'] for d in dates])
axs[1].bar(np.arange(len(g)),g,color=np.where(g>0,'#258499','#b26c2c'),width=.72)
axs[1].axhline(0,color='#475569',lw=.9);axs[1].axhline(lo['score']['gain_M1_minus_M2'],ls='--',lw=1.1,color='#313b4b')
axs[1].set_xticks(range(len(g)),[d[-2:] for d in dates]);axs[1].set_xlabel('Withheld survey night (April 2018)');axs[1].set_ylabel('Common-model loss minus label-slope loss')
axs[1].set_title('B. Night-specific improvement is inconsistent',loc='left',fontsize=11,pad=14)
axs[1].text(.02,-.32,'Positive: label-specific slopes improve prediction\nNegative: common shift predicts better',transform=axs[1].transAxes,fontsize=9)
axs[1].text(.97,.94,f'Overall gain {lo["score"]["gain_M1_minus_M2"]:+.4f}\n5 of 9 nights positive',transform=axs[1].transAxes,ha='right',va='top',fontsize=9)
fig.suptitle('Recorded above-canopy share: within-campaign prediction',fontsize=14,y=.98)
fig.text(.02,.01,'Six focal labels, two towers, one forest. Primary ridge = 0.01. No individual flight heights or LiDAR match.',fontsize=9,color='#475569')
fig.subplots_adjust(bottom=.28,top=.83,wspace=.34)
a.output.parent.mkdir(parents=True,exist_ok=True);fig.savefig(a.output,dpi=180,bbox_inches='tight');plt.close(fig)
