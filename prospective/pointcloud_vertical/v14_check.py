import json
from pathlib import Path
from statistics import mean
r=json.loads(Path(__file__).with_name('V14_result.json').read_text())
for name in ('primary','tight','wide','unmatched','fine','coarse','positive','middle','local','ignore_height','ignore_radius'):
    a=r[name]
    rows=list(a['individuals'].values())
    valid=[v for v in rows if v['n']>=50 and v['sessions']>=2]
    assert a['eligible']==len(valid)
    assert sum(v['n'] for v in rows)==a['matched']<=a['available']
    assert sum(v['n'] for v in valid)==a['eligible_steps']
    if not valid:continue
    gains=[v['other']-v['self'] for v in valid]
    assert abs(mean(gains)-a['gain'])<2e-6
    assert abs(mean(v['persistence']-v['self'] for v in valid)-a['vs_zero'])<2e-6
    assert sum(g>0 for g in gains)==a['positive']
    if len(valid)>1:
        for i,g in enumerate(gains):
            assert abs(mean(gains[:i]+gains[i+1:])-a['deletion'][i])<2e-6
    print(name,len(valid),a['eligible_steps'],a['gain'],a['supported'])
