"""Deterministic readout of the frozen V8 artifacts; no fitting or new endpoint selection."""
import csv, hashlib, json, pathlib as P, shutil
ROOT=P.Path(__file__).resolve().parents[2]
HERE=P.Path(__file__).resolve().parent
FREEZE='1b724369e9422db9cdf89c308517809ab5c840b8'
ARTIFACTS={
 'SERC':dict(id=16719155264,bytes=1861152,sha256='bcc2b84e1e7559dad3c2b9f9fc013d88295123605cebeb4bd98c3ac5e9fb88eb'),
 'SWALLOW':dict(id=16718456969,bytes=1284481,sha256='11385273e9e2b9533b0bac87f65a7db361219df60ea4cf43adc38aaefd3a34bb')}

def main():
    out=dict(freeze_commit=FREEZE,run_id=49215384972,site_order=list(ARTIFACTS),sites={},cross_site_thinning_gate=False)
    rows=[]; checks=0; max_error=0.; scored=0
    for site,receipt in ARTIFACTS.items():
        folder=ROOT/'results/pointcloud_v8_ci'/site
        jp=folder/'V8_RESULT.json'; mp=folder/'V8_MASKS.npz'
        d=json.loads(jp.read_text()); rb=json.loads((folder/'V8_READBACK.json').read_text())
        assert d['status']=='complete' and d['complete'] and d['provenance']['commit']==FREEZE
        assert d['source_replay']['pass_exact'] and d['baseline_readback']['passed'] and rb['passed']
        archive=ROOT/'results/archives'/f'V8_{site}_RESULT.zip'
        assert archive.stat().st_size==receipt['bytes'] and hashlib.sha256(archive.read_bytes()).hexdigest()==receipt['sha256']
        hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (jp,mp)}
        assert d['masks_file']['sha256']==hashes[mp.name]
        assert rb['input_receipts']['json_sha256']==hashes[jp.name] and rb['input_receipts']['mask_archive_sha256']==hashes[mp.name]
        shutil.copyfile(folder/'V8_READBACK.json',HERE/f'V8_{site}_READBACK.json')
        out['sites'][site]=dict(artifact=receipt,result_files_sha256=hashes,source_replay=d['source_replay'],baseline_readback=d['baseline_readback'],independent_readback=rb,summary=d['summary'])
        for arm,a in d['summary']['arms'].items():
            q=a['occupied']['both']; g=a['graph']; n=g['refs']['nested']['C_L']; t=g['refs']['strict_only']['C_L']
            rows.append(dict(site=site,arm=arm,admitted=a['admitted'],stopped=a['stopped'],raw_both_n=q['n'],raw_both_positive=q['positive'],raw_both_median=q['median'],raw_gate=a['occupied_gate'],paired_raw_change_median=a['paired_with_full']['occupied_both_change']['median'],L_nested_n=n['n'],L_nested_positive=n['positive'],L_nested_median=n['median'],L_strict_n=t['n'],L_strict_positive=t['positive'],L_strict_median=t['median'],L_gate=g['L_gate']))
    out['cross_site_thinning_gate']=all(q['summary']['robust_thinning_raw_both'] for q in out['sites'].values())
    out['interpretation']='All three 50% thinnings passed in both regions; 25% passed 2/3 at SERC and 1/3 at SWALLOW. Strict all-treatment robustness failed at both. All raw medians stayed positive and all twelve windows were supported. Original graph-L nonpass is retained.'
    (HERE/'V8_SUMMARY.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    with (HERE/'V8_RESULTS.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print(json.dumps(dict(sites=list(out['sites']),rows=len(rows),cross_site_thinning_gate=out['cross_site_thinning_gate'])))
if __name__=='__main__':main()
