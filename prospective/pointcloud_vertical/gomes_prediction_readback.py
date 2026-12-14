#!/usr/bin/env python3
"""Reproduce the independent V7 output readback without importing forecast code.

This preserves the verifier used for V7_PREDICTION_READBACK.json. It reads saved
coefficients and predictions; it never fits or tunes a model. Defaults resolve
relative to this repository. Existing output is left untouched when identical;
different output is refused, so use --output with a new path when appropriate.

Example:
    python prospective/pointcloud_vertical/gomes_prediction_readback.py \
        --results-dir results/pointcloud_v7 \
        --input results/pointcloud_v7_inputs/checked/recording_checked/paired_windows.csv.gz \
        --readback prospective/pointcloud_vertical/V7_INPUT_READBACK.json
"""

import argparse
import csv
import gzip
import hashlib
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results-dir', type=Path, default=Path('results/pointcloud_v7'))
    parser.add_argument('--result', type=Path, help='Override the V7_RESULT.json path.')
    parser.add_argument('--predictions', type=Path, help='Override the V7_HELD_PREDICTIONS.csv path.')
    parser.add_argument('--input', type=Path, default=Path('results/pointcloud_v7_inputs/checked/recording_checked/paired_windows.csv.gz'))
    parser.add_argument('--readback', type=Path, default=Path('prospective/pointcloud_vertical/V7_INPUT_READBACK.json'))
    parser.add_argument('--output', type=Path, default=Path('prospective/pointcloud_vertical/V7_PREDICTION_READBACK.json'))
    args = parser.parse_args()
    base = Path(__file__).resolve().parents[2]

    def locate(path):
        return path if path.is_absolute() else base / path

    def display_path(path):
        try:
            return str(path.resolve().relative_to(base))
        except ValueError:
            return str(path)

    result_path = locate(args.result) if args.result else locate(args.results_dir) / 'V7_RESULT.json'
    pred_path = locate(args.predictions) if args.predictions else locate(args.results_dir) / 'V7_HELD_PREDICTIONS.csv'
    input_path = locate(args.input)
    readback_path = locate(args.readback)
    protocol_path = base / 'prospective/pointcloud_vertical/V7_PROTOCOL.md'
    code_path = base / 'prospective/pointcloud_vertical/gomes_diel_forecast.py'
    output_path = locate(args.output)
    EXPECTED_COMMIT = 'feb4d9b0eb314d7131482c37eabe54db1893f5de'
    EXPECTED_INPUT_SHA = '7cb3f164ae6b8561cb66da3fed29c88cd7823b0547ee32078dbc75d4bd3cafed'
    roster = ['cormura_brevirostris', 'myotis_riparius', 'peropteryx_kappleri', 'peropteryx_macrotis', 'saccopteryx_bilineata', 'saccopteryx_leptura']
    nights = ['2018-04-%02d' % d for d in range(10, 19)]
    models = ['M0', 'M1', 'M2']
    penalties = [0.01, 0.003, 0.03]
    tolerance = 1e-10
    errors, checked, maximum = [], Counter(), defaultdict(float)

    def sha(p):
        return hashlib.sha256(p.read_bytes()).hexdigest()

    def exact(group, actual, expected, where):
        checked[group] += 1
        if actual != expected:
            errors.append({'check': group, 'where': where, 'actual': actual, 'expected': expected})

    def number(group, actual, expected, where, tol=tolerance):
        checked[group] += 1
        a, e = float(actual), float(expected)
        if not (math.isfinite(a) and math.isfinite(e)):
            errors.append({'check': group, 'where': where, 'actual': str(actual), 'expected': str(expected), 'reason': 'nonfinite'})
            return
        difference = abs(a-e)
        maximum[group] = max(maximum[group], difference)
        if difference > tol:
            errors.append({'check': group, 'where': where, 'actual': a, 'expected': e, 'absolute_difference': difference})

    def compare_tree(actual, expected, where, group='summary'):
        if isinstance(expected, dict):
            exact(group+'_keys', sorted(actual), sorted(expected), where)
            for k in expected:
                if k in actual:
                    compare_tree(actual[k], expected[k], where+'.'+k, group)
        elif isinstance(expected, list):
            exact(group+'_exact', actual, expected, where)
        elif isinstance(expected, bool) or expected is None or isinstance(expected, (str, int)):
            exact(group+'_exact', actual, expected, where)
        else:
            number(group+'_numeric', actual, expected, where)

    def rowkey(r):
        return (r['date'], r['station'], r['species'], r['hour'])

    def hierarchical_weights(rows):
        # Closed-form group cardinalities, independent of forecast helper traversal.
        date_set = {r['date'] for r in rows}
        towers, species, hours = defaultdict(set), defaultdict(set), Counter()
        for r in rows:
            towers[r['date']].add(r['station'])
            species[(r['date'], r['station'])].add(r['species'])
            hours[(r['date'], r['station'], r['species'])] += 1
        return [1.0 / (len(date_set) * len(towers[r['date']]) *
                       len(species[(r['date'], r['station'])]) *
                       hours[(r['date'], r['station'], r['species'])]) for r in rows]

    def sigmoid(x):
        if x >= 0:
            return 1.0 / (1.0 + math.exp(-x))
        a = math.exp(x)
        return a / (1.0+a)

    def cross_entropy(eta, y):
        return max(eta, 0.0) + math.log1p(math.exp(-abs(eta))) - y*eta

    def helmert_entry(s, k, j):
        a = math.sqrt(s) / math.sqrt((j+1)*(j+2))
        return a if k <= j else (-(j+1)*a if k == j+1 else 0.0)

    def independent_score(rows):
        weights = hierarchical_weights(rows)
        losses = {m: math.fsum(w*r['values'][m]['loss'] for w,r in zip(weights,rows)) for m in models}
        aes = {m: math.fsum(w*r['values'][m]['absolute_error'] for w,r in zip(weights,rows)) for m in models}
        return {'rows': len(rows), 'nights': len({r['date'] for r in rows}),
                'labels': len({r['species'] for r in rows}), 'loss': losses,
                'absolute_share_error': aes, 'gain_M1_minus_M2': losses['M1']-losses['M2'],
                'gain_M0_minus_M1': losses['M0']-losses['M1'],
                'gain_M0_minus_M2': losses['M0']-losses['M2']}

    result = json.loads(result_path.read_text())
    readback = json.loads(readback_path.read_text())
    exact('provenance', sha(input_path), EXPECTED_INPUT_SHA, 'corrected input SHA256')
    exact('provenance', readback['status'], 'EXACT_INDEPENDENT_INPUT_REPLAY', 'input replay status')
    exact('provenance', readback['corrected_value_checks'], 2976, 'input replay checks')
    exact('provenance', readback['maximum_absolute_count_difference'], 0, 'input replay count error')
    exact('provenance', readback['inputs']['recording_checked/paired_windows.csv.gz']['sha256'], EXPECTED_INPUT_SHA, 'input replay input hash')
    exact('provenance', result['code_sha256'], sha(code_path), 'forecast implementation SHA256')
    exact('provenance', result['protocol_sha256'], sha(protocol_path), 'protocol SHA256')
    exact('provenance', result['predictions_sha256'], sha(pred_path), 'held predictions SHA256')
    exact('provenance', result['execution_commit'], EXPECTED_COMMIT, 'frozen execution commit')
    exact('run_metadata', result['primary_lambda'], 0.01, 'primary lambda')
    exact('run_metadata', result['penalties'], penalties, 'all fixed lambda values')
    exact('run_metadata', result['status'], 'COMPLETE', 'run status')
    exact('run_metadata', [a['lambda'] for a in result['arms']], penalties, 'arm order')

    source_rows = []
    with gzip.open(input_path, 'rt', newline='') as handle:
        for r in csv.DictReader(handle):
            if r['landscape'] != 'Nouragues':
                continue
            low, high, hour = float(r['low']), float(r['high']), int(r['hour'])
            exact('input_domains', low >= 0 and low.is_integer(), True, 'low '+str(r))
            exact('input_domains', high >= 0 and high.is_integer(), True, 'high '+str(r))
            exact('input_domains', r['species'] in roster, True, 'species')
            exact('input_domains', r['date'] in nights, True, 'date')
            exact('input_domains', r['station'] in ['green','red'], True, 'station')
            exact('input_domains', hour in [0,1,2,3,4,5,19,20,21,22,23], True, 'hour')
            n = int(low+high)
            u = (((hour-18)%24)-6)/5
            source_rows.append({'date':r['date'],'station':r['station'],'species':r['species'],
                                'hour':hour,'low':int(low),'high':int(high),'n':n,
                                'y': high/n if n else None,'u':u,'v':(3*u*u-1)/2})
    source_rows.sort(key=rowkey)
    source_map = {rowkey(r): r for r in source_rows}
    exact('input_keys', len(source_map), len(source_rows), 'unique source row keys')
    input_audit = {'rows': len(source_rows),'positive_total_rows':sum(r['n']>0 for r in source_rows),
                   'zero_total_rows':sum(r['n']==0 for r in source_rows),
                   'nights':sorted({r['date'] for r in source_rows}),
                   'species':sorted({r['species'] for r in source_rows}),
                   'paired_hours':len({(r['date'],r['station'],r['hour']) for r in source_rows}),
                   'input_sha256':sha(input_path),'input_readback_sha256':sha(readback_path)}
    compare_tree(result['input_audit'],input_audit,'input_audit','input_audit')
    exact('input_panel', len(source_rows), 744, '744 admitted rows')
    exact('input_panel', input_audit['paired_hours'], 124, '124 admitted paired windows')
    exact('input_panel', input_audit['positive_total_rows'], 309, '309 positive total rows')
    for k,v in Counter((r['date'],r['station'],r['hour']) for r in source_rows).items():
        exact('input_panel',v,6,'six fixed labels per panel '+str(k))

    with pred_path.open(newline='') as handle:
        raw_predictions = list(csv.DictReader(handle))
    exact('prediction_rows',len(raw_predictions),result['prediction_rows'],'reported prediction row count')
    saved_by_key, saved_by_fold = {}, defaultdict(list)
    for p in raw_predictions:
        key = (float(p['ridge_lambda']),p['strategy'],p['fold'],p['date'],p['station'],p['species'],int(p['hour']))
        exact('prediction_keys',key in saved_by_key,False,'duplicate prediction key '+str(key))
        saved_by_key[key] = p
        saved_by_fold[key[:3]].append(p)
        exact('prediction_keys',key[0] in penalties,True,'lambda domain')
        exact('prediction_keys',key[1] in ['leave_one_night_out','chronological'],True,'strategy domain')

    reconstructed_keys, fold_audits, strategy_audits = set(), [], []
    fit_count = 0
    largest_gradient = 0.0
    for arm in result['arms']:
        lam = arm['lambda']
        exact('run_metadata',arm['primary_penalty'],lam==0.01,'arm primary marker')
        exact('run_metadata',sorted(arm['strategies']),['chronological','leave_one_night_out'],'strategy names')
        for strategy, run in arm['strategies'].items():
            expected_folds = ({'hold_'+d:([v for v in nights if v!=d],[d]) for d in nights}
                              if strategy=='leave_one_night_out' else
                              {'train_10_15_test_16_18':(nights[:6],nights[6:])})
            exact('splits', [f['fold'] for f in run['folds']], list(expected_folds), str((lam,strategy,'fold list')))
            strategy_rows = []
            for fold in run['folds']:
                name = fold['fold']
                tag = str((lam,strategy,name))
                train_dates,test_dates = expected_folds[name]
                exact('splits',fold['train_dates'],train_dates,tag+' training dates')
                exact('splits',fold['test_dates'],test_dates,tag+' test dates')
                exact('splits',sorted(set(train_dates)&set(test_dates)),[],tag+' disjoint nights')
                train_all = [r for r in source_rows if r['date'] in train_dates]
                test_all = [r for r in source_rows if r['date'] in test_dates]
                census = {}
                for species in roster:
                    rs = [r for r in train_all if r['species']==species and r['n']>0]
                    count = sum(r['n'] for r in rs)
                    active = sorted({r['date'] for r in rs})
                    census[species] = {'paired_passes':count,'positive_hours':len(rs),'active_nights':active,
                                       'eligible':count>=20 and len(active)>=3}
                eligible = [s for s in roster if census[s]['eligible']]
                train = [r for r in train_all if r['n']>0 and r['species'] in eligible]
                cells = sorted({(r['species'],r['station']) for r in train})
                test = [r for r in test_all if r['n']>0 and r['species'] in eligible and (r['species'],r['station']) in cells]
                excluded_label = [r for r in test_all if r['n']>0 and r['species'] not in eligible]
                excluded_cell = [r for r in test_all if r['n']>0 and r['species'] in eligible and (r['species'],r['station']) not in cells]
                expected_metadata = {'training_census':census,'training_roster':eligible,
                  'training_cells':[{'species':s,'station':t} for s,t in cells],
                  'train_all_rows':len(train_all),'train_positive_rows':len(train),
                  'test_all_rows':len(test_all),'test_zero_total_rows':sum(r['n']==0 for r in test_all),
                  'test_excluded_label_rows':len(excluded_label),'test_excluded_cell_rows':len(excluded_cell),
                  'test_scored_rows':len(test),'test_scored_species':sorted({r['species'] for r in test})}
                for field,value in expected_metadata.items():
                    compare_tree(fold[field],value,tag+'.'+field,'eligibility')
                exact('splits',len(set(map(rowkey,train))&set(map(rowkey,test))),0,tag+' disjoint row keys')
                exact('fold_status',fold['status'],'SCORED',tag)
                exact('fold_status',sorted(fold['models']),models,tag+' all fixed models')
                exact('prediction_rows',len(saved_by_fold[(lam,strategy,name)]),len(test),tag+' fold CSV rows')
                train_weights = hierarchical_weights(train)
                test_weights = hierarchical_weights(test)
                number('weight_sums',math.fsum(train_weights),1.0,tag+' training')
                number('weight_sums',math.fsum(test_weights),1.0,tag+' test')
                s_count,c_count = len(eligible),len(cells)
                h = [[helmert_entry(s_count,k,j) for j in range(s_count-1)] for k in range(s_count)]
                for j in range(s_count-1):
                    number('basis_sum_zero',math.fsum(h[k][j] for k in range(s_count)),0.0,tag+str(j))
                    for jj in range(s_count-1):
                        number('basis_scaled_orthogonality',math.fsum(h[k][j]*h[k][jj] for k in range(s_count)),float(s_count if j==jj else 0),tag+str((j,jj)))
                reconstructed_models = {}
                fit_gradients = {}
                for model in models:
                    saved = fold['models'][model]
                    coef = saved['coefficients']
                    expected_columns = ['a:'+s+':'+t for s,t in cells]
                    if model!='M0': expected_columns += ['b1:u','b2:v']
                    if model=='M2': expected_columns += ['d_contrast:'+str(j) for j in range(s_count-1)]
                    exact('coefficient_metadata',saved['columns'],expected_columns,tag+model+' columns')
                    exact('coefficient_metadata',saved['parameter_count'],len(expected_columns),tag+model+' parameter count')
                    exact('coefficient_metadata',len(coef),len(expected_columns),tag+model+' coefficient length')
                    diagonal = [1.0/c_count]*c_count + [1.0]*(len(coef)-c_count)
                    compare_tree(saved['penalty_diagonal'],diagonal,tag+model+' penalty diagonal','coefficient')
                    intercepts = {cell:coef[i] for i,cell in enumerate(cells)}
                    compare_tree(saved['intercepts'],[{'species':s,'station':t,'value':intercepts[(s,t)]} for s,t in cells],tag+model+' intercepts','coefficient')
                    b1,b2 = (coef[c_count],coef[c_count+1]) if model!='M0' else (0.0,0.0)
                    slopes = {s:(math.fsum(h[k][j]*coef[c_count+2+j] for j in range(s_count-1)) if model=='M2' else 0.0) for k,s in enumerate(eligible)}
                    number('coefficient_numeric',saved['b1'],b1,tag+model+' b1')
                    number('coefficient_numeric',saved['b2'],b2,tag+model+' b2')
                    compare_tree(saved['species_slopes'],slopes,tag+model+' slopes','coefficient')
                    number('slope_sum_zero',math.fsum(slopes.values()),0.0,tag+model+' sum zero')
                    number('coefficient_numeric',saved['species_slope_sum'],math.fsum(slopes.values()),tag+model+' reported sum')
                    def features(r):
                        x = [float((r['species'],r['station'])==cell) for cell in cells]
                        if model!='M0': x += [r['u'],r['v']]
                        if model=='M2': x += [r['u']*a for a in h[eligible.index(r['species'])]]
                        return x
                    train_ce_terms = []
                    grad_parts = [[] for _ in coef]
                    for r,w in zip(train,train_weights):
                        x = features(r)
                        eta = math.fsum(a*b for a,b in zip(x,coef))
                        p = sigmoid(eta)
                        train_ce_terms.append(w*cross_entropy(eta,r['y']))
                        for j,xj in enumerate(x): grad_parts[j].append(w*xj*(p-r['y']))
                    ce = math.fsum(train_ce_terms)
                    penalty = 0.5*lam*math.fsum(d*a*a for d,a in zip(diagonal,coef))
                    gradient = [math.fsum(g)+lam*d*a for g,d,a in zip(grad_parts,diagonal,coef)]
                    gradmax = max(abs(v) for v in gradient)
                    largest_gradient = max(largest_gradient,gradmax)
                    fit_gradients[model] = gradmax
                    number('training_objective',saved['train_weighted_cross_entropy'],ce,tag+model+' cross entropy')
                    number('training_objective',saved['penalty_value'],penalty,tag+model+' penalty')
                    number('training_objective',saved['objective'],ce+penalty,tag+model+' total objective')
                    number('training_gradient',saved['max_abs_gradient'],gradmax,tag+model+' max absolute gradient')
                    number('weight_sums',saved['training_weight_sum'],math.fsum(train_weights),tag+model+' reported training weight sum')
                    exact('convergence',saved['optimizer_success'],True,tag+model+' optimizer success')
                    exact('convergence',saved['optimizer_status'],0,tag+model+' optimizer status')
                    exact('convergence',saved['converged'],True,tag+model+' convergence marker')
                    exact('convergence',gradmax<=1e-6,True,tag+model+' independent gradient gate')
                    number('convergence_threshold',saved['gradient_tolerance'],1e-6,tag+model+' declared threshold')
                    reconstructed_models[model] = {'intercepts':intercepts,'b1':b1,'b2':b2,'slopes':slopes}
                    fit_count += 1
                fold_rows = []
                for r,w in zip(test,test_weights):
                    key = (lam,strategy,name)+rowkey(r)
                    reconstructed_keys.add(key)
                    exact('prediction_keys',key in saved_by_key,True,str(key)+' present')
                    p = saved_by_key[key]
                    for f in ['low','high','n','hour']:
                        number('prediction_input',p[f],r[f],str(key)+f,0.0)
                    for f in ['y','u','v']:
                        number('prediction_input',p[f],r[f],str(key)+f)
                    number('fold_weights',p['fold_weight'],w,str(key))
                    output = dict(r)
                    output['values'] = {}
                    output['saved'] = p
                    for model in models:
                        mod = reconstructed_models[model]
                        eta = mod['intercepts'][(r['species'],r['station'])] + (mod['b1']+mod['slopes'][r['species']])*r['u'] + mod['b2']*r['v']
                        probability = sigmoid(eta)
                        loss = cross_entropy(eta,r['y'])
                        ae = abs(probability-r['y'])
                        output['values'][model] = {'logit':eta,'p':probability,'loss':loss,'absolute_error':ae}
                        for field,value in output['values'][model].items():
                            number('held_'+field,p[field+'_'+model],value,str(key)+model)
                    fold_rows.append(output)
                compare_tree(fold['score'],independent_score(fold_rows),tag+'.score','fold_score')
                strategy_rows.extend(fold_rows)
                fold_audits.append({'lambda':lam,'strategy':strategy,'fold':name,'training_nights':len(train_dates),
                      'test_nights':len(test_dates),'training_positive_rows':len(train),'training_roster':eligible,
                      'training_cells':len(cells),'scored_rows':len(test),'test_zero_total_rows':sum(r['n']==0 for r in test_all),
                      'excluded_label_keys':[list(rowkey(r)) for r in excluded_label],
                      'excluded_cell_keys':[list(rowkey(r)) for r in excluded_cell],
                      'independent_max_abs_gradient':fit_gradients})
            for r,w in zip(strategy_rows,hierarchical_weights(strategy_rows)):
                number('strategy_weights',r['saved']['strategy_weight'],w,str((lam,strategy,rowkey(r))))
            number('weight_sums',math.fsum(hierarchical_weights(strategy_rows)),1.0,str((lam,strategy,'overall weights')))
            scored_nights = sorted({r['date'] for r in strategy_rows})
            scored_labels = sorted({r['species'] for r in strategy_rows})
            per_night = {d:independent_score([r for r in strategy_rows if r['date']==d]) for d in scored_nights}
            per_label = {s:independent_score([r for r in strategy_rows if r['species']==s]) for s in scored_labels}
            drop_night = {d:independent_score([r for r in strategy_rows if r['date']!=d]) for d in scored_nights}
            drop_label = {s:independent_score([r for r in strategy_rows if r['species']!=s]) for s in scored_labels}
            score = independent_score(strategy_rows)
            positive = sum(s['gain_M1_minus_M2']>0 for s in per_night.values())
            deletion_positive = all(s['gain_M1_minus_M2']>0 for s in list(drop_night.values())+list(drop_label.values()))
            applicable = strategy=='leave_one_night_out'
            support = len(scored_nights)>=7 and len(scored_labels)>=5 and all(s['labels']>=3 for s in per_night.values())
            criterion = support and score['gain_M1_minus_M2']>0 and positive*3>=len(scored_nights)*2 and deletion_positive
            expected_summary = {'status':'SCORED' if support or not applicable else 'SUPPORT_STOP',
                'score':score,'per_night':per_night,'per_label':per_label,'leave_one_night_reaggregation':drop_night,
                'leave_one_label_reaggregation':drop_label,'primary_support_applicable':applicable,
                'primary_support_pass':support if applicable else None,'primary_criterion':criterion if applicable else None,
                'positive_nights':positive,'scored_nights':len(scored_nights),'all_deletion_gains_positive':deletion_positive,'fit_stops':[]}
            compare_tree(run['summary'],expected_summary,str((lam,strategy,'summary')),'strategy_summary')
            strategy_audits.append({'lambda':lam,'strategy':strategy,'rows':len(strategy_rows),'score':score,
                'scored_nights':len(scored_nights),'scored_labels':len(scored_labels),
                'minimum_scored_labels_per_night':min(s['labels'] for s in per_night.values()),
                'positive_gain_nights':positive,'per_night_gain':{d:s['gain_M1_minus_M2'] for d,s in per_night.items()},
                'leave_one_night_gain':{d:s['gain_M1_minus_M2'] for d,s in drop_night.items()},
                'leave_one_label_gain':{s:v['gain_M1_minus_M2'] for s,v in drop_label.items()},
                'primary_support_pass':support if applicable else None,'primary_criterion':criterion if applicable else None})

    exact('prediction_keys',len(reconstructed_keys),len(saved_by_key),'all expected predictions exactly once')
    exact('prediction_keys',sorted(set(saved_by_key)-reconstructed_keys),[],'no unexpected prediction rows')
    exact('run_metadata',fit_count,90,'30 folds times 3 models')
    exact('run_metadata',len(fold_audits),30,'3 lambda times 10 folds')

    report = {'status':'EXACT_INDEPENDENT_PREDICTION_READBACK' if not errors else 'INDEPENDENT_PREDICTION_READBACK_FAILED',
     'scope':'Independent arithmetic and split/eligibility readback of frozen V7 outputs; no optimizer execution or model retuning.',
     'implementation':'Python standard library csv, gzip, math, collections and json only; no import or execution of gomes_diel_forecast.py or its helpers; Helmert entries derived by closed form.',
     'python':sys.version.split()[0],
     'execution_commit':result['execution_commit'],
     'absolute_numeric_tolerance':tolerance,
     'files':{display_path(p):{'bytes':p.stat().st_size,'sha256':sha(p)} for p in [input_path,readback_path,protocol_path,code_path,result_path,pred_path]},
     'formulas':{
       'weight':'1 / (number of scored nights * number of towers in this night * number of species in this tower-night * number of eligible hours in this species-tower-night)',
       'held_probability':'sigmoid(a[species,tower] + b1*u + b2*v + d[species]*u), omitting absent model terms',
       'fractional_cross_entropy':'max(eta,0) + log1p(exp(-abs(eta))) - y*eta; y=high/(low+high)',
       'scaled_Helmert_entry':'H[k,j]=sqrt(S)/sqrt((j+1)(j+2)) for k<=j; -(j+1) times that value for k=j+1; 0 otherwise; d=H theta',
       'penalty':'0.5*lambda*(sum(a^2)/C + b1^2+b2^2+sum(theta^2)), omitting absent model terms',
       'gradient':'sum_rows w*x*(sigmoid(x dot beta)-y) + lambda*penalty_diagonal*beta',
       'reaggregation':'Rebuild all four levels of weights after each per-night/per-label restriction or night/label deletion; no model refit.'},
     'independently_reconstructed_input_audit':input_audit,
     'counts':{'folds':len(fold_audits),'model_fits_read_back':fit_count,'prediction_rows':len(raw_predictions),'held_probabilities':len(raw_predictions)*3,
               'full_strategy_aggregations':len(strategy_audits),'integer_or_structural_and_numeric_checks':sum(checked.values())},
     'checks_by_category':dict(sorted(checked.items())),
     'maximum_absolute_differences':dict(sorted(maximum.items())),
     'largest_independently_recomputed_training_gradient':largest_gradient,
     'model_fits_rerun':0,'forecast_module_imported':False,
     'all_train_test_nights_disjoint':not any(e['check']=='splits' for e in errors),
     'training_eligibility_and_unseen_cell_exclusions_verified':not any(e['check'].startswith('eligibility') for e in errors),
     'all_saved_predictions_and_scores_match':not errors,
     'fold_audits':fold_audits,'strategy_audits':strategy_audits,
     'error_count':len(errors),'errors':errors,
     'limitations':['This verifies arithmetic, support gates, saved coefficient stationarity and train/test separation; it does not rerun fitting or create a new empirical result.',
                    'Saved optimizer success/status is cross-checked and the objective gradient is independently recomputed; iteration history is not reconstructed.',
                    'The existing input replay is verified by hash and status; audio identification, archive positions, detector uptime and detectability are not newly established.',
                    'All output comparisons use absolute numeric tolerance 1e-10; exact in status denotes no discrepancy beyond this tolerance, not bit-for-bit identity of floating arithmetic.',
                    'Within-campaign recorded two-stratum share prediction cannot validate or falsify continuous geometric availability or establish independent-forest generalization.']}
    encoded_report = (json.dumps(report,indent=2,sort_keys=False,allow_nan=False)+'\n').encode('utf-8')
    if output_path.exists():
        if output_path.read_bytes() != encoded_report:
            raise SystemExit('Refusing to overwrite a different existing readback: '+str(output_path)+'. Use --output with a new path to inspect this run.')
        output_action = 'existing report reproduced byte-for-byte; left unchanged'
    else:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_bytes(encoded_report)
        output_action = 'created report'
    print(json.dumps({'status':report['status'],'output':display_path(output_path),'output_action':output_action,
      'errors':errors[:12],'checks':sum(checked.values()),'folds':len(fold_audits),'fits_read_back':fit_count,
      'prediction_rows':len(raw_predictions),'max_held_probability_difference':maximum['held_p'],
      'max_held_loss_difference':maximum['held_loss'],'max_summary_numeric_difference':maximum['strategy_summary_numeric'],
      'max_training_gradient':largest_gradient,'max_gradient_reconstruction_difference':maximum['training_gradient']},indent=2))
    return 1 if errors else 0


if __name__ == '__main__':
    raise SystemExit(main())
