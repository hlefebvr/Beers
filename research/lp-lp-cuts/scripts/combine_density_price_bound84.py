#!/usr/bin/env python3
"""Combine two independent density audits, preserving all six seeds/cases."""
import argparse
from collections import Counter
import itertools
import json
from pathlib import Path
from audit_resource_price_cap84 import compare


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--results', type=Path, default=Path(__file__).resolve().parents[1]/'results')
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    initial_path = args.results/'high7_density_price_bound/audit/audit.json'
    holdout_path = args.results/'high7_density_price_bound_holdout/audit/audit.json'
    initial, holdout = [json.loads(p.read_text()) for p in [initial_path,holdout_path]]
    assert not initial['integrity']['flags'] and not holdout['integrity']['flags']
    assert initial['stored_native_references'] == holdout['stored_native_references']
    assert initial['independent_cplex_references'] == holdout['independent_cplex_references']
    rows = initial['outcomes'] + holdout['outcomes']
    assert len(rows) == len({(r['arm'],r['seed'],r['instance']) for r in rows}) == 84
    names = sorted({r['instance'] for r in rows})
    assert len(names) == 7 and {r['seed'] for r in rows} == set(range(6))
    checks, flags = [], []
    for name in names:
        outcomes = [r for r in rows if r['instance'] == name]
        assert len(outcomes) == 12
        for a,b in itertools.combinations(outcomes,2):
            violations = []
            for first,second in [(a,b),(b,a)]:
                tolerance = 1e-4*max(1.,abs(first['primal']),abs(second['dual']))
                if first['primal'] < second['dual']-tolerance:
                    violations.append(first['run']+' primal beats '+second['run']+' dual')
            checks.append({'instance':name,'left':a['run'],'right':b['run'],'flags':violations})
            flags.extend(violations)
    assert len(checks) == 462
    refs = 0
    for row in rows:
        for label in ['stored_native_references','independent_cplex_references']:
            low,high = initial[label][row['instance']]
            tolerance = 1e-4*max(1.,abs(low),abs(high))
            if row['primal'] < low-tolerance or row['dual'] > high+tolerance:
                flags.append({'kind':label,'run':row['run'],'instance':row['instance']})
            refs += 1
    groups = {'all7':names,'OR5':[n for n in names if n.startswith('OR')],
              'pb6_sento1_controls2':[n for n in names if not n.startswith('OR')]}
    phases = {'initial012':range(3),'holdout345':range(3,6),'all6':range(6)}
    metrics = {}
    for group,members in groups.items():
        for phase,seeds in {**phases,**{f's{s}':[s] for s in range(6)}}.items():
            runs = {}
            for arm in ['control','density']:
                runs[arm] = {f"s{r['seed']}:{r['instance']}":r for r in rows if r['arm']==arm and r['instance'] in members and r['seed'] in seeds}
            metrics[group+'__'+phase] = compare(runs['control'],runs['density'])
    percase = {}
    for name in names:
        baseline = {r['seed']:r for r in rows if r['instance']==name and r['arm']=='control'}
        density = {r['seed']:r for r in rows if r['instance']==name and r['arm']=='density'}
        entry = {'all_six':[]}
        for seed in range(6):
            a,b=baseline[seed],density[seed]
            entry['all_six'].append({'seed':seed,'control_seconds':a['seconds'],'density_seconds':b['seconds'],
                'control_status':a['status'],'density_status':b['status'],'observed_ratio':b['seconds']/a['seconds'],
                'ratio_censored':a['status']!='Optimal' or b['status']!='Optimal',
                'node_ratio':b['nodes']/a['nodes'],'lp_iteration_ratio':b['lp_iterations']/a['lp_iterations'],
                'ticks_ratio':b['synthetic_ticks']/a['synthetic_ticks'],
                'control_load_start':a['load_start'],'control_load_end':a['load_end'],
                'density_load_start':b['load_start'],'density_load_end':b['load_end']})
        for phase,seeds in phases.items():
            entry[phase] = compare({str(s):baseline[s] for s in seeds},{str(s):density[s] for s in seeds})
        percase[name] = entry
    result = {'integrity':{'logs':84,'seeds':6,'cases':7,'parameter_sets':12,'passed_preflights':72,
              'reference_checks':refs,'outcome_pair_checks':len(checks),'directional_pair_checks':len(checks)*2,
              'native_cap_checks':initial['integrity']['native_caps_recertified_in_timing_logs']+holdout['integrity']['native_caps_recertified_in_timing_logs'],
              'flags':flags},'status_counts':{a:dict(Counter(r['status'] for r in rows if r['arm']==a)) for a in ['control','density']},
              'metrics':metrics,'per_case':percase,'outcomes':rows,'pair_checks':checks,
              'scope':'New seeds on the same seven cases; seed holdout, not independent instance/family validation.',
              'load_summary':{a:{'start_min':min(r['load_start'] for r in rows if r['arm']==a),
                  'start_max':max(r['load_start'] for r in rows if r['arm']==a),
                  'end_min':min(r['load_end'] for r in rows if r['arm']==a),
                  'end_max':max(r['load_end'] for r in rows if r['arm']==a)} for a in ['control','density']}}
    args.output.mkdir(parents=True,exist_ok=True)
    (args.output/'combined-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    table=['# Density84: complete six-seed paired metrics','','Common-solved timings exclude gained/lost solves, which are retained explicitly. Pooled observations repeat seven cases; they are not independent new instances.','','| Group | Seeds | Solved control/density | Common | Shift 1 ratio | Shift 10 ratio | Faster/slower | Gained/lost |','|---|---|---:|---:|---:|---:|---:|---:|']
    for key,v in metrics.items():
        group,seeds=key.split('__')
        table.append(f"| {group} | {seeds} | {v['base_solved']}/{v['candidate_solved']} | {v['common_count']} | {v['ratio_shift1']:.6f} | {v['ratio_shift10']:.6f} | {len(v['faster'])}/{len(v['slower'])} | {len(v['gained'])}/{len(v['lost'])} |")
    (args.output/'all-paired-metrics.md').write_text('\n'.join(table)+'\n')
    table=['# Every density case over all six seeds','','Observed ratios with a time-limited control use its censored 300-second limit. Common-solved means exclude those observations.','','| Instance | Seed | Control status | Control seconds | Density seconds | Observed ratio | Censored? | Node ratio | LP iteration ratio |','|---|---:|---|---:|---:|---:|---|---:|---:|']
    for name,entry in percase.items():
        for r in entry['all_six']:
            table.append(f"| {name} | {r['seed']} | {r['control_status']} | {r['control_seconds']:.2f} | {r['density_seconds']:.2f} | {r['observed_ratio']:.6f} | {'yes' if r['ratio_censored'] else 'no'} | {r['node_ratio']:.6f} | {r['lp_iteration_ratio']:.6f} |")
    (args.output/'all-case-seed-outcomes.md').write_text('\n'.join(table)+'\n')
    print(json.dumps(result['integrity']))
    print(json.dumps(result['status_counts']))
    for key,v in metrics.items():
        if not key.split('__')[1].startswith('s'):
            print(key,v['ratio_shift1'],v['ratio_shift10'],v['common_count'],len(v['faster']),len(v['slower']),v['gained'],v['lost'])
    for name,entry in percase.items():
        print(name,'ratios',[round(r['observed_ratio'],6) for r in entry['all_six']], 'combined',entry['all6']['ratio_shift1'],entry['all6']['ratio_shift10'])
    assert not flags, flags


if __name__=='__main__':
    main()
