#!/usr/bin/env python3
"""Audit every planned log and paired comparison in a frozen research sweep."""
import argparse,hashlib,itertools,json,math,re
from pathlib import Path
import analyze_lungo_native as audit

TAGS={'resource_cap':'resource-price-cap','native_policy':'native-diagonal-policy-cuts','slack_cglp':'slack-clause-cglp-cuts','core':'resource-core-price-floor','private':'conic-private-rank','radial':'radial-policy-bound','optimized':'optimized-radial-bound','cglp':'radial-cglp-cuts','value':'radial-value-cglp','maximality':'packing-maximality-cuts','price_mixing':'packing-price-mixing-cuts','conic':'conic-exchange-cuts','menu_prepare':'conic-global-menu-prepare','menu':'conic-global-menu'}

def diagnostic_rows(text,tag):
    """Keep free-form refusal reasons and all numeric fields without losing inf."""
    result=[]
    for line in re.findall(r'^\['+re.escape(tag)+r'\].*$',text,re.M):
        fields,separator,reason=line.partition(' reason=')
        row=dict(re.findall(r'\b(\w+)=([^\s]+)',fields))
        if separator:row['reason']=reason
        result.append(row)
    return result

def new_diagnostics(text):
    """Distinguish registration, pool insertion and actual root delivery.

    A queued floor can be refused or never attempted (e.g. root closes early).
    Restarts may attempt the same registration again, so sum per-event deltas.
    """
    rows={key:diagnostic_rows(text,tag) for key,tag in TAGS.items()}
    rows['deferred_floor']=diagnostic_rows(text,'deferred-objective-floor')
    result={'new_diagnostics':rows}
    for key in TAGS:
        result[key+'_added']=sum(int(row.get('added',0)) for row in rows[key])
    result['core_full_rows']=sum(int(row.get('full_rows',0)) for row in rows['core'])
    result['core_reduced_rows']=sum(int(row.get('core_rows',0)) for row in rows['core'])
    result['core_added']=result['core_full_rows']+result['core_reduced_rows']
    result['private_added']=sum(int(row.get('main_added',0)) for row in rows['private'])
    for field in ['registered','payload_rows','worker_prepared','worker_base','worker_rank']:
        result['private_'+field]=sum(int(row.get(field,0)) for row in rows['private'])
    for field in ['unit_added','rank_added','rank_candidates','rank_certified','slack_added','slack_candidates','slack_certified']:
        result['conic_'+field]=sum(int(row.get(field, row.get('added',0) if field=='unit_added' else 0)) for row in rows['conic'])
    for field in ['floor_cap_added','floor_cap_resources']:
        result['conic_'+field]=sum(int(row.get(field,0)) for row in rows['conic'])
    for field in ['slack_rank_added','slack_rank_candidates','slack_rank_certified','slack_rank_pool']:
        result['conic_'+field]=sum(int(row.get(field,0)) for row in rows['conic'])
    result['menu_slack_rank_prepared']=sum(int(row.get('slack_rank_added',0)) for row in rows['menu_prepare'])
    result['menu_floor_cap_prepared']=sum(int(row.get('floor_cap_prepared',0)) for row in rows['menu_prepare'])
    result['menu_prepared']=sum(int(x.get('prepared',0)) for x in rows['menu_prepare'])
    result['menu_registered']=sum(int(x.get('registered',0)) for x in rows['menu_prepare'])
    result['menu_main_added']=sum(int(x.get('main_added',0)) for x in rows['menu_prepare'])
    # Native diagnostics log only the first positive-depth selection event.
    # These rows prove delivery, but do not count all subsequent insertions.
    selected=[x for x in rows['menu'] if x.get('stage')=='node-selected']
    result['menu_first_event_rows']=sum(int(x.get('rows',0)) for x in selected)
    result['menu_first_depth']=min((int(x['depth']) for x in selected),default=None)
    result['menu_mapped_max']=max((int(x.get('mapped',0)) for x in rows['menu']),default=0)
    result['menu_refused_max']=max((int(x.get('refused',0)) for x in rows['menu']),default=0)
    result['radial_queued']=sum(int(row.get('queued',0)) for row in rows['radial'])
    result['deferred_floor_attempts']=len(rows['deferred_floor'])
    for field in ['pooled','delivered']:
        result['deferred_floor_'+field]=sum(int(row.get(field,0)) for row in rows['deferred_floor'])
    result['value_objective_rows']=sum(int(row.get('objective_rows',0)) for row in rows['value'])
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['campaign','plan','pin','preflight','inputs','output']:p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();c=a.campaign;e=c/'evaluation-worktree';plan=json.loads(a.plan.read_text());pin=a.pin
    for f,h in json.loads((pin/'manifest.json').read_text()).items():assert hashlib.sha256((pin/f).read_bytes()).hexdigest()==h
    for subset,fs in json.loads(a.inputs.read_text()).items():
        for f,h in fs.items():assert hashlib.sha256((c/('instances-'+subset)/f).read_bytes()).hexdigest()==h
    pf=json.loads(a.preflight.read_text());expected_pf=6*len({(arm,seed) for family,arm,subset,seed,jobs in plan['plan']});assert len(pf)==expected_pf and all(v['passed'] for v in pf)
    for n,rows in json.loads((c/'or35-reference-intervals.json').read_text()).items():
        rs=[r for r in rows if r.get('status') in {'Optimal','Time limit reached'}]
        lo=[r['dual'] for r in rs if r.get('dual') is not None and math.isfinite(r['dual'])];hi=[r['primal'] for r in rs if r.get('primal') is not None and math.isfinite(r['primal'])]
        if lo and hi:audit.REFERENCES[n]=(max(lo),min(hi))
    parse=audit.load_parser(e);runs={};groups={};total=0
    table=['# Complete frozen-plan timing table','','Times include preparation and certification. All planned cases and regressions are retained.','','| Run | Instance | Status | Seconds | Gap (%) | Critical price | Vector price | Radial | Optimized | Leader CGLP | Value CGLP | Maximality | Price mixing | Slack CGLP | Native diagonal | Resource price cap | Conic exchange | Conic rank | Conic slack | Floor-capped rows | Common slack rank rows | Menu prepared | First menu event rows | First menu depth | Objective rows | Late queued | Late pooled | Late delivered |','|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    table[-1]='|'+'|'.join(['---']*3+['---:']*(len(table[-2].split('|'))-5))+'|'
    for family,arm,subset,seed,jobs in plan['plan']:
        name=f'lp-{family}-{arm}-s{seed}-300';directory=e/'results'/name;names=sorted(f.stem for f in (c/('instances-'+subset)).glob('*.aux'));assert names and {f.stem for f in directory.glob('*.log')}==set(names)
        run=audit.read_run([directory],names,parse,1e-4);assert not run['flags'],run['flags'];params=run['params'][0]
        assert params['solver']==str(pin/'highs-bilevel') and params['git_commit']==(pin/'highs-bilevel.git-commit').read_text().strip()
        assert (params['time_limit'],params['jobs'],params['solver_threads'])==(300,jobs,1)
        assert params['solver_args']==['-r','lp-lp','-t','300','-j','1','--seed',str(seed)] and params['env_knobs']=={**plan['common'],**plan['variants'][arm]}
        for n,r in run['records'].items():
            s=Path(r['path']).read_text();assert r['exit_code']==(3 if r['status']=='Time limit reached' else 0)
            r.update(new_diagnostics(s))
            legacy={'critical_price_added':'HBS_CRITICAL_PRICE_BOUND','response_added':'HBS_RESPONSE_CUTS','packing_policy_added':'HBS_PACKING_STRATEGY_CUTS','packing_precedence_added':'HBS_PACKING_PRECEDENCE','packing_aggregate_added':'HBS_PACKING_AGGREGATE'}
            for counter,gate in legacy.items():
                if params['env_knobs'].get(gate)=='0':assert not r[counter],(name,n,gate,r[counter])
            if params['env_knobs'].get('HBS_CONIC_EXCHANGE_RANK_THREE_CUTS')=='0':assert not r['conic_rank_added']
            if params['env_knobs'].get('HBS_CONIC_EXCHANGE_GLOBAL_MENU')=='0':assert not r['menu_registered'] and not r['menu_first_event_rows']
            if params['env_knobs'].get('HBS_CONIC_EXCHANGE_GLOBAL_MENU')=='1':assert r['menu_main_added']==0
            if params['env_knobs'].get('HBS_RESOURCE_PRICE_CAP_CUT')=='0':assert not r['resource_cap_added']
            if params['env_knobs'].get('HBS_NATIVE_DIAGONAL_POLICY_CUTS')=='0':assert not r['native_policy_added']
            if params['env_knobs'].get('HBS_SLACK_CLAUSE_CGLP_CUTS')=='0':assert not r['slack_cglp_added']
            if params['env_knobs'].get('HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS')=='0':assert not r['core_added']
            if params['env_knobs'].get('HBS_RESOURCE_CORE_PRICE_FLOOR_CORES')=='0':assert not r['core_reduced_rows']
            if params['env_knobs'].get('HBS_CONIC_EXCHANGE_PRIVATE_RANK')=='0':assert not r['private_added'] and not r['private_registered']
            if params['env_knobs'].get('HBS_CONIC_EXCHANGE_PRIVATE_RANK')=='1' and params['env_knobs'].get('HBS_CONIC_EXCHANGE_GLOBAL_MENU')=='1':assert not r['private_added']
            if params['env_knobs'].get('HBS_CONIC_EXCHANGE_SLACK_RANK_THREE_CUTS')=='0':assert not r['conic_slack_rank_added'] and not r['menu_slack_rank_prepared']
            if params['env_knobs'].get('HBS_CONIC_EXCHANGE_SLACK_FLOOR_CAP')=='0':assert not r['conic_floor_cap_added'] and not r['menu_floor_cap_prepared']
            if params['env_knobs'].get('HBS_CONIC_EXCHANGE_SLACK_CUTS')=='0':assert not r['conic_slack_added']
            if params['env_knobs'].get('HBS_CONIC_EXCHANGE_CUTS')=='0':assert not r['conic_added']
            if arm=='control':assert not any(r[k] for k in legacy)
            if arm=='control':assert not any(r[k+'_added'] for k in TAGS) and not r['vector_price_added'] and not r['radial_queued'] and not r['deferred_floor_attempts']
            gap='—' if r['gap_pct'] is None else f"{r['gap_pct']:.6g}"
            table.append(f"| {name} | {n} | {r['status']} | {r['time']:.2f} | {gap} | {r['critical_price_added']} | {r['vector_price_added']} | {r['radial_added']} | {r['optimized_added']} | {r['cglp_added']} | {r['value_added']} | {r['maximality_added']} | {r['price_mixing_added']} | {r['slack_cglp_added']} | {r['native_policy_added']} | {r['resource_cap_added']} | {r['conic_added']} | {r['conic_rank_added']} | {r['conic_slack_added']} | {r['conic_floor_cap_added']} | {r['conic_slack_rank_added']} | {r['menu_prepared']} | {r['menu_first_event_rows']} | {r['menu_first_depth']} | {r['value_objective_rows']} | {r['radial_queued']} | {r['deferred_floor_pooled']} | {r['deferred_floor_delivered']} |")
        runs[name]=run;groups.setdefault((family,subset,seed,jobs),[]).append(name);total+=len(names)
    pairs={}
    for names_in_group in groups.values():
        for left,right in itertools.combinations(names_in_group,2):
            b,v=runs[left],runs[right];names=sorted(b['records']);comparison=audit.analyze(b,v,names,1e-4);assert not comparison['pair_flags'],comparison['pair_flags'];common=comparison['common_solved'];comparison['faster']=sum(v['records'][n]['time']<b['records'][n]['time'] for n in common);comparison['slower']=sum(v['records'][n]['time']>b['records'][n]['time'] for n in common);pairs[left+'__'+right]=comparison
    integrity=dict(expected_runs=len(plan['plan']),completed_runs=len(runs),expected_logs=total,completed_logs=total,preflight_passes=expected_pf,pin_inputs_unchanged=True,status_reference_all_pair_flags=0)
    a.output.mkdir(exist_ok=True,parents=True);(a.output/'analysis.json').write_text(json.dumps(dict(runs=runs,pairs=pairs,integrity=integrity),indent=2,allow_nan=False)+'\n');(a.output/'integrity.json').write_text(json.dumps(integrity,indent=2)+'\n');(a.output/'per-instance-table.md').write_text('\n'.join(table)+'\n')
    print(json.dumps(integrity))
    for k,v in pairs.items():print(k,'solves',v['candidate']['solved'],'common ratios',v['common_shift1_candidate_over_base'],v['common_shift10_candidate_over_base'],'faster/slower',v['faster'],v['slower'])
if __name__=='__main__':main()
