#!/usr/bin/env python3
"""Audit every planned log and paired comparison in a frozen research sweep."""
import argparse,hashlib,itertools,json,math,re
from pathlib import Path
import analyze_lungo_native as audit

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
    table=['# Complete frozen-plan timing table','','Times include preparation and certification. All planned cases and regressions are retained.','','| Run | Instance | Status | Seconds | Gap (%) | Radial | Optimized | Leader CGLP | Value CGLP | Objective rows |','|---|---|---|---:|---:|---:|---:|---:|---:|---:|']
    tags={'radial':'radial-policy-bound','optimized':'optimized-radial-bound','cglp':'radial-cglp-cuts','value':'radial-value-cglp'}
    for family,arm,subset,seed,jobs in plan['plan']:
        name=f'lp-{family}-{arm}-s{seed}-300';directory=e/'results'/name;names=sorted(f.stem for f in (c/('instances-'+subset)).glob('*.aux'));assert names and {f.stem for f in directory.glob('*.log')}==set(names)
        run=audit.read_run([directory],names,parse,1e-4);assert not run['flags'],run['flags'];params=run['params'][0]
        assert params['solver']==str(pin/'highs-bilevel') and params['git_commit']==(pin/'highs-bilevel.git-commit').read_text().strip()
        assert (params['time_limit'],params['jobs'],params['solver_threads'])==(300,jobs,1)
        assert params['solver_args']==['-r','lp-lp','-t','300','-j','1','--seed',str(seed)] and params['env_knobs']=={**plan['common'],**plan['variants'][arm]}
        for n,r in run['records'].items():
            s=Path(r['path']).read_text();assert r['exit_code']==(3 if r['status']=='Time limit reached' else 0)
            r['new_diagnostics']={}
            for key,tag in tags.items():
                rows=re.findall(r'^\['+re.escape(tag)+r'\].*$',s,re.M);r[key+'_added']=sum(int(v) for v in re.findall(r'^\['+re.escape(tag)+r'\].*?\badded=(\d+)',s,re.M));r['new_diagnostics'][key]=[dict(re.findall(r'\b(\w+)=([^\s]+)',v.split(' reason=',1)[0])) for v in rows]
            r['value_objective_rows']=sum(int(v) for v in re.findall(r'^\[radial-value-cglp\].*?\bobjective_rows=(\d+)',s,re.M))
            assert not any(r[k] for k in ['critical_price_added','response_added','packing_policy_added','packing_precedence_added','packing_aggregate_added'])
            if arm=='control':assert not any(r[k+'_added'] for k in tags) and not r['vector_price_added']
            gap='—' if r['gap_pct'] is None else f"{r['gap_pct']:.6g}"
            table.append(f"| {name} | {n} | {r['status']} | {r['time']:.2f} | {gap} | {r['radial_added']} | {r['optimized_added']} | {r['cglp_added']} | {r['value_added']} | {r['value_objective_rows']} |")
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
