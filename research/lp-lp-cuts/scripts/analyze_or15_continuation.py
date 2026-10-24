#!/usr/bin/env python3
"""Audit the frozen OR15 five-configuration screen and OR5/OR29 repeats."""
import argparse, hashlib, itertools, json, math, re
from pathlib import Path
import analyze_lungo_native as audit

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--campaign',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
    c=a.campaign;e=c/'evaluation-worktree';o=a.output;o.mkdir(exist_ok=True,parents=True)
    plan=json.loads((c/'or15-plan.json').read_text());pin=Path((c/'or15-pin.txt').read_text().strip())
    for f,h in json.loads((pin/'manifest.json').read_text()).items():assert hashlib.sha256((pin/f).read_bytes()).hexdigest()==h
    for subset,files in json.loads((o/'input-manifests.json').read_text()).items():
        for f,h in files.items():assert hashlib.sha256((c/('instances-'+subset)/f).read_bytes()).hexdigest()==h
    pf=json.loads((c/'or15-preflight/summary.json').read_text());assert len(pf)==66 and all(r['passed'] for r in pf)
    for name,rows in json.loads((c/'or35-reference-intervals.json').read_text()).items():
        rs=[r for r in rows if r.get('status') in {'Optimal','Time limit reached'}]
        lows=[r['dual'] for r in rs if r.get('dual') is not None and math.isfinite(r['dual'])];ups=[r['primal'] for r in rs if r.get('primal') is not None and math.isfinite(r['primal'])]
        if lows and ups:audit.REFERENCES[name]=(max(lows),min(ups))
    parser=audit.load_parser(e);runs={};total=0
    table=['# OR15 screen and OR5/OR29 paired repeats','','All solver times include preparation. Seed-0 OR15 is exploratory selection data.','','| Run | Instance | Status | Seconds | Incumbent | Lower bound | Gap (%) | Radial rows | Optimized rows | CGLP rows | Price rows | Actual price primal |','|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    for family,arm,subset,seed,jobs in plan['plan']:
        name=f'lp-{family}-{arm}-s{seed}-300';d=e/'results'/name;names=sorted(f.stem for f in (c/('instances-'+subset)).glob('*.aux'))
        assert {f.stem for f in d.glob('*.log')}==set(names),name
        r=audit.read_run([d],names,parser,1e-4);assert not r['flags'],r['flags'];p=r['params'][0]
        assert p['solver']==str(pin/'highs-bilevel') and p['git_commit']==(pin/'highs-bilevel.git-commit').read_text().strip()
        assert (p['time_limit'],p['jobs'],p['solver_threads'])==(300,jobs,1)
        assert p['solver_args']==['-r','lp-lp','-t','300','-j','1','--seed',str(seed)]
        assert p['env_knobs']=={**plan['common'],**plan['variants'][arm]},p['env_knobs']
        for n,v in r['records'].items():
            s=Path(v['path']).read_text();assert v['exit_code']==(3 if v['status']=='Time limit reached' else 0)
            for tag,key in [('radial-policy-bound','radial'),('optimized-radial-bound','optimized'),('radial-cglp-cuts','cglp')]:
                v[key+'_summary']=re.findall(r'^\['+tag+r'\].*$',s,re.M)
                v[key+'_added']=sum(map(int,re.findall(r'^\['+tag+r'\].*?\badded=(\d+)',s,re.M)))
            v['actual_price_primal']=bool(re.search(r'^  \* vector-price-primal\s+',s,re.M))
            assert not any(v[k] for k in ['critical_price_added','response_added','packing_policy_added','packing_precedence_added','packing_aggregate_added'])
            if arm=='control':assert not any(v[k+'_added'] for k in ['radial','optimized','cglp']) and v['vector_price_added']==0 and not v['actual_price_primal']
            def f(k):return '—' if v[k] is None else f'{v[k]:.6g}'
            table.append(f"| {name} | {n} | {v['status']} | {f('time')} | {f('primal')} | {f('dual')} | {f('gap_pct')} | {v['radial_added']} | {v['optimized_added']} | {v['cglp_added']} | {v['vector_price_added']} | {int(v['actual_price_primal'])} |")
        runs[name]=r;total+=len(names)
    assert total==53,total
    pairs={}
    for family,seeds,arms in [('or15',[0],['control','radial','optimized','cglp','weighted-cglp']),('or5-repeat',[1,2],['control','compact']),('or29-repeat',[1,2],['control','radial'])]:
        for seed in seeds:
            for left,right in itertools.combinations(arms,2):
                ln=f'lp-{family}-{left}-s{seed}-300';rn=f'lp-{family}-{right}-s{seed}-300';b=runs[ln];v=runs[rn];names=sorted(b['records']);r=audit.analyze(b,v,names,1e-4);assert not r['pair_flags'],r['pair_flags']
                common=r['common_solved'];r['faster']=sum(v['records'][n]['time']<b['records'][n]['time'] for n in common);r['slower']=sum(v['records'][n]['time']>b['records'][n]['time'] for n in common)
                pairs[ln+'__'+rn]=r
    integrity=dict(expected_logs=53,completed_logs=total,preflight_passes=66,pin_input_hashes_unchanged=True,status_reference_pair_flags=0)
    (o/'analysis.json').write_text(json.dumps(dict(runs=runs,pairs=pairs,integrity=integrity),indent=2,allow_nan=False)+'\n');(o/'per-instance-table.md').write_text('\n'.join(table)+'\n');(o/'integrity.json').write_text(json.dumps(integrity,indent=2)+'\n')
    print(json.dumps({k:{f:v[f] for f in ['base','candidate','gained_solves','lost_solves','common_shift1_candidate_over_base','common_shift10_candidate_over_base','faster','slower']} for k,v in pairs.items() if '-control-' in k},indent=2))
if __name__=='__main__':main()
