#!/usr/bin/env python3
"""Read-only raw-log audit of the complete84-outcome resource-core probe study.

Run only after timing; writes task-local research evidence, never solver code,
benchmark logs, database, dashboard metadata or the integration branch.
"""
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import analyze_lungo_native as native

ARMS=('control','uniform-floor','core-sd','core-native')
PHASES=('high7-resource-core-probe','high7-resource-core-probe-repeat')
COMPARISONS=(('control','uniform-floor'),('control','core-sd'),('control','core-native'),
             ('uniform-floor','core-sd'),('uniform-floor','core-native'),('core-sd','core-native'))

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def last(text,label,cast=float):
    found=re.findall(r'^\s*'+re.escape(label)+r'\s+(.+?)\s*$',text,re.M)
    assert found,label
    return cast(found[-1])
def sgm(values,shift):
    return math.exp(sum(math.log(max(0.,v)+shift)for v in values)/len(values))-shift if values else None

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--campaign',type=Path,default=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023'))
    ap.add_argument('--research',type=Path,default=Path(__file__).resolve().parents[1])
    a=ap.parse_args();c=a.campaign;e=c/'evaluation-worktree';out=a.research/'results/resource_core_probe_all_seeds';out.mkdir(exist_ok=True)
    references=dict(native.REFERENCES)
    for name,rows in json.loads((c/'or35-reference-intervals.json').read_text()).items():
        rows=[r for r in rows if r.get('status') in {'Optimal','Time limit reached'}]
        lo=[r['dual']for r in rows if r.get('dual')is not None and math.isfinite(r['dual'])]
        hi=[r['primal']for r in rows if r.get('primal')is not None and math.isfinite(r['primal'])]
        if lo and hi:references[name]=(max(lo),min(hi))
    records=[];checks={};flags=[];pin_seen=set();input_seen={};starts=[]
    for phase in PHASES:
        plan=json.loads((c/(phase+'-plan.json')).read_text());pin=Path(plan['pin']);pin_seen.add(str(pin))
        for name,h in json.loads((pin/'manifest.json').read_text()).items():assert sha(pin/name)==h,(pin,name)
        pf=json.loads((c/(phase+'-preflight/summary.json')).read_text());expected=6*len({(arm,seed)for _,arm,_,seed,_ in plan['plan']})
        assert len(pf)==expected and all(r['passed']and r['exit']==0 for r in pf)
        manifests=json.loads((c/'high7-menu-input-manifests.json').read_text())['high7']
        for name,h in manifests.items():assert sha(c/'instances-high7'/name)==h,name
        input_seen.update(manifests);checks[phase]={'preflights':len(pf),'plan_sha256':sha(c/(phase+'-plan.json'))}
        names=sorted(p.stem for p in(c/'instances-high7').glob('*.aux'));assert len(names)==7
        for family,arm,subset,seed,jobs in plan['plan']:
            run=f'lp-{family}-{arm}-s{seed}-300';d=e/'results'/run;params=json.loads((d/'params.json').read_text());starts.append(params['date'])
            knobs={**plan['common'],**plan['variants'][arm]}
            assert params['env_knobs']==knobs and params['solver']==str(pin/'highs-bilevel')
            assert params['git_commit']==(pin/'highs-bilevel.git-commit').read_text().strip()
            assert params['time_limit']==300 and params['jobs']==jobs==3 and params['solver_threads']==1
            assert params['solver_args']==['-r','lp-lp','-t','300','-j','1','--seed',str(seed)]
            assert {p.stem for p in d.glob('*.log')}==set(names)
            for name in names:
                path=d/(name+'.log');text=path.read_text();assert 'wall time:'in text
                env=json.loads(last(text,'env knobs:',str));assert env==knobs,(run,name)
                status=last(text,'Status',str);assert status in{'Optimal','Time limit reached'},(run,name,status)
                seconds=float(re.findall(r'^  Timing\s+([0-9.]+)s total\s*$',text,re.M)[-1])
                exit_code=last(text,'exit code:',int);assert exit_code==(0 if status=='Optimal'else 3)
                primal=last(text,'Primal bound');dual=last(text,'Dual bound');gap=float(last(text,'Gap',str).split('%')[0])
                lo,hi=references[name];tol=1e-4*max(1.,abs(primal),abs(lo),abs(hi))
                if primal<lo-tol or dual>hi+tol:flags.append([run,name,'stored_reference_violation'])
                if status=='Optimal'and primal>hi+tol:flags.append([run,name,'optimal_above_reference_incumbent'])
                lines=re.findall(r'^\[resource-core-price-floor\].*$',text,re.M)
                assert len(lines)==(0 if arm=='control'else 1),(run,name,len(lines))
                diagnostic=dict(re.findall(r'\b(\w+)=([^\s]+)',lines[0].partition(' reason=')[0]))if lines else{}
                if diagnostic:
                    z=diagnostic
                    assert z['matched']=='1'and z['full_rows']=='1'and z['full_policy_trials']==z['configured_full_trials']=='0'
                    assert z['full_policy_branches']==z['full_policy_lp_solves']=='16'
                    assert int(z['added'])==int(z['full_rows'])+int(z['core_rows'])and 0<=int(z['core_rows'])<=3
                    assert int(z['iterations'])<=200000 and float(z['seconds'])<=10.1,(run,name,z['seconds'])
                    if arm=='uniform-floor':assert z['core_rows']==z['native_probe_calls']==z['probes']=='0'
                    elif arm=='core-sd':assert z['probe_source']=='plain-kkt-private-SD'and z['native_probe_calls']=='0'
                    else:
                        assert z['probe_source']=='native-first-root-lp'and z['probe_mode']=='2'
                        assert int(z['native_probe_captures'])<=int(z['native_probe_calls'])
                record=dict(run=run,seed=seed,arm=arm,instance=name,status=status,seconds=seconds,
                    preparation=last(text,'Preparation',lambda v:float(v.rstrip('s'))),nodes=last(text,'Nodes',int),
                    primal=primal,dual=dual,gap_pct=gap,exit_code=exit_code,path=str(path),sha256=sha(path),core=diagnostic)
                records.append(record)
    assert len(pin_seen)==1 and len(records)==84
    by={(r['seed'],r['instance'],r['arm']):r for r in records};keys=sorted({(r['seed'],r['instance'])for r in records});assert len(keys)==21
    for seed,name in keys:
        for aa,bb in itertools.permutations(ARMS,2):
            p,q=by[seed,name,aa],by[seed,name,bb]
            if p['primal']<q['dual']-1e-4*max(1.,abs(p['primal']),abs(q['dual'])):flags.append([seed,name,aa,bb,'primal_beats_paired_dual'])
    prefix_fields=('full_floor','full_uniform_floor','full_policy_trials','full_policy_lp_solves','full_policy_iterations','full_policy_branches')
    floor_pairs=[]
    for seed,name in keys:
        baseline=by[seed,name,'uniform-floor']['core'];row={'seed':seed,'instance':name,'prefix':{f:baseline[f]for f in prefix_fields},'changed':{}}
        for arm in('core-sd','core-native'):
            z=by[seed,name,arm]['core'];row['changed'][arm]=[f for f in prefix_fields if z[f]!=baseline[f]]
        floor_pairs.append(row)
    def compare(base,candidate,selected):
        common=[key for key in selected if by[key+(base,)]['status']==by[key+(candidate,)]['status']=='Optimal']
        def vals(arm,kk):return[by[key+(arm,)]['seconds']for key in kk]
        ratios={}
        capped={}
        for shift in(1,10):
            b=sgm(vals(base,common),shift);v=sgm(vals(candidate,common),shift)
            ratios[str(shift)]=v/b if b and v is not None else None
            capped[str(shift)]=sgm([min(300.,x)for x in vals(candidate,selected)],shift)/sgm([min(300.,x)for x in vals(base,selected)],shift)
        return dict(base=base,candidate=candidate,pairs=len(selected),common=len(common),
            base_solves=sum(by[key+(base,)]['status']=='Optimal'for key in selected),candidate_solves=sum(by[key+(candidate,)]['status']=='Optimal'for key in selected),
            gained=[list(key)for key in selected if by[key+(base,)]['status']!='Optimal'and by[key+(candidate,)]['status']=='Optimal'],
            lost=[list(key)for key in selected if by[key+(base,)]['status']=='Optimal'and by[key+(candidate,)]['status']!='Optimal'],
            faster=sum(by[key+(candidate,)]['seconds']<by[key+(base,)]['seconds']for key in common),
            slower=sum(by[key+(candidate,)]['seconds']>by[key+(base,)]['seconds']for key in common),ratios=ratios,capped_ratios=capped)
    comparisons={f'{b}__{v}':compare(b,v,keys)for b,v in COMPARISONS}
    per_seed={str(seed):{f'{b}__{v}':compare(b,v,[key for key in keys if key[0]==seed])for b,v in COMPARISONS}for seed in(0,1,2)}
    per_instance={name:{f'{b}__{v}':compare(b,v,[key for key in keys if key[1]==name])for b,v in COMPARISONS}for name in sorted({key[1]for key in keys})}
    mechanism={}
    for arm in ARMS:
        rows=[r for r in records if r['arm']==arm];z=[r['core']for r in rows if r['core']]
        flat=lambda c:abs(float(c['first_probe_objective'])-float(c['last_probe_objective']))<=1e-9*max(1.,abs(float(c['first_probe_objective'])))
        mechanism[arm]=dict(cases=len(rows),full_rows=sum(int(c['full_rows'])for c in z),core_rows=sum(int(c['core_rows'])for c in z),
            probe_objective_flat=sum(flat(c)for c in z if int(c['probes'])>0),probe_cases=sum(int(c['probes'])>0 for c in z),
            native_probe_calls=sum(int(c['native_probe_calls'])for c in z),native_probe_captures=sum(int(c['native_probe_captures'])for c in z),
            signed_penalties=sum(int(c['signed_penalties'])for c in z),preparation_sum=sum(r['preparation']for r in rows))
    recovery=c/'resource-core-probe-repeat-recovery-20261027';inv=json.loads((recovery/'inventory-before-resume.json').read_text())
    for path,digest in inv['completed_logs'].items():assert sha(Path(path))==digest,path
    for z in inv['partial_logs'].values():assert sha(Path(z['saved']))==z['sha256']
    output=dict(scope='84complete logs,21paired case/seeds,4arms,oneimmutablepin42e027105; seed2after documented downtime',pin=next(iter(pin_seen)),
        preflights=sum(z['preflights']for z in checks.values()),configuration_checks=checks,input_files=len(input_seen),
        full_floor_prefix_mismatches=sum(any(z['changed'].values())for z in floor_pairs),floor_pairing=floor_pairs,
        comparisons=comparisons,per_seed=per_seed,per_instance=per_instance,mechanism=mechanism,records=records,flags=flags,
        recovery=dict(inventory=str(recovery/'inventory-before-resume.json'),original_completed_logs_preserved=len(inv['completed_logs']),partial_logs_preserved=len(inv['partial_logs']),
            note=inv['note'],original_seed2_control_date=json.loads(Path(inv['original_params']['lp-high7-resource-core-probe-repeat-control-s2-300']['path']).read_text())['date']))
    (out/'independent-pooled-audit.json').write_text(json.dumps(output,indent=2)+'\n')
    (out/'full-floor-pairing.json').write_text(json.dumps(floor_pairs,indent=2)+'\n')
    columns=['seed','instance','arm','status','seconds','preparation','nodes','gap_pct']
    fields=['full_floor','full_policy_trials','full_policy_lp_solves','full_policy_iterations','core_rows','probes','first_probe_objective','last_probe_objective','native_probe_calls','native_probe_captures','native_probe_iterations','native_probe_seconds','iterations','seconds']
    table=['\t'.join(columns+['core_'+f for f in fields])]
    for record in sorted(records,key=lambda x:(x['seed'],x['instance'],ARMS.index(x['arm']))):
        table.append('\t'.join(str(record[f])for f in columns)+'\t'+'\t'.join(record['core'].get(f,'')for f in fields))
    (out/'all-cases.tsv').write_text('\n'.join(table)+'\n')
    report=['# Resource-core probe variants: complete three-seed study','',
        'All seven predefined cases and four arms are retained: feature-off, the common uniform floor, private-SD-guided cores, and native-first-root-LP-guided cores. Times include preparation and certification. No automatic activation or novelty claim follows from this experiment.','',
        'The study has84 completed outcomes,72 saved actual-configuration preflights,300s per case,jobs3/thread1, and immutable pin `lp-resource-core-probe-42e027105`. Main seed0 and seed1 ran before interruption; seed2 resumed at10:10UTC on27October after a downtime gap. Three unfinished seed2-control logs and all original parameters were preserved. The28 completed seed1 logs were hash-checked unchanged. There is no claim of one continuous timing session.','',
        '## Pooled comparisons','','Ratios below one favor the candidate; common solved sets and gained/lost outcomes are stated separately.','',
        '| Candidate / reference | Solves | Common pairs | Faster / slower | Shift1 ratio | Shift10 ratio |','|---|---:|---:|---:|---:|---:|']
    for key,v in comparisons.items():report.append(f"| {v['candidate']} / {v['base']} | {v['candidate_solves']} / {v['base_solves']} | {v['common']} | {v['faster']} / {v['slower']} | {v['ratios']['1']:.6f} | {v['ratios']['10']:.6f} |")
    report+=['','## Per-seed comparisons','','| Seed | Candidate / reference | Common pairs | Shift1 / shift10 | Gained / lost solves |','|---:|---|---:|---:|---|']
    for seed,items in per_seed.items():
        for key,v in items.items():report.append(f"| {seed} | {v['candidate']} / {v['base']} | {v['common']} | {v['ratios']['1']:.6f} / {v['ratios']['10']:.6f} | {len(v['gained'])} / {len(v['lost'])} |")
    report+=['','## Every model and seed','','| Seed | Instance | Off s | Uniform s | SD-core s | Native-core s |','|---:|---|---:|---:|---:|---:|']
    for seed,name in keys:
        cells=[]
        for arm in ARMS:
            z=by[seed,name,arm];cells.append(f"{z['seconds']:.2f}"+(' (TL)'if z['status']!='Optimal'else''))
        report.append('| '+str(seed)+' | '+name+' | '+' | '.join(cells)+' |')
    report+=['','## Mechanism and integrity','',f"Uniform full-floor prefix mismatches across enabled arms: {output['full_floor_prefix_mismatches']} of21 case/seeds. The independently reparsed status/reference/all-pair flags total {len(flags)}. Every original pin/input hash and saved preflight was checked after timing.",'',
        '| Arm | Full rows | Reduced rows | Flat probe objectives / probed cases | Native calls / captures | Preparation sum s |','|---|---:|---:|---:|---:|---:|']
    for arm,m in mechanism.items():report.append(f"| {arm} | {m['full_rows']} | {m['core_rows']} | {m['probe_objective_flat']} / {m['probe_cases']} | {m['native_probe_calls']} / {m['native_probe_captures']} | {m['preparation_sum']:.2f} |")
    report+=['','Published rows and root-probe progress are mechanism evidence, not evidence of solve-time benefit. Compare each guided-core profile against the common uniform-floor arm for incremental profile value, and against off for end-to-end value. These comparisons include probing, generation, certification and insertion; there is no probe-only/no-row arm to separate those effects. A flat probe objective does not rule out effects deeper in the tree. Native probe work is separately logged and is not covered by the direct200000-iteration allowance.','',
        'Artifacts: [`independent-pooled-audit.json`](../results/resource_core_probe_all_seeds/independent-pooled-audit.json), [`all-cases.tsv`](../results/resource_core_probe_all_seeds/all-cases.tsv), and [`full-floor-pairing.json`](../results/resource_core_probe_all_seeds/full-floor-pairing.json). Generic analyses, frozen plans, pin provenance, and preflight transcripts remain under `high7_resource_core_probe` and `high7_resource_core_probe_repeat`. Incomplete interrupted logs are recovery evidence only, not outcomes.']
    (a.research/'docs/RESOURCE_CORE_PROBE_TIMING_REPORT.md').write_text('\n'.join(report)+'\n')
    summary=dict(logs=len(records),preflights=output['preflights'],flags=flags,full_floor_prefix_mismatches=output['full_floor_prefix_mismatches'],comparisons=comparisons,mechanism=mechanism)
    print(json.dumps(summary,indent=2))
    assert not flags,flags
    (c/'resource-core-probe-pooled-audit-complete.json').write_text(json.dumps(summary,indent=2)+'\n')

if __name__=='__main__':main()
