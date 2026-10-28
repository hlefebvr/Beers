#!/usr/bin/env python3
"""Read-only 63-log audit of the explicitly BUGGED-GUIDANCE profile; zero solves."""
import argparse
from fractions import Fraction as Q
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import subprocess

COMMIT = 'a0ac0b2a41a9b1bcce428b83f7d486f742700db1'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def tag(line): return dict(re.findall(r'(\w+)=([^\s]+)', line.split(' reason=', 1)[0]))
def last(text, pattern, conv=float):
    values = re.findall(pattern, text, re.M); assert values, pattern
    return conv(values[-1])
def sgm(values, shift): return math.exp(sum(math.log(v + shift) for v in values) / len(values)) - shift

def hybrid_audit(path):
    h = json.loads(path.read_text()); plan = json.loads(Path(h['plan_path']).read_text())
    assert sha(Path(h['plan_path'])) == h['plan_sha256']
    assert all(sha(Path(p)) == v for p,v in h['input_sha256'].items())
    assert all(sha(Path(p)) == v for p,v in h['source_sha256'].items())
    assert h['selected'] == plan['selected'] and h['lp_calls'] == 7
    summary=[]
    for r, selected in zip(h['records'], h['selected']):
        assert all(r[k] == selected[k] for k in selected)
        d=r['data']; n=d['n']; p=list(map(Q,d['p'])); F=[list(map(Q,a)) for a in d['F']]; b=list(map(Q,d['B']))
        W=[list(map(Q,a)) for a in d['W']]; B=list(map(Q,d['A'])); q=list(map(Q,r['q']))
        assert len(q)==n and all(0<=x<=1 for x in q)
        assert all(sum(x*y for x,y in zip(a,q))<=bb for a,bb in zip(F,b))
        point=r['saved_private_point']; original=dict(zip(point['original_kkt_col_names'],map(Q,point['original_kkt_point'])))
        a=[1-original[x] for x in d['gate_partner_names']]
        assert list(map(str,a)) == r['binding']['exact_original_availability']
        scores=[pp*(min(aa,qq)-qq*aa) for pp,aa,qq in zip(p,a,q)]
        K=sorted((j for j in range(n) if scores[j]>0),key=lambda j:(-scores[j],d['follower_names'][j]))[:3]
        assert K==r['selection']['indices'] and list(map(str,scores))==r['selection']['all_exact_pointwise_gains']
        result=r['result']; proof=result['proof']; cert=result['certificate']; v=list(map(Q,proof['v']))
        assert proof['q']==r['q'] and proof['selected']==K and all(0<=x<=pp and Q(float(x))==x for x,pp in zip(v,p))
        bounds=[]
        assert len(proof['multipliers'])==2**len(K)
        for bits,m in zip(itertools.product((0,1),repeat=len(K)),proof['multipliers']):
            H=[pp*qq for pp,qq in zip(p,q)]; C=Q(0)
            for i,bit in zip(K,bits):
                if bit:C+=p[i]*q[i];H[i]=Q(0)
                else:H[i]=p[i]
            lam=[max(Q(0),Q(x)) for x in m['lambda']]
            lower=C+sum((sum(row)-cap)*x for row,cap,x in zip(W,B,lam))
            lower+=sum(min(Q(0),H[j]-v[j]-sum(row[j]*x for row,x in zip(W,lam))) for j in range(n))
            bounds.append(lower)
        assert list(map(str,bounds))==cert['branch_lower_bounds'] and min(bounds)==Q(cert['exact_beta'])
        # Independent weak-dual upper for the ENTIRE diagonal family.
        dl=[max(Q(0),Q(x)) for x in r['baseline_diagonal']['proof']['resource_multipliers']]
        upper=sum(cap*x for cap,x in zip(b,dl))+sum(max(Q(0),p[j]*a[j]-sum(row[j]*x for row,x in zip(F,dl))) for j in range(n))
        assert upper==Q(r['baseline_diagonal']['certificate']['exact_best_diagonal_upper'])
        row=result['original_row']; omitted={k:Q(vv) for k,vv in row['omitted_positive_coefficients'].items()}
        expected={name:vv for name,vv in zip(d['gate_partner_names'],v) if vv>0};expected.update(zip(d['follower_names'],p))
        assert {name:Q(val) for name,val in row['coefficients'].items()}=={name:val for name,val in expected.items() if name not in omitted}
        safe=min(bounds)+sum(v)-sum(omitted.values())
        assert Q(row['exact_compensated_lower'])==safe and Q(row['lower'])<=safe
        coeff={name:Q(val) for name,val in row['coefficients'].items()}
        demand=Q(row['lower'])-sum(value*original[name] for name,value in coeff.items() if name in d['gate_partner_names'])
        profit=sum(pp*original[name] for pp,name in zip(p,d['follower_names']))
        ev=result['evaluation']; assert demand==Q(ev['exact_original_published_required_profit_at_stored_point']) and demand-profit==Q(ev['exact_original_published_violation'])
        uniform=Q(r['uniform_reference']['conservative_print_interval'][1]); assert sha(Path(r['uniform_reference']['old_log']))==r['uniform_reference']['old_log_sha256']
        assert demand-upper==Q(r['comparison']['exact_published_demand_minus_entire_diagonal_upper'])
        summary.append({'instance':r['instance'],'selected':r['selection']['names'],'terms':len(bounds),'lp_calls':result['lp_calls'],'lp_status':result['status'],'simplex_iterations':result['simplex_iterations'],'seconds':r['seconds'],'over_ten_seconds':r['over_ten_seconds'],'published_demand':float(demand),'published_violation':float(demand-profit),'normalized_violation':float(Q(ev['exact_original_published_normalized_violation'])),'entire_diagonal_upper':float(upper),'demand_minus_entire_diagonal_upper':str(demand-upper),'uniform_interval_upper':float(uniform),'demand_minus_uniform_upper':str(demand-uniform),'above_diagonal_by_1e_6':demand-upper>Q(1,10**6),'above_uniform_by_1e_6':demand-uniform>Q(1,10**6),'nonzero_budget_multipliers':sum(Q(x)!=0 for m in proof['multipliers'] for x in m['lambda'])})
    assert len(summary)==7
    return {'artifact_sha256':sha(path),'independent_exact_certificates':7,'lp_calls_in_this_audit':0,'original_lp_calls':h['lp_calls'],'original_seconds':h['seconds'],'profile':h['profile'],'inactive_or_refused':0,'records':summary}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--campaign',type=Path,default=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023'));args=ap.parse_args()
    research=Path(__file__).resolve().parents[1]; out=research/'results/native_diagonal_bugged_guidance_audit';out.mkdir(exist_ok=True)
    rows=[];checks={};manifests={};source_checks={}
    for phase in ('high7_native_diagonal_policy','high7_native_diagonal_policy_repeat'):
        root=research/'results'/phase;analysis=json.loads((root/'analysis.json').read_text());plan=json.loads((root/(phase.replace('_','-')+'-plan.json')).read_text());pin=Path(plan['pin'])
        assert analysis['integrity']['status_reference_all_pair_flags']==0
        assert (pin/'highs-bilevel.git-commit').read_text().strip()==COMMIT
        assert f"libhighs.so.1 => {pin}/libhighs.so.1" in (pin/'ldd.txt').read_text()
        assert f"export LD_LIBRARY_PATH={pin}\n" in (pin/'highs-bilevel').read_text()
        assert (pin/'libhighs.so.1').resolve()==(pin/'libhighs.so.1.15.1').resolve()
        for f,h in json.loads((pin/'manifest.json').read_text()).items():assert sha(pin/f)==h;manifests[str(pin/f)]=h
        for f,h in json.loads((pin/'native-source-sha256.json').read_text()).items():
            blob=subprocess.check_output(['git','show',COMMIT+':'+f]);assert hashlib.sha256(blob).hexdigest()==h;source_checks[f]=h
        source=subprocess.check_output(['git','show',COMMIT+':highs/bilevel/core/native_packing_policy_cuts.cpp']).decode()
        assert 'lp.a_matrix_.start_.push_back(0)' in source
        sparse=subprocess.check_output(['git','show',COMMIT+':highs/util/HighsSparseMatrix.cpp']).decode();assert 'this->start_.assign(1, 0)' in sparse
        for f,h in json.loads((root/'input-manifests.json').read_text())['high7'].items():assert sha(args.campaign/'instances-high7'/f)==h
        pf=json.loads((root/'preflight/summary.json').read_text());assert all(p['passed'] and p['exit']==0 for p in pf)
        pf_records=[]
        for entry in pf:
            pp=root/'preflight'/f"{entry['arm']}-s{entry['seed']}-{entry['instance']}.txt";pt=pp.read_text()
            assert last(pt,r'^  Status\s+(.+)$',str)=='Optimal'
            value=last(pt,r'^  Primal bound\s+([-+0-9.eE]+)$')
            assert abs(value-entry['actual'])<=1e-8*max(1,abs(value))
            pf_records.append({'path':str(pp),'sha256':sha(pp),'actual':value,'seed':entry['seed'],'arm':entry['arm'],'instance':entry['instance']})
        checks[phase]={'preflights':len(pf),'raw_preflight_records':pf_records,'integrity':analysis['integrity'],'analysis_sha256':sha(root/'analysis.json')}
        final_path=args.campaign/(phase.replace('_','-')+'-finalization-complete.json')
        final=json.loads(final_path.read_text());assert final['finalized_runs']==len(analysis['runs']) and final['tracked_logs']==analysis['integrity']['expected_logs'] and final['live_history_preserved']
        checks[phase]['finalization']={'path':str(final_path),'sha256':sha(final_path),'record':final}
        for run,data in analysis['runs'].items():
            arm=next(a for a in ('control','one-row','three-rows') if f'-{a}-s' in run);seed=int(re.search(r'-s(\d+)-300$',run)[1]);expected=dict(plan['common']);expected.update(plan['variants'][arm])
            directory=Path(next(iter(data['records'].values()))['path']).parent;params=json.loads((directory/'params.json').read_text())
            assert params['env_knobs']==expected and params['git_commit']==COMMIT and params['solver']==str(pin/'highs-bilevel')
            assert (params['jobs'],params['solver_threads'],params['time_limit'])==(3,1,300)
            assert params['solver_args']==['-r','lp-lp','-t','300','-j','1','--seed',str(seed)]
            assert len(data['records'])==len(list(directory.glob('*.log')))==7
            for name,ref in data['records'].items():
                assert all(not v for k,v in ref['new_diagnostics'].items() if k!='native_policy')
                path=directory/(name+'.log');t=path.read_text();assert json.loads(last(t,r'^env knobs: (.+)$',str))==expected and 'wall time:' in t
                lines=re.findall(r'^\[native-diagonal-policy-cuts\].*$',t,re.M);assert len(lines)==(arm!='control');c=tag(lines[0]) if lines else None
                r={'run':run,'arm':arm,'seed':seed,'instance':name,'path':str(path),'sha256':sha(path),'status':last(t,r'^  Status\s+(.+)$',str),'seconds':last(t,r'^  Timing\s+([0-9.]+)s total$'),'preparation':last(t,r'^    Preparation\s+([0-9.]+)s$'),'nodes':last(t,r'^  Nodes\s+(\d+)$',int),'exit':last(t,r'^exit code: (\d+)$',int),'primal':last(t,r'^  Primal bound\s+([-+0-9.eE]+)$'),'dual':last(t,r'^  Dual bound\s+([-+0-9.eE]+)$'),'gap_pct':last(t,r'^  Gap\s+([0-9.]+)%'),'main_initial_root_printed':last(t,r'^  Relaxation\s+([-+0-9.eE]+) \('),'main_separation_objective_printed':last(t,r'^  Separation\s+.*objective ([-+0-9.eE]+) \('),'main_rootdone_bound_printed':last(t,r'^  [A-Z]\s+\d+s\s+0\s+\d+\s+[-+0-9.eE]+\s+([-+0-9.eE]+)\s+'),'load_start':last(t,r'^load at start: (.+)$'),'load_end':last(t,r'^load at end: (.+)$'),'policy':c,'reference_lower':ref['reference_lower'],'reference_upper':ref['reference_upper']}
                assert r['exit']==(0 if r['status']=='Optimal' else 3) and ref['time_source']=='solver Timing' and ref['time']==r['seconds']
                tol=1e-4*max(1,abs(r['primal']));assert r['primal']>=ref['reference_lower']-tol and r['dual']<=ref['reference_upper']+tol
                if c:
                    limit=1 if arm=='one-row' else 3
                    assert c['native_status']=='17'
                    assert c['matched']=='1' and int(c['added'])==int(c['direct_lps'])==limit and int(c['captures'])==int(c['probes'])==limit+1 and c['final_capture']=='1'
                    assert int(c['direct_iterations'])<=200000 and float(c['seconds'])<10 and float(c['last_violation'])>0
                    assert abs(float(c['seconds'])-r['preparation'])<.012
                rows.append(r)
    assert len(rows)==63 and sum(x['preflights'] for x in checks.values())==54
    by={(r['seed'],r['instance'],r['arm']):r for r in rows};keys=sorted({(r['seed'],r['instance']) for r in rows})
    for s,n in keys:
        for a,b in itertools.product(('control','one-row','three-rows'),repeat=2):assert by[s,n,a]['primal']>=by[s,n,b]['dual']-1e-4*max(1,abs(by[s,n,a]['primal']))
    def compare(base,cand,selected):
        common=[k for k in selected if by[k+(base,)]['status']==by[k+(cand,)]['status']=='Optimal'];vals=lambda arm,kk:[by[k+(arm,)]['seconds'] for k in kk]
        return {'base':base,'candidate':cand,'pairs':len(selected),'common':len(common),'base_solves':sum(by[k+(base,)]['status']=='Optimal' for k in selected),'candidate_solves':sum(by[k+(cand,)]['status']=='Optimal' for k in selected),'gained':[list(k) for k in selected if by[k+(base,)]['status']!='Optimal' and by[k+(cand,)]['status']=='Optimal'],'lost':[list(k) for k in selected if by[k+(base,)]['status']=='Optimal' and by[k+(cand,)]['status']!='Optimal'],'faster':sum(by[k+(cand,)]['seconds']<by[k+(base,)]['seconds'] for k in common),'slower':sum(by[k+(cand,)]['seconds']>by[k+(base,)]['seconds'] for k in common),'common_ratios':{str(shift):sgm(vals(cand,common),shift)/sgm(vals(base,common),shift) for shift in (1,10)},'capped_all_ratios':{str(shift):sgm([min(300,x) for x in vals(cand,selected)],shift)/sgm([min(300,x) for x in vals(base,selected)],shift) for shift in (1,10)}}
    comparisons={}
    for label,selected in [('pooled',keys)]+[(f'seed{s}',[k for k in keys if k[0]==s]) for s in (0,1,2)]:
        for a,b in [('control','one-row'),('control','three-rows'),('one-row','three-rows')]:comparisons[f'{label}:{a}__{b}']=compare(a,b,selected)
    output={'profile':'BUGGED-GUIDANCE; valid repaired policy rows, shifted resource guidance matrix; not intended best diagonal control','source_commit':COMMIT,'scope':'all63 completed logs/54 preflights; all7 cases and seeds0/1/2 retained; no numerical solve/build','bug':'HighsSparseMatrix clear initializes start_={0}; push_back(0) adds a second zero. Row0 becomes empty and row r>=1 uses original F[r-1] with RHS b[r]; original last resource row is outside the first num_row vectors. Independent raw-resource certification repairs guidance before publication.','configuration_checks':checks,'verified_pin_manifest':manifests,'verified_pinned_source':source_checks,'comparisons':comparisons,'records':rows,'hybrid':hybrid_audit(research/'results/hybrid-clipped-policy-screen.json'),'soundness_flags':[]}
    (out/'audit.json').write_text(json.dumps(output,indent=2)+'\n')
    columns=['seed','instance','arm','status','seconds','preparation','nodes','primal','dual','gap_pct','main_initial_root_printed','main_separation_objective_printed','main_rootdone_bound_printed'];extra=['added','direct_lps','direct_iterations','captures','first_probe_objective','last_probe_objective','last_violation','seconds']
    (out/'all-cases.tsv').write_text('\t'.join(columns+['policy_'+x for x in extra])+'\n'+'\n'.join('\t'.join(str(r[x]) for x in columns)+'\t'+'\t'.join(str((r['policy'] or {}).get(x,'NA')) for x in extra) for r in sorted(rows,key=lambda r:(r['seed'],r['instance'],r['arm'])))+'\n')
    print(json.dumps({'logs':len(rows),'preflights':54,'comparisons':{k:v for k,v in comparisons.items() if k.startswith('pooled')},'hybrid_diagonal_gains':sum(r['above_diagonal_by_1e_6'] for r in output['hybrid']['records']),'hybrid_uniform_gains':sum(r['above_uniform_by_1e_6'] for r in output['hybrid']['records'])},indent=2))
if __name__=='__main__':main()
