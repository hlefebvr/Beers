#!/usr/bin/env python3
"""No-solver exact single-resource policy floors and global price lifts.

Each R={r} floor uses the complete scalar price interval. Multiple leader
budgets are relaxed to deterministic single budgets. C_s bounds policy
consumption, not availability consumption; both lift controls are reported.
Run only after native timing and its audit have finished.
"""
from __future__ import annotations
import argparse
from fractions import Fraction as Q
import hashlib
import json
import math
from pathlib import Path
import time
from audit_or810_local_density_candidates import ROOT, bind_raw, sha
from verify_critical_price_exact import exact_optimum


def upward(value):
    result=float(value)
    if Q(result)<value:
        result=math.nextafter(result,math.inf)
    assert math.isfinite(result) and Q(result)>=value
    return Q(result)


def downward(value):
    result=float(value)
    if Q(result)>value:
        result=math.nextafter(result,-math.inf)
    assert math.isfinite(result) and Q(result)<=value
    return Q(result)


def fractional_support(gain,weights,capacity):
    order=sorted(range(len(gain)),key=lambda i:(-gain[i]/weights[i],i))
    remaining=capacity
    value=Q(0)
    chosen=[]
    for i in order:
        take=min(Q(1),remaining/weights[i])
        value+=gain[i]*take
        remaining-=weights[i]*take
        if take:
            chosen.append([i,str(take)])
        if remaining==0:
            break
    assert remaining>=0
    return value,chosen


def leader_relaxations(W,A):
    assert W and all(v.denominator==1 for row in W for v in row) and all(a.denominator==1 for a in A)
    if len(W)==1:
        return [{'kind':'exact_single_leader_budget','rows':[0],
                 'w':[int(v) for v in W[0]],'A':int(A[0])}]
    n=len(W[0])
    aggregate={'kind':'sum_all_raw_leader_budgets','rows':list(range(len(W))),
               'w':[int(sum(row[i] for row in W)) for i in range(n)],'A':int(sum(A))}
    eligible=[r for r,row in enumerate(W) if sum(row)>0]
    if not eligible:
        return [aggregate]
    tight=min(eligible,key=lambda r:(A[r]/sum(W[r]),r))
    single={'kind':'tightest_uniform_load_raw_budget','rows':[tight],
            'w':[int(v) for v in W[tight]],'A':int(A[tight])}
    return [aggregate,single]


def analytic_controls():
    # Existing resource-core toy: two prices are essential. Complete axis
    # coverage still omits positive-positive prices and is no global floor.
    scale=4
    p=[1,1]; F=[[8,1],[1,8]]; b=[4,4]
    model={'p':p,'a':F[0],'w':[4,4],'A':1,'B':b[0]}
    report,L=exact_optimum(model)
    assert L==Q(37,32)
    full_y=[Q(4,9),Q(4,9)]
    full_price=[Q(1,9),Q(1,9)] # Resource rows scaled by four.
    assert all(sum(a*y for a,y in zip(row,full_y))==bb for row,bb in zip(F,b))
    assert all(sum(F[s][i]*full_price[s] for s in range(2))==p[i] for i in range(2))
    assert sum(full_y)==Q(8,9)<L
    C,_=fractional_support(list(map(Q,F[1])),list(map(Q,F[0])),Q(b[0]))
    assert C==Q(67,8)
    lifted=sum(full_y)+(C-b[1])*full_price[1]
    assert lifted>=L
    return {'axis_floor':str(L),'full_two_price_value':str(sum(full_y)),
            'policy_consumption_upper':str(C),'global_lift_activity':str(lifted),
            'axis_union_is_not_global_price_coverage':True,'all_checks_pass':True}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--execute',action='store_true')
    parser.add_argument('--self-test',action='store_true')
    parser.add_argument('--timing-completion',type=Path)
    parser.add_argument('--captures',type=Path,default=ROOT/'results/or810_subset_mixed_native')
    parser.add_argument('--inputs',type=Path,default=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023/instances-or810'))
    parser.add_argument('--output',type=Path,default=ROOT/'results/or810_exact_resource_core_screen.json')
    args=parser.parse_args()
    if args.self_test:
        print(json.dumps(analytic_controls(),indent=2));return
    if not args.execute:
        parser.error('use --execute after timing is idle, or --self-test')
    if not args.timing_completion or not args.timing_completion.is_file():
        parser.error('--execute requires the completed current timing/audit marker')
    if json.loads(args.timing_completion.read_text()).get('status')!='complete':
        parser.error('the supplied timing status is not complete')
    started=time.monotonic()
    controls=analytic_controls()
    freeze_path=args.captures/'freeze.json'
    freeze=json.loads(freeze_path.read_text())
    source_hashes={str(freeze_path.relative_to(ROOT)):sha(freeze_path)}
    results=[]
    counts={'cases':0,'points':0,'singleton_cores':0,'exact_scalar_oracles':0,
            'resource_point_pairs':0,'policy_lift_violations_1e_6':0,
            'represented_policy_lift_violations_1e_6':0,'availability_lift_violations_1e_6':0}
    for name in freeze['names']:
        base_path=args.captures/(name+'.json');c=json.loads(base_path.read_text())
        p,F,b,W,A=bind_raw(c,args.inputs/name,freeze['input_hashes'])
        source_hashes[str(base_path.relative_to(ROOT))]=sha(base_path)
        ext_path=args.captures/(name+'.extension.json');ext=json.loads(ext_path.read_text())
        source_hashes[str(ext_path.relative_to(ROOT))]=sha(ext_path)
        n,nx=c['items'],c['nx']
        points=[]
        for arm in ('baseline','full','subset','aggregate','gap'):
            captured=(c if arm in ('baseline','full','subset') else ext)[arm]
            if not captured['valid']:
                continue
            point=list(map(Q,captured['point']))
            prices=[point[j] for j in c['resource_dual_columns']]
            assert all(value>=-Q(1,1000000) for value in prices)
            support=[s for s,v in enumerate(prices) if v>Q(1,100000000)]
            points.append({'arm':arm,'point':point,'prices':prices,
                           'positive_resource_price_support':support,
                           'exact_zero_resource_prices':[s for s,v in enumerate(prices) if v==0],
                           'committed_face_evidence':False})
        relaxations=leader_relaxations(W,A)
        cores=[]
        for r in range(len(F)):
            floor_reports=[]
            for relaxation in relaxations:
                model={'p':[int(v) for v in p],'a':[int(v) for v in F[r]],
                       'w':relaxation['w'],'A':relaxation['A'],'B':int(b[r])}
                report,L=exact_optimum(model)
                floor_reports.append({'relaxation':relaxation['kind'],'lower':str(L),'exact_oracle':report})
                counts['exact_scalar_oracles']+=1
            L=max(Q(v['lower']) for v in floor_reports)
            penalties=[]
            for s in range(len(F)):
                if s==r:
                    continue
                C,witness=fractional_support(F[s],F[r],b[r])
                assert C<=sum(F[s])
                fractional=[v for v in witness if Q(v[1])!=1]
                support_summary={'full_items':sum(Q(v[1])==1 for v in witness),
                                 'fractional':fractional,
                                 'witness_sha256':hashlib.sha256(json.dumps(witness,separators=(',',':')).encode()).hexdigest()}
                penalties.append({'resource':s,'policy_consumption_upper':str(C),
                                  'availability_consumption_upper':str(sum(F[s])),
                                  'exact_penalty':str(C-b[s]),'represented_penalty':str(upward(C-b[s])),
                                  'support_witness':support_summary})
            evaluations=[]
            rhs=downward(L)
            for saved in points:
                point=saved['point'];prices=saved['prices']
                profit=sum(pp*yy for pp,yy in zip(p,point[nx:nx+n]))
                activity=profit+sum(Q(v['exact_penalty'])*prices[v['resource']] for v in penalties)
                represented=profit+sum(Q(v['represented_penalty'])*prices[v['resource']] for v in penalties)
                availability=profit+sum((Q(v['availability_consumption_upper'])-b[v['resource']])*prices[v['resource']] for v in penalties)
                violation=L-activity
                represented_violation=rhs-represented
                availability_violation=L-availability
                counts['resource_point_pairs']+=1
                if violation>Q(1,1000000):counts['policy_lift_violations_1e_6']+=1
                if represented_violation>Q(1,1000000):counts['represented_policy_lift_violations_1e_6']+=1
                if availability_violation>Q(1,1000000):counts['availability_lift_violations_1e_6']+=1
                evaluations.append({'arm':saved['arm'],'profit':str(profit),
                                    'exact_policy_lift_activity':str(activity),'exact_policy_lift_violation':str(violation),
                                    'represented_policy_lift_violation':str(represented_violation),
                                    'exact_availability_lift_violation':str(availability_violation),
                                    'point_face_premise_holds':all(v==0 for s,v in enumerate(prices) if s!=r)})
            cores.append({'resource':r,'raw_follower_row':c['raw_follower_rows'][r],
                          'dual_column':c['resource_dual_columns'][r],
                          'price_interval':['0',str(max(pp/aa for pp,aa in zip(p,F[r])))],
                          'lower':str(L),'represented_rhs':str(rhs),'floor_reports':floor_reports,
                          'penalties':penalties,'evaluations':evaluations})
            counts['singleton_cores']+=1
        results.append({'instance':name,'resources':len(F),'items':n,'leader_budgets':len(W),
                        'leader_relaxations':relaxations,
                        'points':[{k:v for k,v in pt.items() if k not in ('point','prices')} for pt in points],
                        'axis_union_lower_under_support_at_most_one':str(min(Q(core['lower']) for core in cores)),
                        'axis_union_is_complete_global_price_disjunction':False,
                        'cores':cores})
        counts['cases']+=1;counts['points']+=len(points)
        print(name,'cores',len(cores),'oracles',len(cores)*len(relaxations),'elapsed',time.monotonic()-started,flush=True)
    result={'scope':'exact no-solver singleton resource policy lift screen of archived first-LP points; no native bound/runtime claim',
            'native_calls':0,'lp_calls':0,'script_sha256':sha(__file__),
            'dependencies_sha256':{'verify_critical_price_exact.py':sha(Path(__file__).with_name('verify_critical_price_exact.py')),
                                   'audit_or810_local_density_candidates.py':sha(Path(__file__).with_name('audit_or810_local_density_candidates.py'))},
            'timing_completion':{'path':str(args.timing_completion),'sha256':sha(args.timing_completion)},
            'files_sha256':source_hashes,'analytic_controls':controls,'counts':counts,
            'elapsed_seconds':time.monotonic()-started,'results':results}
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(counts),flush=True)


if __name__=='__main__':
    main()
