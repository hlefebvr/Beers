#!/usr/bin/env python3
"""Summarize the no-solver screen and independently recertify consumption.

The independent consumption check constructs a fractional-knapsack dual price
using the existing integer cross-product ordering, then evaluates its upper
certificate exactly. It does not trust a greedy objective as an upper bound.
"""
from __future__ import annotations
import argparse
import csv
from fractions import Fraction as Q
import json
from pathlib import Path
from audit_or810_local_density_candidates import ROOT, sha
from verify_critical_price_exact import ratio_order


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--screen',type=Path,default=ROOT/'results/or810_exact_resource_core_screen.json')
    parser.add_argument('--captures',type=Path,default=ROOT/'results/or810_subset_mixed_native')
    parser.add_argument('--summary',type=Path,default=ROOT/'results/or810_exact_resource_core_summary.json')
    parser.add_argument('--per-core',type=Path,default=ROOT/'results/or810_exact_resource_core_per_core.csv')
    args=parser.parse_args()
    screen=json.loads(args.screen.read_text())
    rows=[];best_by_case=[];per_core=[];certificates=[];support=[]
    minimum_penalty=None
    for result in screen['results']:
        path=args.captures/(result['instance']+'.json')
        assert sha(path)==screen['files_sha256'][str(path.relative_to(ROOT))]
        capture=json.loads(path.read_text())
        F=capture['F'];b=capture['b'];p=capture['p'];P=sum(map(Q,p))
        case_rows=[]
        for point in result['points']:
            support.append({'instance':result['instance'],'arm':point['arm'],
                            'positive_prices':len(point['positive_resource_price_support']),
                            'exact_zero_prices':len(point['exact_zero_resource_prices']),
                            'committed_face_evidence':point['committed_face_evidence']})
        for core in result['cores']:
            r=core['resource']
            for penalty in core['penalties']:
                s=penalty['resource'];gain=list(map(int,F[s]));weights=list(map(int,F[r]));B=int(b[r])
                if B>=sum(weights):
                    price=Q(0)
                else:
                    used=0;price=None
                    for i in ratio_order(gain,weights,list(range(len(p)))):
                        used+=weights[i]
                        if used>=B:
                            price=Q(gain[i],weights[i]);break
                    assert price is not None
                dual=B*price+sum(max(Q(0),Q(g)-price*a) for g,a in zip(gain,weights))
                assert dual==Q(penalty['policy_consumption_upper'])
                assert Q(penalty['exact_penalty'])==dual-Q(b[s])
                assert Q(penalty['represented_penalty'])>=Q(penalty['exact_penalty'])
                value=abs(Q(penalty['represented_penalty']))
                if value and (minimum_penalty is None or value<minimum_penalty):minimum_penalty=value
                certificates.append({'instance':result['instance'],'core':r,'omitted_resource':s,
                                     'dual_price':str(price),'exact_upper':str(dual)})
            norm=P+sum(abs(Q(v['represented_penalty'])) for v in core['penalties'])
            core_rows=[]
            for evaluation in core['evaluations']:
                v=Q(evaluation['represented_policy_lift_violation'])
                row={'instance':result['instance'],'resources':result['resources'],'items':result['items'],
                     'core':r,'raw_follower_row':core['raw_follower_row'],'dual_column':core['dual_column'],
                     'arm':evaluation['arm'],'floor':core['lower'],'profit':evaluation['profit'],
                     'represented_violation':str(v),'violation':float(v),'normalization_l1':str(norm),
                     'normalized_violation':str(v/norm),'normalized_violation_float':float(v/norm),
                     'availability_violation':float(Q(evaluation['exact_availability_lift_violation'])),
                     'point_face_premise_holds':evaluation['point_face_premise_holds']}
                rows.append(row);case_rows.append(row);core_rows.append(row)
            best=max(core_rows,key=lambda row:Q(row['represented_violation']))
            baseline=next(row for row in core_rows if row['arm']=='baseline')
            per_core.append({**best,'baseline_violation':baseline['violation'],
                             'baseline_normalized_violation':baseline['normalized_violation_float']})
        best_by_case.append({'instance':result['instance'],
                             'best':max(case_rows,key=lambda row:Q(row['represented_violation'])),
                             'best_baseline':max((row for row in case_rows if row['arm']=='baseline'),key=lambda row:Q(row['represented_violation'])),
                             'best_normalized':max(case_rows,key=lambda row:Q(row['normalized_violation']))})
    summary={'source_sha256':sha(args.screen),'script_sha256':sha(__file__),
             'normalization':'sum raw profits + sum absolute represented omitted-price coefficients',
             'counts':screen['counts'],'best_by_case':best_by_case,
             'positive_rows':[row for row in rows if Q(row['represented_violation'])>Q(1,1000000)],
             'maximum_normalized':max(rows,key=lambda row:Q(row['normalized_violation'])),
             'maximum_availability_violation':max(row['availability_violation'] for row in rows),
             'minimum_nonzero_represented_dual_coefficient':str(minimum_penalty),
             'point_supports':support,'actual_committed_node_faces_available':False,
             'independent_consumption_upper_replay':{'certificates':certificates,'count':len(certificates),
                                                      'all_exact_checks_pass':True,'lp_calls':0,'native_calls':0}}
    args.summary.write_text(json.dumps(summary,indent=2)+'\n')
    with args.per_core.open('w',newline='') as output:
        writer=csv.DictWriter(output,fieldnames=list(per_core[0]),lineterminator='\n');writer.writeheader();writer.writerows(per_core)
    print(json.dumps({'counts':screen['counts'],'consumption_replayed':len(certificates),
                      'maximum_normalized':summary['maximum_normalized'],
                      'minimum_nonzero_represented_dual_coefficient':str(minimum_penalty)},indent=2))


if __name__=='__main__':
    main()
