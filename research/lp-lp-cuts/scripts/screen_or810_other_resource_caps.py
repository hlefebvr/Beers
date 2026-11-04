#!/usr/bin/env python3
"""Bounded certified other-resource strengthening of rowwise density caps.

LPs only choose nonnegative prices. Every cap is certified with exact raw
integer data and binary64 price fractions. This script never modifies a
native model, invokes native bilevel BnB, or claims runtime value.
"""
from __future__ import annotations
import argparse
from collections import defaultdict
import csv
from fractions import Fraction as Q
import hashlib
import json
import math
import os
from pathlib import Path
import time
import warnings

for knob in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[knob]='1'
from prototype_multiresource_price import collect
import certify_other_resource_density as proof
import prototype_density_resource_dual_bound as density

ROOT=Path(__file__).resolve().parents[1]
DEFAULT_TIMEOUTS=ROOT/'results/or810_corrected_full_results/auto-unsolved-gaps.csv'
DEFAULT_INPUT=Path('/home/tkleinert/repositories/bobilib/interdiction/multidimensional-knapsack-interdiction/or')

def digest(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def subset(timeout_csv):
    cells=defaultdict(list)
    for row in csv.DictReader(timeout_csv.open()):
        cells[(int(row['resources']),int(row['items']))].append(row['instance'])
    return [min(cells[key]) for key in sorted(cells) if key[0] in (4,5,9,15,29)]

def canonical(d):
    c=density.model(d['p'],d['F'],d['B'])
    # collect preserves AUX item order and lexically sorts whole resource rows.
    c['item_names']=['aux-item-'+str(i) for i in range(d['n'])]
    c['row_names']=['lexical-resource-'+str(i) for i in range(len(d['F']))]
    return c

def guidance(c,r,M,seconds):
    import numpy as np
    from scipy.optimize import linprog,OptimizeWarning
    p,F,b=density.validate(c)
    H=[i for i in range(len(p)) if p[i]>M*F[r][i]]
    others=[j for j in range(len(F)) if j!=r]
    if not H:
        return {'lp_calls':0,'certificate':proof.upper(c,r,M,[0]*len(others))}
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',OptimizeWarning)
        lp=linprog([-float(F[r][i]) for i in H],
            A_ub=np.array([[float(F[j][i]) for i in H] for j in others]),
            b_ub=[float(b[j]) for j in others],bounds=(0,1),method='highs-ds',
            options={'threads':1,'time_limit':max(.001,seconds),'maxiter':200000})
    out={'lp_calls':1,'status':int(lp.status),'message':lp.message,
         'numerical_load_upper':None if lp.fun is None else -float(lp.fun)}
    values=getattr(lp.ineqlin,'marginals',None)
    if values is not None and all(math.isfinite(float(x)) for x in values):
        prices=[max(Q(0),-Q(float(v))) for v in values]
        try: out['certificate']=proof.upper(c,r,M,prices)
        except AssertionError as e: out['reason']=str(e)
    else: out['reason']='No finite other-price guidance'
    return out

def scan(args):
    start=time.monotonic()
    names=subset(args.timeout_csv)
    plan={'selected':names,'selection':'first lexical AUTO timeout in every resource/item cell; all rows retained',
          'input_directory':str(args.instance_dir),'timeout_csv':str(args.timeout_csv),
          'timeout_csv_sha256':digest(args.timeout_csv),'script_sha256':digest(__file__),
          'max_seconds':args.seconds,'lp_seconds':args.lp_seconds,'threads':1,
          'scope':density.SCOPE,'native_runs':0,'results':[]}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.with_suffix('.plan.json').write_text(json.dumps(plan,indent=2)+'\n')
    calls=0
    for name in names:
        if time.monotonic()-start>=args.seconds:
            plan['results'].append({'instance':name,'status':'unattempted total budget'}); continue
        d=collect(args.instance_dir/name); c=canonical(d)
        record={'instance':name,'source':d['source'],'items':d['n'],'resources':len(d['F']),
                'data':c,'rows':[]}
        for r in range(len(d['F'])):
            old=density.select(c,r)['certificate']
            row={'resource_index':r,'old_cap':old['represented_bound'],'old_certificate':old,
                 'attempts':[],'selected_cap':old['represented_bound'],'selected_certificate':None}
            # Monotone predicate in M. Unknown/failed lower trials retain the
            # previously certified higher endpoint; they never establish a cap.
            values=sorted({Q(0),Q(old['represented_bound'])}|{Q(p,f) for p,f in zip(d['p'],d['F'][r]) if Q(p,f)<Q(old['represented_bound'])})
            low=-1; high=len(values)-1
            while high-low>1 and time.monotonic()-start<args.seconds:
                mid=(low+high)//2
                M=Q(density.up(values[mid]))
                trial={'critical_exact':str(values[mid]),'represented_M':float(M)}
                try: trial.update(guidance(c,r,M,min(args.lp_seconds,args.seconds-(time.monotonic()-start))))
                except Exception as e: trial.update({'error':repr(e),'lp_calls':0})
                calls+=trial['lp_calls']; row['attempts'].append(trial)
                if 'certificate' in trial:
                    high=mid; row['selected_cap']=float(M); row['selected_certificate']=trial['certificate']
                else: low=mid
            row['search_complete']=high-low<=1
            row['improvement_pct']=100*(1-row['selected_cap']/row['old_cap']) if row['old_cap'] else 0
            record['rows'].append(row)
        plan['results'].append(record)
        print(name,{'rows':len(record['rows']),'improved':sum(x['improvement_pct']>1e-8 for x in record['rows']),
                    'max_improvement_pct':max(x['improvement_pct'] for x in record['rows'])},flush=True)
    plan.update({'elapsed_seconds':time.monotonic()-start,'lp_calls':calls})
    args.output.write_text(json.dumps(plan,indent=2)+'\n')
    replay(plan)
    print(json.dumps({'elapsed_seconds':plan['elapsed_seconds'],'lp_calls':calls,'output':str(args.output)}))

def replay(plan):
    checked=0
    for record in plan['results']:
        if 'data' not in record: continue
        d=collect(Path(plan['input_directory'])/record['instance']); c=canonical(d)
        assert d['source']==record['source'] and c==record['data']
        for row in record['rows']:
            r=row['resource_index']; assert density.select(c,r)['certificate']==row['old_certificate']
            for trial in row['attempts']:
                if 'certificate' not in trial: continue
                cert=trial['certificate']; assert proof.upper(c,r,Q(cert['M']),list(map(Q,cert['prices'])))==cert
                checked+=1
            cert=row['selected_certificate']
            if cert is not None:
                assert float(Q(cert['M']))==row['selected_cap']
                assert proof.upper(c,r,Q(cert['M']),list(map(Q,cert['prices'])))==cert
            else: assert row['selected_cap']==row['old_cap']
    print(json.dumps({'exact_certificates_replayed':checked,'lp_calls':0}))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--instance-dir',type=Path,default=DEFAULT_INPUT)
    ap.add_argument('--timeout-csv',type=Path,default=DEFAULT_TIMEOUTS)
    ap.add_argument('--output',type=Path,default=ROOT/'results/or810_other_resource_caps/screen.json')
    ap.add_argument('--seconds',type=float,default=120)
    ap.add_argument('--lp-seconds',type=float,default=1)
    ap.add_argument('--replay',type=Path)
    args=ap.parse_args()
    if args.replay: replay(json.loads(args.replay.read_text()))
    else:
        proof.controls()
        scan(args)
