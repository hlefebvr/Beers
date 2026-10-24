#!/usr/bin/env python3
"""Diagnostic root LP strength screen; floating LP objectives are NOT certificates."""
import argparse
import json
import math
import time
import warnings
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, OptimizeWarning
from scipy.sparse import coo_matrix
from prototype_multiresource_price import collect


def solve(data, cap, variant, seconds):
    n, k = data['n'], len(data['F'])
    p, F, W, B, A = data['p'], data['F'], data['W'], data['B'], data['A']
    extended = variant != 'compact'
    cols = 2*n+k+(n*k if extended else 0)
    cost = np.zeros(cols); cost[n:n+k] = B; cost[n+k:2*n+k] = 1
    bounds = [(0,1)]*n+[(0,u) for u in cap]+[(0,q) for q in p]
    if extended: bounds += [(0,cap[r]) for r in range(k) for _ in range(n)]
    rr=[]; cc=[]; vv=[]; rhs=[]
    def add(entries, upper):
        row=len(rhs)
        for col,value in entries:
            if value:rr.append(row);cc.append(col);vv.append(float(value))
        rhs.append(float(upper))
    for w,a in zip(W,A):add(list(enumerate(w)),a)
    for i in range(n):
        ql=max(0,p[i]-sum(F[r][i]*cap[r] for r in range(k)))
        if ql:add([(i,-ql),(n+k+i,-1)],-ql)
        add([(i,-p[i]),(n+k+i,-1)]+[(n+r,-F[r][i]) for r in range(k)],-p[i])
    if extended:
        def v(r,i):return 2*n+k+r*n+i
        for r,u in enumerate(cap):
            for i in range(n):
                add([(i,u),(n+r,1),(v(r,i),-1)],u)
                add([(v(r,i),1),(i,-u)],0)
                add([(v(r,i),1),(n+r,-1)],0)
        for i in range(n):
            add([(i,-p[i]),(n+k+i,-1)]+[(n+r,-F[r][i]) for r in range(k)]+[(v(r,i),F[r][i]) for r in range(k)],-p[i])
        if variant == 'leader_rlt':
            for r,u in enumerate(cap):
                for w,a in zip(W,A):
                    add([(v(r,i),w[i]) for i in range(n)]+[(n+r,-a)],0)
                    add([(i,u*w[i]) for i in range(n)]+[(v(r,i),-w[i]) for i in range(n)]+[(n+r,a)],u*a)
    matrix=coo_matrix((vv,(rr,cc)),shape=(len(rhs),cols)).tocsr()
    started=time.monotonic()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',OptimizeWarning)
        result=linprog(cost,A_ub=matrix,b_ub=rhs,bounds=bounds,method='highs-ds',options={'threads':1,'time_limit':seconds,'dual_feasibility_tolerance':1e-8,'primal_feasibility_tolerance':1e-8})
    return {'status':int(result.status),'message':result.message,'objective':None if not result.success else float(result.fun),'solve_seconds':time.monotonic()-started,'columns':cols,'rows':len(rhs),'nonzeros':len(vv)}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign',type=Path,required=True)
    parser.add_argument('--previous-audit',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--seconds',type=float,default=60)
    args=parser.parse_args();started=time.monotonic()
    variants=['compact','product_mc','leader_rlt']
    fixture={'n':2,'p':[1,1],'F':[[1,.25],[.25,1]],'B':[.5,.5],'W':[[1,1]],'A':[1.5]}
    controls={v:solve(fixture,[1,1],v,3) for v in variants}
    assert all(v['status']==0 for v in controls.values())
    assert abs(controls['compact']['objective']-.2)<1e-8
    assert abs(controls['product_mc']['objective']-.2)<1e-8
    assert abs(controls['leader_rlt']['objective']-1/3)<1e-8
    print('LIVE STRICTNESS CONTROL compact=.2, productMC=.2, leaderRLT=1/3',flush=True)
    prior=json.loads(args.previous_audit.read_text())['secondary'];names=[]
    for name,record in prior['both']['records'].items():
        dims=int(record['private_search']['dimensions'])
        if dims in [5,15]:names.append((dims,name))
    # Dimension15 first: it is the main open structural target.
    names.sort(key=lambda t:(-t[0],t[1]));results=[]
    for dims,name in names:
        if time.monotonic()-started>=args.seconds:break
        data=collect(args.campaign/'instances-or-high14'/name)
        record=prior['both']['records'][name]
        upper=float(record['private_search']['upper'])
        cap=[math.nextafter(upper/b,math.inf) for b in data['B']]
        row={'instance':name,'items':data['n'],'resources':dims,'native_recorded_upper':upper,'price_caps':cap,'source':data['source'],'variants':{}}
        for variant in variants:
            remaining=args.seconds-(time.monotonic()-started)
            if remaining<=0:break
            row['variants'][variant]=solve(data,cap,variant,min(8.,remaining))
        results.append(row)
        print(name,{v:None if r['objective'] is None else round(r['objective'],6) for v,r in row['variants'].items()},flush=True)
    result={'fixture':controls,'elapsed_seconds':time.monotonic()-started,'results':results,'note':'LP-strength diagnostics only. Price caps use previously native-certified upper values from the recorded audit. These floating LP objectives have not been repaired as certificates and must not be installed as cuts.'}
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(result,indent=2)+'\n')
    print('DONE',len(results),'cases',result['elapsed_seconds'],flush=True)


if __name__=='__main__':main()
