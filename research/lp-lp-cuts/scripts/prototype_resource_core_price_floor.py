#!/usr/bin/env python3
"""Resource-core policy floors with exact dual-price lifting; no native changes."""
import argparse, json, math, time, warnings
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, OptimizeWarning
from prototype_multiresource_price import collect
from prototype_weighted_radial import optimize, certificate


def upper_certificate(d, core, s, mu, den, tau=0, floor=Q(0)):
    assert den > 0 and len(mu)==len(core) and all(isinstance(v,int) and v>=0 for v in mu)
    assert isinstance(tau,int) and tau>=0
    residual=[d['F'][s][i]*den-sum(d['F'][r][i]*v for r,v in zip(core,mu))+tau*d['p'][i] for i in range(d['n'])]
    return (Q(sum(d['B'][r]*v for r,v in zip(core,mu))+sum(max(0,v) for v in residual))-tau*floor)/den


def rounded_upper(v):
    x=float(v)
    if Q.from_float(x)<v:x=math.nextafter(x,math.inf)
    return x


def rounded_lower(v):
    x=float(v)
    if Q.from_float(x)>v:x=math.nextafter(x,-math.inf)
    return x


def replay_uniform(d, row, core):
    n=d['n'];p=d['p'];W=d['W'];c=[sum(w)-a for w,a in zip(W,d['A'])];den=row['duals_common_denominator'];bounds=[]
    assert all(d['source'][k]==row['source'][k] for k in ['mps_sha256','aux_sha256'])
    for cert in row['certificates']:
        if cert['kind']!='availability' and cert['resource'] not in core:continue
        alpha=cert['alpha_nums'];assert len(alpha)==len(W) and all(isinstance(v,int) and v<=0 for v in alpha)
        if cert['kind']=='availability':
            value=Q(-sum(cc*aa for cc,aa in zip(c,alpha))+sum(min(0,p[i]*den+sum(w[i]*aa for w,aa in zip(W,alpha))) for i in range(n)),den)
        else:
            s=cert['resource'];f=d['F'][s];b=d['B'][s];beta=cert['beta_nums'];gamma=cert['gamma_num'];cap=Q(cert['cap'])
            assert len(beta)==n and all(isinstance(v,int) and v<=0 for v in beta)
            assert cap>=min(Q(b)*max(Q(wi,fi) for wi,fi in zip(w,f))/cc for w,cc in zip(W,c) if cc>0)
            residual=[p[i]*den+sum(w[i]*aa for w,aa in zip(W,alpha))-beta[i]-f[i]*gamma for i in range(n)]
            residual.append(-sum(cc*aa for cc,aa in zip(c,alpha))+sum(beta))
            value=(Q(b*gamma)+cap*sum(min(0,v) for v in residual))/den
        value=max(Q(0),value);assert value==Q(cert['lower']);bounds.append(value)
    assert len(bounds)==len(core)+1
    return min(bounds)


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--instance-dir',type=Path,required=True);ap.add_argument('--points',type=Path);ap.add_argument('--uniform-screen',type=Path);ap.add_argument('--weighted-screen',type=Path);ap.add_argument('--output',type=Path);ap.add_argument('--replay',type=Path);ap.add_argument('--seconds',type=float,default=10);args=ap.parse_args()
    if args.replay:
        report=json.loads(args.replay.read_text());count=0
        for r in report['results']:
            d=collect(args.instance_dir/r['instance']);core=r['core'];assert core==sorted(set(core)) and all(0<=j<len(d['F']) for j in core)
            p=r['point'];mapping=r['collector_to_native_resource'];assert sorted(mapping)==list(range(len(d['F'])))
            assert all(d['F'][j]==p['raw_resource_matrix'][i] and d['B'][j]==p['raw_resource_capacities'][i] for j,i in enumerate(mapping))
            assert r['collector_resource_prices']==[p['resource_price_values'][i] for i in mapping]
            rd={**d,'F':[d['F'][s] for s in core],'B':[d['B'][s] for s in core]}
            L=replay_uniform(d,r['uniform_source_certificate'],core)
            cert=r['weighted_certificate']
            if cert:
                den=cert['common_denominator'];assert den>0 and len(cert['theta_nums'])==d['n'] and all(isinstance(v,int) and 0<=v<=den for v in cert['theta_nums'])
                assert len(cert['mu_nums'])==len(core)+1 and all(len(mu)==len(d['W']) and all(isinstance(v,int) and v>=0 for v in mu) for mu in cert['mu_nums'])
                got=certificate(rd,Q(cert['trial']),cert['theta_nums'],cert['mu_nums'],den);assert got['guarantee']==cert['guarantee'];L=max(L,Q(got['guarantee']))
            assert L==Q(r['lower']) and Q.from_float(r['represented_rhs'])<=L
            assert sorted(c['resource'] for c in r['penalties'])==[j for j in range(len(d['F'])) if j not in core]
            for c in r['penalties']:
                assert Q(c['profit_floor'])<=L
                C=upper_certificate(d,core,c['resource'],c['mu_nums'],c['denominator'],c['tau_num'],Q(c['profit_floor']));assert C==Q(c['capacity_upper']);M=C-d['B'][c['resource']]
                assert M==Q(c['penalty']) and Q.from_float(c['represented_coefficient'])>=M
            count+=1
        print(json.dumps({'exact_replayed':count,'lp_solves':0,'all_checks_pass':True}));return
    assert args.seconds<=10 and args.seconds>0
    start=time.monotonic();deadline=start+args.seconds
    points=json.loads(args.points.read_text());uniform={r['instance']:r for r in json.loads(args.uniform_screen.read_text())['results']};weighted={r['instance']:r for r in json.loads(args.weighted_screen.read_text())['results']}
    selected=[p for p in points if p['stage']=='kRootDone-before-deferred'];results=[]
    for ix,p in enumerate(selected):
        d=collect(args.instance_dir/p['instance']);assert d['p']==p['raw_profits']
        mapping=[]
        for f,b in zip(d['F'],d['B']):
            matches=[j for j,(pf,pb) in enumerate(zip(p['raw_resource_matrix'],p['raw_resource_capacities'])) if pf==f and pb==b];assert len(matches)==1;mapping.append(matches[0])
        assert sorted(mapping)==list(range(len(d['F'])))
        prices=[p['resource_price_values'][j] for j in mapping]
        core=[s for s,v in enumerate(prices) if v>1e-10];assert core
        rd={**d,'F':[d['F'][s] for s in core],'B':[d['B'][s] for s in core]}
        unif=uniform[p['instance']];L=replay_uniform(d,unif,core);old=weighted[p['instance']];best=None
        fair_deadline=min(deadline,time.monotonic()+max(0,deadline-time.monotonic())/(len(selected)-ix))
        # Leave half each member's fair allowance for resource usage certificates.
        synthesis=optimize(rd,max(float(L),old['best_certificate']['guarantee_decimal']),old['native_recorded_upper']*1.12,8,time.monotonic()+max(0,fair_deadline-time.monotonic())*.5)
        best=synthesis['best_certificate']
        if best:L=max(L,Q(best['guarantee']))
        penalties=[]
        for s in range(len(d['F'])):
            if s in core:continue
            den=1<<40;mu=[0]*len(core);tau=0;status='box fallback';profit_floor=Q.from_float(rounded_lower(L))
            remaining=fair_deadline-time.monotonic()
            if remaining>.01:
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore',OptimizeWarning)
                    lp=linprog(-np.asarray(d['F'][s],float),A_ub=np.asarray(rd['F']+[[-pi for pi in d['p']]],float),b_ub=rd['B']+[-float(profit_floor)],bounds=(0,1),method='highs-ds',options={'threads':1,'time_limit':max(.01,remaining),'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
                if lp.success:
                    mu=[max(0,round(-float(v)*den)) for v in lp.ineqlin.marginals[:-1]];tau=max(0,round(-float(lp.ineqlin.marginals[-1])*den));status='profit-aware dual residual upper'
            C=upper_certificate(d,core,s,mu,den,tau,profit_floor);M=C-d['B'][s]
            penalties.append({'resource':s,'capacity_upper':str(C),'penalty':str(M),'represented_coefficient':rounded_upper(M),'mu_nums':mu,'denominator':den,'tau_num':tau,'profit_floor':str(profit_floor),'status':status})
        rhs=rounded_lower(L);point_profit=sum(Q(pi)*Q.from_float(float(yi)) for pi,yi in zip(d['p'],p['follower']));assert abs(float(point_profit)-p['dual_bound'])<1e-5
        activity=point_profit+sum(Q.from_float(c['represented_coefficient'])*Q.from_float(float(prices[c['resource']])) for c in penalties)
        row={'instance':p['instance'],'source':d['source'],'core':core,'collector_to_native_resource':mapping,'collector_resource_prices':prices,'old_uniform':unif['radial_lower'],'old_weighted':old['best_certificate']['guarantee_decimal'],'uniform_core_lower':str(replay_uniform(d,unif,core)),'weighted_certificate':best,'weighted_history':synthesis['history'],'lower':str(L),'represented_rhs':rhs,'penalties':penalties,'point':p,'exact_saved_point_profit':str(point_profit),'recorded_point_violation':float(Q.from_float(rhs)-activity),'uniform_source_certificate':unif,'seconds_total_so_far':time.monotonic()-start};results.append(row)
        print(p['instance'],'core',core,'L',float(L),'old weighted',row['old_weighted'],'gapgain',float(L)-row['old_weighted'],'viol',row['recorded_point_violation'],'elapsed',time.monotonic()-start,flush=True)
    report={'results':results,'elapsed_seconds':time.monotonic()-start,'note':'Exact policy floor and capacity multiplier certificates; old root points only selection/violation diagnostics. No native cut or runtime claim. Price support selection does not enter validity. Objective source point printed dual_bound used only as a saved diagnostic.'}
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':main()
