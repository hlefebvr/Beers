#!/usr/bin/env python3
"""Global-optimum-preserving packing resource cap; source-only until both gates.

--prepare-only/--self-test/--replay use stdlib and zero LPs. --solve permits
at most two sequential research LPs per frozen case; no native solves/builds.
"""
import argparse
from decimal import Decimal
from fractions import Fraction as Q
import hashlib
import json
import math
import os
from pathlib import Path
import re
import time
import warnings

RESEARCH=Path(__file__).resolve().parents[1]
CAMPAIGN=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
SOURCE=RESEARCH/'results/fresh-recourse-diagonal-screen.json'
REFERENCES=RESEARCH/'results/native_diagonal_bugged_guidance_audit/audit.json'
PLAN=RESEARCH/'results/competitive-resource-cap-plan.json'
READY=RESEARCH/'results/competitive-resource-cap-ready.json'
OUTPUT=RESEARCH/'results/competitive-resource-cap-screen.json'
CAP_DONE=CAMPAIGN/'high7-resource-price-cap-repeat-controller-complete.txt'
CORE_DONE=CAMPAIGN/'core-guidance-row-offset-regression/complete.json'
PROFILE='GLOBAL-OPTIMUM-PRESERVING; not valid for every bilevel-feasible leader/KKT'

def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def object_digest(obj):return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def rational(x):
    if isinstance(x,float):assert math.isfinite(x),'nonfinite binary guidance'
    z=Q(x);assert abs(z)<Q(10)**100,'unrepresentable research datum'
    return z

def canonical(data):
    n=data['n'];p=list(map(rational,data['p']));F=[list(map(rational,r)) for r in data['F']];b=list(map(rational,data['B']))
    W=[list(map(rational,r)) for r in data['W']];B=list(map(rational,data['A']))
    assert type(n) is int and 0<n<=128 and len(p)==n and all(x>0 for x in p)
    assert 0<len(F)<=32 and len(F)==len(b) and len(W)==len(B)<=64
    assert all(len(r)==n and all(x>=0 for x in r) for r in F+W)
    assert all(x>0 for x in b) and all(x>=0 for x in B)
    assert len(data['follower_names'])==len(set(data['follower_names']))==n
    assert len(data['gate_partner_names'])==len(set(data['gate_partner_names']))==n
    assert not set(data['follower_names'])&set(data['gate_partner_names'])
    return n,p,F,b,W,B

def down(value):
    value=rational(value);out=float(value);assert math.isfinite(out)
    if Q(out)>value:out=math.nextafter(out,-math.inf)
    assert Q(out)<=value
    return out

def up(value):
    value=rational(value);out=float(value);assert math.isfinite(out)
    if Q(out)<value:out=math.nextafter(out,math.inf)
    assert Q(out)>=value
    return out

def repair_leader(data,candidate):
    n,_,_,_,W,B=canonical(data);assert len(candidate)==n
    clipped=[min(Q(1),max(Q(0),rational(z))) for z in candidate]
    loads=[sum(w*x for w,x in zip(row,clipped)) for row in W]
    scale=min([Q(1)]+[cap/load for cap,load in zip(B,loads) if load>cap])
    x=[Q(down(z*scale)) for z in clipped]
    assert all(0<=z<=1 for z in x)
    assert all(sum(w*z for w,z in zip(row,x))<=cap for row,cap in zip(W,B))
    return {'candidate_binary_exact':list(map(str,map(rational,candidate))),'clip_then_exact_common_scale':str(scale),'x':list(map(str,x)),'availability':list(map(str,[1-z for z in x]))}

def certify(data,x,prices):
    n,p,F,b,W,B=canonical(data);x=list(map(rational,x));assert len(x)==n and all(0<=z<=1 for z in x),'infeasible leader box'
    loads=[sum(w*z for w,z in zip(row,x)) for row in W];assert all(load<=cap for load,cap in zip(loads,B)),'infeasible leader budgets'
    assert len(prices)==len(F),'resource price dimension'
    pi=[max(Q(0),rational(z)) for z in prices];a=[1-z for z in x]
    reduced=[max(Q(0),p[j]-sum(row[j]*z for row,z in zip(F,pi))) for j in range(n)]
    U=sum(bb*z for bb,z in zip(b,pi))+sum(aa*r for aa,r in zip(a,reduced))
    assert U>=0
    return {'scope':PROFILE,'x':list(map(str,x)),'availability':list(map(str,a)),'leader_loads':list(map(str,loads)),
            'nonnegative_prices':list(map(str,pi)),'nonnegative_reduced_profits':list(map(str,reduced)),
            'exact_upper':str(U),'binary_upper_up':up(U),'binary_upper_exact':str(Q(up(U))),
            'argument':'z*=min_x phi(1-x)<=phi(1-x_witness)<=U; all global-opt KKT satisfy b lambda<=p y=z* (other nonnegative gate/upper-box dual costs retained); leader-only zero-sum domain required'}

def feasible_profit(data,y,availability=None):
    n,p,F,b,_,_=canonical(data);y=list(map(rational,y));a=[Q(1)]*n if availability is None else list(map(rational,availability))
    assert len(y)==len(a)==n and all(0<=yy<=aa<=1 for yy,aa in zip(y,a))
    assert all(sum(v*z for v,z in zip(row,y))<=cap for row,cap in zip(F,b))
    return sum(pp*z for pp,z in zip(p,y))

def repair_follower(data,candidate,a):
    n,_,F,b,_,_=canonical(data);a=list(map(rational,a));assert len(candidate)==n
    y=[min(aa,max(Q(0),rational(z))) for aa,z in zip(a,candidate)]
    loads=[sum(v*z for v,z in zip(row,y)) for row in F]
    scale=min([Q(1)]+[cap/load for cap,load in zip(b,loads) if load>cap])
    y=[Q(down(z*scale)) for z in y];feasible_profit(data,y,a)
    return list(map(str,y))

def self_test():
    d={'n':1,'p':[1],'F':[[1]],'B':[1],'W':[[1]],'A':['1/2'],'follower_names':['y'],'gate_partner_names':['x']}
    repair=repair_leader(d,[Q(3,4)]);assert repair['x']==['1/2']
    c=certify(d,repair['x'],[0]);assert Q(c['exact_upper'])==Q(1,2)
    # x=0,y=1,lambda=1,eta=0 is a worse feasible bilevel KKT point;
    # x=1/2,y=1/2,lambda=0,eta=1 is globally optimal and retained.
    assert Q(1)>Q(c['exact_upper'])>=Q(0)
    assert certify(d,['1/2'],[-3])==c # clamp finite negative price guidance
    assert Q(certify(d,['1/2'],[2])['exact_upper'])==2
    assert repair_leader(d,[-1])['x']==['0'] and repair_leader(d,[2])['x']==['1/2']
    # Named follower order, reversed leader gate map, asymmetric budgets.
    m={'n':2,'p':[7,3],'F':[[1,2]],'B':[2],'W':[[0,1],[1,0]],'A':['1/4','3/4'],'follower_names':['yA','yB'],'gate_partner_names':['xB','xA']}
    named={'xA':Q(1,4),'xB':Q(3,4)};correct=[named[x] for x in m['gate_partner_names']]
    assert certify(m,correct,[0])['leader_loads']==['1/4','3/4']
    rejects=0
    for fn in [lambda:certify(d,[1],[0]),lambda:certify(d,[-1],[0]),lambda:certify(d,['1/2'],[]),lambda:certify(d,['1/2'],[float('nan')]),lambda:repair_leader(d,[float('inf')]),lambda:certify(m,[named['xA'],named['xB']],[0]),lambda:feasible_profit(d,[2])]:
        try:fn()
        except (AssertionError,ValueError,OverflowError):rejects+=1
        else:raise AssertionError('negative control accepted')
    assert rejects==7
    z=dict(d);z['A']=[0];assert repair_leader(z,[1])['x']==['0']
    assert feasible_profit(d,repair_follower(d,[1],[Q(1,2)]),[Q(1,2)])==Q(1,2)
    return {'lp_calls':0,'competitive_upper':'1/2','all_followers_full_box_value':'1','worse_feasible_kkt_resource_cost':'1','optimal_kkt_resource_cost':'0','negative_controls':rejects,'named_mapping_and_zero_budget_controls':True}

def frozen_context():
    source=json.loads(SOURCE.read_text());refs=json.loads(REFERENCES.read_text());reference={r['instance']:r for r in refs['records'] if r['arm']=='control' and r['seed']==0}
    assert len(source['records'])==7
    rows=[]
    for old in source['records']:
        data=old['data'];canonical(data);assert data['exact_structure_verification']['all_exact_structural_checks_pass']
        point=old['saved_private_point'];assert point['valid'] and point['profile']==source['profile']
        assert point['follower_names']==data['follower_names'] and point['gate_partner_names']==data['gate_partner_names']
        q=old['diagonal']['proof']['q'];fullprofit=feasible_profit(data,q)
        ref=reference[old['instance']]
        rows.append({'instance':old['instance'],'source_record_sha256':object_digest(old),'data_sha256':object_digest(data),
                     'input_sha256':data['input_hashes'],'follower_names':data['follower_names'],'gate_partner_names':data['gate_partner_names'],
                     'full_box_feasible_q':q,'full_box_feasible_profit':str(fullprofit),
                     'recorded_independent_reference_lower':str(Q(str(ref['reference_lower']))),
                     'reference_lower_printed_token':str(ref['reference_lower']),
                     'reference_lower_print_unit':str(Q(10)**Decimal(str(ref['reference_lower'])).as_tuple().exponent),
                     'zero_lp_x0_pi0_upper':str(sum(map(Q,data['p']))),
                     'recorded_independent_reference_upper':str(Q(str(ref['reference_upper']))),
                     'reference_scope':'inherited independently recorded proven-dual/feasible bracket, printed precision; not exact optimum',
                     'reference_profit_units':'same positive follower profit as zero-sum leader objective; raw rebind required before LP'})
    return source,rows

def dependencies():
    scripts=['prototype_competitive_resource_cap.py','screen_fresh_recourse_diagonal.py','screen_exchange_recourse_affine.py','screen_exchange_recourse_policy.py','prototype_exchange_recourse_affine.py','prototype_exchange_recourse_policy.py','verify_conic_native_census.py','verify_critical_price_exact.py']
    source=json.loads(SOURCE.read_text())
    capture=Path(source['capture_folder'])
    paths=[Path(__file__).parent/x for x in scripts]+[SOURCE,REFERENCES,RESEARCH/'docs/competitive_resource_cap_plan.md',Path(source['census_path']),capture/'COMPLETE.json',capture/'capture-metadata.json',capture/'points.json']
    return {str(p):digest(p) for p in paths}

def make_plan():
    _,rows=frozen_context()
    return {'status':'SOURCE ONLY; no numerical LP/build/capture launched','scope':PROFILE,'cases':7,'selected':rows,'source_path':str(SOURCE),'references_path':str(REFERENCES),
            'max_lp_calls':14,'max_lp_calls_per_case':2,'seconds_per_call_including_setup':2,'seconds_per_case_including_binding':10,'simplex_iteration_limit_per_call':200000,'solver_threads':1,
            'leader_guidance':'one max p*x LP over genuine W*x<=B,unit box; fixed rule; exact clip/scale/down repair',
            'follower_guidance':'optional one max p*y LP over F*y<=b,0<=y<=1-repaired_x; any nonnegative resource prices certified independently',
            'comparators':['pi=0 at repaired feasible leader','optional follower resource-price guidance','all-followers full-box cap exact binary64 from17-digit CAP producer log','saved exact feasible full-box q lower','inherited independently proven optimal dual lower bracket in profit units'],
            'fallback':'finite exact feasible x=0 and pi=0 when leader LP unavailable; retain original LP failure/status; never retry',
            'retain':'all seven outcomes including failures,inactive,unattempted,reference misses,LP timeouts and numerical errors',
            'gates':[str(CAP_DONE),str(CORE_DONE)],'source_sha256':dependencies(),'pure_controls':self_test(),
            'novelty':'known optimization-valid upper-bound constraint principle; no novelty, all-followers-validity, runtime or main-root claim'}

def validate_gate():
    assert CAP_DONE.exists(),'CAP84 complete marker required before any numerical LP/import'
    assert CORE_DONE.exists(),'resource-core guidance full regression validation marker required'
    core=json.loads(CORE_DONE.read_text());assert core['status']=='failing control observed; corrected focused and full suites pass; no new timing'
    steps={x['step']:x['exit'] for x in core['steps']}
    assert steps['old-control']!=0 and all(steps[k]==0 for k in ('fixed-control','configure','build','hbs','ordinary','capi'))
    return {str(p):digest(p) for p in (CAP_DONE,CORE_DONE)}

def lp(data,kind,seconds,a=None):
    started=time.monotonic();r={'kind':kind,'lp_calls':0}
    try:
        import numpy as np
        from scipy.optimize import linprog,OptimizeWarning
        from scipy.sparse import csr_matrix
        _,p,F,b,W,B=canonical(data)
        matrix,cap=(W,B) if kind=='leader' else (F,b)
        # Build the literal raw row/RHS pairs. Do not shift, sort independently,
        # normalize or drop small raw float/sparse coefficients.
        raw=np.array([[float(v) for v in row] for row in matrix],dtype=float)
        sparse=csr_matrix(raw);assert np.array_equal(sparse.toarray(),raw)
        remaining=min(2.,seconds)-(time.monotonic()-started)
        if remaining<=0:
            r['reason']='setup exhausted allowance';return r
        bounds=[(0,1)]*len(p) if kind=='leader' else [(0,float(v)) for v in a]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',OptimizeWarning);r['lp_calls']=1
            res=linprog([-float(v) for v in p],A_ub=sparse if len(matrix) else None,b_ub=np.array(cap,dtype=float) if len(matrix) else None,bounds=bounds,method='highs-ds',options={'threads':1,'time_limit':remaining,'maxiter':200000})
        r.update({'status':int(res.status),'message':str(res.message),'simplex_iterations':int(res.nit)})
        if res.x is not None and np.all(np.isfinite(res.x)):r['primal_binary_exact']=[str(Q(float(v))) for v in res.x]
        if kind=='follower':
            dual=getattr(getattr(res,'ineqlin',None),'marginals',None)
            if dual is not None and len(dual)==len(F) and np.all(np.isfinite(dual)):r['resource_price_binary_exact']=[str(Q(float(-v))) for v in dual]
    except Exception as e:r['error']=repr(e)
    finally:
        r['seconds']=time.monotonic()-started;r['over_two_seconds']=r['seconds']>2
    return r

def cap_reference(instance):
    path=CAMPAIGN/'evaluation-worktree/results/lp-high7-resource-price-cap-packing-upper-s0-300'/(instance+'.log')
    text=path.read_text();lines=[l for l in text.splitlines() if l.startswith('[resource-price-cap]')];assert len(lines)==1 and ' matched=1 ' in lines[0] and ' added=1 ' in lines[0] and ' mode=1 ' in lines[0]
    token=re.search(r'\bupper=([^ ]+)',lines[0])[1];value=float(token);assert math.isfinite(value) and value>=0
    return {'path':str(path),'sha256':digest(path),'printed17_upper':token,'exact_binary64_upper':str(Q(value)),'scope':'ALL followers: Phi(1)<=U_all; not exact full-box optimum'}

def compare(cert,selected,allcap):
    U=Q(cert['binary_upper_exact']);ref=Q(selected['recorded_independent_reference_lower'])
    # A printed proven lower is widened down by one last decimal unit.
    assert Q(selected['reference_lower_printed_token'])==ref
    unit=Q(selected['reference_lower_print_unit']);lo=ref-unit
    full=Q(selected['full_box_feasible_profit']);old=Q(allcap['exact_binary64_upper'])
    return {'exact_upper_minus_reference_lower_widened':str(U-lo),'above_recorded_proven_lower':U>=lo,
            'reference_lower_widened':str(lo),'exact_upper_minus_all_follower_upper':str(U-old),'strictly_below_all_follower_upper_by_1e_6':old-U>Q(1,10**6),
            'exact_upper_minus_full_box_feasible_profit':str(U-full),'proves_below_full_box_optimum':U<full,
            'scope':'cap-vs-cap comparison; reference bracket not exact optimum; no target-ratio assumption'}

def solve(plan,started):
    gate=validate_gate();assert all(digest(p)==h for p,h in plan['source_sha256'].items())
    for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
    source,selected=frozen_context();assert selected==plan['selected']
    output={**plan,'status':'complete; all7 outcomes retained','plan_sha256':digest(PLAN),'gate_sha256':gate,'records':[],'lp_calls':0}
    for i,(old,item) in enumerate(zip(source['records'],selected)):
        case_start=started if i==0 else time.monotonic();r={'instance':item['instance'],'lp_attempts':[]};output['records'].append(r)
        try:
            # Raw exact binding occurs only now, after both timing/build gates.
            import screen_fresh_recourse_diagonal as fresh
            import screen_exchange_recourse_policy as floors
            assert digest(source['census_path'])==source['census_sha256']
            census=json.loads(Path(source['census_path']).read_text());raw=next(z for z in census['records'] if z['instance']==item['instance'])
            data,_,binding=fresh.bind(floors.load(raw),old['saved_private_point']);assert data==old['data']
            r['raw_binding']=binding;r['all_follower_cap']=cap_reference(item['instance'])
            rem=lambda:10-(time.monotonic()-case_start)
            leader=lp(data,'leader',rem()) if rem()>0 else {'lp_calls':0,'reason':'case allowance exhausted before leader LP'};r['lp_attempts'].append(leader)
            candidate=leader.get('primal_binary_exact',['0']*data['n']);repair=repair_leader(data,candidate);r['leader_repair']=repair
            baseline=certify(data,repair['x'],['0']*len(data['F']));r['certified_candidates']=[{'source':'pi0 at repaired feasible leader','certificate':baseline}]
            a=list(map(Q,repair['availability']))
            follower=lp(data,'follower',rem(),a) if rem()>0 else {'lp_calls':0,'reason':'case allowance exhausted before optional follower LP'};r['lp_attempts'].append(follower)
            if 'resource_price_binary_exact' in follower:
                cert=certify(data,repair['x'],follower['resource_price_binary_exact']);r['certified_candidates'].append({'source':'optional follower price guidance','certificate':cert})
            if 'primal_binary_exact' in follower:
                y=repair_follower(data,follower['primal_binary_exact'],a);r['follower_feasible_lower']={'y':y,'exact_profit':str(feasible_profit(data,y,a))}
            r['chosen']=min(r['certified_candidates'],key=lambda z:Q(z['certificate']['binary_upper_exact']))
            if 'follower_feasible_lower' in r:assert Q(r['chosen']['certificate']['binary_upper_exact'])>=Q(r['follower_feasible_lower']['exact_profit'])
            r['comparison']=compare(r['chosen']['certificate'],item,r['all_follower_cap'])
            r['status']='certified global-optimum cap' if r['comparison']['above_recorded_proven_lower'] else 'REFERENCE GUARD FAILURE; retain and investigate; do not install'
        except Exception as e:r['status']='input/mapping/certificate refusal';r['error']=repr(e)
        r['seconds']=time.monotonic()-case_start;r['over_ten_seconds']=r['seconds']>10
        output['lp_calls']+=sum(z['lp_calls'] for z in r['lp_attempts']);assert output['lp_calls']<=14
    output['seconds']=time.monotonic()-started
    return output

def replay(screen):
    assert all(digest(p)==h for p,h in screen['source_sha256'].items())
    assert digest(PLAN)==screen['plan_sha256']
    source,selected=frozen_context();assert selected==screen['selected'];count=0
    for old,item,r in zip(source['records'],selected,screen['records']):
        if 'chosen' not in r:continue
        data=old['data'];repair=repair_leader(data,r['leader_repair']['candidate_binary_exact']);assert repair==r['leader_repair']
        for candidate in r['certified_candidates']:
            c=candidate['certificate'];assert certify(data,c['x'],c['nonnegative_prices'])==c
            count+=1
        assert min(r['certified_candidates'],key=lambda z:Q(z['certificate']['binary_upper_exact']))==r['chosen']
        assert cap_reference(item['instance'])==r['all_follower_cap']
        assert compare(r['chosen']['certificate'],item,r['all_follower_cap'])==r['comparison']
        if 'follower_feasible_lower' in r:
            lower=r['follower_feasible_lower'];assert feasible_profit(data,lower['y'],repair['availability'])==Q(lower['exact_profit'])
    return {'cases':len(screen['records']),'exact_certificates_replayed':count,'lp_calls':0,'scope':PROFILE}

def main():
    ap=argparse.ArgumentParser(description=__doc__);m=ap.add_mutually_exclusive_group(required=True)
    m.add_argument('--self-test',action='store_true');m.add_argument('--prepare-only',action='store_true');m.add_argument('--solve',action='store_true');m.add_argument('--replay',type=Path)
    args=ap.parse_args()
    if args.self_test:print(json.dumps(self_test(),indent=2));return
    if args.prepare_only:
        plan=make_plan();PLAN.write_text(json.dumps(plan,indent=2)+'\n');READY.write_text(json.dumps({'status':'source-only ready; requires CAP84 and full core guidance regression markers','plan_path':str(PLAN),'plan_sha256':digest(PLAN),'source_sha256':plan['source_sha256'],'lp_calls':0,'pure_controls':plan['pure_controls']},indent=2)+'\n');print(json.dumps({'cases':7,'lp_calls':0,'plan_sha256':digest(PLAN)}));return
    if args.replay:print(json.dumps(replay(json.loads(args.replay.read_text()))));return
    started=time.monotonic();ready=json.loads(READY.read_text());assert digest(PLAN)==ready['plan_sha256'];plan=json.loads(PLAN.read_text());result=solve(plan,started)
    OUTPUT.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'cases':len(result['records']),'lp_calls':result['lp_calls'],'seconds':result['seconds']}))
if __name__=='__main__':main()
