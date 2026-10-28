#!/usr/bin/env python3
"""Exact synthetic price-cover pairs and a gated zero-LP seven-case scan.

No native solve, numerical LP, build or CGLP appears in this source. All
actual scans require explicit invocation after the preceding density screen.
"""
from fractions import Fraction as Q
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import time
import prototype_density_resource_dual_bound as density

RESEARCH=Path(__file__).resolve().parents[1]
CAMPAIGN=density.CAMPAIGN
PLAN=RESEARCH/'results/resource-price-cover-pairs-plan.json'
READY=RESEARCH/'results/resource-price-cover-pairs-ready.json'
ANALYTIC=RESEARCH/'results/resource-price-cover-pairs-analytic.json'
OUTPUT=RESEARCH/'results/resource-price-cover-pairs-screen.json'
DENSITY_SCREEN=RESEARCH/'results/density-resource-dual-bound-screen.json'
DENSITY_COMPLETE=CAMPAIGN/'density-resource-bound-controller/complete.json'
SCOPE='ALL follower-optimal KKT representations, every unit-box availability; no leader-optimality premise'

def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def objsha(x):return density.object_digest(x)
def rationals(x):return list(map(density.rational,x))

def knapsack_support(d,h,capacity,M):
    """Exact bounded fractional knapsack, with independent primal/dual proof."""
    d,h,M=map(rationals,(d,h,M));cap=density.rational(capacity);n=len(d)
    assert len(h)==len(M)==n and cap>=0 and all(v>=0 for v in d+h+M)
    z=[Q(0)]*n;remaining=cap
    for j in range(n):
        if h[j]==0:z[j]=M[j]
    order=sorted((j for j in range(n) if h[j]>0),key=lambda j:(-d[j]/h[j],j))
    tau=Q(0)
    for j in order:
        take=min(M[j],remaining/h[j]);z[j]=take;remaining-=h[j]*take
        if take<M[j]:tau=d[j]/h[j];break
    # At a degenerate full-item boundary choose the next ratio; either dual
    # endpoint supports the same optimum. If everything fits, tau=0.
    primal=sum(v*x for v,x in zip(d,z))
    dual=cap*tau+sum(m*max(Q(0),v-tau*w) for m,v,w in zip(M,d,h))
    assert all(0<=x<=m for x,m in zip(z,M)) and sum(w*x for w,x in zip(h,z))<=cap and primal==dual
    return {'exact_support':str(primal),'primal':list(map(str,z)),'capacity_price':str(tau),
            'exact_dual_support':str(dual),'exact_remaining_capacity':str(remaining)}

def pair_certificate(data,M,r,s,Ts):
    p,F,b=density.validate(data);M=rationals(M);assert len(M)==len(F)
    assert type(r) is int and type(s) is int and 0<=r<len(F) and 0<=s<len(F) and r!=s
    Mr,Ms=M[r],M[s];T=density.rational(Ts)
    assert Mr>0 and Ms>0 and T>=Ms and Q(float(T))==T,'positive anchor/other bounds and represented Ts>=Ms required'
    # No unverified arbitrary box can enter the face branch.
    for row in (r,s):density.certify(data,row,M[row])
    J=[i for i in range(len(p)) if F[r][i]*Mr>=p[i] and F[s][i]*T>=p[i]]
    outside=sum(F[r][i] for i in range(len(p)) if i not in J)
    assert outside<b[r],'strict outside-J capacity deficit required'
    rhs=Mr*T;rhs_up=density.up(rhs)
    return {'data_sha256':objsha(data),'anchor':r,'other':s,'anchor_name':data['row_names'][r],'other_name':data['row_names'][s],
            'exact_Mr':str(Mr),'exact_Ms':str(Ms),'Ts':float(T),'exact_Ts_binary64':str(T),
            'J':[data['item_names'][i] for i in J],'exact_outside_capacity':str(outside),'exact_capacity_margin':str(b[r]-outside),
            'exact_normalized_coefficients':[str(1/Mr),str(1/T)],'exact_normalized_upper':'1',
            'unscaled_represented_coefficients':[float(T),float(Mr)],'exact_unscaled_upper':str(rhs),'unscaled_upper_up':rhs_up,
            'exact_unscaled_upper_binary64':str(Q(rhs_up)),'scope':SCOPE,
            'argument':'lambda_r=0 uses lambda_s<=Ms<=Ts; lambda_r>0 forces positive y_i in J; nu_i=0 and nonnegative stationarity imply lambda_r/Mr+lambda_s/Ts<=1'}

def select_pair(data,M,r,s):
    p,F,b=density.validate(data);M=rationals(M)
    assert r!=s and M[r]>0 and M[s]>0,'zero anchors/other boxes have no box strengthening'
    Mr,Ms=M[r],M[s]
    candidates=sorted({p[i]/F[s][i] for i in range(len(p)) if F[r][i]*Mr>=p[i] and F[s][i]>0})
    chosen=None
    for threshold in sorted({Ms}|{max(Ms,v) for v in candidates}):
        J=[i for i in range(len(p)) if F[r][i]*Mr>=p[i] and F[s][i]*threshold>=p[i]]
        outside=sum(F[r][i] for i in range(len(p)) if i not in J)
        if outside<b[r]:chosen=threshold;break
    assert chosen is not None,'insufficient eligible anchor consumption for every finite Ts'
    Ts=density.up(chosen);cert=pair_certificate(data,M,r,s,Ts)
    return {'exact_minimum_threshold':str(chosen),'candidate_rule':'least threshold>=Ms from exact other-resource item densities, whole equal-density groups; round up then independently recertify',
            'certificate':cert}

def assess(cert,b,U,lambda_point=None):
    r,s=cert['anchor'],cert['other'];Mr=Q(cert['exact_Mr']);Ms=Q(cert['exact_Ms']);T=Q(cert['exact_Ts_binary64']);U=Q(U)
    support=knapsack_support([1/Mr,1/T],[b[r],b[s]],U,[Mr,Ms]);value=Q(support['exact_support'])
    unscaled=knapsack_support([T,Mr],[b[r],b[s]],U,[Mr,Ms]);published_upper=Q(cert['exact_unscaled_upper_binary64'])
    out={'exact_box_maximum':str(1+Ms/T),'strict_box_strengthening':Ms>0,
         'box_plus_aggregate_support':support,'exact_box_plus_aggregate_maximum':str(value),
         'strictly_beyond_box_plus_aggregate':value>1,'strictly_beyond_box_plus_aggregate_by_1e_6':value-1>Q(1,10**6),
         'represented_unscaled_box_plus_aggregate_support':unscaled,
         'represented_row_strictly_beyond_box_plus_aggregate':Q(unscaled['exact_support'])>published_upper,
         'comparison_scope':'exact maximum over all density boxes and b*lambda<=U; other resource prices zero realizes this two-variable support'}
    if lambda_point is not None:
        lam=rationals(lambda_point);lhs=lam[r]/Mr+lam[s]/T;unscaled_lhs=T*lam[r]+Mr*lam[s]
        out['private_first_point']={'exact_pair_lhs':str(lhs),'exact_pair_violation':str(lhs-1),'violated_by_1e_6':lhs-1>Q(1,10**6),
             'exact_unscaled_lhs':str(unscaled_lhs),'exact_unscaled_violation':str(unscaled_lhs-published_upper),
             'pair_box_feasible':0<=lam[r]<=Mr and 0<=lam[s]<=Ms,
             'aggregate_cap_feasible':all(z>=0 for z in lam) and sum(Q(bb)*z for bb,z in zip(b,lam))<=U,
             'scope':'stored DECLARED PRIVATE BUILD+SD first point, no new capture/main-root/runtime implication'}
    return out

def toy_native_ef_witness():
    """Exact lift for stated raw unit boxes; does not claim facade equivalence."""
    F=[[Q(1),Q(1,2)],[Q(1),Q(1,4)]];b=[Q(1),Q(3,4)];p=[Q(1),Q(1)]
    x=[Q(3,8),Q(1,2)];y=[Q(5,8),Q(1,2)];lam=[Q(5,8)]*2;eta=[Q(0),Q(17,32)];nu=[Q(1,4),Q(0)];z=[Q(0),Q(1,2)]
    assert all(0<=xx<=1 and 0<=yy<=1-xx for xx,yy in zip(x,y)) and sum(x)<=1
    slack=[bb-sum(f*yy for f,yy in zip(row,y)) for row,bb in zip(F,b)];assert all(v>=0 for v in slack)
    assert all(sum(row[i]*ll for row,ll in zip(F,lam))+eta[i]-nu[i]==p[i] for i in range(2))
    assert all(0<=v<=1 for v in lam+eta) and all(0<=v<=2 for v in nu)
    assert sum(bb*ll for bb,ll in zip(b,lam))<=Q(3,2)
    # Individual convex hull of every complementarity pair, using resource
    # price box1, gate price box1, lower-dual box2, original follower box1.
    assert all(ll+ss/bb<=1 for ll,ss,bb in zip(lam,slack,b))
    assert all(ee+(1-xx-yy)<=1 for ee,xx,yy in zip(eta,x,y))
    assert all(vv/2+yy<=1 for vv,yy in zip(nu,y))
    # Full ordinary McCormick x_i*eta_i boxes [0,1]^2, plus BOTH
    # complementarity-substituted envelope sides for eta_i*(1-y_i).
    for xx,yy,ee,zz in zip(x,y,eta,z):
        assert max(Q(0),xx+ee-1)<=zz<=min(xx,ee)
        assert max(Q(0),ee-yy)<=zz<=min(ee,1-yy)
    profit=sum(pp*yy for pp,yy in zip(p,y));base=profit-sum(bb*ll for bb,ll in zip(b,lam))-sum(eta)
    assert base+sum(z)==0 # native lin_sd >=0, here equality
    # Per-link native OE1,OE2,C1,C2 upper facets are z<=eta,x,eta,1-y.
    facet_margins=[[ee-zz,xx-zz,ee-zz,1-yy-zz] for xx,yy,ee,zz in zip(x,y,eta,z)]
    assert all(v>=0 for row in facet_margins for v in row)
    assert all(base+sum(row[f]+zz for row,zz in zip(facet_margins,z))>=0 for f in range(4))
    assert sum(lam)==Q(5,4)>1
    return {'p':list(map(str,p)),'F':[list(map(str,row)) for row in F],'b':list(map(str,b)),
        'x':list(map(str,x)),'y':list(map(str,y)),'lambda':list(map(str,lam)),'gate_eta':list(map(str,eta)),
        'lower_nu':list(map(str,nu)),'sd_z':list(map(str,z)),'resource_slacks':list(map(str,slack)),
        'exact_profit':str(profit),'exact_aggregate_activity':str(sum(bb*ll for bb,ll in zip(b,lam))),
        'exact_native_lin_sd_activity':str(base+sum(z)),'native_OE1_OE2_C1_C2_slacks':[[str(v) for v in row] for row in facet_margins],
        'exact_price_pair_violation':str(sum(lam)-1),'scope':'specified raw-box KKT LP plus all pairwise complementarity hulls and FULL native SD EF families; not a current presolved/facade/native-capture assertion'}

def self_test():
    data=density.model([1,1],[[1,'1/2'],[1,'1/4']],[1,'3/4']);M=[1.,1.]
    chosen=select_pair(data,M,0,1);assert chosen['certificate']['J']==['y0'] and chosen['certificate']['Ts']==1.
    full=density.check_kkt(data,['1/2',1],[1,0],[0,'1/2'],[0,0],[1,1]);assert Q(full['exact_profit'])==Q(3,2)
    cert=chosen['certificate'];comparison=assess(cert,data['b'],Q(3,2),[Q(5,8)]*2)
    assert comparison['strictly_beyond_box_plus_aggregate'] and Q(comparison['exact_box_plus_aggregate_maximum'])==Q(7,4)
    enlarged=pair_certificate(data,M,0,1,1.5);assert set(cert['J'])<=set(enlarged['J'])
    assert assess(enlarged,data['b'],Q(1,2))['strictly_beyond_box_plus_aggregate'] is False
    threshold_model=density.model([1,1],[[1,'1/2'],['1/2',1]],[1,1])
    threshold_pair=select_pair(threshold_model,[1,1],0,1)
    assert threshold_pair['certificate']['Ts']==2. and Q(assess(threshold_pair['certificate'],threshold_model['b'],Q(4,3))['exact_box_plus_aggregate_maximum'])==Q(7,6)
    threshold_opt=density.check_kkt(threshold_model,['2/3','2/3'],['2/3','2/3'],[0,0],[0,0],[1,1])
    assert Q(threshold_opt['exact_profit'])==Q(4,3)
    # General capacity cover fails at equality: y0=0,y1=1 with resource
    # lambda1 has F[:,item0]*lambda>p0; outside-J capacity equals b.
    equality=density.model(['1/2',1],[[1,1]],[1]);equality_kkt=density.check_kkt(equality,[0,1],[1],[0,0],['1/2',0],[1,1])
    impossible=density.model([1,1],[[1,'1/2'],[0,1]],[1,'1/2'])
    bad=[]
    for name,fn in [('Ts_below_Ms',lambda:pair_certificate(data,M,0,1,.5)),('zero_anchor',lambda:pair_certificate(data,[0,1],0,1,1.)),
       ('same_row',lambda:pair_certificate(data,M,0,0,1.)),('infinite_Ts',lambda:pair_certificate(data,M,0,1,float('inf'))),
       ('unverified_box',lambda:pair_certificate(data,[.5,1],0,1,1.)),('insufficient_eligible_consumption',lambda:select_pair(impossible,[1,1],0,1))]:
        try:fn()
        except (AssertionError,ValueError,OverflowError):bad.append(name)
        else:raise AssertionError(name+' accepted')
    # A zero-resource coefficient is free in the support oracle, not dropped.
    assert Q(knapsack_support([1,2],[0,1],1,[3,2])['exact_support'])==5
    assert Q(knapsack_support([1,1],[1,1],0,[1,1])['exact_support'])==0
    return {'lp_calls':0,'official_case_scans':0,'native_builds':0,'positive_model':data,'density_boxes':M,
        'pair':chosen,'exact_full_box_profit_certificate':full,'strictness_comparison':comparison,
        'native_sd_ef_nonimplication_witness':toy_native_ef_witness(),'larger_Ts_certificate':enlarged,'larger_Ts_necessary_positive_control':{'model':threshold_model,'pair':threshold_pair,'exact_full_box_certificate':threshold_opt},
        'aggregate_already_implies_control':assess(enlarged,data['b'],Q(1,2)),
        'cover_equality_counterexample':equality_kkt,'negative_controls':bad,
        'novelty':'known disjunctive convexification and KKT implication; no novelty claim or prior-literature exclusion'}

def dependencies():
    paths=[Path(__file__),RESEARCH/'docs/resource_price_cover_pairs.md',density.SOURCE,density.PLAN,density.READY,Path(density.__file__),
           RESEARCH/'scripts/capture_private_native_first.cpp',RESEARCH/'scripts/run_private_native_first_capture.py',RESEARCH.parents[1]/'highs/mip/HighsSdRootAggregate.cpp']
    previous=json.loads(density.READY.read_text())['source_sha256'];return {**previous,**{str(p):digest(p) for p in paths}}

def make_plan():
    _,selected=density.source_selection()
    return {'status':'SOURCE ONLY; no official scan run','scope':SCOPE,'cases':7,'selected':selected,'source_sha256':dependencies(),
       'previous_density_screen':str(DENSITY_SCREEN),'previous_density_controller_complete':str(DENSITY_COMPLETE),
       'pair_rule':'ALL ordered distinct resource pairs, positive represented density boxes, minimum exact Ts>=Ms at whole item-density threshold groups; exact recertification',
       'case_seconds':10,'lp_calls':0,'solver_builds':0,'solver_threads':1,'raw_model_rebindings':0,
       'point_rule':'all old first captured resource prices, hash-bound named original KKT mapping; guidance only',
       'retain':'every pair including zero, refusal, aggregate-implied, box-strong, private-point miss; no outcome-based pair selection',
       'comparator':'exact two-variable fractional knapsack support over density boxes plus actual recorded ALL-follower U cap; other prices zero',
       'reporting_threshold_exact':'1/1000000','gates':[str(density.CAP_DONE),str(density.CORE_DONE),str(DENSITY_COMPLETE)],
       'execution':'only explicit root queue/invocation after successful density scan; no background auto-execution',
       'pure_controls':{'lp_calls':0,'native_ef_lift_verified':True,'negative_controls':len(self_test()['negative_controls'])}}

def resource_prices(old):
    point=old['saved_private_point'];data=old['data'];names=point['original_kkt_col_names'];values=point['original_kkt_point'];n=data['n'];leader_rows=len(point['raw_leader_capacities'])
    assert len(names)==len(values)==point['original_kkt_columns'] and len(set(names))==len(names)
    assert point['capture_metadata']['cpp_source_sha256']==digest(RESEARCH/'scripts/capture_private_native_first.cpp')
    assert point['profile']=='DECLARED PRIVATE BUILD+SD PROFILE; NOT untouched facade equivalence' and point['exact_native_stage']
    assert data['F']==[[str(Q(v)) for v in row] for row in point['raw_resource_matrix']] and data['B']==[str(Q(v)) for v in point['raw_resource_capacities']]
    rows=point['raw_resource_follower_rows'];assert len(rows)==len(data['F'])==len(set(rows))
    result=[];mapping=[]
    for r,local in enumerate(rows):
        column=2*n+local;expected=f'lambda_{leader_rows+local}'
        assert names[column]==expected and math.isfinite(float(values[column]))
        result.append(Q(values[column]));mapping.append({'resource_name':data['resource_names'][r],'original_local_follower_row':local,'original_kkt_column':column,'original_kkt_column_name':expected})
    return result,mapping

def validate_gate():
    gates=density.validate_gate();assert DENSITY_COMPLETE.exists(),'successful earlier density scan/replay required; root must explicitly queue this scan'
    complete=json.loads(DENSITY_COMPLETE.read_text());assert all(s['exit']==0 for s in complete['steps']) and {s['step'] for s in complete['steps']}=={'scan','replay'}
    assert Path(complete['result'])==DENSITY_SCREEN and digest(DENSITY_SCREEN)==complete['sha256']
    return {**gates,str(DENSITY_COMPLETE):digest(DENSITY_COMPLETE),str(DENSITY_SCREEN):digest(DENSITY_SCREEN)}

def summarize(result):
    pairs=[p for r in result['records'] for p in r['pairs']];valid=[p for p in pairs if 'comparison' in p]
    return {'cases':len(result['records']),'ordered_pairs':len(pairs),'certified_pairs':len(valid),'refused_or_unattempted':len(pairs)-len(valid),
       'strict_box_strengthening':sum(p['comparison']['strict_box_strengthening'] for p in valid),
       'strict_beyond_box_plus_aggregate':sum(p['comparison']['strictly_beyond_box_plus_aggregate'] for p in valid),
       'strict_beyond_box_plus_aggregate_by_1e_6':sum(p['comparison']['strictly_beyond_box_plus_aggregate_by_1e_6'] for p in valid),
       'already_implied_by_box_plus_aggregate':sum(not p['comparison']['strictly_beyond_box_plus_aggregate'] for p in valid),
       'old_private_first_point_violations_by_1e_6':sum(p['comparison']['private_first_point']['violated_by_1e_6'] for p in valid),
       'old_point_violations_while_ALL_density_boxes_and_aggregate_hold':sum(p['comparison']['private_first_point']['violated_by_1e_6'] and r.get('private_point_all_density_boxes_feasible',False) and p['comparison']['private_first_point']['aggregate_cap_feasible'] for r in result['records'] for p in r['pairs'] if 'comparison' in p),
       'old_point_violations_while_pair_boxes_and_full_aggregate_hold':sum(p['comparison']['private_first_point']['violated_by_1e_6'] and p['comparison']['private_first_point']['pair_box_feasible'] and p['comparison']['private_first_point']['aggregate_cap_feasible'] for p in valid),'lp_calls':0}

def scan(plan,started):
    gates=validate_gate();assert all(digest(p)==h for p,h in plan['source_sha256'].items())
    source,selected=density.source_selection();assert selected==plan['selected'];prior=json.loads(DENSITY_SCREEN.read_text());density.replay_scan(prior)
    prior_by={r['instance']:r for r in prior['records']};result={**plan,'status':'complete; every ordered pair retained','plan_sha256':digest(PLAN),'gate_sha256':gates,'records':[]}
    for k,(old,item) in enumerate(zip(source['records'],selected)):
        start=started if k==0 else time.monotonic();m=item['resources'];record={'instance':item['instance'],'pairs':[]};result['records'].append(record)
        try:
            before=prior_by[item['instance']];data=before['canonical_model'];assert data['F']==old['data']['F'] and data['p']==old['data']['p'] and data['b']==old['data']['B']
            M=[]
            for r,row in enumerate(before['resources']):
                assert row['row_index']==r and row['row_name']==data['row_names'][r]
                c=row['selection']['certificate'];assert density.certify(data,r,c['represented_bound'])==c;M.append(Q(c['exact_binary64_bound']))
            assert len(M)==m;lam,mapping=resource_prices(old);U=before['caps']['packing-upper']['exact_binary64_upper']
            record.update({'model':data,'density_boxes':list(map(str,M)),'recorded_all_follower_cap':before['caps']['packing-upper'],
                 'captured_resource_prices':list(map(str,lam)),'resource_price_mapping':mapping,
                 'private_point_all_density_boxes_feasible':all(0<=v<=M[r] for r,v in enumerate(lam)),
                 'private_point_max_negative_price':str(max([Q(0)]+[-v for v in lam]))})
            for r in range(m):
                for s in range(m):
                    if r==s:continue
                    pair={'anchor':r,'other':s};record['pairs'].append(pair)
                    if time.monotonic()-start>=10:pair['status']='unattempted; case allowance exhausted';continue
                    try:
                        chosen=select_pair(data,M,r,s);pair['selection']=chosen;pair['comparison']=assess(chosen['certificate'],data['b'],U,lam)
                        pair['status']='certified; no native delivery or runtime claim'
                    except Exception as error:pair['status']='pair refusal';pair['error']=repr(error)
            record['status']='all ordered pairs retained'
        except Exception as error:
            record['status']='density/input/price-map refusal';record['error']=repr(error)
            record['pairs']=[{'anchor':r,'other':s,'status':'unattempted due to case refusal'} for r in range(m) for s in range(m) if r!=s]
        record['seconds']=time.monotonic()-start;record['over_ten_seconds']=record['seconds']>10
    result['seconds']=time.monotonic()-started;result['summary']=summarize(result);return result

def replay(result):
    assert digest(PLAN)==result['plan_sha256'] and all(digest(p)==h for p,h in result['source_sha256'].items())
    assert all(digest(p)==h for p,h in result['gate_sha256'].items())
    prior=json.loads(DENSITY_SCREEN.read_text());density.replay_scan(prior);prior_by={r['instance']:r for r in prior['records']}
    source,selected=density.source_selection();assert selected==result['selected'];assert [r['instance'] for r in result['records']]==[r['instance'] for r in selected]
    old_by={r['instance']:r for r in source['records']};checked=0
    for r in result['records']:
        m=next(x['resources'] for x in selected if x['instance']==r['instance'])
        assert {(p['anchor'],p['other']) for p in r['pairs']}=={(a,b) for a in range(m) for b in range(m) if a!=b} and len(r['pairs'])==m*(m-1)
        if 'model' not in r:continue
        previous=prior_by[r['instance']];assert r['model']==previous['canonical_model']
        assert r['recorded_all_follower_cap']==density.cap_record(r['instance'],'packing-upper')
        assert r['density_boxes']==[x['selection']['certificate']['exact_binary64_bound'] for x in previous['resources']]
        lam,mapping=resource_prices(old_by[r['instance']]);assert list(map(str,lam))==r['captured_resource_prices'] and mapping==r['resource_price_mapping']
        assert all(0<=v<=Q(r['density_boxes'][i]) for i,v in enumerate(lam))==r['private_point_all_density_boxes_feasible']
        for pair in r['pairs']:
            if 'comparison' not in pair:continue
            chosen=select_pair(r['model'],r['density_boxes'],pair['anchor'],pair['other']);assert chosen==pair['selection']
            assert assess(chosen['certificate'],r['model']['b'],r['recorded_all_follower_cap']['exact_binary64_upper'],lam)==pair['comparison'];checked+=1
    assert summarize(result)==result['summary'];return {'cases':len(result['records']),'exact_pair_certificates_replayed':checked,'lp_calls':0}

def main():
    ap=argparse.ArgumentParser(description=__doc__);mode=ap.add_mutually_exclusive_group(required=True)
    mode.add_argument('--self-test',action='store_true');mode.add_argument('--prepare-only',action='store_true');mode.add_argument('--scan',action='store_true');mode.add_argument('--replay',type=Path)
    args=ap.parse_args()
    if args.self_test:
        out=self_test();out['source_sha256']=digest(__file__);ANALYTIC.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'lp_calls':0,'official_case_scans':0,'negative_controls':len(out['negative_controls']),'native_ef_lift':'exactly verified','pair_violation':'1/4'}));return
    if args.prepare_only:
        out=make_plan();PLAN.write_text(json.dumps(out,indent=2)+'\n');READY.write_text(json.dumps({'status':'source-only; root explicit queue after density success','plan_sha256':digest(PLAN),'plan_path':str(PLAN),'source_sha256':out['source_sha256'],'lp_calls':0},indent=2)+'\n');print(json.dumps({'cases':7,'lp_calls':0,'official_case_scans':0,'plan_sha256':digest(PLAN)}));return
    if args.replay:print(json.dumps(replay(json.loads(args.replay.read_text()))));return
    started=time.monotonic();ready=json.loads(READY.read_text());assert digest(PLAN)==ready['plan_sha256'];out=scan(json.loads(PLAN.read_text()),started)
    OUTPUT.write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out['summary']))
if __name__=='__main__':main()
