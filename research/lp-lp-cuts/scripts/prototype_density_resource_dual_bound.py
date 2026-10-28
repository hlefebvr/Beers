#!/usr/bin/env python3
"""Pure exact rowwise density/capacity dual bound. Zero LPs, no case scans.

Known single-row continuous-knapsack dual-bound machinery; see accompanying
provenance note. This source does not bind or mutate a native solver model.
"""
import argparse
from fractions import Fraction as Q
import hashlib
import json
import math
import os
import re
import time
from pathlib import Path

RESEARCH=Path(__file__).resolve().parents[1]
OUTPUT=RESEARCH/'results/density-resource-dual-bound-analytic.json'
SCOPE='every follower-optimal KKT representation, every unit-box availability; no leader-optimality restriction'

def rational(x):
    if isinstance(x,float):assert math.isfinite(x),'nonfinite datum'
    v=Q(x);assert math.isfinite(float(v)),'unrepresentable datum'
    return v

def object_digest(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def validate(data):
    n=len(data['p']);p=list(map(rational,data['p']));F=[list(map(rational,row)) for row in data['F']];b=list(map(rational,data['b']))
    assert n>0 and len(F)==len(b)==len(data['row_names'])>0
    assert len(set(data['row_names']))==len(F) and len(set(data['item_names']))==len(data['item_names'])==n
    assert all(v>0 for v in p) and all(len(row)==n and all(v>=0 for v in row) for row in F)
    assert all(v>0 for v in b),'positive row RHS required'
    assert data['senses']==['<=']*len(F),'free/equality or wrong-sense row duals refused'
    assert list(map(rational,data['actual_lower']))==[Q(0)]*n,'actual zero follower lower bounds required'
    assert list(map(rational,data['global_upper']))==[Q(1)]*n,'genuine global unit upper bounds required'
    # Other stationarity terms allowed here are precisely the nonnegative
    # canonical upper/gate duals; actual native signs/complementarity need a
    # future raw/built/actual-KKT binder, not an unverified metadata bit.
    return p,F,b

def up(value):
    value=rational(value);out=float(value)
    if Q(out)<value:out=math.nextafter(out,math.inf)
    assert math.isfinite(out) and Q(out)>=value
    return out

def certify(data,row_index,represented_bound):
    p,F,b=validate(data);assert type(row_index) is int and 0<=row_index<len(F)
    M=rational(represented_bound);assert M>=0 and Q(float(M))==M,'bound must be finite nonnegative binary64'
    row=F[row_index];H=[i for i in range(len(p)) if p[i]>M*row[i]]
    capacity=sum(row[i] for i in H);assert capacity<b[row_index],'strict high-profit capacity deficit required'
    return {'data_sha256':object_digest(data),'row_index':row_index,'row_name':data['row_names'][row_index],
            'represented_bound':float(M),'exact_binary64_bound':str(M),'strict_high_items':[data['item_names'][i] for i in H],
            'exact_potential_high_capacity':str(capacity),'exact_row_capacity':str(b[row_index]),
            'exact_strict_capacity_margin':str(b[row_index]-capacity),'scope':SCOPE,
            'premises':'actual y lower0; genuine y<=1; nonnegative resource/gate/upper dual terms; actual row/lower complementarity; no free/equality duals'}

def select(data,row_index):
    p,F,b=validate(data);assert type(row_index) is int and 0<=row_index<len(F)
    row=F[row_index];order=sorted((i for i in range(len(p)) if row[i]>0),key=lambda i:(-p[i]/row[i],data['item_names'][i]))
    cumulative=Q(0);critical=Q(0);chosen=None
    for i in order:
        cumulative+=row[i]
        if cumulative>=b[row_index]:critical=p[i]/row[i];chosen=i;break
    # When all possible row consumption is strictly below b, positive lambda
    # cannot complement a binding resource, so M=0. If total equals b, keep
    # the final density; replacing the >= test by > would be unsound.
    bound=up(critical);certificate=certify(data,row_index,bound)
    return {'ordered_positive_weight_items':[data['item_names'][i] for i in order],
            'exact_critical_density':str(critical),'critical_item':None if chosen is None else data['item_names'][chosen],
            'certificate':certificate}

def outward_screen(data,row_index,bound):
    """Conservative model of a future floating certificate, never its proof.

    Include every item whose exact high-profit test might be true. An
    interval ambiguity includes the item. Upward-enclose load, downward-
    enclose RHS. Refuse equality or uncertainty; never use an epsilon.
    """
    p,F,b=validate(data);M=rational(bound);assert M>=0 and Q(float(M))==M
    possible=[]
    for i,f in enumerate(F[row_index]):
        product=M*f;lo=math.nextafter(float(product),-math.inf)
        assert Q(lo)<=product
        if p[i]>Q(lo):possible.append(i)
    load=0.
    for i in possible:
        exact=Q(load)+F[row_index][i];load=math.nextafter(float(exact),math.inf)
        assert Q(load)>=exact
    rhs=math.nextafter(float(b[row_index]),-math.inf);assert Q(rhs)<=b[row_index]
    return {'possible_high_items':[data['item_names'][i] for i in possible],
            'load_upper_binary_exact':str(Q(load)),'rhs_lower_binary_exact':str(Q(rhs)),
            'accepted':Q(load)<Q(rhs),'note':'conservative interval diagnostic; exact Fraction certificate remains authoritative'}

def safe_outward(data,row,bound):
    try:return outward_screen(data,row,bound)
    except (AssertionError,ValueError,OverflowError) as error:return {'accepted':False,'refusal':repr(error)}

def check_kkt(data,y,lam,upper_dual,lower_dual,actual_upper):
    """Independent exact general LP KKT checker, including negative/free cases.

    Intentionally does not call validate: counterexamples show why each
    packing guard is needed. It performs no optimization.
    """
    p=list(map(Q,data['p']));F=[list(map(Q,row)) for row in data['F']];b=list(map(Q,data['b']));lb=list(map(Q,data['actual_lower']))
    y=list(map(Q,y));lam=list(map(Q,lam));eta=list(map(Q,upper_dual));nu=list(map(Q,lower_dual));a=list(map(Q,actual_upper));n=len(p)
    assert len(y)==len(eta)==len(nu)==len(a)==n and len(lam)==len(F)
    assert all(lo<=yy<=aa and ee>=0 and vv>=0 and ee*(aa-yy)==0 and vv*(yy-lo)==0 for lo,yy,aa,ee,vv in zip(lb,y,a,eta,nu))
    for row,cap,z,sense in zip(F,b,lam,data['senses']):
        load=sum(v*yy for v,yy in zip(row,y))
        if sense=='<=':assert z>=0 and load<=cap and z*(cap-load)==0
        else:assert sense=='=' and load==cap
    assert all(sum(row[i]*z for row,z in zip(F,lam))+eta[i]-nu[i]==p[i] for i in range(n))
    profit=sum(pp*yy for pp,yy in zip(p,y));dual=sum(cap*z for cap,z in zip(b,lam))+sum(aa*ee-lo*vv for aa,ee,lo,vv in zip(a,eta,lb,nu))
    assert profit==dual
    return {'exact_profit':str(profit),'resource_duals':list(map(str,lam)),'exact_dual_objective':str(dual)}

def model(p,F,b,lower=None,upper=None,senses=None):
    n=len(p);return {'p':p,'F':F,'b':b,'actual_lower':[0]*n if lower is None else lower,
                    'global_upper':[1]*n if upper is None else upper,'senses':['<=']*len(F) if senses is None else senses,
                    'item_names':[f'y{i}' for i in range(n)],'row_names':[f'resource{i}' for i in range(len(F))]}

def controls():
    d=model([3,1],[[1,1]],['3/2']);best=select(d,0);assert best['certificate']['represented_bound']==1
    witness=check_kkt(d,[1,'1/2'],[1],[2,0],[0,0],[1,1]);assert Q(witness['exact_profit'])==Q(7,2)
    assert Q(1)<Q(7,2)/Q(3,2)<3
    # Exact high-set tie handling excludes density exactly M; a floating
    # product interval may include it, and must then refuse rather than lie.
    interval=outward_screen(d,0,1.);assert not interval['accepted']
    relaxed=math.nextafter(1.,math.inf);assert outward_screen(d,0,relaxed)['accepted']
    exact_up=select(model([1],[[3]],[1]),0);assert Q(exact_up['certificate']['exact_binary64_bound'])>=Q(1,3)
    # Degenerate capacity equality requires the UPPER density endpoint.
    equal=model([3,1],[[1,1]],[1]);assert select(equal,0)['certificate']['represented_bound']==3
    equality_kkt=check_kkt(equal,[1,0],[3],[0,0],[0,2],[1,1]);assert Q(equality_kkt['resource_duals'][0])>1
    redundant=model([3,1],[[1,1]],[3]);assert select(redundant,0)['certificate']['represented_bound']==0
    total_equal=model([3,1],[[1,1]],[2]);assert select(total_equal,0)['certificate']['represented_bound']==1
    allzero=model([3,1],[[0,0]],[1]);assert select(allzero,0)['certificate']['represented_bound']==0
    zero_item=model([9,3,1],[[0,1,1]],['3/2']);assert select(zero_item,0)['certificate']['represented_bound']==1
    ties=model([2,2,1],[[1,1,1]],['3/2']);assert select(ties,0)['certificate']['represented_bound']==2
    # Honest non-dominance: a second resource can make ideal aggregate caps
    # stronger than this row's density bound. This is a synthetic exact KKT.
    suppressed=model([3,1],[[1,1],[100,100]],['3/2','1/10'])
    suppressed_kkt=check_kkt(suppressed,['1/1000',0],[0,'3/100'],[0,0],[0,2],[1,1])
    assert Q(suppressed_kkt['exact_profit'])/Q(3,2)==Q(1,500)<Q(select(suppressed,0)['certificate']['exact_binary64_bound'])
    # Actual, exact KKT counterexamples for invalid premises.
    zero_rhs=model([1],[[1]],[0]);zero_kkt=check_kkt(zero_rhs,[0],[5],[0],[4],[1])
    lb=model([1],[[1]],['1/2'],lower=['1/2']);lb_kkt=check_kkt(lb,['1/2'],[5],[0],[4],[1])
    nonunit=model([3,1],[[1,1]],['3/2'],upper=[2,2]);nonunit_kkt=check_kkt(nonunit,['3/2',0],[3],[0,0],[0,2],[2,2])
    negative=model([1],[[1],[-1]],['1/2','-1/2']);negative_kkt=check_kkt(negative,['1/2'],[5,4],[0],[0],[1])
    free=model([1],[[1],[1]],['1/2','1/2'],senses=['<=','=']);free_kkt=check_kkt(free,['1/2'],[5,-4],[0],[0],[1])
    refusals=[]
    for name,fn in [('equality_high_capacity',lambda:certify(equal,0,1.)),('zero_rhs',lambda:select(zero_rhs,0)),('actual_positive_lower',lambda:select(lb,0)),('nonunit_upper',lambda:select(nonunit,0)),('negative_other_resource',lambda:select(negative,0)),('free_other_dual',lambda:select(free,0)),('nonfinite_price',lambda:certify(d,0,float('inf'))),('negative_price',lambda:certify(d,0,-1.)),('fraction_not_binary_bound',lambda:certify(d,0,Q(1,3))),('missing_lower_complementarity',lambda:check_kkt(model([1],[[1]],['1/2']),['1/2'],[5],[0],[4],[1])),('missing_row_complementarity',lambda:check_kkt(model([1],[[1]],['1/2']),[0],[5],[0],[4],[1]))]:
        try:fn()
        except (AssertionError,ValueError,OverflowError):refusals.append(name)
        else:raise AssertionError('invalid control accepted: '+name)
    # Named row/RHS mapping and frozen-payload corruption controls.
    m=model([3,1],[[1,1],[1,2]],['3/2',2]);saved=select(m,0)['certificate'];changed=json.loads(json.dumps(m));changed['b'].reverse()
    assert certify(changed,0,1.)!=saved
    changed=json.loads(json.dumps(saved));changed['exact_potential_high_capacity']='0';assert changed!=certify(m,0,1.)
    return {'scope':'standalone synthetic exact controls only; no official case/model scan','lp_calls':0,'native_builds':0,'case_scans':0,
            'positive_example':best,'positive_example_kkt':witness,'full_box_profit':'7/2','full_box_value_over_capacity':'7/3','maximum_item_density':'3',
            'exact_fractional_roundup_example':exact_up,'interval_exact_tie_refusal':interval,'interval_one_ulp_larger_acceptance':outward_screen(d,0,relaxed),
            'degenerate_equality_counterexample':equality_kkt,'zero_rhs_counterexample':zero_kkt,'nonzero_lower_counterexample':lb_kkt,
            'nonunit_upper_counterexample':nonunit_kkt,'negative_resource_counterexample':negative_kkt,'free_dual_counterexample':free_kkt,
            'negative_controls':refusals,'named_rhs_and_payload_mutation_controls':True,'density_weaker_than_ideal_aggregate_cap_counterexample':{'model':suppressed,'kkt':suppressed_kkt,'target_density_bound':'1','ideal_aggregate_implied_price_bound':'1/500'},
            'provenance':'Known single-row continuous-knapsack dual upper bounds; Ioslovich/Gutman2008 Sec2 Thm1 cites Ioslovich/Makarenkov1975; independently proved strict-capacity version here, no novelty claim.'}


SOURCE=RESEARCH/'results/fresh-recourse-diagonal-screen.json'
PLAN=RESEARCH/'results/density-resource-dual-bound-plan.json'
READY=RESEARCH/'results/density-resource-dual-bound-ready.json'
SCAN=RESEARCH/'results/density-resource-dual-bound-screen.json'
CAMPAIGN=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
CAP_DONE=CAMPAIGN/'high7-resource-price-cap-repeat-controller-complete.txt'
CORE_DONE=CAMPAIGN/'core-guidance-row-offset-regression/complete.json'

def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def source_selection():
    source=json.loads(SOURCE.read_text());assert len(source['records'])==7
    selected=[]
    for old in source['records']:
        d=old['data'];assert d['exact_structure_verification']['all_exact_structural_checks_pass']
        converted=model(d['p'],d['F'],d['B']);converted['row_names']=d['resource_names'];converted['item_names']=d['follower_names'];validate(converted)
        selected.append({'instance':old['instance'],'items':d['n'],'resources':len(d['F']),'source_record_sha256':object_digest(old),
                         'canonical_data_sha256':object_digest(d),'resource_row_names':d['resource_names'],'follower_names':d['follower_names'],
                         'gate_partner_names':d['gate_partner_names'],'input_sha256':d['input_hashes']})
    assert len({x['instance'] for x in selected})==7
    return source,selected

def dependencies():
    source=json.loads(SOURCE.read_text());capture=Path(source['capture_folder'])
    scripts=['prototype_density_resource_dual_bound.py','screen_fresh_recourse_diagonal.py','screen_exchange_recourse_affine.py','screen_exchange_recourse_policy.py','prototype_exchange_recourse_affine.py','prototype_exchange_recourse_policy.py','verify_conic_native_census.py','verify_critical_price_exact.py']
    paths=[Path(__file__).parent/x for x in scripts]+[SOURCE,Path(source['census_path']),capture/'COMPLETE.json',capture/'capture-metadata.json',capture/'points.json',RESEARCH/'docs/density_resource_dual_bound.md']
    return {str(p):digest(p) for p in paths}

def make_plan():
    _,selected=source_selection()
    return {'status':'SOURCE ONLY; analytic controls only, no official seven-case scan executed','scope':SCOPE,'selected':selected,
            'source_sha256':dependencies(),'source_path':str(SOURCE),'cases':7,'maximum_raw_case_bindings':7,'lp_calls':0,'solver_builds':0,'solver_threads':1,
            'seconds_per_case_including_binding':10,'seconds_per_lp_call':None,'max_lp_calls':0,
            'gates':[str(CAP_DONE),str(CORE_DONE)],'policy':'one exact density sort per original named follower resource, independently certify represented binary64 bound using strict high-set capacity deficit',
            'comparators':['exact simple profit-box bound sum(p)/b_r','recorded all-followers box producer upper/b_r','recorded all-followers packing producer upper/b_r','maximum positive-weight item density','saved full-box feasible profit/b_r as LOWER on ideal Phi(1)/b_r, never a dual upper'],
            'retain':'all seven cases and every resource, all refusals, weak bounds, zeros, equality/interval ambiguities and failures',
            'reporting_threshold_exact':'1/1000000','novelty':'known rowwise continuous-knapsack dual upper bound; Ioslovich/Gutman2008 Sec2 Thm1 and cited1975 antecedent; not a new cut family',
            'pure_controls':{'negative_controls':len(controls()['negative_controls']),'lp_calls':0,'case_scans':0}}

def validate_gate():
    assert CAP_DONE.exists(),'CAP84 completion required before official seven-case scan'
    assert CORE_DONE.exists(),'full successful resource-core guidance validation required'
    data=json.loads(CORE_DONE.read_text());assert data['status']=='failing control observed; corrected focused and full suites pass; no new timing'
    steps={s['step']:s['exit'] for s in data['steps']}
    assert steps['old-control']!=0 and all(steps[k]==0 for k in ('fixed-control','configure','build','hbs','ordinary','capi'))
    return {str(p):digest(p) for p in (CAP_DONE,CORE_DONE)}

_VERIFIED_PINS={}

def cap_record(instance,arm):
    mode={'box':'0','packing-upper':'1'}[arm]
    folder=CAMPAIGN/'evaluation-worktree/results'/f'lp-high7-resource-price-cap-{arm}-s0-300';path=folder/(instance+'.log')
    text=path.read_text();lines=[line for line in text.splitlines() if line.startswith('[resource-price-cap]')]
    assert len(lines)==1 and ' matched=1 ' in lines[0] and ' added=1 ' in lines[0] and f' mode={mode} ' in lines[0]
    token=re.search(r'\bupper=([^ ]+)',lines[0])[1];upper=float(token);assert math.isfinite(upper) and upper>=0 and 'wall time:' in text
    params=json.loads((folder/'params.json').read_text());assert params['env_knobs']['HBS_RESOURCE_PRICE_CAP_CUT']=='1' and params['env_knobs']['HBS_RESOURCE_PRICE_CAP_MODE']==mode
    assert (params['jobs'],params['solver_threads'],params['time_limit'])==(3,1,300)
    pin=Path(params['solver']).parent;manifest=json.loads((pin/'manifest.json').read_text());key=(str(pin),object_digest(manifest))
    if key not in _VERIFIED_PINS:
        assert all(digest(pin/f)==h for f,h in manifest.items());_VERIFIED_PINS[key]=True
    assert (pin/'highs-bilevel.git-commit').read_text().strip()==params['git_commit']
    return {'path':str(path),'sha256':digest(path),'printed17_upper':token,'exact_binary64_upper':str(Q(upper)),
            'params_sha256':digest(folder/'params.json'),'source_commit':params['git_commit'],'pin':str(pin),'verified_pin_manifest':manifest,
            'scope':'ALL follower optima, all unit-box leaders: Phi(1)<=this upper; not exact Phi(1)'}

def compare_row(selection,p,b,box,packing,full_profit):
    M=Q(selection['certificate']['exact_binary64_bound']);denom=Q(b)
    caps={'exact_profit_box':sum(map(Q,p))/denom,'recorded_box':Q(box['exact_binary64_upper'])/denom,
          'recorded_packing':Q(packing['exact_binary64_upper'])/denom}
    row={'exact_'+name+'_price_upper':str(value) for name,value in caps.items()}
    for name,value in caps.items():
        row['density_minus_'+name]=str(M-value);row['strictly_tighter_than_'+name+'_by_1e_6']=value-M>Q(1,10**6)
    row['full_box_feasible_profit_over_capacity']=str(full_profit/denom)
    row['density_below_feasible_profit_over_capacity']=M<full_profit/denom
    row['proves_density_below_ideal_full_box_aggregate_price_cap']=M<full_profit/denom
    row['full_box_lower_scope']='feasible q gives LOWER on ideal Phi(1)/b_r, not a price upper bound'
    return row

def scan(plan,started):
    gates=validate_gate();assert all(digest(p)==h for p,h in plan['source_sha256'].items())
    source,selected=source_selection();assert selected==plan['selected']
    for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
    output={**plan,'status':'complete; all seven outcomes and all resources retained','plan_sha256':digest(PLAN),'gate_sha256':gates,'records':[]}
    for i,(old,item) in enumerate(zip(source['records'],selected)):
        start=started if i==0 else time.monotonic();record={'instance':item['instance'],'resources':[]};output['records'].append(record)
        try:
            import screen_fresh_recourse_diagonal as fresh
            import screen_exchange_recourse_policy as floors
            assert digest(source['census_path'])==source['census_sha256']
            census=json.loads(Path(source['census_path']).read_text());raw=next(r for r in census['records'] if r['instance']==item['instance'])
            data,_,binding=fresh.bind(floors.load(raw),old['saved_private_point']);assert data==old['data']
            record['raw_binding']=binding
            # Bind exact original numbers to the binary coefficients a native
            # bound would target. Refuse any raw/binary mismatch rather than
            # claiming this source-only proof already validates native delivery.
            assert all(Q(float(Q(x)))==Q(x) for row in data['F'] for x in row)
            assert all(Q(float(Q(x)))==Q(x) for x in data['p']+data['B'])
            d=model(data['p'],data['F'],data['B']);d['row_names']=data['resource_names'];d['item_names']=data['follower_names']
            record['canonical_model']=d;record['caps']={arm:cap_record(item['instance'],arm) for arm in ('box','packing-upper')}
            q=list(map(Q,old['diagonal']['proof']['q']));assert len(q)==data['n'] and all(0<=x<=1 for x in q)
            assert all(sum(Q(v)*x for v,x in zip(row,q))<=Q(b) for row,b in zip(data['F'],data['B']))
            full_profit=sum(Q(v)*x for v,x in zip(data['p'],q));record['full_box_feasible_q']=list(map(str,q));record['full_box_feasible_profit']=str(full_profit)
            for r in range(len(d['F'])):
                rr={'row_index':r,'row_name':d['row_names'][r]};record['resources'].append(rr)
                if time.monotonic()-start>=10:rr['status']='unattempted; case allowance exhausted';continue
                try:
                    selection=select(d,r);rr['selection']=selection;rr['comparison']=compare_row(selection,d['p'],d['b'][r],record['caps']['box'],record['caps']['packing-upper'],full_profit)
                    densities=[Q(pp)/Q(ff) for pp,ff in zip(d['p'],d['F'][r]) if Q(ff)>0]
                    rr['exact_maximum_item_density']=str(max(densities)) if densities else '0'
                    rr['outward_interval_diagnostic']=safe_outward(d,r,selection['certificate']['represented_bound'])
                    rr['status']='exact certificate; native integration not attempted'
                except Exception as error:rr['status']='row certificate refusal';rr['error']=repr(error)
            record['status']='all resources retained'
        except Exception as error:
            record['status']='raw/input/comparator refusal';record['error']=repr(error)
            if not record['resources']:record['resources']=[{'row_index':i,'row_name':n,'status':'unattempted due to case refusal'} for i,n in enumerate(item['resource_row_names'])]
        record['seconds']=time.monotonic()-start;record['over_ten_seconds']=record['seconds']>10
    output['seconds']=time.monotonic()-started;output['summary']=scan_summary(output)
    return output

def scan_summary(screen):
    rows=[r for c in screen['records'] for r in c['resources']];valid=[r for r in rows if 'comparison' in r]
    return {'cases':len(screen['records']),'resource_rows':len(rows),'exact_certified_rows':len(valid),'refused_or_unattempted_rows':len(rows)-len(valid),'lp_calls':0,
            'strictly_tighter_than_recorded_packing_by_1e_6':sum(r['comparison']['strictly_tighter_than_recorded_packing_by_1e_6'] for r in valid),
            'strictly_tighter_than_recorded_box_by_1e_6':sum(r['comparison']['strictly_tighter_than_recorded_box_by_1e_6'] for r in valid),
            'below_ideal_full_box_cap_proved_via_feasible_q':sum(r['comparison']['proves_density_below_ideal_full_box_aggregate_price_cap'] for r in valid),
            'interval_diagnostic_acceptances':sum(r['outward_interval_diagnostic']['accepted'] for r in valid)}

def replay_scan(screen):
    assert digest(PLAN)==screen['plan_sha256'] and all(digest(p)==h for p,h in screen['source_sha256'].items())
    source,selected=source_selection();assert selected==screen['selected'];replayed=0
    for old,item,record in zip(source['records'],selected,screen['records']):
        assert record['instance']==item['instance'] and len(record['resources'])==item['resources']
        if 'canonical_model' not in record or 'caps' not in record or 'full_box_feasible_profit' not in record:continue
        d=record['canonical_model'];validate(d)
        assert d['F']==old['data']['F'] and d['p']==old['data']['p'] and d['b']==old['data']['B']
        assert d['row_names']==item['resource_row_names'] and d['item_names']==item['follower_names']
        assert all(cap_record(item['instance'],arm)==saved for arm,saved in record['caps'].items())
        q=list(map(Q,record['full_box_feasible_q']));assert all(0<=x<=1 for x in q)
        assert all(sum(Q(v)*x for v,x in zip(row,q))<=Q(b) for row,b in zip(d['F'],d['b']))
        full=sum(Q(v)*x for v,x in zip(d['p'],q));assert full==Q(record['full_box_feasible_profit'])
        for rr in record['resources']:
            if 'selection' not in rr:continue
            r=rr['row_index'];assert select(d,r)==rr['selection']
            assert compare_row(rr['selection'],d['p'],d['b'][r],record['caps']['box'],record['caps']['packing-upper'],full)==rr['comparison']
            assert safe_outward(d,r,rr['selection']['certificate']['represented_bound'])==rr['outward_interval_diagnostic'];replayed+=1
    assert scan_summary(screen)==screen['summary']
    return {'cases':7,'exact_resource_bounds_replayed':replayed,'lp_calls':0}

def main():
    ap=argparse.ArgumentParser(description=__doc__);mode=ap.add_mutually_exclusive_group(required=True)
    mode.add_argument('--self-test',action='store_true');mode.add_argument('--prepare-only',action='store_true');mode.add_argument('--scan',action='store_true');mode.add_argument('--replay',type=Path)
    ap.add_argument('--output',type=Path);args=ap.parse_args()
    if args.self_test:
        result=controls();result['source_sha256']=digest(__file__)
        if args.output:args.output.write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps({'lp_calls':0,'case_scans':0,'negative_controls':len(result['negative_controls']),'density_bound':result['positive_example']['certificate']['represented_bound'],'all_exact_controls':'pass'}));return
    if args.prepare_only:
        plan=make_plan();PLAN.write_text(json.dumps(plan,indent=2)+'\n');READY.write_text(json.dumps({'status':'source-only ready; official zero-LP seven-case scan requires both success gates','plan_path':str(PLAN),'plan_sha256':digest(PLAN),'source_sha256':plan['source_sha256'],'lp_calls':0},indent=2)+'\n');print(json.dumps({'cases':7,'lp_calls':0,'raw_case_scans':0,'plan_sha256':digest(PLAN)}));return
    if args.replay:print(json.dumps(replay_scan(json.loads(args.replay.read_text()))));return
    started=time.monotonic();ready=json.loads(READY.read_text());assert digest(PLAN)==ready['plan_sha256'];result=scan(json.loads(PLAN.read_text()),started)
    (args.output or SCAN).write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result['summary']))
if __name__=='__main__':main()
