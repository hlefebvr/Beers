#!/usr/bin/env python3
"""Zero-LP joint price-support caps using other-resource load certificates.

Reuses exact raw data and saved arbitrary other-resource prices. Every row
is independently Fraction-certified. It is not a native root-closure study.
"""
from __future__ import annotations
import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import statistics
import time
import certify_other_resource_density as old_proof

ROOT=Path(__file__).resolve().parents[1]

def digest(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def two_support(cost0,cost1,budget,cap0=Q(1),cap1=Q(1),gain0=Q(1),gain1=Q(1)):
    """Exact two-variable fractional knapsack, with zero-cost support."""
    entries=sorted([(cost0,cap0,gain0),(cost1,cap1,gain1)],key=lambda x:Q(-1) if x[0]==0 else -x[2]/x[0])
    value=Q(0)
    for cost,cap,gain in entries:
        take=cap if cost==0 else min(cap,max(Q(0),budget/cost))
        value+=gain*take; budget-=cost*take
    return value

def coefficients(data,r,prices):
    F=[list(map(Q,row)) for row in data['F']]; b=list(map(Q,data['b'])); prices=list(map(Q,prices))
    assert prices[r]==0 and all(x>=0 for x in prices)
    constant=sum(c*p for c,p in zip(b,prices))
    residual=[max(Q(0),F[r][i]-sum(row[i]*p for row,p in zip(F,prices))) for i in range(len(data['p']))]
    return constant,residual

def certify(data,r,s,Mr,Ms,prices,T):
    p=list(map(Q,data['p']));F=[list(map(Q,row)) for row in data['F']];b=list(map(Q,data['b']))
    assert r!=s and Mr>0 and Ms>0 and T>=1
    constant,residual=coefficients(data,r,prices)
    h=[two_support(F[r][i]*Mr,F[s][i]*Ms,p[i]) for i in range(len(p))]
    outside=[i for i,v in enumerate(h) if v>T]
    upper=constant+sum(residual[i] for i in outside)
    assert upper<b[r]
    rhs=T*Mr*Ms
    represented=float(rhs)
    import math
    if Q(represented)<rhs: represented=math.nextafter(represented,math.inf)
    assert Q(represented)>=rhs
    return {'anchor':r,'other':s,'Mr':str(Mr),'Ms':str(Ms),'T':str(T),
            'prices':list(map(str,prices)),'outside_items':outside,
            'exact_load_upper':str(upper),'exact_load_margin':str(b[r]-upper),
            'publication_coefficients':[float(Ms),float(Mr)],'publication_rhs':represented,
            'publication_rhs_exact':str(Q(represented)),
            'represented_normalized_rhs':float(Q(represented)/(Mr*Ms))}

def choose(data,r,s,Mr,Ms,prices):
    p=list(map(Q,data['p']));F=[list(map(Q,row)) for row in data['F']];b=list(map(Q,data['b']))
    constant,residual=coefficients(data,r,prices)
    h=[two_support(F[r][i]*Mr,F[s][i]*Ms,p[i]) for i in range(len(p))]
    # Entire exact-tie groups leave the strict high-support set together.
    upper=constant+sum(w for w,v in zip(residual,h) if v>1)
    T=Q(1)
    if upper>=b[r]:
        for value in sorted(set(v for v in h if v>1)):
            upper-=sum(w for w,v in zip(residual,h) if v==value)
            T=value
            if upper<b[r]: break
    return certify(data,r,s,Mr,Ms,prices,T)

def full_box_upper(data,caps):
    p=list(map(Q,data['p']));F=[list(map(Q,row)) for row in data['F']];b=list(map(Q,data['b']))
    values=[sum(p)]
    for row,cap,Mr in zip(F,b,caps):
        values.append(cap*Mr+sum(max(Q(0),pp-f*Mr) for pp,f in zip(p,row)))
    return min(values)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source',type=Path,default=ROOT/'results/or810_other_resource_caps/screen.json')
    ap.add_argument('--output',type=Path,default=ROOT/'results/or810_joint_price_caps/screen.json')
    ap.add_argument('--max-pairs-per-case',type=int,default=10)
    ap.add_argument('--seconds',type=float,default=60.)
    ap.add_argument('--replay',type=Path)
    args=ap.parse_args();start=time.monotonic()
    source=json.loads(args.source.read_text())
    if args.replay:
        result=json.loads(args.replay.read_text()); assert result['source_sha256']==digest(args.source)
        lookup={c['instance']:c for c in source['results']}; count=0
        for case in result['cases']:
            c=lookup[case['instance']];caps=[Q(r['selected_cap']) for r in c['rows']]
            assert str(full_box_upper(c['data'],caps))==case['certified_full_box_upper']
            for row in case['rows']:
                cert=row['certificate']
                assert certify(c['data'],cert['anchor'],cert['other'],Q(cert['Mr']),Q(cert['Ms']),list(map(Q,cert['prices'])),Q(cert['T']))==cert
                count+=1
        print(json.dumps({'exact_joint_rows_replayed':count,'lp_calls':0}));return
    planned=[]
    for c in source['results']:
        k=c.get('resources',0)
        pairs=[(r,s) for r in range(k) for s in range(k) if r!=s][:args.max_pairs_per_case]
        planned.append({'instance':c['instance'],'selected_pairs':pairs})
    result={'source':str(args.source),'source_sha256':digest(args.source),'script_sha256':digest(__file__),
            'selection':'first lexical ordered resource-index pairs, at most configured count per case; all15 sourcecases retained',
            'planned':planned,'max_seconds':args.seconds,'lp_calls':0,'native_solves':0,'scope':'ALL follower-optimal KKT, all availability boxes; no leader premise','cases':[]}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.with_suffix('.plan.json').write_text(json.dumps(result,indent=2)+'\n')
    for c,plan in zip(source['results'],planned):
        case={'instance':c['instance'],'resources':c['resources'],'items':c['items'],'rows':[]}
        caps=[Q(r['selected_cap']) for r in c['rows']]
        U=full_box_upper(c['data'],caps);case['certified_full_box_upper']=str(U)
        b=list(map(Q,c['data']['b']))
        for r,s in plan['selected_pairs']:
            if time.monotonic()-start>=args.seconds:
                case['rows'].append({'anchor':r,'other':s,'status':'unattempted budget'});continue
            old=c['rows'][r]['selected_certificate'];assert old is not None
            # Recheck the coordinate certificate used to select arbitrary pi.
            assert old_proof.upper(c['data'],r,Q(old['M']),list(map(Q,old['prices'])))==old
            prices=[Q(0)]*len(caps)
            for j,pi in zip(old['other_rows'],old['prices']): prices[j]=Q(pi)
            cert=choose(c['data'],r,s,caps[r],caps[s],prices)
            pair_support=two_support(b[r],b[s],U,caps[r],caps[s],1/caps[r],1/caps[s])
            row={'certificate':cert,'box_support':2.,'box_plus_certified_full_box_support':str(pair_support),
                 'strict_beyond_box':Q(cert['publication_rhs_exact'])/(caps[r]*caps[s])<2,
                 'strict_beyond_box_plus_full_box_cap':Q(cert['publication_rhs_exact'])/(caps[r]*caps[s])<pair_support}
            case['rows'].append(row)
        result['cases'].append(case)
        print(c['instance'],{'pairs':len(case['rows']),'strict_box':sum(r.get('strict_beyond_box',False) for r in case['rows']),
                            'strict_aggregate':sum(r.get('strict_beyond_box_plus_full_box_cap',False) for r in case['rows'])},flush=True)
    rows=[r for c in result['cases'] for r in c['rows'] if 'certificate' in r]
    T=[r['certificate']['represented_normalized_rhs'] for r in rows]
    result.update({'elapsed_seconds':time.monotonic()-start,'rows':len(rows),
                   'strict_box':sum(r['strict_beyond_box'] for r in rows),
                   'strict_box_plus_certified_full_box_cap':sum(r['strict_beyond_box_plus_full_box_cap'] for r in rows),
                   'normalized_rhs_min':min(T),'normalized_rhs_median':statistics.median(T),'normalized_rhs_max':max(T),
                   'full_native_SD_nonimplication':'not measured; only box plus certified aggregate comparison'})
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('cases','planned')}))

if __name__=='__main__':main()
