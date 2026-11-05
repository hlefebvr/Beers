#!/usr/bin/env python3
"""Exact density-threshold mass-cut screen of every archived first LP point.

No numerical optimizer or native solver is imported or called. Finite binary64
points are guidance only. The rows use an independently certified global cap.
"""
from __future__ import annotations
import argparse
from fractions import Fraction as Q
import json
import math
from pathlib import Path
from audit_or810_local_density_candidates import ROOT, bind_raw, critical_cap, sha


def up(value):
    result = float(value)
    if Q(result) < value:
        result = math.nextafter(result, math.inf)
    assert math.isfinite(result) and Q(result) >= value
    return Q(result)


def power_two_up(value):
    if value == 0:
        return Q(0)
    exponent = math.frexp(float(value))[1] - 1
    result = Q(2) ** exponent
    if result < value:
        result *= 2
    assert result >= value and Q(float(result)) == result
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--captures', type=Path, default=ROOT/'results/or810_subset_mixed_native')
    parser.add_argument('--inputs', type=Path, default=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023/instances-or810'))
    parser.add_argument('--output', type=Path, default=ROOT/'results/or810_density_mass_screen.json')
    args = parser.parse_args()
    freeze_path = args.captures/'freeze.json'
    freeze = json.loads(freeze_path.read_text())
    records = []
    source_hashes = {str(freeze_path.relative_to(ROOT)):sha(freeze_path)}
    counts = {'points':0,'resource_point_pairs':0,'exact_breakpoints':0,'guarded_thresholds':0,
              'exact_violations_1e_6':0,'guarded_violations_1e_6':0,'power_two_repaired_violations_1e_6':0}
    for name in freeze['names']:
        base_path = args.captures/(name+'.json')
        c = json.loads(base_path.read_text())
        p,F,b,_,_ = bind_raw(c,args.inputs/name,freeze['input_hashes'])
        source_hashes[str(base_path.relative_to(ROOT))] = sha(base_path)
        ext_path = args.captures/(name+'.extension.json')
        ext = json.loads(ext_path.read_text())
        source_hashes[str(ext_path.relative_to(ROOT))] = sha(ext_path)
        n,nx = c['items'],c['nx']
        assert all(c['resource_dual_columns'][r] == 2*n+c['raw_follower_rows'][r] for r in range(len(F)))
        caps = []
        for row,bb,stored in zip(F,b,c['M']):
            exact,load = critical_cap(p,row,bb,[Q(1)]*n)
            cap = Q(stored)
            assert cap >= exact and sum(a for pp,a in zip(p,row) if pp>cap*a)<bb
            caps.append(cap)
        for arm in ('baseline','full','subset','aggregate','gap'):
            cap_point = (c if arm in ('baseline','full','subset') else ext)[arm]
            if not cap_point['valid']:
                continue
            point = list(map(Q,cap_point['point']))
            y = point[nx:nx+n]
            box_residual=max(Q(0),-min(y),max(y)-1)
            assert box_residual<=Q(1,1000000)
            counts['points'] += 1
            best = None
            for r,(row,bb,M) in enumerate(zip(F,b,caps)):
                counts['resource_point_pairs'] += 1
                assert all(a.denominator == 1 and a>0 and a<2**53 for a in row) and bb.denominator==1 and bb<2**53
                raw = sorted({Q(0),M} | {pp/a for pp,a in zip(p,row) if pp/a<=M})
                epsilon = Q(1,10000000)*max(Q(1),M)
                guarded = {max(Q(0),min(M,up(T)+sign*epsilon)) for T in raw for sign in (-1,1)}-set(raw)
                ordered = sorted((pp/a,a*yy) for pp,a,yy in zip(p,row,y))
                cursor = 0
                high_mass = sum(a*yy for a,yy in zip(row,y))
                zero_violation = bb*point[c['resource_dual_columns'][r]]-M*high_mass
                for T in sorted(set(raw)|guarded):
                    while cursor<len(ordered) and ordered[cursor][0]<=T:
                        high_mass -= ordered[cursor][1]
                        cursor += 1
                    violation = bb*point[c['resource_dual_columns'][r]]-(M-T)*high_mass-bb*T
                    normalized = violation/bb
                    is_raw = T in raw
                    counts['exact_breakpoints' if is_raw else 'guarded_thresholds'] += 1
                    if normalized>Q(1,1000000):
                        counts['exact_violations_1e_6' if is_raw else 'guarded_violations_1e_6'] += 1
                    # This conservative emitted control keeps every coefficient
                    # exact binary64: integer F multiplied by a power of two.
                    # Increasing M-T weakens the <= row because y>=0. Keep all
                    # negative terms strictly above the backend tiny threshold.
                    delta = power_two_up(M-T)
                    if delta:
                        delta = max(delta,power_two_up(Q(2,1000000000)/min(row)))
                    rhs = up(bb*T)
                    repaired = (bb*point[c['resource_dual_columns'][r]]-delta*high_mass-rhs)/bb
                    # Captured guidance can miss the nonnegative box by a few
                    # ulps. Preserve that residual rather than clamping points.
                    repair_change_bound=max(Q(0),-high_mass)*(delta-(M-T))/bb
                    assert repaired<=normalized+repair_change_bound
                    if repaired>Q(1,1000000):
                        counts['power_two_repaired_violations_1e_6'] += 1
                    candidate = {'resource':r,'raw_follower_row':c['raw_follower_rows'][r],
                                 'dual_column':c['resource_dual_columns'][r],
                                 'threshold':str(T),'cap':str(M),'is_exact_breakpoint':is_raw,
                                 'high_density_mass':str(high_mass),'capacity':str(bb),
                                 'normalized_exact_violation':str(normalized),
                                 'normalized_zero_threshold_violation':str(zero_violation/bb),
                                 'repaired_delta':str(delta),'repaired_rhs':str(rhs),
                                 'normalized_repaired_violation':str(repaired)}
                    if best is None or normalized>Q(best['normalized_exact_violation']):
                        best=candidate
            records.append({'instance':name,'arm':arm,'point_box_residual':str(box_residual),'best':best})
    result = {'scope':'exact archived first-LP point separation only; no native bound or runtime claim',
              'native_calls':0,'lp_calls':0,'threshold_guard':'1e-7*max(1,M), both signs, clipped to [0,M]',
              'repair':'delta=up_to_power_of_two(M-T), negative integer F*delta exact; RHS rounded up; y>=0 makes this weaker',
              'script_sha256':sha(__file__),'dependencies_sha256':{
                  'audit_or810_local_density_candidates.py':sha(Path(__file__).with_name('audit_or810_local_density_candidates.py')),
                  'verify_critical_price_exact.py':sha(Path(__file__).with_name('verify_critical_price_exact.py'))},
              'files_sha256':source_hashes,'counts':counts,'records':records}
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(counts))
    print('maximum normalized exact violation',max(float(Q(r['best']['normalized_exact_violation'])) for r in records))


if __name__=='__main__':
    main()
