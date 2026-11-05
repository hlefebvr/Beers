#!/usr/bin/env python3
"""Exact arithmetic screen of archived root points; no LP or native solve.

The hypothetical children fix selected y columns to zero. They are proof-domain
examples, not captured search nodes or evidence of a runtime benefit.
"""
from __future__ import annotations
import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
import statistics
import itertools
from verify_critical_price_exact import read_aux, read_mps

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def critical_cap(p, row, capacity, upper):
    """First exact ratio with strict high-support load deficit."""
    load = sum(aa * uu for aa, uu in zip(row,upper))
    if load < capacity:
        return Q(0), load
    ordered = sorted((pp/aa, aa*uu) for pp, aa, uu in zip(p,row,upper) if aa > 0)
    for cap, tied in itertools.groupby(ordered,key=lambda v:v[0]):
        load -= sum(weight for _,weight in tied)
        if load < capacity:
            return cap, load
    raise AssertionError("positive capacity must admit empty support")


def support_cap(p, row, capacity, upper, constant, residual, objective_upper=None):
    """Reuse arbitrary other-resource prices; optionally dualize profit too."""
    order = sorted(range(len(p)), key=lambda i: (-residual[i] / p[i], i))
    def load(cap):
        high = [i for i in order if p[i] > cap * row[i]]
        if objective_upper is None:
            return constant + sum(residual[i] * upper[i] for i in high)
        remaining = objective_upper
        out = constant
        for i in high:
            take = min(upper[i], remaining / p[i])
            out += residual[i] * take
            remaining -= p[i] * take
        return out
    candidates = sorted({Q(0)} | {pp / aa for pp, aa in zip(p, row) if aa > 0})
    lo, hi = 0, len(candidates)
    while lo < hi:
        mid = (lo + hi) // 2
        if load(candidates[mid]) < capacity:
            hi = mid
        else:
            lo = mid + 1
    return None if lo == len(candidates) else (candidates[lo], load(candidates[lo]))


def bind_raw(capture, stem, hashes):
    for ext in ('.aux', '.mps.gz'):
        assert sha(str(stem) + ext) == hashes[stem.name + ext]
    profits, follower_rows, _ = read_aux(Path(str(stem) + '.aux'))
    rows, matrix, columns, rhs, lower, upper, _ = read_mps(Path(str(stem) + '.mps.gz'))
    n, nx = capture['items'], capture['nx']
    names = capture['original_names']
    ys = names[nx:nx+n]
    xs = [names[j] for j in capture['gate_partner_columns']]
    assert ys == list(profits) and len(set(xs)) == n
    p = [Q(v) for v in capture['p']]
    F = [[Q(v) for v in row] for row in capture['F']]
    b = [Q(v) for v in capture['b']]
    assert p == [profits[y] for y in ys]
    objectives = [r for r, sense in rows.items() if sense == 'N']
    assert len(objectives) == 1 and not rhs.get(objectives[0], 0)
    assert matrix[objectives[0]] == dict(zip(ys, p))
    assert all(lower.get(x, 0) == 0 and upper.get(x) == 1 for x in xs)
    assert all(lower.get(y, 0) == 0 and (upper.get(y) is None or upper[y] >= 1) for y in ys)
    raw_resources = []
    for r in follower_rows:
        assert rows[r] == 'L'
        entries = matrix[r]
        if set(entries) <= set(ys):
            raw_resources.append((tuple(entries.get(y, 0) for y in ys), rhs.get(r, 0)))
        else:
            assert any(entries == {x: Q(1), y: Q(1)} and rhs.get(r, 0) == 1
                       for x, y in zip(xs, ys))
    assert sorted(raw_resources) == sorted(zip(map(tuple, F), b))
    budgets = sorted(set(rows) - follower_rows - set(objectives))
    W, A = [], []
    for r in budgets:
        assert rows[r] == 'L' and rhs.get(r, 0) >= 0
        assert all(x in xs and v >= 0 for x, v in matrix[r].items())
        W.append([matrix[r].get(x, 0) for x in xs]); A.append(rhs.get(r, 0))
    return p, F, b, W, A


def upper_witness(p, F, b, W, A, points, partners, price_columns):
    candidates = []
    for label, point in points:
        x = [min(Q(1), max(Q(0), point[j])) for j in partners]
        loads = [sum(w * xx for w, xx in zip(row, x)) for row in W]
        scale = min([Q(1)] + [a / load for a, load in zip(A, loads) if load > a])
        x = [scale * xx for xx in x]
        assert all(sum(w * xx for w, xx in zip(row, x)) <= a for row, a in zip(W, A))
        for price_label, price_point in points:
            prices = [max(Q(0), price_point[j]) for j in price_columns]
            gains = [max(Q(0), pp - sum(F[s][i] * prices[s] for s in range(len(b))))
                     for i, pp in enumerate(p)]
            value = sum(bb * ll for bb, ll in zip(b, prices)) + sum((1-xx) * gg for xx, gg in zip(x, gains))
            candidates.append((value, label, price_label, x, prices))
    return min(candidates, key=lambda v: (v[0], v[1], v[2]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--captures', type=Path, default=ROOT/'results/or810_subset_mixed_native')
    parser.add_argument('--inputs', type=Path, default=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023/instances-or810'))
    parser.add_argument('--output', type=Path, default=ROOT/'results/or810_local_density_screen.json')
    args = parser.parse_args()
    freeze = json.loads((args.captures/'freeze.json').read_text())
    other_path = ROOT/'results/or810_other_resource_caps/screen.json'
    other = {r['instance']: r for r in json.loads(other_path.read_text())['results']}
    records, aggregate_checks = [], []
    sources = {str(other_path.relative_to(ROOT)): sha(other_path),
               str((args.captures/'freeze.json').relative_to(ROOT)): sha(args.captures/'freeze.json')}
    for name in freeze['names']:
        path = args.captures/(name+'.json')
        capture = json.loads(path.read_text())
        assert capture['valid']
        p, F, b, W, A = bind_raw(capture, args.inputs/name, freeze['input_hashes'])
        sources[str(path.relative_to(ROOT))] = sha(path)
        n, nx = capture['items'], capture['nx']
        points = []
        for arm in ('baseline', 'full', 'subset'):
            if capture[arm]['valid']:
                points.append((arm, list(map(Q, capture[arm]['point']))))
        extension = args.captures/(name+'.extension.json')
        ext = json.loads(extension.read_text()); sources[str(extension.relative_to(ROOT))] = sha(extension)
        for arm in ('aggregate', 'gap'):
            if ext[arm]['valid']:
                points.append((arm, list(map(Q, ext[arm]['point']))))
        for label, point in points:
            violation = sum(bb * point[j] for bb, j in zip(b, capture['resource_dual_columns'])) - sum(pp * yy for pp, yy in zip(p, point[nx:nx+n]))
            aggregate_checks.append({'instance': name, 'arm': label, 'exact_violation': str(violation), 'violation': float(violation)})
        U, leader_label, price_label, witness_x, witness_price = upper_witness(
            p, F, b, W, A, points, capture['gate_partner_columns'], capture['resource_dual_columns'])
        old = other[name]; oldF = [tuple(map(Q, row)) for row in old['data']['F']]
        assert len(set(oldF)) == len(oldF)
        assert sorted(zip(oldF,map(Q,old['data']['b']))) == sorted(zip(map(tuple,F),b))
        assert list(map(Q,old['data']['p'])) == p
        guides = []
        for row in F:
            rr = oldF.index(tuple(row)); cert = old['rows'][rr]['selected_certificate']
            pi = [Q(0)] * len(F)
            for s, value in zip(cert['other_rows'], cert['prices']):
                pi[list(map(tuple,F)).index(oldF[s])] = Q(value)
            guides.append(pi)
        base = [critical_cap(p, row, bb, [Q(1)]*n)[0] for row, bb in zip(F,b)]
        guided_base, competitive, competitive_simple, cached_guides = [], [], [], []
        for r, (row, bb) in enumerate(zip(F,b)):
            pi = guides[r]; assert pi[r] == 0 and all(v >= 0 for v in pi)
            constant = sum(bs * pp for bs, pp in zip(b,pi))
            residual = [max(Q(0), row[i]-sum(F[s][i]*pi[s] for s in range(len(F)))) for i in range(n)]
            cached_guides.append((constant,residual))
            guided = support_cap(p,row,bb,[Q(1)]*n,constant,residual)
            old_cap = min(base[r], guided[0]) if guided else base[r]
            guided_base.append(old_cap)
            competitive_simple.append(min(old_cap, U/bb))
            cand = support_cap(p,row,bb,[Q(1)]*n,constant,residual,U)
            zero_cand = support_cap(p,row,bb,[Q(1)]*n,Q(0),list(row),U)
            competitive.append(min([old_cap,U/bb] + ([cand[0]] if cand else []) + ([zero_cand[0]] if zero_cand else [])))
        baseline_point = points[0][1]
        duals = [baseline_point[capture['original_names'].index('lambda_lb_'+capture['original_names'][nx+i])] for i in range(n)]
        violating = sorted((i for i in range(n) if baseline_point[nx+i] * duals[i] > Q(1,100000000)),
                           key=lambda i: (-baseline_point[nx+i]*duals[i],capture['original_names'][nx+i]))
        branches = []
        for count in range(1,len(violating)+1):
            fixed = set(violating[:count]); upper = [Q(0) if i in fixed else Q(1) for i in range(n)]
            caps = []
            for r, (row, bb) in enumerate(zip(F,b)):
                constant,residual = cached_guides[r]
                candidate = support_cap(p,row,bb,upper,constant,residual)
                caps.append(min(critical_cap(p,row,bb,upper)[0],candidate[0]) if candidate else critical_cap(p,row,bb,upper)[0])
            branches.append({'depth':count,'fixed_zero_items':sorted(fixed),'exact_caps':list(map(str,caps)),
                             'improved_resources':sum(c < old-Q(1,1000000) for c,old in zip(caps,guided_base)),
                             'median_ratio':statistics.median(float(c/old) for c,old in zip(caps,guided_base))})
        records.append({'instance':name,'resources':len(F),'items':n,'exact_base_caps':list(map(str,base)),
                        'exact_guided_base_caps':list(map(str,guided_base)),
                        'competitive_witness':{'upper':str(U),'leader_point_source':leader_label,'price_source':price_label,
                                               'leader':list(map(str,witness_x)),'prices':list(map(str,witness_price))},
                        'competitive_simple_caps':list(map(str,competitive_simple)),
                        'competitive_support_caps':list(map(str,competitive)),
                        'competitive_improvements_over_simple':sum(c < old-Q(1,1000000) for c,old in zip(competitive,competitive_simple)),
                        'hypothetical_children':branches})
    out = {'scope':'exact arithmetic only, no LP/native call; hypothetical y=0 branches are not actual search node snapshots',
           'native_calls':0,'lp_calls':0,'script_sha256':sha(__file__),'files_sha256':sources,
           'direct_aggregate':{'checks':aggregate_checks,'count':len(aggregate_checks),
                               'meaningful_violations_1e_6':sum(r['violation']>1e-6 for r in aggregate_checks),
                               'maximum_violation':max(r['violation'] for r in aggregate_checks)},'records':records}
    args.output.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({'points':len(aggregate_checks),'aggregate_violations':out['direct_aggregate']['meaningful_violations_1e_6'],
                      'cases':len(records),'hypothetical_children':sum(len(r['hypothetical_children']) for r in records),
                      'competitive_improved_caps':sum(r['competitive_improvements_over_simple'] for r in records)}))
    for r in records:
        branches=r['hypothetical_children']
        print(r['instance'], 'competitive',r['competitive_improvements_over_simple'],
              'first',branches[0] if branches else None,'last',branches[-1] if branches else None)


if __name__ == '__main__':
    main()
