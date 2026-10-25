#!/usr/bin/env python3
"""Research-only sparse conic blocker CGLP; no cutoff or objective floor.

One exact conic direction is chosen per saved point. The common model and
CGLP implementation are reused from prototype_packing_maximality. Exact
replay checks the direction and every disjunction term without LP solves.
"""
import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import time

import prototype_conic_exchange as conic
from prototype_multiresource_price import collect
from prototype_packing_maximality import model, separate, exact_certificate
from verify_critical_price_exact import read_aux, read_mps


def ordered_data(instance_dir, point):
    stem = instance_dir/point['instance']; data = collect(stem)
    profits, _, _ = read_aux(Path(str(stem)+'.aux'))
    aux_names = list(profits); native_names = point['follower_names']
    assert len(set(native_names)) == len(native_names) == data['n']
    assert set(native_names) == set(aux_names)
    permutation = [aux_names.index(name) for name in native_names]
    data['p'] = [data['p'][j] for j in permutation]
    for key in ('F', 'W'):
        data[key] = [[row[j] for j in permutation] for row in data[key]]
    assert data['p'] == point['raw_profits']
    raw_resources = Counter((b, *row) for b, row in
                            zip(point['raw_resource_capacities'], point['raw_resource_matrix']))
    collected_resources = Counter((b, *row) for b, row in zip(data['B'], data['F']))
    assert raw_resources == collected_resources
    rows, matrix, _, rhs, _, _, _ = read_mps(Path(data['source']['mps']))
    partners = {}
    native_set = set(native_names)
    for name, row in matrix.items():
        ys = set(row) & native_set
        if len(ys) != 1 or len(row) != 2 or rows[name] != 'L' or rhs.get(name, 0) != 1:
            continue
        y = next(iter(ys)); x = next(k for k in row if k != y)
        if row[y] == row[x] == 1:
            assert y not in partners
            partners[y] = x
    assert [partners[y] for y in native_names] == point['gate_partner_names']
    leaders = dict(zip(point['leader_names'], point['leader_point']))
    assert all(abs(a-(1-leaders[partners[y]])) <= 1e-10
               for a, y in zip(point['availability'], native_names))
    data['follower_names'] = native_names
    data['order_verification'] = {'aux_to_native_permutation': permutation,
        'profits_exact_match': True, 'resource_capacity_row_multiset_exact_match': True,
        'gate_partners_exact_match': True}
    return data


def terms_for(data, direction):
    n = data['n']; i = direction['receiver']
    return [({i: Fraction(1), n+i: Fraction(-1)}, Fraction(0))] + [
        ({n+j: Fraction(1)}, Fraction(0)) for j in direction['donors']]


def clipped(point):
    a = [min(1., max(0., float(v))) for v in point['availability']]
    y = [min(aa, max(0., float(v))) for aa, v in zip(a, point['follower'])]
    return a+y


def compare_unit(record):
    cut = record['separation']; gamma = [Fraction(v) for v in cut['gamma']]
    norm = sum(abs(v) for v in gamma)
    assert norm > 0
    normalized = Fraction(cut['exact_violation'])/norm
    direction = record['direction']; i = direction['receiver']; n = record['data']['n']
    expected = [Fraction(0)]*(2*n)
    expected[i] = -1; expected[n+i] = 1
    for donor in direction['donors']:
        expected[n+donor] = -1
    scale = -gamma[i]
    return {'cglp_exact_l1_norm': str(norm),
            'cglp_exact_l1_normalized_violation': str(normalized),
            'exact_normalized_improvement': str(normalized-Fraction(record['unit_normalized_exact_violation'])),
            'exact_positive_multiple_of_unit_cut': scale > 0 and
                gamma == [scale*v for v in expected] and
                Fraction(cut['delta']) == -len(direction['donors'])*scale}


def replay(record):
    point = record['point']; direction = record['direction']; data = record['data']
    conic.replay_certificate(point, direction)
    assert data['p'] == point['raw_profits']
    assert Counter((b, *row) for b, row in zip(data['B'], data['F'])) == Counter(
        (b, *row) for b, row in zip(point['raw_resource_capacities'], point['raw_resource_matrix']))
    cut = record['separation']
    if cut.get('status') != 0:
        return 0
    rows, _ = model(data); terms = terms_for(data, direction)
    gamma = [Fraction(v) for v in cut['gamma']]
    assert len(gamma) == 2*data['n']
    assert len(cut['term_certificates']) == len(terms)
    nums = []
    for cert in cut['term_certificates']:
        values = [0]*(len(rows)+1); seen = set()
        for i, value in cert['multiplier_nums']:
            assert isinstance(i, int) and 0 <= i < len(values) and i not in seen
            assert isinstance(value, int) and value >= 0
            seen.add(i); values[i] = value
        nums.append(values)
    lower, certs = exact_certificate(rows, terms, gamma, nums, cut['dual_common_denominator'])
    assert str(lower) == cut['delta']
    assert all(a['term_lower'] == b['term_lower'] for a, b in zip(certs, cut['term_certificates']))
    exact_point = [Fraction(v) for v in record['guidance_point']]
    violation = lower-sum(g*v for g, v in zip(gamma, exact_point))
    assert str(violation) == cut['exact_violation']
    assert sum(abs(g) for g in gamma) <= 1+Fraction(len(gamma), 1 << 40)
    if 'exact_comparison' in record:
        assert compare_unit(record) == record['exact_comparison']
    return len(terms)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--conic-screen', type=Path)
    p.add_argument('--instance-dir', type=Path)
    p.add_argument('--output', type=Path)
    p.add_argument('--replay', type=Path)
    p.add_argument('--seconds', type=float, default=90.)
    p.add_argument('--cglp-seconds', type=float, default=4.)
    args = p.parse_args()
    if args.replay:
        result = json.loads(args.replay.read_text())
        terms = sum(replay(r) for r in result['records'] if 'separation' in r)
        print(json.dumps({'points': len(result['records']), 'terms_replayed': terms,
                          'cuts_replayed': sum(r.get('separation', {}).get('status') == 0
                                               for r in result['records']), 'lp_solves': 0}))
        return
    assert args.conic_screen and args.instance_dir and args.output
    source = args.conic_screen.read_bytes(); screen = json.loads(source)
    checked = 0
    for record in screen['records']:
        for direction in record['certificates']:
            conic.replay_certificate(record['point'], direction); checked += 1
    assert checked == 31
    started = time.monotonic(); records = []
    for source_record in screen['records']:
        point = source_record['point']
        certificates = [c for c in source_record['certificates'] if c['violated']]
        direction = min(certificates, key=lambda c: (
            -Fraction(c['clipped_exact_violation'])/(len(c['donors'])+2),
            c['receiver'], tuple(c['donors'])))
        data = ordered_data(args.instance_dir, point)
        unit = Fraction(direction['clipped_exact_violation'])/(len(direction['donors'])+2)
        record = {'point': point, 'data': data, 'direction': direction,
                  'unit_normalized_exact_violation': str(unit),
                  'unit_normalized_violation': float(unit), 'guidance_point': clipped(point)}
        records.append(record)
        left = args.seconds-(time.monotonic()-started)
        if left <= 0:
            record['failure'] = 'global budget exhausted'; continue
        rows, _ = model(data); terms = terms_for(data, direction)
        before = time.monotonic()
        cut = separate(rows, terms, record['guidance_point'], min(left, args.cglp_seconds))
        record['separation_seconds'] = time.monotonic()-before
        record['separation'] = cut
        if cut.get('status') == 0:
            replay(record)
            record['exact_comparison'] = compare_unit(record)
            record['gain_over_unit'] = cut['repaired_violation']/float(unit)
            record['improvement_over_unit'] = cut['repaired_violation']-float(unit)
        print(point['instance'], point['stage'], 'unit', float(unit), 'cglp',
              cut.get('repaired_violation'), 'status', cut['status'], flush=True)
    output = {'family': 'sparse conic disjunction CGLP', 'selector_source': str(args.conic_screen),
              'selector_sha256': hashlib.sha256(source).hexdigest(),
              'conic_directions_replayed_before_solves': checked,
              'solver_threads': 1, 'cglp_seconds': args.cglp_seconds,
              'global_seconds': args.seconds, 'elapsed_seconds': time.monotonic()-started,
              'objective_floor': None, 'incumbent_cutoff': None, 'records': records}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2)+'\n')


if __name__ == '__main__':
    main()
