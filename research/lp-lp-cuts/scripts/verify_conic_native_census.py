#!/usr/bin/env python3
"""Independent exact verification of every native packing admission; no LPs."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path

from verify_critical_price_exact import read_aux, read_mps


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def exact_structure(record):
    paths = list(map(Path, record['inputs']))
    aux = next(p for p in paths if p.name.endswith('.aux'))
    mps = next(p for p in paths if p != aux)
    profits, follower_rows, aux_hash = read_aux(aux)
    rows, matrix, columns, rhs, lower, upper, mps_hash = read_mps(mps)
    assert aux_hash == record['inputs'][str(aux)] and mps_hash == record['inputs'][str(mps)]
    followers = set(profits); leaders = columns-followers
    assert len(leaders) == len(followers) == record['follower_items']
    assert all(p > 0 for p in profits.values())
    objectives = [r for r in rows if rows[r] == 'N']; assert len(objectives) == 1
    objective = objectives[0]
    assert all(matrix.get(objective, {}).get(y, 0) == p for y, p in profits.items())
    assert all(matrix.get(objective, {}).get(x, 0) == 0 for x in leaders)
    if record['native_vector_match']:
        assert rhs.get(objective, 0) == 0
    assert all(lower.get(x, 0) == 0 and upper.get(x) == 1 for x in leaders)
    assert all(lower.get(y, 0) == 0 and (upper.get(y) is None or upper[y] >= 1) for y in followers)

    def normalized(row):
        assert rows[row] in ('L', 'G')
        sign = 1 if rows[row] == 'L' else -1
        return {c: sign*v for c, v in matrix.get(row, {}).items()}, sign*rhs.get(row, 0)

    partners = {}; resources = []; budgets = []
    assert follower_rows <= set(rows)
    for name in sorted(follower_rows):
        entries, capacity = normalized(name)
        xs = {c: v for c, v in entries.items() if c in leaders}
        ys = {c: v for c, v in entries.items() if c in followers}
        if xs:
            assert len(xs) == len(ys) == 1 and capacity == 1
            x, xv = next(iter(xs.items())); y, yv = next(iter(ys.items()))
            assert xv == yv == 1 and y not in partners and x not in partners.values()
            partners[y] = x
        else:
            assert ys and capacity > 0 and all(v > 0 for v in ys.values())
            resources.append((name, ys, capacity))
    assert set(partners) == followers and set(partners.values()) == leaders
    for name in sorted(set(rows)-follower_rows-set(objectives)):
        entries, capacity = normalized(name)
        assert entries and set(entries) <= leaders and capacity > 0 and all(v > 0 for v in entries.values())
        budgets.append((name, entries, capacity))
    n, k, l = len(followers), len(resources), len(budgets)
    assert (n, k, l) == (record['follower_items'], record['resources'], record['budgets'])
    assert record['native_vector_match'] == (k >= 2) and record['native_scalar_match'] == (k == 1)
    eligible = record['native_vector_match'] and 0 < n <= 128 and 5 < k <= 32 and 1 < l <= 64
    assert record['proposed_lp_lp_preeligible'] == eligible
    assert record['proposed_mip_lp_preeligible'] is False
    F = [v for _, entries, _ in resources for v in entries.values()]
    W = [v for _, entries, _ in budgets for v in entries.values()]
    return {'instance': record['instance'], 'family': record['family'],
        'items': n, 'resources': k, 'budgets': l, 'lp_lp_preeligible': eligible,
        'all_exact_structural_checks_pass': True, 'follower_resource_nonzeros': len(F),
        'full_resource_support': all(len(entries) == n for _, entries, _ in resources),
        'resource_coefficient_range': [str(min(F)), str(max(F))],
        'resource_capacity_range': [str(min(b for _, _, b in resources)), str(max(b for _, _, b in resources))],
        'leader_coefficient_range': [str(min(W)), str(max(W))],
        'profit_range': [str(min(profits.values())), str(max(profits.values()))],
        'exact_unit_bijective_gates': n, 'mps_sha256': mps_hash, 'aux_sha256': aux_hash}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('census', 'old-metadata', 'pin-manifest', 'output'):
        parser.add_argument('--'+name, type=Path, required=True)
    args = parser.parse_args()
    census = json.loads(args.census.read_text()); old = json.loads(args.old_metadata.read_text())
    manifest = json.loads(args.pin_manifest.read_text()); records = census['records']
    selection = Path(census['provenance']['selection'])
    assert digest(selection) == census['provenance']['selection_sha256']
    with selection.open() as stream:
        selected = list(csv.DictReader(stream))
    assert len(selected) == len(records) == 264
    assert {(r['family'], r['instance']) for r in selected} == {(r['family'], r['instance']) for r in records}
    assert census['provenance']['complete_detector_records'] and census['provenance']['detector_exit_code'] == 0
    assert all(r['status'] == 'loaded' for r in records)
    verified = [exact_structure(r) for r in records if r['native_scalar_match'] or r['native_vector_match']]
    eligible = [r for r in verified if r['lp_lp_preeligible']]
    old_keys = {(r['family'], r['instance']) for r in old['instances']}
    all_matches = {(r['family'], r['instance']) for r in verified}
    assert old_keys <= all_matches
    pin_checks = []
    for name, info in manifest['files'].items():
        same = digest(info['path']) == info['sha256']; assert same
        pin_checks.append({'file': name, 'sha256_unchanged': same})
    refusal_counts = Counter(r['reason'] for r in records if not (r['native_scalar_match'] or r['native_vector_match']))
    result = {'scope': 'Independent exact MPS/AUX checks of all native admissions and policy guards; no optimization',
        'selected_rows': len(records), 'selected_families': len({r['family'] for r in records}),
        'native_packing_matches': len(verified), 'independently_verified_admissions': len(verified),
        'native_nonmatches': len(records)-len(verified), 'eligible_lp_lp': len(eligible),
        'eligible_mip_lp': 0, 'old_metadata_rows': len(old_keys), 'old_metadata_all_native_matched': True,
        'new_admissions': [r for r in verified if (r['family'], r['instance']) not in old_keys],
        'eligible_models': eligible, 'all_admissions': verified, 'native_refusal_counts': dict(refusal_counts),
        'pin_hash_checks_after_census': pin_checks, 'lp_solves': 0,
        'source_hashes': {str(p): digest(p) for p in (args.census, args.old_metadata, args.pin_manifest, Path(__file__))},
        'inherited_reader_validation': manifest['inherited_validation'],
        'limitations': ['This detector-only library pin is not a fully validated benchmark solver.',
                       'MENU test failure is preserved; raw structural verification is not solver performance evidence.',
                       'All models admitted by the native scan were independently verified; native refusal reasons are retained, not independently rederived here.']}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: result[k] for k in ('selected_rows', 'native_packing_matches', 'independently_verified_admissions', 'native_nonmatches', 'eligible_lp_lp', 'eligible_mip_lp')}))


if __name__ == '__main__':
    main()
