#!/usr/bin/env python3
"""Six-cut exact algebra/cross-witness audit only; no LP imports or calls."""
import argparse
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path

import prototype_slack_clause_hull as hull
from replay_floor_capped_slack import min_cover


def old_rows(data, source):
    inputs = source['inputs']; name = data['instance']; n = data['n']; rows = []
    def add(family, label, coefficients, rhs):
        rows.append(dict(family=family, label=label, coefficients=coefficients, rhs=rhs))
    def role_row(receivers, donors, weight=Q(1), resource=None):
        coefficients = [Q(0)] * (2 * n)
        for i in receivers:
            coefficients[i] -= weight; coefficients[n + i] += weight
        for j in donors:
            coefficients[n + j] -= weight
        if resource is not None:
            for j, value in enumerate(data['F'][resource]):
                coefficients[n + j] += 2 * Q(value)
        return coefficients
    caps = {}
    def residual_cap(s, floor):
        if (s, floor) not in caps:
            caps[s, floor] = Q(data['B'][s]) - Q(min_cover(data['F'][s], data['p'], floor)['exact_resource_minimum'])
        return caps[s, floor]
    for index, record in enumerate(inputs['units']):
        if record['instance'] == name:
            c = record['certificate']
            add('unit', f'unit:{index}', role_row([c['receiver']], c['donors']), Q(-len(c['donors'])))
    for index, record in enumerate(inputs['directions']):
        if record['instance'] != name:
            continue
        c = record['certificate']; coefficients, rhs = hull.plain_slack_row(data, c)
        add('slack', f'slack:{index}', coefficients, rhs)
        s = c['slack_resource']; b = Q(data['B'][s])
        for label, value in inputs['floors'].items():
            floor = Q(value); M = residual_cap(s, floor)
            coefficients = role_row([c['receiver']], c['donors'], M)
            for j, value in enumerate(data['F'][s]):
                coefficients[n + j] += Q(value)
            add('floor_capped_slack', f'floor_capped_slack:{index}:{label}', coefficients,
                b - M * (len(c['donors']) + 1))
    for index, row in enumerate(next(r['rows'] for r in inputs['old_rank_rows'] if r['instance'] == name)):
        R, D = row['receivers'], row['donors']
        add('unit_rank', f'unit_rank:{index}', role_row(R, D), Q(2 - len(R) - len(D)))
    for index, row in enumerate(source['analysis']['triangles']):
        if row['instance'] != name:
            continue
        R, D, s = row['receivers'], row['donors'], row['resource']; b = Q(data['B'][s])
        add('common_slack_rank', f'common_slack_rank:{index}', role_row(R, D, b, s),
            2 * b - b * (len(R) + len(D)))
        for label, value in inputs['floors'].items():
            M = residual_cap(s, Q(value))
            add('floor_capped_common_slack_rank', f'floor_capped_common_slack_rank:{index}:{label}',
                role_row(R, D, M, s), 2 * b - M * (len(R) + len(D)))
    for label, value in inputs['floors'].items():
        add('floor', 'floor:' + label, [Q(0)] * n + list(map(Q, data['p'])), Q(value))
    return rows


def multiple(coefficients, rhs, old):
    j = next(i for i, v in enumerate(old['coefficients']) if v)
    scale = coefficients[j] / old['coefficients'][j]
    return scale > 0 and coefficients == [scale * v for v in old['coefficients']] and rhs == scale * old['rhs']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--screen', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    screen_bytes = args.screen.read_bytes(); screen = json.loads(screen_bytes)
    source_bytes = Path(screen['input_path']).read_bytes()
    assert hashlib.sha256(source_bytes).hexdigest() == screen['input_sha256']
    source = json.loads(source_bytes); data = screen['data']; n = data['n']
    replayed = sum(hull.replay_record(data, record) for record in screen['records'])
    assert hull.positive_instrument() == screen['positive_instrument']
    rows = old_rows(data, source)
    profiles = {
        'units_slack_floors': {'unit', 'slack', 'floor'},
        'units_slack_floors_and_slack_rank_caps': {'unit', 'slack', 'floor', 'floor_capped_slack',
            'common_slack_rank', 'floor_capped_common_slack_rank'},
        'units_unit_rank_floors_and_common_slack_ranks': {'unit', 'unit_rank', 'floor',
            'common_slack_rank', 'floor_capped_common_slack_rank'},
        'all_checked_old_rows': {r['family'] for r in rows}}
    evaluations = {}
    for witness in screen['records']:
        point = list(map(Q, witness['availability'] + witness['follower']))
        assert all(sum(v * point[j] for j, v in row.items()) <= rhs for row, rhs in hull.primal_rows(data))
        evaluation = {}
        for family in sorted({r['family'] for r in rows}):
            members = [r for r in rows if r['family'] == family]
            values = [hull.evaluate(r['coefficients'], r['rhs'], point) for r in members]
            best = max(range(len(values)), key=lambda i: Q(values[i]['exact_l1_normalized_violation']))
            evaluation[family] = dict(rows=len(values), violated=sum(Q(v['exact_violation']) > 0 for v in values),
                best_normalized=values[best]['exact_l1_normalized_violation'], best_row=members[best]['label'])
        evaluations[witness['label']] = evaluation
    summaries = []
    table = ['label\tterms\tselected_boxsum_normalized\tcglp_normalized\tunit_rank_best_normalized\tplain_slack_best_normalized\tfloor_capped_slack_best_normalized\told_positive_multiples']
    for record in screen['records']:
        cut = record['cut']; coefficients = list(map(Q, cut['exact_coefficients'])); rhs = Q(cut['exact_rhs'])
        represented = list(map(Q, cut['binary64_coefficients'])); represented_rhs = Q(cut['binary64_rhs'])
        cross = []
        for witness in screen['records']:
            point = list(map(Q, witness['availability'] + witness['follower']))
            evidence = hull.evaluate(represented, represented_rhs, point)
            cross.append(dict(witness=witness['label'], **evidence))
        disproved = {label: [r['witness'] for r in cross if Q(r['exact_violation']) > 0 and all(
            evaluations[r['witness']][family]['violated'] == 0 for family in families)]
            for label, families in profiles.items()}
        matches = [r['label'] for r in rows if multiple(coefficients, rhs, r)]
        exact_availability = [[i, str(v)] for i, v in enumerate(coefficients[:n]) if v]
        exact_follower = [[i, str(v)] for i, v in enumerate(coefficients[n:]) if v]
        original_rhs = rhs - sum(coefficients[:n])
        summary = dict(label=record['label'], selected_certificate=record['selected_certificate'],
            terms=len(record['cglp']['multiplier_binary64_hex']), old_family_evaluations=evaluations[record['label']],
            selected_boxsum=cut['boxsum_comparison'], new_violation=cut['stored_rational_witness'],
            positive_multiple_old_row_matches=matches, exact_availability_coefficients=exact_availability,
            exact_follower_coefficients=exact_follower, exact_rhs=str(rhs),
            original_leader_coefficients=[[data['gate_partner_names'][i], str(-v)]
                                          for i, v in enumerate(coefficients[:n]) if v],
            original_follower_coefficients=[[data['follower_names'][i], str(v)]
                                            for i, v in enumerate(coefficients[n:]) if v],
            original_rhs=str(original_rhs), cross_witness_evaluations=cross,
            exact_nonimplication_witnesses_by_profile=disproved,
            coordinate_note='All exact coordinates retained, including tiny residuals; no coefficient sparsification.',
            unresolved='No implication decision for a profile lacking a feasible separating witness.')
        summaries.append(summary)
        table.append('\t'.join([record['label'], str(summary['terms']),
            cut['boxsum_comparison']['selected_boxsum']['exact_l1_normalized_violation'],
            cut['stored_rational_witness']['exact_l1_normalized_violation'],
            evaluations[record['label']]['unit_rank']['best_normalized'],
            evaluations[record['label']]['slack']['best_normalized'],
            evaluations[record['label']]['floor_capped_slack']['best_normalized'], str(len(matches))]))
    report = dict(screen_sha256=hashlib.sha256(screen_bytes).hexdigest(),
        source_sha256=hashlib.sha256(source_bytes).hexdigest(), exact_terms_replayed=replayed,
        cuts=len(summaries), solver_calls_in_this_audit=0, original_cglp_attempts=screen['lp_calls'],
        original_compute_seconds=screen['compute_elapsed_seconds'], positive_instrument=True,
        profiles={label: sorted(families) for label, families in profiles.items()},
        original_old_row_counts={family: sum(r['family'] == family for r in rows) for family in profiles['all_checked_old_rows']},
        summaries=summaries,
        scope='Exact statements concern the fixed six rational points and saved old families. No full-family dominance or native runtime claim.')
    args.output.mkdir(exist_ok=True, parents=True)
    (args.output / 'analysis.json').write_text(json.dumps(report, indent=2) + '\n')
    (args.output / 'six-cases.tsv').write_text('\n'.join(table) + '\n')
    print(json.dumps(dict(cuts=len(summaries), terms=replayed, solver_calls=0,
        old_positive_multiple_matches=sum(len(r['positive_multiple_old_row_matches']) for r in summaries),
        nonimplication={r['label']: r['exact_nonimplication_witnesses_by_profile'] for r in summaries}), indent=2))


if __name__ == '__main__':
    main()
