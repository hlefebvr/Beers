#!/usr/bin/env python3
"""Collect recorded LP-LP intervals for a frozen OR inventory, without solves.

Read both databases through SQLite mode=ro. Keep rejected evidence and coverage
holes. Historical membership is name-based; these databases do not retain
per-input hashes, so this collector does not invent historical hash validation.
"""
import argparse
import json
import math
import sqlite3
from pathlib import Path


def finite(x):
    return isinstance(x, (int, float)) and math.isfinite(x)


def invalid_tagged(tags):
    """Honor the existing exact curation tag, never infer validity from timing."""
    return isinstance(tags, str) and 'invalid' in {v.strip().casefold() for v in tags.split(',')}


def lp_lp(arguments):
    try:
        args = json.loads(arguments or '[]')
    except (ValueError, TypeError):
        return False
    return isinstance(args, list) and any(
        x in ('-r', '--relaxation') and i + 1 < len(args) and args[i + 1] == 'lp-lp'
        or x in ('--relaxation=lp-lp', '-r=lp-lp') for i, x in enumerate(args))


def normalize_numeric_fields(row):
    """SQLite preserves infinities, but maps stored NaN to NULL already."""
    for key, value in list(row.items()):
        if isinstance(value, float) and not math.isfinite(value):
            row.setdefault('nonfinite_numeric_provenance', {})[key] = {
                'sqlite_value_repr': repr(value),
                'qualification': 'SQLite numeric value; original solver token unavailable'}
            row[key] = None
    return row


def collect(inventory, databases, excluded_prefix='lp-or810-auto-census-'):
    names = sorted(r['stem'] for r in inventory['records'])
    rows = {n: [] for n in names}
    rejected, sources, errors = [], [], []
    for path in databases:
        path = path.resolve()
        try:
            with sqlite3.connect(path.as_uri() + '?mode=ro', uri=True) as db:
                db.row_factory = sqlite3.Row
                sources.append({'database': str(path),
                                'cplex_baseline_tagged_runs': [dict(r) for r in db.execute(
                                    "SELECT label,dirname,date,solver,solver_args,tags FROM runs "
                                    "WHERE ','||COALESCE(tags,'')||',' LIKE '%,cplex-baseline,%'")],
                                'run_count': db.execute('SELECT COUNT(*) FROM runs').fetchone()[0]})
                marks = ','.join('?' for _ in names)
                query = ('SELECT r.label,r.dirname,r.date,r.git_commit,r.solver,r.solver_path,'
                         'r.instance_dir,r.solver_args,r.env_knobs,r.tags,r.results_dir,r.notes,r.time_limit,r.jobs,r.solver_threads,'
                         'i.instance,i.status,i.primal,i.dual,i.time_s,i.gap_pct '
                         'FROM instance_results i JOIN runs r ON r.id=i.run_id '
                         f'WHERE i.instance IN ({marks}) ORDER BY i.instance,r.label')
                for row in db.execute(query, names):
                    v = normalize_numeric_fields(dict(row))
                    v['database'] = str(path)
                    v['membership_evidence'] = 'exact instance name; historical input hashes unavailable in DB'
                    reason = None
                    if v['dirname'].startswith(excluded_prefix):
                        reason = 'current campaign excluded from independent recorded references'
                    elif invalid_tagged(v['tags']):
                        reason = 'recorded run explicitly tagged invalid; endpoints retained as rejected provenance, not a reference interval'
                    elif not lp_lp(v['solver_args']):
                        reason = 'explicit LP-LP relaxation metadata absent or incompatible'
                    elif v['status'] not in ('Optimal', 'Time limit reached'):
                        reason = 'not a usable finite feasible/proven interval status'
                    elif not finite(v['primal']) and not finite(v['dual']):
                        reason = 'no finite interval endpoint'
                    if reason:
                        v['rejection'] = reason
                        rejected.append(v)
                    else:
                        rows[v['instance']].append(v)
        except (sqlite3.Error, OSError, ValueError, TypeError) as error:
            evidence = {'database': str(path), 'error': f'{type(error).__name__}: {error}'}
            errors.append(evidence)
            sources.append({**evidence, 'available': False, 'cplex_baseline_tagged_runs': None})
    coverage = {}
    for n, values in rows.items():
        coverage[n] = {'rows': len(values), 'finite_lower': any(finite(r['dual']) for r in values),
                       'finite_upper': any(finite(r['primal']) for r in values),
                       'cplex_rows': sum(r['solver'] == 'sos1_kkt' for r in values)}
    invalid_rows = [r for r in rejected if invalid_tagged(r.get('tags'))]
    return {'references': rows, 'coverage': coverage, 'sources': sources, 'rejected': rejected,
            'invalid_tagged_evidence': {'rejected_rows': len(invalid_rows),
                'run_labels': sorted({r['label'] for r in invalid_rows}),
                'policy': 'Existing exact invalid curation tag excludes every endpoint from reference envelopes; full row, notes, tags and source database remain in rejected evidence. No outcome-based reference filtering.'},
            'collection_errors': errors, 'finalization_blocked': bool(errors),
            'missing_any_evidence': [n for n, v in coverage.items() if not v['rows']],
            'missing_lower': [n for n, v in coverage.items() if not v['finite_lower']],
            'missing_upper': [n for n, v in coverage.items() if not v['finite_upper']],
            'qualification': 'Recorded evidence only; no new CPLEX solves. Explicitly invalid-tagged runs remain in rejected evidence and cannot certify interval endpoints. No cplex-baseline tag in one DB does not establish absence elsewhere.'}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inventory', type=Path, required=True)
    p.add_argument('--database', type=Path, action='append', required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    report = collect(json.loads(a.inventory.read_text()), a.database)
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    print(json.dumps({'covered_names': len(report['coverage']) - len(report['missing_any_evidence']),
                      'missing_any_evidence': len(report['missing_any_evidence']),
                      'collection_errors': len(report['collection_errors'])}))
    return 1 if report['collection_errors'] else 0


if __name__ == '__main__':
    raise SystemExit(main())
