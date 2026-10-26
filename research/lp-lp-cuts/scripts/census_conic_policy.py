#!/usr/bin/env python3
"""Read-only automatic-conic eligibility census, no instance-name filters.

--stored-metadata does not parse models or invoke a native executable.
--detector runs the prepared detect-only driver on ALL selected rows AFTER
timing. Neither mode launches an LP, modifies benchmark data, or publishes.
"""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()


def metadata_guard(record):
    n = record['follower_variables']; k = record['follower_resource_rows']; l = record['leader_rows']
    return (record['leader_variables'] == n and 0 < n <= 128 and 5 < k <= 32 and 1 < l <= 64
            and record['leader_rows_with_follower_terms'] == 0
            and record['follower_rows_touching_leader'] == n)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--selection', type=Path, required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--stored-metadata', type=Path)
    mode.add_argument('--detector', type=Path)
    parser.add_argument('--instance-root', type=Path,
                        default=Path('/home/tkleinert/repositories/bobilib/full'))
    parser.add_argument('--pin-manifest', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--seconds', type=float, default=900.)
    args = parser.parse_args()
    raw = args.selection.read_bytes(); selected = list(csv.DictReader(io.StringIO(raw.decode())))
    assert selected and len({(r['family'], r['instance']) for r in selected}) == len(selected)
    records = []; provenance = {'selection': str(args.selection),
        'selection_sha256': hashlib.sha256(raw).hexdigest(), 'selected_rows': len(selected)}
    if args.stored_metadata:
        old = json.loads(args.stored_metadata.read_text())
        lookup = {(r['family'], r['instance']): r for r in old['instances']}
        provenance.update({'metadata': str(args.stored_metadata), 'metadata_sha256': digest(args.stored_metadata),
            'metadata_selection_sha256_matches': old['selection']['sha256'] == provenance['selection_sha256']})
        for row in selected:
            prior = lookup.get((row['family'], row['instance']))
            records.append({**row, 'metadata_observed': prior is not None,
                'dimension_preeligible': metadata_guard(prior) if prior else None,
                'strict_conic_native_admission': 'not checked by this metadata audit',
                'dimensions': {k: prior[k] for k in ('leader_variables', 'follower_variables',
                    'leader_rows', 'follower_resource_rows')} if prior else None})
        kind = 'stored metadata projection only; no model parsing or native execution'
    else:
        assert args.pin_manifest and args.seconds > 0
        assert len({r['instance'] for r in selected}) == len(selected), 'flat instance directory needs unique stems'
        provenance.update({'detector': str(args.detector), 'detector_sha256': digest(args.detector),
            'pin_manifest': json.loads(args.pin_manifest.read_text()), 'pin_manifest_sha256': digest(args.pin_manifest)})
        queued = []; lookup = {}
        for index, row in enumerate(selected):
            stem = args.instance_root/row['instance']; aux = Path(str(stem)+'.aux')
            mps = Path(str(stem)+'.mps.gz')
            if not mps.is_file():
                mps = Path(str(stem)+'.mps')
            record = {**row, 'id': str(index)}; records.append(record)
            if not aux.is_file() or not mps.is_file():
                record.update({'status': 'missing input', 'mps': str(mps), 'aux': str(aux)})
                continue
            record['inputs'] = {str(p): digest(p) for p in (mps, aux)}
            queued.append(str(index)+'\t'+str(mps)+'\t'+str(aux)); lookup[str(index)] = record
        env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
        try:
            completed = subprocess.run([str(args.detector)], input='\n'.join(queued)+'\n',
                capture_output=True, text=True, timeout=args.seconds, env=env, check=False)
        except subprocess.TimeoutExpired as error:
            def decoded(value):
                return value.decode(errors='replace') if isinstance(value, bytes) else (value or '')
            completed = subprocess.CompletedProcess([str(args.detector)], 124,
                decoded(error.stdout), decoded(error.stderr)+'\nowned detect-only census reached its wall cap\n')
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.with_suffix('.stdout.log').write_text(completed.stdout)
        args.output.with_suffix('.stderr.log').write_text(completed.stderr)
        seen = set()
        for line in completed.stdout.splitlines():
            if not line.startswith('CONICRAW\t'):
                continue
            fields = line.split('\t', 10); assert len(fields) == 11
            key = fields[1]; assert key in lookup and key not in seen; seen.add(key)
            load, vector, scalar, n, k, l, lp, mip = map(int, fields[2:10])
            lookup[key].update({'status': 'loaded' if load else 'loader refusal',
                'native_vector_match': bool(vector), 'native_scalar_match': bool(scalar),
                'follower_items': n, 'resources': k, 'budgets': l,
                'proposed_lp_lp_preeligible': bool(lp), 'proposed_mip_lp_preeligible': bool(mip), 'reason': fields[10]})
        for key in set(lookup)-seen:
            lookup[key].update({'status': 'missing detector record'})
        provenance['detector_exit_code'] = completed.returncode
        provenance['complete_detector_records'] = len(seen) == len(lookup) and completed.returncode == 0
        kind = 'all-selection native raw detect-only census; no optimization'
    families = sorted({r['family'] for r in selected})
    groups = [{
        'family': f, 'selected': sum(r['family'] == f for r in records),
        'metadata_observed': sum(r['family'] == f and r.get('metadata_observed', False) for r in records),
        'dimension_preeligible': sum(r['family'] == f and r.get('dimension_preeligible') is True for r in records),
        'native_packing_matches': None if args.stored_metadata else sum(r['family'] == f and
            (r.get('native_vector_match', False) or r.get('native_scalar_match', False)) for r in records),
        'proposed_lp_lp_preeligible': None if args.stored_metadata else sum(r['family'] == f and r.get('proposed_lp_lp_preeligible', False) for r in records),
    } for f in families]
    result = {'kind': kind, 'provenance': provenance, 'groups': groups, 'records': records,
        'limitations': ['Raw admission and dimensional eligibility do not prove native cut delivery or runtime benefit.',
                       'Original integer types can be relaxed in lp-lp; mip-lp automatic activation is refused.',
                       'No family, filename, seed, objective, runtime, or measured-gain field affects eligibility.']}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'selected': len(selected), 'families': len(families),
        'metadata_observed': sum(r.get('metadata_observed', False) for r in records),
        'dimension_preeligible': sum(r.get('dimension_preeligible') is True for r in records),
        'native_lp_lp_preeligible': None if args.stored_metadata else sum(r.get('proposed_lp_lp_preeligible', False) for r in records)}))


if __name__ == '__main__':
    main()
