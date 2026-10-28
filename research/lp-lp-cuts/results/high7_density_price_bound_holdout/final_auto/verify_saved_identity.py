#!/usr/bin/env python3
"""Independently recertify archived automatic/force/off identity; zero LPs."""
from fractions import Fraction as Q
import gzip
import hashlib
import json
from pathlib import Path
import re

out = Path(__file__).resolve().parent
results = out.parent.parent
expected = json.loads((results/'high7_density_price_bound/evidence/mechanism/summary.json').read_text())['proofs']
by_case = {}
for proof in expected:
    by_case.setdefault(proof['instance'], {})[proof['row']['follower_row']] = proof
canonical = {r['instance']: r['data'] for r in json.loads((results/'fresh-recourse-diagonal-screen.json').read_text())['records']}
complete = json.loads((out/'controller/complete.json').read_text())
assert len(complete['checks']) == 21
assert len({(r['mode'],r['instance']) for r in complete['checks']}) == 21
checks, count = [], 0
for record in complete['checks']:
    name, mode = record['instance'], record['mode']
    assert record['exit'] in [0,3]
    path = out/'controller/mechanism'/(mode+'-'+name+'.log.gz')
    text = gzip.decompress(path.read_bytes()).decode()
    summaries = re.findall(r'^\[density-resource-price-bound\].*$',text,re.M)
    rows = [dict(re.findall(r'(\w+)=([^ ]+)',line)) for line in re.findall(r'^\[density-resource-price-bound-row\].*$',text,re.M)]
    if mode == 'off':
        assert not summaries and not rows and record['rows'] == 0
    else:
        assert len(summaries) == 1 and len(rows) == record['rows'] == 15
        assert ('mode=auto' if mode == 'default' else 'mode=force') in summaries[0]
        assert 'matched=1' in summaries[0] and 'lp_solves=0' in summaries[0]
        assert record['identical_to_timing_pin']
        d = canonical[name]
        seen = set()
        for row in rows:
            proof = by_case[name][row['follower_row']]
            assert row == proof['row']
            resource = proof['resource']; seen.add(resource)
            j = d['resource_names'].index(resource)
            M, upper, rhs = Q(float(row['cap'])),Q(float(row['high_load_upper'])),Q(row['rhs'])
            high = sum(Q(f) for p,f in zip(d['p'],d['F'][j]) if Q(p)>M*Q(f))
            assert 0 <= high <= upper < rhs == Q(d['B'][j])
            checks.append({'instance':name,'mode':mode,'resource':resource,'cap':str(M),
                           'exact_high_capacity':str(high),'rhs':str(rhs),'identical_and_valid':True})
        assert seen == set(d['resource_names'])
        count += len(rows)
    # Other experimental row families must remain inactive under defaults.
    tags = ['resource-price-cap','native-diagonal-policy-cuts','resource-core-price-floor','slack-clause-cglp-cuts',
            'conic-private-rank','radial-policy-bound','optimized-radial-bound','radial-cglp-cuts',
            'radial-value-cglp','packing-maximality-cuts','packing-price-mixing-cuts','conic-exchange-cuts',
            'conic-global-menu-prepare','conic-global-menu','vector-price-bound','critical-price-bound','response-cuts']
    for tag in tags:
        for line in re.findall(r'^\['+re.escape(tag)+r'\].*$',text,re.M):
            assert not any(int(z) for z in re.findall(r'\b(?:added|full_rows|core_rows|main_added|registered|rows)=(\d+)',line)),(name,mode,line)
assert count == len(checks) == 210
for row in json.loads((out/'archive-manifest.json').read_text())['files']:
    path = out/row['archive'];data=path.read_bytes();assert hashlib.sha256(data).hexdigest()==row['archive_sha256']
    if path.suffix=='.gz':data=gzip.decompress(data)
    assert len(data)==row['source_bytes'] and hashlib.sha256(data).hexdigest()==row['source_sha256']
result = {'capture_outcomes':21,'default_caps':105,'forced_caps':105,'off_rows':0,
          'exact_original_pin_identity_and_recertification':True,'other_experimental_families_active':False,
          'lp_calls':0,'checks':checks}
(out/'independent-identity.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k!='checks'}))
