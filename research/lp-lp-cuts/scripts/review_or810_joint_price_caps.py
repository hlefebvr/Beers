#!/usr/bin/env python3
"""Zero-LP diagnostic: joint rows versus printed incumbent aggregate.

Printed incumbents are strength guidance, NOT independently certified upper
bounds. This script does not install or certify an incumbent cutoff.
"""
import csv
from fractions import Fraction as Q
import hashlib
import json
from pathlib import Path
from screen_or810_joint_price_caps import two_support

ROOT=Path(__file__).resolve().parents[1]
SOURCE=ROOT/'results/or810_joint_price_caps/screen.json'
INC=ROOT/'results/or810_corrected_full_results/auto-unsolved-gaps.csv'

def main():
    d=json.loads(SOURCE.read_text());raw=json.loads(Path(d['source']).read_text())
    by={c['instance']:c for c in raw['results']}
    incumbents={r['instance']:Q(r['primal']) for r in csv.DictReader(INC.open())}
    rows=[]
    for c in d['cases']:
        b=list(map(Q,by[c['instance']]['data']['b']))
        for row in c['rows']:
            if 'certificate' not in row:continue
            cert=row['certificate'];r,s=cert['anchor'],cert['other'];Mr,Ms=Q(cert['Mr']),Q(cert['Ms'])
            rhs=Q(cert['publication_rhs_exact'])/(Mr*Ms)
            current=two_support(b[r],b[s],incumbents[c['instance']],Mr,Ms,1/Mr,1/Ms)
            enlarged=two_support(b[r],b[s],incumbents[c['instance']]*Q(101,100),Mr,Ms,1/Mr,1/Ms)
            rows.append({'instance':c['instance'],'anchor':r,'other':s,'represented_normalized_rhs':str(rhs),
                'printed_incumbent':str(incumbents[c['instance']]),'support_box_plus_printed_incumbent_aggregate':str(current),
                'support_box_plus_101pct_printed_incumbent_aggregate':str(enlarged),
                'strict_beyond_printed_incumbent_aggregate':current>rhs,
                'strict_beyond_101pct_printed_incumbent_aggregate':enlarged>rhs})
    out={'joint_screen_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
         'incumbent_csv_sha256':hashlib.sha256(INC.read_bytes()).hexdigest(),'lp_calls':0,
         'scope':'strength diagnostic only; printed incumbents not independently certified; no cutoff installed',
         'native_SD_redundancy_condition':'full native relaxation enforces b_resource*lambda<=p*y and current objective cutoff',
         'rows':rows,'count':len(rows),
         'strict_beyond_printed_incumbent_aggregate':sum(r['strict_beyond_printed_incumbent_aggregate'] for r in rows),
         'strict_beyond_101pct_printed_incumbent_aggregate':sum(r['strict_beyond_101pct_printed_incumbent_aggregate'] for r in rows)}
    target=SOURCE.parent/'incumbent-aggregate-review.json';target.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k!='rows'}))
if __name__=='__main__':main()
