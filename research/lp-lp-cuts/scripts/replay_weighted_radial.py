#!/usr/bin/env python3
"""Replay exact weighted radial guarantees; no LP optimization calls."""
import argparse,json
from pathlib import Path
from fractions import Fraction
from prototype_multiresource_price import collect
from prototype_weighted_radial import certificate

p=argparse.ArgumentParser(description=__doc__);p.add_argument('--screen',type=Path,required=True);p.add_argument('--instance-dir',type=Path,required=True);args=p.parse_args();screen=json.loads(args.screen.read_text());count=0
for row in screen['results']:
    selected=row['best_certificate']
    if not selected:continue
    data=collect(args.instance_dir/row['instance'])
    assert all(data['source'][key]==row['source'][key] for key in ['mps_sha256','aux_sha256'])
    Q=selected['common_denominator'];assert Q>0
    assert all(isinstance(v,int) and 0<=v<=Q for v in selected['theta_nums'])
    assert all(isinstance(v,int) and v>=0 for mu in selected['mu_nums'] for v in mu)
    replay=certificate(data,Fraction(selected['trial']),selected['theta_nums'],selected['mu_nums'],Q)
    for key in ['guarantee','availability_lower','resource_certificates']:
        assert replay[key]==selected[key],(row['instance'],key)
    count+=1
fixture={'n':2,'p':[1,1],'F':[[20,40],[40,20]],'B':[20,39],'W':[[1,1]],'A':[Fraction(1,10)]}
s=screen['control']['best_certificate'];check=certificate(fixture,Fraction(s['trial']),s['theta_nums'],s['mu_nums'],s['common_denominator']);assert check['guarantee']==s['guarantee'];count+=1
print(json.dumps({'certificates_replayed':count,'all_exact_checks_pass':True,'lp_solves':0}))
