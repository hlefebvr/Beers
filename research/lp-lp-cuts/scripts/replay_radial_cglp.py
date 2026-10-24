#!/usr/bin/env python3
"""Replay radial-cutoff CGLP cuts exactly, with no optimization calls."""
import argparse,json
from fractions import Fraction
from pathlib import Path
from prototype_multiresource_price import collect
from prototype_radial_cglp import branches

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--screen',type=Path,required=True)
parser.add_argument('--instance-dir',type=Path,required=True)
args=parser.parse_args();screen=json.loads(args.screen.read_text());cuts=0;term_count=0
for row in screen['results']:
    data=collect(args.instance_dir/row['instance'])
    assert all(data['source'][key]==row['source'][key] for key in ['mps_sha256','aux_sha256'])
    terms=branches(data,row['upper']);n=data['n'];m=len(data['W']);block=m+2*n+1;c=[sum(w)-a for w,a in zip(data['W'],data['A'])]
    for iteration in row['iterations']:
        cut=iteration.get('separation')
        if not cut or cut.get('status')!=0 or cut['repaired_violation']<=1e-7:continue
        gamma=[Fraction(s) for s in cut['gamma']];Q=cut['dual_common_denominator'];assert len(gamma)==n and Q>0
        assert len(cut['term_certificates'])==len(terms)
        lowers=[]
        for (g,h),cert in zip(terms,cut['term_certificates']):
            nums=[0]*block
            for i,v in cert['multiplier_nums']:
                assert isinstance(v,int) and v>=0 and 0<=i<block
                nums[i]=v
            mu=nums[:m];up=nums[m:m+n];lo=nums[m+n:m+2*n];tau=Fraction(nums[-1],Q)
            e=[gamma[i]-Fraction(sum(w[i]*v for w,v in zip(data['W'],mu)),Q)+Fraction(up[i]-lo[i],Q)+g[i]*tau for i in range(n)]
            beta=Fraction(sum(cc*v for cc,v in zip(c,mu))-sum(up),Q)-h*tau+sum(min(Fraction(0),v) for v in e)
            assert beta==Fraction(cert['term_lower'])
            lowers.append(beta);term_count+=1
        assert min(lowers)==Fraction(cut['delta'])
        cuts+=1
print(json.dumps({'cuts_replayed':cuts,'terms_replayed':term_count,'all_exact_checks_pass':True,'lp_solves':0}))
