"""Small external check on faithful continuous BOLIB v2 examples."""
import argparse
import json
from pathlib import Path
import platform
import time
import numpy as np
import scipy
from bilevel_cuts.public_instances import public_instances,REFERENCE_VALUES,ARCHIVE_URL,ARCHIVE_SHA256
from bilevel_cuts.oracle import enumerate_regions,optimize_bilevel
from bilevel_cuts.cuts import box_vertices
from experiments.benchmark import run_method,summarize


METHODS=['hpr','mccormick','value','response_norm','partition_norm',
         'minorant','mc_response_norm','mc_partition_norm']


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rounds',type=int,default=8)
    parser.add_argument('--output',default='results/public7.json')
    args=parser.parse_args()
    started=time.perf_counter()
    records=[]
    target=Path(args.output);target.parent.mkdir(parents=True,exist_ok=True)
    for p in public_instances():
        regions=enumerate_regions(p)
        optimum=optimize_bilevel(p,regions=regions)
        if not optimum.success or abs(optimum.value-REFERENCE_VALUES[p.name])>1e-6:
            raise ArithmeticError('Public reference optimum mismatch: '+p.name)
        midpoint=(p.x_lower+p.x_upper)/2
        left_hi,right_lo=p.x_upper.copy(),p.x_lower.copy()
        left_hi[0],right_lo[0]=midpoint[0],midpoint[0]
        domains=[('root',p.x_lower,p.x_upper),('left',p.x_lower,left_hi),
                 ('right',right_lo,p.x_upper),
                 ('deep',.75*p.x_lower+.25*p.x_upper,.25*p.x_lower+.75*p.x_upper)]
        for domain,lo,hi in domains:
            optimum=optimize_bilevel(p,lo,hi,regions)
            record={'instance':p.name,'domain':domain,'status':optimum.status,
                    'source_reference_value':REFERENCE_VALUES[p.name],
                    'x_lower':lo.tolist(),'x_upper':hi.tolist()}
            if optimum.success:
                vertex_results=[p.follower(x) for x in box_vertices(lo,hi)]
                record.update({'optimum':optimum.value,'nx':p.n_x,'ny':p.n_y,
                               'follower_rows':p.n_rows,
                               'box_envelope_supported':all(r.success for r in vertex_results),
                               'methods':{}})
                for method in METHODS:
                    result=run_method(p,method,lo,hi,regions,args.rounds)
                    if result['bound']>optimum.value+1e-6:
                        raise ArithmeticError('Public bound exceeds optimum: '+p.name+'/'+method)
                    record['methods'][method]=result
            records.append(record)
        output={'configuration':{'rounds':args.rounds,'methods':METHODS,
                                 'response_coefficient_limit':1000.,
                                 'regularization_objective_tolerance':1e-6},
                'source':{'archive_url':ARCHIVE_URL,'archive_sha256':ARCHIVE_SHA256},
                'versions':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__},
                'records':records,'elapsed_s':time.perf_counter()-started,
                'summary':summarize(records)}
        target.write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
        print(p.name,'reference verified; root and three local domains complete',flush=True)


if __name__=='__main__':
    main()
