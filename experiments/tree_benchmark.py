"""Small root-only versus local-cut spatial-tree demonstration."""
import argparse
from dataclasses import asdict
import json
from pathlib import Path
import numpy as np
from bilevel_cuts.examples import coupled_tent,absolute_coupling,xor_response
from bilevel_cuts.instances import random_instance
from bilevel_cuts.oracle import optimize_bilevel
from bilevel_cuts.tree import spatial_branch_and_bound


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--seeds',type=int,default=10)
    parser.add_argument('--max-nodes',type=int,default=250)
    parser.add_argument('--rounds',type=int,default=2)
    parser.add_argument('--output',default='results/tree.json')
    args = parser.parse_args()
    instances = [coupled_tent(),absolute_coupling(),xor_response()]
    instances += [random_instance(s,n_x=2,n_y=2,n_extra=4,n_upper=2)
                  for s in range(args.seeds)]
    records = []
    for p in instances:
        optimum = optimize_bilevel(p)
        for family in ('none','value','response','minorant','partition'):
            for local in ((False,) if family=='none' else (False,True)):
                result = spatial_branch_and_bound(p,family,local,args.rounds,
                                                  args.max_nodes,validate_cuts=True)
                assert result.lower_bound<=optimum.value+1e-6
                assert result.upper_bound>=optimum.value-1e-6
                record = {'instance':p.name,'family':family,'local_cuts':local,
                          'true_optimum':optimum.value,**asdict(result)}
                record['incumbent'] = (None if result.incumbent is None
                                       else result.incumbent.tolist())
                records.append(record)
                print(p.name,family,'local' if local else 'root',
                      result.nodes,result.status,flush=True)
        Path(args.output).parent.mkdir(parents=True,exist_ok=True)
        Path(args.output).write_text(json.dumps({'configuration':vars(args),
                                    'records':records},indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
