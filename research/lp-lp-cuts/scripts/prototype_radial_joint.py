#!/usr/bin/env python3
"""Numerical joint price-LP convexification over every radial cutoff term."""
import argparse,json,time
from pathlib import Path
from prototype_radial_cglp import compact,branches
from prototype_multiresource_price import collect

p=argparse.ArgumentParser(description=__doc__);p.add_argument('--campaign',type=Path,required=True);p.add_argument('--cglp-screen',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=30);args=p.parse_args();start=time.monotonic();source=json.loads(args.cglp_screen.read_text());out=[]
for original in source['results']:
    if time.monotonic()-start>=args.seconds:break
    data=collect(args.campaign/'instances-or-high14'/original['instance']);terms=branches(data,original['upper']);rows=[]
    for index,(g,h) in enumerate(terms):
        remaining=args.seconds-(time.monotonic()-start)
        if remaining<=0:break
        cut={'gamma':[str(-v) for v in g],'delta':str(-h)}
        lp=compact(data,original['upper'],[cut],original['radial_floor'],min(3,remaining))
        rows.append({'branch':index,'status':int(lp.status),'objective':float(lp.fun) if lp.success else None,'message':lp.message})
    good=[r['objective'] for r in rows if r['status']==0]
    lower=min(good) if len(rows)==len(terms) and good and all(r['status'] in [0,2] for r in rows) else None
    out.append({'instance':original['instance'],'source':original['source'],'upper':original['upper'],'radial_floor':original['radial_floor'],'branch_lps':rows,'numerical_disjunctive_bound':lower})
args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps({'elapsed_seconds':time.monotonic()-start,'results':out,'note':'Numerical LP strength diagnostics only. No repaired bound/infeasibility certificates.'},indent=2)+'\n')
