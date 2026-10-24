#!/usr/bin/env python3
"""Screen a radial feasible-policy lower bound using exact finite-box certificates.

No timing or native-performance claim is made. Input is the same strict
positive full-support integer packing class as collect(). Each approximate
SciPy dual is rounded to a shared rational denominator; its signed residual
is minimized exactly over a finite variable box. All resource terms must be
covered before the radial minimum is returned.
"""
import sys,time,math,json,warnings,argparse
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog,OptimizeWarning
sys.path.insert(0,str(Path(__file__).resolve().parent))
from prototype_multiresource_price import collect
parser=argparse.ArgumentParser(description="Certified radial-policy root-bound screen; SciPy only selects dual multipliers")
parser.add_argument('--instances-file',type=Path,required=True)
parser.add_argument('--instance-dir',type=Path,required=True)
parser.add_argument('--references-json',type=Path,required=True)
parser.add_argument('--prior-json',type=Path,required=True)
parser.add_argument('--output',type=Path,required=True)
parser.add_argument('--seconds',type=float,default=60.)
args=parser.parse_args()
refs=json.loads(args.references_json.read_text())
prior=json.loads(args.prior_json.read_text())
names=[s.strip() for s in args.instances_file.read_text().splitlines() if s.strip() and not s.startswith('#')]
assert names and len(names)==len(set(names))
start=time.monotonic();Q=1<<40;results=[]
for name in names:
 if time.monotonic()-start>=args.seconds:break
 st=time.monotonic();d=collect(args.instance_dir/name);n=d['n'];W=d['W'];A=d['A'];F=d['F'];B=d['B'];p=d['p'];cvec=[sum(w)-a for w,a in zip(W,A)];m=len(W)
 WW=np.asarray(W,dtype=float);pp=np.asarray(p,dtype=float)
 lp_options={'threads':1,'time_limit':max(.01,args.seconds-(time.monotonic()-start)),'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9}
 with warnings.catch_warnings():
  warnings.simplefilter('ignore',OptimizeWarning)
  basic=linprog(pp,A_ub=-WW,b_ub=-np.asarray(cvec),bounds=(0,1),method='highs-ds',options=lp_options)
 if not basic.success:raise RuntimeError((name,basic.message))
 alpha=[min(0,round(float(v)*Q)) for v in basic.ineqlin.marginals]
 base_num=sum(-cc*aa for cc,aa in zip(cvec,alpha))+sum(min(0,p[i]*Q+sum(W[j][i]*alpha[j] for j in range(m))) for i in range(n))
 certificates=[{'kind':'availability','lp_value':float(basic.fun),'lower':str(max(Fraction(0),Fraction(base_num,Q))),'alpha_nums':alpha}]
 for s,(f,b) in enumerate(zip(F,B)):
  if time.monotonic()-start>=args.seconds:break
  caps=[Fraction(b)*max(Fraction(wi,fi) for wi,fi in zip(w,f))/cc for w,cc in zip(W,cvec) if cc>0]
  if not caps:raise RuntimeError('zero global optimum case not expected')
  cap_exact=min(caps);cap_up=math.nextafter(float(cap_exact),math.inf);cap=Fraction.from_float(cap_up)
  aub=np.zeros((m+n,n+1));aub[:m,:n]=-WW;aub[:m,n]=cvec
  aub[m:,:n]=np.eye(n);aub[m:,n]=-1
  aeq=np.zeros((1,n+1));aeq[0,:n]=f
  lp_options['time_limit']=max(.01,args.seconds-(time.monotonic()-start))
  with warnings.catch_warnings():
   warnings.simplefilter('ignore',OptimizeWarning)
   lp=linprog(np.r_[pp,0],A_ub=aub,b_ub=np.zeros(m+n),A_eq=aeq,b_eq=[b],bounds=(0,cap_up),method='highs-ds',options=lp_options)
  if not lp.success:raise RuntimeError((name,s,lp.message))
  alpha=[min(0,round(float(v)*Q)) for v in lp.ineqlin.marginals[:m]];beta=[min(0,round(float(v)*Q)) for v in lp.ineqlin.marginals[m:]];gamma=round(float(lp.eqlin.marginals[0])*Q)
  residual=[p[i]*Q+sum(W[j][i]*alpha[j] for j in range(m))-beta[i]-f[i]*gamma for i in range(n)]
  residual.append(-sum(cc*aa for cc,aa in zip(cvec,alpha))+sum(beta))
  certified=max(Fraction(0),(Fraction(b*gamma)+cap*sum(min(0,v) for v in residual))/Q)
  certificates.append({'kind':'resource','resource':s,'lp_value':float(lp.fun),'lower':str(certified),'cap':str(cap),'alpha_nums':alpha,'beta_nums':beta,'gamma_num':gamma})
 complete=len(certificates)==len(F)+1
 if complete:
  lower=min(Fraction(v['lower']) for v in certificates)
  lowerf=float(lower)
 else:lower=None;lowerf=None
 usable=[x for x in refs[name] if x.get('status') in ['Optimal','Time limit reached']]
 upper=min(x['primal'] for x in usable if x.get('primal') is not None and math.isfinite(x['primal']))
 row={'instance':name,'n':n,'leader_resources':m,'follower_resources':len(F),'complete':complete,'certified_radial_lower':None if lower is None else str(lower),'radial_lower':lowerf,'reference_upper':upper,'reference_gap_pct':None if lowerf is None else 100*(upper-lowerf)/abs(upper),'plain_final_dual':prior['off']['records'][name]['dual'],'seconds':time.monotonic()-st,'duals_common_denominator':Q,'certificates':certificates,'source':d['source']}
 assert lowerf is None or lowerf<=upper+1e-6*max(1,abs(upper)),(name,lowerf,upper)
 results.append(row);print(name,'radial',lowerf,'upper',upper,'gap%',row['reference_gap_pct'],'sec',row['seconds'],flush=True)
args.output.parent.mkdir(parents=True,exist_ok=True)
args.output.write_text(json.dumps({'elapsed_seconds':time.monotonic()-start,'results':results,'note':'Exact Fraction finite-box dual residual certificates; SciPy only selects multipliers. No native timing claim.'},indent=2)+'\n')
print('DONE',len(results),'of'+str(len(names)),time.monotonic()-start,flush=True)
