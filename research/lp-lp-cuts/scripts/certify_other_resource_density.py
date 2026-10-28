#!/usr/bin/env python3
"""Source-only exact controls and plan. Deliberately no numerical LP path."""
import argparse
from fractions import Fraction as Q
import hashlib,json,math
from pathlib import Path
import prototype_density_resource_dual_bound as density
R=Path(__file__).resolve().parents[1]

def upper(data,r,M,prices):
 p,F,b=density.validate(data);M=density.rational(M);others=[j for j in range(len(F)) if j!=r]
 assert M>=0 and len(prices)==len(others)
 pi=[max(Q(0),density.rational(x)) for x in prices];H=[i for i in range(len(p)) if p[i]>M*F[r][i]]
 U=sum(b[j]*v for j,v in zip(others,pi))+sum(max(Q(0),F[r][i]-sum(F[j][i]*v for j,v in zip(others,pi))) for i in H)
 assert U<b[r],'strict target-load deficit required'
 return {'M':str(M),'H':H,'other_rows':others,'prices':list(map(str,pi)),'exact_load_upper':str(U),'exact_margin':str(b[r]-U)}

def attain(data,r,t,y):
 p,F,b=density.validate(data);t=Q(t);y=list(map(Q,y));assert t>=0
 assert len(y)==len(p) and all(0<=v<=1 for v in y)
 assert all(sum(v*z for v,z in zip(row,y))<=cap for row,cap in zip(F,b))
 if t>0:assert sum(v*z for v,z in zip(F[r],y))==b[r]
 assert all(v==0 or pp>=t*f for v,pp,f in zip(y,p,F[r]))
 lam=[Q(0)]*len(F);lam[r]=t;mu=[max(Q(0),pp-t*f) for pp,f in zip(p,F[r])];nu=[max(Q(0),t*f-pp) for pp,f in zip(p,F[r])]
 return density.check_kkt(data,y,lam,mu,nu,y)

def controls():
 d=density.model([3,2,1],[[1,1,1],[1,1,'1/8']],['3/2','7/8'])
 c=upper(d,0,1,[1]);assert Q(c['exact_load_upper'])==Q(7,8)
 assert density.select(d,0)['certificate']['represented_bound']==2.
 k=attain(d,0,1,['1/2',0,1]);assert Q(k['exact_profit'])==Q(5,2)
 omitted=[Q(3,4),Q(0),Q(1)];assert sum(omitted)==Q(7,4) and sum(a*v for a,v in zip(map(Q,d['F'][1]),omitted))==Q(7,8)
 U=Q(7,8)+max(Q(0),1-Q(1,8));assert U==Q(7,4)>Q(3,2)
 equal=density.model([3,2,1],[[1,1,1],[1,1,'1/8']],['3/2','3/2']);equal_kkt=attain(equal,0,2,[1,'1/2',0])
 failures=0
 for fn in [lambda:upper(d,0,Q(1,2),[1]),lambda:upper(equal,0,1,[1]),lambda:upper(d,0,1,[float('nan')]),lambda:upper(d,0,1,[1,1]),lambda:upper(d,0,1,[-1]),lambda:attain(d,0,1,[1,0,'1/2']),lambda:attain(d,0,2,['1/2',0,1])]:
  try:fn()
  except (AssertionError,ValueError,OverflowError):failures+=1
  else:raise AssertionError('invalid control accepted')
 zero=density.model([3,2,1,7],[[1,1,1,0],[1,1,'1/8',1]],['3/2','7/8']);assert upper(zero,0,1,[1])['exact_load_upper']=='7/8';attain(zero,0,1,['1/2',0,1,0])
 return {'lp_calls':0,'official_case_scans':0,'model':d,'row_only_bound':'2','stronger_upper':c,'attained_KKT':k,'omitted_target_maximum':'7/4','omitted_target_primal':list(map(str,omitted)),'equality_deficit_refusal_KKT':equal_kkt,'negative_controls':failures,'zero_target_weight_control':True,'scope':'cube-wide ALL follower-optimal KKT; attainment not promised for true leader budget'}

def prepare():
 source,selected=density.source_selection();rows=[]
 for old,item in zip(source['records'],selected):
  names=old['data']['resource_names'];chosen=set(sorted(names)[:7])
  rows.append({'instance':item['instance'],'source_record_sha256':item['source_record_sha256'],'input_sha256':item['input_sha256'],'resources':[{'row_index':i,'row_name':n,'selected':n in chosen,'status':'queued fixed half-density trial' if n in chosen else 'unattempted by predeclared budget'} for i,n in enumerate(names)]})
 paths=[Path(__file__),R/'docs/other_resource_density_bound.md',density.SOURCE,Path(density.__file__)]
 plan={'status':'SOURCE ONLY; no LP implementation or official scan','cases':7,'selected':rows,'max_lp_calls':49,'max_lp_calls_per_case':7,'seconds_per_call_including_setup':2,'seconds_per_case_including_binding':10,'simplex_iterations_per_call':200000,'solver_threads':1,'selection':'first seven original resource names lexically per case; one trial M=up(simple represented Mr/2); no adaptive bisection or replacement','source_sha256':{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},'gates':['/home/tkleinert/bench-campaigns/lp-response-lungo-20261023/high7-density-price-bound-controller-complete.txt','separately reviewed future LP implementation','explicit root scheduling'],'retain':'all15rows/case, including8predeclaredunattempted, inactive,miss,unknown,timeout,refusal,overrun','lp_calls_so_far':0,'pure_controls':controls()}
 (R/'results/other-resource-density-plan.json').write_text(json.dumps(plan,indent=2)+'\n')

if __name__=='__main__':
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--prepare-only',action='store_true');args=ap.parse_args()
 result=controls();(R/'results/other-resource-density-analytic.json').write_text(json.dumps(result,indent=2)+'\n')
 if args.prepare_only:prepare()
 print(json.dumps({'lp_calls':0,'official_case_scans':0,'negative_controls':result['negative_controls'],'exact_stronger_bound':'1','row_only_bound':'2','attained':'1','LP_implementation':'absent'}))
