#!/usr/bin/env python3
"""Reusable path adapter for the separately preserved executed exact replay.

Only campaign/repository/output path plumbing differs from the executed copy.
Do not run with python -O: assertions perform certificate checks.
"""
from pathlib import Path
from fractions import Fraction as Q
import sys,json,re,hashlib,math
import argparse
parser = argparse.ArgumentParser(description='Replay all 810 OR structures and 6030 native density caps with exact fractions. Run only when timing measurements are idle.')
parser.add_argument('--campaign', type=Path, required=True, help='Campaign root containing frozen inputs, manifests and evaluation-worktree results')
parser.add_argument('--output', type=Path, help='Proof JSON destination; default: CAMPAIGN/or810-density-exact-replay.json')
args = parser.parse_args()
r = Path(__file__).resolve().parents[4]
c = args.campaign.resolve()
sys.path.insert(0, str(r/'research/lp-lp-cuts/scripts'))
from verify_critical_price_exact import read_aux,read_mps
manifest=json.loads((c/'or810-input-manifests.json').read_text())['or810'];inventory=json.loads((c/'full-or-inventory.json').read_text())['records'];logs=c/'evaluation-worktree/results/lp-or810-corrected-full-density_only-s0-300';proofs=[];instrument=False
for item in inventory:
 name=item['stem'];stem=c/'instances-or810'/name;aux=Path(str(stem)+'.aux');mps=Path(str(stem)+'.mps.gz');p,followers,ha=read_aux(aux);senses,A,cols,b,lb,ub,hm=read_mps(mps);assert ha==manifest[aux.name] and hm==manifest[mps.name]
 ys=set(p);xs=cols-ys;n=len(ys);assert n==len(xs) and n>0 and all(v>0 for v in p.values());assert all(lb.get(x,0)==0 and ub.get(x)==1 for x in xs);assert all(lb.get(y,0)==0 and (ub.get(y) is None or ub[y]>=1) for y in ys)
 order=aux.read_text().split('@CONSTRSBEGIN',1)[1].split('@CONSTRSEND',1)[0].split();assert set(order)==followers and len(order)==len(followers)
 objective=[k for k,v in senses.items() if v=='N'];assert len(objective)==1 and not b.get(objective[0],0);assert all(A[objective[0]].get(y,0)==v for y,v in p.items()) and not any(A[objective[0]].get(x,0) for x in xs)
 resources={};partners={}
 for index,row in enumerate(order):
  assert senses[row]=='L';ax={x:v for x,v in A.get(row,{}).items() if x in xs};fy={y:v for y,v in A.get(row,{}).items() if y in ys}
  if ax:
   assert len(ax)==len(fy)==1 and list(ax.values())==list(fy.values())==[1] and b.get(row,0)==1; y=next(iter(fy));x=next(iter(ax));assert y not in partners;partners[y]=x
  else:
   assert b.get(row,0)>0 and all(v>=0 for v in fy.values());resources[index]=(row,fy,b[row])
 assert set(partners)==ys and set(partners.values())==xs and len(resources)==item['raw_resource_count_estimate_aux_constraints_minus_vars']
 budget=set(senses)-followers-set(objective)
 for row in budget:assert senses[row]=='L' and b.get(row,0)>=0 and all(x in xs and v>=0 for x,v in A.get(row,{}).items())
 text=(logs/(name+'.log')).read_text();caps=[dict(re.findall(r'(\w+)=([^ ]+)',line)) for line in text.splitlines() if line.startswith('[density-resource-price-bound-row]')];assert len(caps)==len(resources)
 seen=set()
 for cap in caps:
  j=int(cap['follower_row']);assert j in resources and j not in seen;seen.add(j);row,f,capacity=resources[j];assert int(cap['column'])==2*n+j and int(cap['resource_row'])==len(budget)+j
  M=Q(float(cap['cap']));upper=Q(float(cap['high_load_upper']));rhs=Q(float(cap['rhs']));assert all(Q(float(v))==v for v in [*p.values(),*f.values(),capacity]);assert math.isfinite(float(M)) and M>=0 and rhs==capacity
  high=sum((v for y,v in f.items() if p[y]>M*v),Q(0));assert 0<=high<=upper<rhs,(name,j,high,upper,rhs)
  if not instrument and sum(f.values(),Q(0))>=capacity:instrument=True # M=0 would have highload>=capacity, a rejected false certificate.
  proofs.append({'instance':name,'resource':row,'follower_row':j,'column':int(cap['column']),'cap_binary64':str(M),'exact_high_load':str(high),'reported_upper_binary64':str(upper),'capacity':str(rhs),'strict_margin':str(rhs-high)})
 assert seen==set(resources)
assert len(inventory)==810 and len(proofs)==6030 and instrument
out=args.output.resolve() if args.output else c/'or810-density-exact-replay.json';out.write_text(json.dumps({'instances':810,'caps':6030,'all_exact_strict_deficits_pass':True,'rejected_zero_cap_control':instrument,'proofs':proofs},indent=2)+'\n');print('PASS810structures/6030exactcapcertificates/zero-capnegativecontrol')
