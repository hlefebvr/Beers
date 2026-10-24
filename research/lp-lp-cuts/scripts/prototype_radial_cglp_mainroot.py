#!/usr/bin/env python3
"""Separate recorded named main KKT root points, without native modifications."""
import argparse,json,time
from pathlib import Path
from fractions import Fraction
from prototype_multiresource_price import collect
from verify_critical_price_exact import read_aux,read_mps
from prototype_radial_cglp import branches,separate,radial_at
from prototype_radial_profit_cover import cover


def leader_order(stem,point):
    profit,follower_rows,_=read_aux(Path(str(stem)+'.aux'))
    mps=Path(str(stem)+'.mps.gz')
    if not mps.exists():mps=Path(str(stem)+'.mps')
    rows,matrix,cols,rhs,lower,upper,_=read_mps(mps)
    partner={}
    for row in follower_rows:
        entries=matrix.get(row,{})
        cx={c:v for c,v in entries.items() if c in point}
        cy={c:v for c,v in entries.items() if c in profit}
        if not cx:continue
        assert len(cx)==len(cy)==1 and list(cx.values())==[1] and list(cy.values())==[1] and rhs[row]==1
        y,x=next(iter(cy)),next(iter(cx));assert y not in partner
        partner[y]=x
    assert set(partner)==set(profit)
    return [partner[y] for y in profit]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--points',type=Path,required=True);p.add_argument('--campaign',type=Path,required=True)
    p.add_argument('--previous-audit',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=60);args=p.parse_args();start=time.monotonic()
    observed=json.loads(args.points.read_text());prior=json.loads(args.previous_audit.read_text())['secondary']['both']['records'];results=[]
    for name,captures in observed.items():
        stem=args.campaign/'instances-or-high14'/name;data=collect(stem);upper=float(prior[name]['private_search']['upper']);terms=branches(data,upper);profit_cover=cover(data,Fraction.from_float(upper))
        for label,capture in captures.items():
            if time.monotonic()-start>=args.seconds:break
            assert capture['stage']=='kRoot-kFirst';order=leader_order(stem,capture['point']);x=[capture['point'][key] for key in order];a=[1-v for v in x]
            row={'instance':name,'mode':label,'stage':capture['stage'],'source':data['source'],'upper':upper,'observed_root_bound':capture['dual_bound'],'observed_incumbent':capture['incumbent'],'leader_names':order,'leader_point':x,'availability':a,'policy_value':radial_at(data,a),'cut_count':0,'iterations':[]}
            row['policy_exceeds_upper']=row['policy_value']>upper+1e-6
            row['leader_profit']=sum(v*pi for v,pi in zip(x,data['p']))
            row['profit_cover_required']=float(Fraction(profit_cover['leader_profit_lower']))
            row['profit_cover_violation']=row['profit_cover_required']-row['leader_profit']
            row['profit_cover_normalized_violation']=row['profit_cover_violation']/sum(data['p'])
            row['max_leader_row_violation']=max([0.]+[sum(wi*xi for wi,xi in zip(w,x))-b for w,b in zip(data['W'],data['A'])])
            if row['policy_exceeds_upper']:
                cut=separate(data,terms,a,min(5,args.seconds-(time.monotonic()-start)))
                row['separation']=cut
                if cut.get('status')==0 and cut['repaired_violation']>1e-7:
                    row['cut_count']=1
                    row['iterations']=[{'separation':cut}]
            print(name,label,'bound',row['observed_root_bound'],'policy',row['policy_value'],'profitcovervio',row['profit_cover_violation'],'CGLPvio',row.get('separation',{}).get('repaired_violation'),flush=True)
            results.append(row)
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps({'elapsed_seconds':time.monotonic()-start,'results':results,'note':'Recorded actual main root points at kRoot/kFirst, not later cut closure. Numerical point violation diagnostics and exact per-term cutoff cut certificates; no native performance claim.'},indent=2)+'\n')
    print('DONE',len(results),'points',time.monotonic()-start,flush=True)


if __name__=='__main__':main()
