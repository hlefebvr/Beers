#!/usr/bin/env python3
"""Exact no-LP remaining-profit cover for the radial incumbent disjunction."""
import argparse,json,time
from pathlib import Path
from fractions import Fraction
from prototype_multiresource_price import collect


def cover(data,upper):
    U=Fraction(upper);p=data['p'];P=sum(p);certificates=[]
    for s,(f,b) in enumerate(zip(data['F'],data['B'])):
        g=[Fraction(b*pi)-U*fi for pi,fi in zip(p,f)]
        positive=sorted([i for i,v in enumerate(g) if v>0],key=lambda i:Fraction(p[i],g[i]),reverse=True)
        capacity=-sum(min(Fraction(0),v) for v in g);tau=Fraction(0)
        if capacity<sum(g[i] for i in positive):
            for i in positive:
                if capacity<=g[i]:tau=Fraction(p[i],g[i]);break
                capacity-=g[i]
        K=sum(max(Fraction(0),Fraction(pi)-tau*gi) for pi,gi in zip(p,g))
        certificates.append({'resource':s,'upper_profit':str(K),'tau':str(tau)})
    K=max([U]+[Fraction(c['upper_profit']) for c in certificates])
    return {'U':str(U),'total_profit':P,'remaining_profit_upper':str(K),'leader_profit_lower':str(Fraction(P)-K),'certificates':certificates}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign',type=Path,required=True);parser.add_argument('--previous-audit',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True);args=parser.parse_args();start=time.monotonic()
    previous=json.loads(args.previous_audit.read_text())['secondary']['both']['records'];results=[]
    for name,row in previous.items():
        if int(row['private_search']['dimensions']) not in [5,15,29]:continue
        data=collect(args.campaign/'instances-or-high14'/name)
        result=cover(data,Fraction.from_float(float(row['private_search']['upper'])))
        results.append({'instance':name,'source':data['source'],**result})
        print(name,'interdicted-profit lower',float(Fraction(result['leader_profit_lower'])),flush=True)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps({'elapsed_seconds':time.monotonic()-start,'results':results,'note':'Exact no-LP per-term upper certificates. Cutoff-valid for objective<=U, not every feasible bilevel point.'},indent=2)+'\n')


if __name__=='__main__':main()
