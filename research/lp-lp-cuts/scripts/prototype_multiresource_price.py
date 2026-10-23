#!/usr/bin/env python3
"""Research-only exact certificates for multidimensional follower price search.

SciPy selects candidate multipliers/leader points; integer/Fraction arithmetic
certifies all bounds. Arrangement mode must cover ALL vertices before claiming
a global lower bound. Box mode maintains a complete price-domain cover and can
return a valid lower bound at an interrupted frontier. No native solver timing.
"""
from __future__ import annotations
import argparse
from fractions import Fraction
import heapq
import itertools
import json
import math
from pathlib import Path
import time
import warnings
import numpy as np
from scipy.optimize import linprog, OptimizeWarning
from verify_critical_price_exact import read_aux, read_mps, integer, UnsupportedModel, decimal_string


def collect(stem):
    stem = Path(stem)
    mps = Path(str(stem)+'.mps.gz')
    if not mps.exists(): mps = Path(str(stem)+'.mps')
    profit, follower_rows, auxhash = read_aux(Path(str(stem)+'.aux'))
    rows, matrix, columns, rhs, lower, upper, mpshash = read_mps(mps)
    ys = list(profit); leaders = columns-set(ys)
    objs = [r for r in rows if rows[r]=='N']
    if len(objs)!=1 or rhs.get(objs[0],0) or len(leaders)!=len(ys):
        raise UnsupportedModel('requires bijective linear zero-offset model')
    obj = matrix.get(objs[0],{})
    if any(obj.get(x,0) for x in leaders) or any(profit[y]<=0 or obj.get(y,0)!=profit[y] for y in ys):
        raise UnsupportedModel('requires identical positive follower/leader profits')
    if any(lower.get(x,0)!=0 or upper.get(x)!=1 for x in leaders):
        raise UnsupportedModel('leader boxes must be [0,1]')
    if any(lower.get(y,0)!=0 or (upper.get(y) is not None and upper[y]<1) for y in ys):
        raise UnsupportedModel('unsupported follower bounds')
    budgets = sorted(set(rows)-follower_rows-set(objs)); resources=[]; partner={}
    for r in budgets:
        if rows[r]!='L' or rhs.get(r,0)<0 or any(c not in leaders or v<0 for c,v in matrix.get(r,{}).items()):
            raise UnsupportedModel('leader budgets must be nonnegative leader-only rows')
    for r in follower_rows:
        e=matrix.get(r,{}); cx={c:v for c,v in e.items() if c in leaders}; dy={c:v for c,v in e.items() if c in profit}
        if rows[r]!='L': raise UnsupportedModel('requires follower <= rows')
        if cx:
            if len(cx)!=1 or len(dy)!=1 or list(cx.values())!=[1] or list(dy.values())!=[1] or rhs.get(r,0)!=1:
                raise UnsupportedModel('requires exact unit gates')
            x,y=next(iter(cx)),next(iter(dy))
            if y in partner or x in partner.values(): raise UnsupportedModel('nonbijective gates')
            partner[y]=x
        else:
            if set(dy)!=set(ys) or any(v<=0 for v in dy.values()) or rhs.get(r,0)<0:
                raise UnsupportedModel('requires positive full-support follower resources')
            resources.append(r)
    if set(partner)!=set(ys) or not resources or not budgets:
        raise UnsupportedModel('missing gates/resources/budgets')
    resources.sort()
    return {'instance':stem.name,'n':len(ys),'p':[integer(profit[y],'profit') for y in ys],
        'F':[[integer(matrix[r][y],'resource') for y in ys] for r in resources],
        'B':[integer(rhs.get(r,0),'capacity') for r in resources],
        'W':[[integer(matrix.get(r,{}).get(partner[y],0),'leader weight') for y in ys] for r in budgets],
        'A':[integer(rhs.get(r,0),'leader capacity') for r in budgets],
        'source':{'mps':str(mps),'mps_sha256':mpshash,'aux_sha256':auxhash}}


def rationalize_nonnegative(values, denominator):
    if not all(math.isfinite(float(v)) for v in values): raise ValueError('nonfinite LP multiplier')
    return [max(0,round(float(v)*denominator)) for v in values]


def leader_point(model, values, denominator):
    X=[min(denominator,max(0,round(float(x)*denominator))) for x in values]
    acts=[sum(w*x for w,x in zip(row,X)) for row in model['W']]
    scale=min([Fraction(1)]+[Fraction(a*denominator,v) for a,v in zip(model['A'],acts) if v>a*denominator])
    X=[x*scale.numerator for x in X]; denominator*=scale.denominator
    assert all(sum(w*x for w,x in zip(row,X))<=a*denominator for row,a in zip(model['W'],model['A']))
    return X,denominator


def gain(model, price):
    return [max(Fraction(0),Fraction(p)-sum(a[i]*lam for a,lam in zip(model['F'],price))) for i,p in enumerate(model['p'])]


def exact_upper(model, price, X, denominator):
    return sum(b*lam for b,lam in zip(model['B'],price))+sum(g*Fraction(denominator-x,denominator) for g,x in zip(gain(model,price),X))


def exact_lower(model, low, high, M, denominator):
    # For every lambda in [low,high], g(lambda)>=g(high) and B.lambda>=B.low.
    value=sum(b*lam for b,lam in zip(model['B'],low))-Fraction(sum(a*m for a,m in zip(model['A'],M)),denominator)
    for i,g in enumerate(gain(model,high)):
        value+=min(g,Fraction(sum(row[i]*m for row,m in zip(model['W'],M)),denominator))
    return max(Fraction(0),value)


class Oracle:
    def __init__(self,model,bits,seconds,max_lps):
        self.model=model; self.q=1<<bits; self.started=time.monotonic(); self.seconds=seconds; self.max_lps=max_lps; self.calls=0
        self.W=np.asarray(model['W'],dtype=float); self.A=np.asarray(model['A'],dtype=float)
        self.upper=None; self.best=None
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',OptimizeWarning)
            lp=linprog(-np.asarray(model['p'],dtype=float),A_ub=model['F'],b_ub=model['B'],bounds=(0,1),method='highs-ds',options={'threads':1})
        if not lp.success: raise ValueError('initial follower LP failed')
        price=[Fraction(v,self.q) for v in rationalize_nonnegative(-lp.ineqlin.marginals,self.q)]
        self.update(price,[0]*model['n'],self.q)
    def expired(self): return time.monotonic()-self.started>=self.seconds or self.calls>=self.max_lps
    def update(self,price,X,denominator):
        upper=exact_upper(self.model,price,X,denominator)
        if self.upper is None or upper<self.upper:
            self.upper=upper; self.best={'price':[str(x) for x in price],'leader_numerators':X,'leader_denominator':denominator}
    def solve(self,price):
        if self.expired(): return None
        costs=-np.asarray([float(v) for v in gain(self.model,price)])
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',OptimizeWarning)
            lp=linprog(costs,A_ub=self.W,b_ub=self.A,bounds=(0,1),method='highs-ds',options={'threads':1,'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9,'time_limit':max(.001,self.seconds-(time.monotonic()-self.started))})
        self.calls+=1
        if not lp.success: return None
        M=rationalize_nonnegative(-lp.ineqlin.marginals,self.q)
        X,den=leader_point(self.model,lp.x,self.q)
        self.update(price,X,den)
        return M
    def result(self,lower,**kwargs):
        if lower is not None and lower>self.upper: raise ValueError('exact lower exceeds exact upper')
        return {'instance':self.model['instance'],'items':self.model['n'],'follower_resources':len(self.model['F']),'leader_budgets':len(self.model['W']),
            'lower':None if lower is None else str(lower),'lower_decimal':None if lower is None else decimal_string(lower),
            'upper':str(self.upper),'upper_decimal':decimal_string(self.upper),'relative_gap':None if lower is None else float((self.upper-lower)/max(Fraction(1),abs(self.upper))),
            'lp_calls':self.calls,'seconds':time.monotonic()-self.started,'exact_upper_certificate':self.best,'source':self.model['source'],**kwargs}


def vertices(model):
    if len(model['F'])!=2: raise UnsupportedModel('arrangement requires exactly2resources')
    a,b=model['F']; p=model['p']; n=model['n']; out={(0,0,1)}
    def put(x,y,q):
        if q<0:x,y,q=-x,-y,-q
        if q==0 or x<0 or y<0:return
        g=math.gcd(math.gcd(x,y),q);out.add((x//g,y//g,q//g))
    for i in range(n):put(p[i],0,a[i]);put(0,p[i],b[i])
    for i in range(n):
        for j in range(i):put(p[i]*b[j]-b[i]*p[j],a[i]*p[j]-p[i]*a[j],a[i]*b[j]-b[i]*a[j])
    return sorted(out,key=lambda v:Fraction(model['B'][0]*v[0]+model['B'][1]*v[1],v[2]))


def run_vertices(model,args):
    oracle=Oracle(model,args.bits,args.seconds,args.max_lps)
    prices=vertices(model); lower=None; solved=0; cheap=0; last=None; checked=0
    for P,R,Q in prices:
        price=[Fraction(P,Q),Fraction(R,Q)]
        trivial=Fraction(model['B'][0]*P+model['B'][1]*R,Q)
        if trivial>=oracle.upper:
            certified=trivial;cheap+=1
        else:
            if oracle.expired(): break
            if last is not None:
                certified=exact_lower(model,price,price,last,oracle.q)
            else:certified=trivial
            if certified<oracle.upper:
                M=oracle.solve(price)
                if M is None:break
                last=M;solved+=1
                certified=max(certified,exact_lower(model,price,price,M,oracle.q))
        lower=certified if lower is None else min(lower,certified)
        checked+=1
    complete=checked==len(prices)
    return oracle.result(lower if complete else None,mode='vertices',complete=complete,arrangement_vertices=len(prices),vertices_checked=checked,leader_lps=solved,trivial_price_screened=cheap,minimum_checked_lower=str(lower))


def run_boxes(model,args):
    oracle=Oracle(model,args.bits,args.seconds,args.max_lps)
    d=len(model['F']); low=tuple(Fraction(0) for _ in range(d))
    high=tuple(max(Fraction(p,a) for p,a in zip(model['p'],row)) for row in model['F'])
    serial=itertools.count(); heap=[]; evaluated=0
    def bound(lo,hi):
        nonlocal evaluated
        M=oracle.solve(hi)
        if M is None:M=[0]*len(model['A'])
        evaluated+=1
        return exact_lower(model,lo,hi,M,oracle.q)
    heapq.heappush(heap,(bound(low,high),next(serial),low,high)); splits=0
    while heap and not oracle.expired() and len(heap)<args.max_boxes:
        lb,ident,lo,hi=heap[0]
        if oracle.upper-lb<=Fraction(str(args.relative_gap))*max(Fraction(1),abs(oracle.upper)):break
        r=max(range(d),key=lambda k:float(model['B'][k]*(hi[k]-lo[k])))
        mid=(lo[r]+hi[r])/2
        if mid==lo[r] or mid==hi[r]:break
        hi1=list(hi);hi1[r]=mid;lo2=list(lo);lo2[r]=mid
        left=(lo,tuple(hi1));right=(tuple(lo2),hi)
        # Parent remains in the cover until BOTH child bounds have been computed.
        children=[(bound(l,h),next(serial),l,h) for l,h in (left,right)]
        heapq.heappop(heap)
        for child in children:heapq.heappush(heap,child)
        splits+=1
    return oracle.result(heap[0][0],mode='boxes',complete_cover=True,frontier_boxes=len(heap),boxes_evaluated=evaluated,splits=splits)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('instance');p.add_argument('--mode',choices=('vertices','boxes'),default='boxes');p.add_argument('--seconds',type=float,default=20);p.add_argument('--max-lps',type=int,default=30000);p.add_argument('--max-boxes',type=int,default=10000);p.add_argument('--bits',type=int,default=40);p.add_argument('--relative-gap',type=float,default=.005)
    args=p.parse_args();model=collect(args.instance)
    result=run_vertices(model,args) if args.mode=='vertices' else run_boxes(model,args)
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
