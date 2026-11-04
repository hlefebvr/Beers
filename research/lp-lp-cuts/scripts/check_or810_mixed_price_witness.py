#!/usr/bin/env python3
"""Tiny exact nonimplication witness for mixed packing price/activity cuts.

No LP, native solver, build, case scan or benchmark is invoked. The stated
EF is checked explicitly; this does not assert untouched facade equivalence.
"""
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
import prototype_density_resource_dual_bound as density

ROOT=Path(__file__).resolve().parents[1]

def main():
    p=[Q(3),Q(2),Q(1)];F=[[Q(1)]*3];b=[Q(3,2)];M=Q(2)
    data=density.model(list(map(str,p)),[list(map(str,row)) for row in F],list(map(str,b)))
    assert density.select(data,0)['certificate']['represented_bound']==2.
    # Small genuine leader budget, identical positive follower/leader profit.
    x=[Q(1,4),Q(0),Q(0)];y=[Q(3,4),Q(1,4),Q(1,2)]
    lam=[Q(2)];eta=[Q(1),Q(0),Q(0)];nu=[Q(0),Q(0),Q(1)];z=[Q(3,4),Q(0),Q(0)]
    assert sum(x)<=Q(1,4)
    assert all(0<=xx<=1 and 0<=yy<=1-xx for xx,yy in zip(x,y))
    resource_slack=b[0]-sum(y);assert resource_slack==0
    assert 0<=lam[0]<=M and lam[0]/M+resource_slack/b[0]<=1
    assert all(lam[0]+ee-vv==pp for pp,ee,vv in zip(p,eta,nu))
    # Gate eta<=profit is the common canonical bound, and ordinary stationarity
    # FBBT with lambda<=2, eta<=p gives the valid boxed-relaxation nu<=2.
    assert all(0<=ee<=pp and 0<=vv<=2 for pp,ee,vv in zip(p,eta,nu))
    assert all(ee/pp+(1-xx-yy)<=1 for pp,xx,yy,ee in zip(p,x,y,eta))
    assert all(vv/2+yy<=1 for vv,yy in zip(nu,y))
    facets=[]
    for pp,xx,yy,ee,zz in zip(p,x,y,eta,z):
        assert max(Q(0),ee-pp*(1-xx))<=zz<=min(ee,pp*xx)
        assert max(Q(0),ee-pp*yy)<=zz<=min(ee,pp*(1-yy))
        # OE1,OE2,C1,C2 for actual unit boxes and eta upper pp.
        facets.append([ee,pp*xx,ee,pp*(1-yy)])
    profit=sum(pp*yy for pp,yy in zip(p,y));base=profit-b[0]*lam[0]-sum(eta)
    assert base+sum(z)==0
    assert all(base+sum(facets[i][f] for i,f in enumerate(choice))>=0 for choice in product(range(4),repeat=3))
    assert b[0]*lam[0]<=profit
    mixed_activity=lam[0]+(M-p[2])*y[2]
    assert mixed_activity==Q(5,2)>M
    # Actual follower KKT points, independently checked: one leader-feasible,
    # another with y3 positive over the unrestricted availability cube.
    true=density.check_kkt(data,[Q(3,4),Q(3,4),0],[2],[1,0,0],[0,0,1],[Q(3,4),1,1])
    assert Q(true['exact_profit'])==Q(15,4)
    positive=density.check_kkt(data,[0,Q(1,2),1],[1],[2,1,0],[0,0,0],[0,Q(1,2),1])
    assert 1+(M-p[2])*1==M
    # Exact objective for leader xsum<=1/4: a1>=3/4, a2>=3/4 and
    # a1+a2>=7/4. Greedy fills a1 and then1.5-a1 from item2, so Phi=4-x1.
    # Hence optimum15/4 is attained by the first true KKT point.
    output={'lp_calls':0,'native_solves':0,'builds':0,'official_case_scans':0,
        'p':list(map(str,p)),'F':[list(map(str,row)) for row in F],'b':list(map(str,b)),
        'leader_budget':'x0+x1+x2<=1/4','density_resource_cap':'2',
        'x':list(map(str,x)),'y':list(map(str,y)),'lambda':list(map(str,lam)),
        'eta':list(map(str,eta)),'nu':list(map(str,nu)),'sd_z':list(map(str,z)),
        'exact_relaxation_point_objective':str(profit),'exact_true_optimum':'15/4',
        'exact_sd_activity':str(base+sum(z)),'all_64_native_corner_aggregates_pass':True,
        'mixed_row':'lambda_resource+y_low_profit<=2','exact_mixed_activity':str(mixed_activity),
        'exact_violation':str(mixed_activity-M),'true_KKT':true,'positive_y_cube_KKT':positive,
        'scope':'Specified raw-box KKT relaxation, all individual pair hulls and FULL native SD EF OE1/OE2/C1/C2 families; not full facade/root equivalence, and no scalar critical-price floor included',
        'novelty':'Elementary disjunctive convexification; no novelty claim'}
    path=ROOT/'results/or810_mixed_price_witness.json';path.write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps({'checks':'passed','relaxation_objective':str(profit),'true_optimum':'15/4',
        'mixed_violation':str(mixed_activity-M),'LPs':0,'native_solves':0,'output':str(path)}))

if __name__=='__main__':main()
