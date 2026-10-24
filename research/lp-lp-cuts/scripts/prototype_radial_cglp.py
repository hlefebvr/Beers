#!/usr/bin/env python3
"""Research-only radial cutoff CGLP, with exact per-term residual certificates.

Every generated cut is optimality-valid for objective <= the supplied U.
Closure LP objectives below are numerical diagnostics, NOT bound certificates.
"""
import argparse,json,math,time,warnings
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog,OptimizeWarning
from scipy.sparse import coo_matrix
from prototype_multiresource_price import collect


def lp(c,aub,bub,bounds,seconds,aeq=None,beq=None):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',OptimizeWarning)
        return linprog(c,A_ub=aub,b_ub=bub,A_eq=aeq,b_eq=beq,bounds=bounds,method='highs-ds',options={'threads':1,'time_limit':max(.01,seconds),'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})


def matrix(rows,columns):
    ri=[];ci=[];v=[]
    for r,entries in enumerate(rows):
        for c,x in entries:
            if x:ri.append(r);ci.append(c);v.append(float(x))
    return coo_matrix((v,(ri,ci)),shape=(len(rows),columns)).tocsr()


def compact(data,upper,cuts,floor,seconds):
    n=data['n'];k=len(data['F']);columns=2*n+k
    cost=np.zeros(columns);cost[n:n+k]=data['B'];cost[n+k:]=1
    cap=[math.nextafter(upper/b,math.inf) for b in data['B']]
    rows=[];rhs=[]
    for w,a in zip(data['W'],data['A']):rows.append(list(enumerate(w)));rhs.append(a)
    for i,p in enumerate(data['p']):
        ql=max(0,p-sum(data['F'][r][i]*cap[r] for r in range(k)))
        if ql:rows.append([(i,-ql),(n+k+i,-1)]);rhs.append(-ql)
        rows.append([(i,-p),(n+k+i,-1)]+[(n+r,-data['F'][r][i]) for r in range(k)]);rhs.append(-p)
    if floor is not None:rows.append([(i,-v) for i,v in enumerate(cost)]);rhs.append(-floor)
    for cut in cuts:
        gamma=[Fraction(s) for s in cut['gamma']];delta=Fraction(cut['delta'])
        rows.append([(i,float(g)) for i,g in enumerate(gamma)])
        rhs.append(math.nextafter(float(sum(gamma)-delta),math.inf))
    bounds=[(0,1)]*n+[(0,u) for u in cap]+[(0,p) for p in data['p']]
    result=lp(cost,matrix(rows,columns),rhs,bounds,seconds)
    return result


def branches(data,upper):
    U=Fraction.from_float(upper);p=data['p'];result=[]
    for resource in range(-1,len(data['F'])):
        if resource<0:g=[Fraction(v) for v in p];h=U
        else:g=[Fraction(data['B'][resource]*v)-U*f for v,f in zip(p,data['F'][resource])];h=Fraction(0)
        scale=max([Fraction(1),abs(h)]+[abs(v) for v in g])
        # Downward coefficients and upward RHS enlarge each branch.
        g=[Fraction.from_float(math.nextafter(float(v/scale),-math.inf)) for v in g]
        h=Fraction.from_float(math.nextafter(float(h/scale),math.inf)) if h else Fraction(0)
        result.append((g,h))
    return result


def separate(data,terms,abar,seconds):
    n=data['n'];m=len(data['W']);t=len(terms);block=m+2*n+1;columns=2*n+1+t*block;delta=2*n
    cost=np.r_[abar,-np.asarray(abar),-1,np.zeros(t*block)]
    rows=[];rhs=[];eq=[]
    c=[sum(w)-a for w,a in zip(data['W'],data['A'])]
    for s,(g,h) in enumerate(terms):
        base=2*n+1+s*block
        for i in range(n):
            eq.append([(i,1),(n+i,-1)]+[(base+j,-w[i]) for j,w in enumerate(data['W'])]+[(base+m+i,1),(base+m+n+i,-1),(base+block-1,float(g[i]))])
        rows.append([(delta,1)]+[(base+j,-v) for j,v in enumerate(c)]+[(base+m+i,1) for i in range(n)]+[(base+block-1,float(h))]);rhs.append(0)
    rows.append([(i,1) for i in range(2*n)]);rhs.append(1)
    bounds=[(0,None)]*(2*n)+[(None,None)]+[(0,None)]*(t*block)
    result=lp(cost,matrix(rows,columns),rhs,bounds,seconds,matrix(eq,columns),np.zeros(t*n))
    if not result.success:return {'status':int(result.status),'message':result.message}
    Q=1<<40;gamma=[Fraction(round(float(result.x[i]-result.x[n+i])*Q),Q) for i in range(n)]
    lowers=[];certs=[]
    for s,(g,h) in enumerate(terms):
        base=2*n+1+s*block
        nums=[max(0,round(float(v)*Q)) for v in result.x[base:base+block]]
        mu=nums[:m];up=nums[m:m+n];lo=nums[m+n:m+2*n];tau=Fraction(nums[-1],Q)
        residual=[gamma[i]-Fraction(sum(w[i]*v for w,v in zip(data['W'],mu)),Q)+Fraction(up[i]-lo[i],Q)+g[i]*tau for i in range(n)]
        bound=Fraction(sum(cc*v for cc,v in zip(c,mu))-sum(up),Q)-h*tau+sum(min(Fraction(0),v) for v in residual)
        lowers.append(bound);certs.append({'multiplier_nums':[[i,v] for i,v in enumerate(nums) if v],'term_lower':str(bound)})
    beta=min(lowers);violation=float(beta)-sum(float(g)*a for g,a in zip(gamma,abar))
    return {'status':0,'numerical_cglp_violation':-float(result.fun),'repaired_violation':violation,'gamma':[str(g) for g in gamma],'delta':str(beta),'dual_common_denominator':Q,'term_certificates':certs}


def radial_at(data,a):
    numerator=sum(p*v for p,v in zip(data['p'],a))
    return numerator/max([1.]+[sum(f*v for f,v in zip(row,a))/b for row,b in zip(data['F'],data['B'])])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign',type=Path,required=True);parser.add_argument('--previous-audit',type=Path,required=True)
    parser.add_argument('--radial-screen',type=Path,required=True);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--seconds',type=float,default=60);parser.add_argument('--rounds',type=int,default=5)
    args=parser.parse_args();start=time.monotonic()
    previous=json.loads(args.previous_audit.read_text())['secondary']['both']['records']
    radial={r['instance']:r for r in json.loads(args.radial_screen.read_text())['results']}
    names=[n for n,r in previous.items() if int(r['private_search']['dimensions'])==15]+['OR10x500-0.50_10.dat-50']
    out=[]
    for name in names:
        if time.monotonic()-start>=args.seconds:break
        data=collect(args.campaign/'instances-or-high14'/name);upper=float(previous[name]['private_search']['upper']);terms=branches(data,upper);cuts=[]
        floor=math.nextafter(float(Fraction(radial[name]['certified_radial_lower'])),-math.inf)
        remaining=lambda:max(.01,args.seconds-(time.monotonic()-start))
        base=compact(data,upper,[],None,min(3,remaining()));current=compact(data,upper,[],floor,min(3,remaining()))
        row={'instance':name,'resources':len(data['F']),'source':data['source'],'upper':upper,'radial_floor':floor,'compact_root':float(base.fun) if base.success else None,'iterations':[]}
        for iteration in range(args.rounds):
            if not current.success or remaining()<.05:break
            a=1-current.x[:data['n']];value=radial_at(data,a)
            record={'closure_objective_before':float(current.fun),'policy_at_root':float(value),'policy_exceeds_upper':bool(value>upper+1e-6)}
            if value<=upper+1e-6:record['reason']='root point already satisfies radial cutoff disjunction';row['iterations'].append(record);break
            cut=separate(data,terms,a,min(4,remaining()));record['separation']=cut
            if cut.get('status')!=0 or cut['repaired_violation']<=1e-7:record['reason']='no repaired separating cut';row['iterations'].append(record);break
            cuts.append(cut);current=compact(data,upper,cuts,floor,min(3,remaining()));record['closure_objective_after']=float(current.fun) if current.success else None
            row['iterations'].append(record)
        row['cut_count']=len(cuts);row['final_closure_objective']=float(current.fun) if current.success else None;out.append(row)
        print(name,'root',row['compact_root'],'radial',floor,'cuts',len(cuts),'closure',row['final_closure_objective'],'policy',[round(v['policy_at_root'],3) for v in row['iterations']],flush=True)
    args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps({'elapsed_seconds':time.monotonic()-start,'results':out,'note':'Research only. Each cutoff cut has exact finite-box per-term residual certificate; root LP objective values are not certified bounds. U uses a previously recorded native guarded feasible upper value, not a new C++ delivery path.'},indent=2)+'\n')
    print('DONE',len(out),'cases',time.monotonic()-start,flush=True)


if __name__=='__main__':main()
