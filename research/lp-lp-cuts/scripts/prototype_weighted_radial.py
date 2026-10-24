#!/usr/bin/env python3
"""Weighted radial-policy synthesis with exact arbitrary-multiplier certificates."""
import argparse,json,math,time,warnings
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog,OptimizeWarning
from scipy.sparse import coo_matrix
from prototype_multiresource_price import collect


def trial(data,value,seconds):
    n=data['n'];m=len(data['W']);k=len(data['F']);block=m+n;cols=n+(k+1)*block
    rows=[];rr=[];cc=[];vv=[];rhs=[];c=[sum(w)-a for w,a in zip(data['W'],data['A'])]
    for term in range(k+1):
        start=n+term*block
        coeff=data['p'] if term==0 else [p-(value/data['B'][term-1])*f for p,f in zip(data['p'],data['F'][term-1])]
        for i in range(n):
            row=len(rhs)
            rr.append(row);cc.append(i);vv.append(-coeff[i])
            for j,w in enumerate(data['W']):rr.append(row);cc.append(start+j);vv.append(w[i])
            rr.append(row);cc.append(start+m+i);vv.append(-1);rhs.append(0)
        row=len(rhs)
        for j,v in enumerate(c):rr.append(row);cc.append(start+j);vv.append(-v)
        for i in range(n):rr.append(row);cc.append(start+m+i);vv.append(1)
        rhs.append(-value if term==0 else 0)
    matrix=coo_matrix((np.asarray(vv,dtype=float),(rr,cc)),shape=(len(rhs),cols)).tocsr()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',OptimizeWarning)
        result=linprog(np.zeros(cols),A_ub=matrix,b_ub=rhs,bounds=[(0,1)]*n+[(0,None)]*((k+1)*block),method='highs-ds',options={'threads':1,'time_limit':max(.01,seconds),'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
    if not result.success:return {'status':int(result.status),'message':result.message}
    Q=1<<40;theta=[min(Q,max(0,round(float(v)*Q))) for v in result.x[:n]]
    mu=[[max(0,round(float(v)*Q)) for v in result.x[n+t*block:n+t*block+m]] for t in range(k+1)]
    return {'status':0,**certificate(data,Fraction.from_float(value),theta,mu,Q)}


def certificate(data,value,theta,mu,Q):
    n=data['n'];m=len(data['W']);c=[sum(w)-a for w,a in zip(data['W'],data['A'])];p=data['p']
    def weighted(murow):return [sum(w[i]*v for w,v in zip(data['W'],murow)) for i in range(n)]
    w0=weighted(mu[0]);L0=Fraction(sum(cc*v for cc,v in zip(c,mu[0]))+sum(min(0,p[i]*theta[i]-w0[i]) for i in range(n)),Q)
    branches=[];lower=L0
    if L0>0:
        for s,(f,b) in enumerate(zip(data['F'],data['B'])):
            wm=weighted(mu[s+1]);den=value.denominator;num=value.numerator
            residual=[den*b*(p[i]*theta[i]-wm[i])-num*f[i]*theta[i] for i in range(n)]
            Bs=Fraction(den*b*sum(cc*v for cc,v in zip(c,mu[s+1]))+sum(min(0,v) for v in residual),Q*den)
            ratio=value+min(Fraction(0),Bs)/(min(Fraction(fi,pi) for fi,pi in zip(f,p))*L0)
            branches.append({'resource':s,'residual_lower':str(Bs),'corrected_ratio_lower':str(ratio)})
            lower=min(lower,ratio)
    else:lower=Fraction(0)
    lower=max(Fraction(0),lower)
    return {'trial':str(value),'guarantee':str(lower),'guarantee_decimal':float(lower),'availability_lower':str(L0),'theta_nums':theta,'mu_nums':mu,'common_denominator':Q,'resource_certificates':branches}


def optimize(data,low,high,rounds,deadline):
    history=[];best=None
    for iteration in range(rounds):
        remaining=deadline-time.monotonic()
        if remaining<=.05:break
        mid=(low+high)/2;result=trial(data,mid,min(1,remaining));record={'trial':mid,'status':result['status']}
        if result['status']==0:
            guarantee=result['guarantee_decimal'];record['certified_guarantee']=guarantee
            if best is None or guarantee>best['guarantee_decimal']:best=result
            low=max(low,min(mid,guarantee))
            if mid-low>max(1e-6,abs(mid)*1e-7):
                record['certificate_loss']=mid-low
                if guarantee<=low:high=mid
        else:
            # Failed/numerically infeasible trials only guide this heuristic
            # search. No impossible-value certificate is claimed.
            high=mid
            if result['status']!=2:record['message']=result.get('message')
        history.append(record)
    return {'best_certificate':best,'history':history,'lower_search_bracket':low,'upper_search_bracket':high}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign',type=Path,required=True);parser.add_argument('--previous-audit',type=Path,required=True)
    parser.add_argument('--radial-screen',type=Path,required=True);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--seconds',type=float,default=60);parser.add_argument('--rounds',type=int,default=12)
    args=parser.parse_args();start=time.monotonic();deadline=start+args.seconds
    fixture={'n':2,'p':[1,1],'F':[[20,40],[40,20]],'B':[20,39],'W':[[1,1]],'A':[Fraction(1,10)]}
    control=certificate(fixture,Fraction(19,20),[20,1],[[1],[1],[1]],20)
    # The explicit feasible policy theta=(1,1/20) has value19/20; the
    # multiplier vectors below are not selected analytically here, so use
    # the LP feasibility oracle to demonstrate an actual certified gain.
    control=optimize(fixture,float(Fraction(19,29)),1.,12,deadline)
    assert control['best_certificate'] and control['best_certificate']['guarantee_decimal']>.949
    print('LIVE weighted-policy control guarantee',control['best_certificate']['guarantee_decimal'],'vs uniform19/29',flush=True)
    old=json.loads(args.previous_audit.read_text())['secondary']['both']['records'];radial={r['instance']:r for r in json.loads(args.radial_screen.read_text())['results']}
    names=[n for n,row in old.items() if int(row['private_search']['dimensions'])==15]
    names.sort(key=lambda n:('0.50_7.' not in n,n));rows=[]
    for name in names:
        if time.monotonic()>=deadline:break
        data=collect(args.campaign/'instances-or-high14'/name);lo=radial[name]['radial_lower'];hi=float(old[name]['private_search']['upper'])
        result=optimize(data,lo,hi,args.rounds,deadline)
        row={'instance':name,'source':data['source'],'uniform_radial_lower':lo,'native_recorded_upper':hi,**result};rows.append(row)
        print(name,'uniform',lo,'weighted',None if result['best_certificate'] is None else result['best_certificate']['guarantee_decimal'],'bracket',result['lower_search_bracket'],result['upper_search_bracket'],'trials',len(result['history']),flush=True)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps({'elapsed_seconds':time.monotonic()-start,'control':control,'results':rows,'note':'Exact arbitrary-multiplier residual guarantees, not floating feasibility/objective claims. Bisection infeasibility endpoints are numerical search diagnostics, not independently certified impossibility proofs.'},indent=2,default=str)+'\n')
    print('DONE',len(rows),'cases',time.monotonic()-start,flush=True)


if __name__=='__main__':main()
