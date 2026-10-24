# Research audit only; run from the solver worktree root. No timing claims.
import sys,os,time,json,warnings,hashlib
os.environ['OMP_NUM_THREADS']='1'
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog,OptimizeWarning
sys.path.insert(0,str(Path.cwd()/'research/lp-lp-cuts/scripts'))
from prototype_multiresource_price import collect
warnings.simplefilter('ignore',OptimizeWarning)
c=Path('/home/tkleinert/bench-campaigns/lp-response-lungo-20261023')
names=sorted(set((c/'subset-or-high14.txt').read_text().split())-set((c/'subset-or4-2.txt').read_text().split()))
Q=1<<30

def modular_rank(matrix,prime=1000003):
    a=np.asarray(matrix,dtype=np.int64).copy()%prime
    m,n=a.shape;r=0
    for j in range(n):
        pivot=next((i for i in range(r,m) if a[i,j]),None)
        if pivot is None:continue
        a[[r,pivot]]=a[[pivot,r]]
        a[r]=(a[r]*pow(int(a[r,j]),prime-2,prime))%prime
        for i in range(r+1,m):
            a[i]=(a[i]-a[i,j]*a[r])%prime
        r+=1
        if r==m:break
    return r

results=[]
for name in names:
    model=collect(c/'instances-or-high14'/name)
    F=model['F'];B=model['B'];n=model['n'];d=len(F)
    entry={'instance':name,'n':n,'resource_count':d,'leader_count':len(model['W']),
           'rank_F_mod1000003':modular_rank(F),'rank_F_profit_mod1000003':modular_rank(F+[model['p']]),
           'rank_F_W_mod1000003':modular_rank(F+model['W']),
           'distinct_profit_coefficients':len(set(model['p'])),'rows':[],'source':model['source']}
    follower=linprog(-np.array(model['p'],dtype=float),A_ub=F,b_ub=B,bounds=(0,1),method='highs-ds',options={'threads':1,'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    assert follower.success
    entry['follower_at_x0_active_resource_duals']=[i for i,z in enumerate(follower.ineqlin.marginals) if -z>1e-8]
    for r in range(d):
        keep=[i for i in range(d) if i!=r]
        lp=linprog(-np.array(F[r],dtype=float),A_ub=np.array([F[i] for i in keep],dtype=float),b_ub=np.array([B[i] for i in keep],dtype=float),bounds=(0,1),method='highs-ds',options={'threads':1,'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
        assert lp.success,(name,r,lp.message)
        Y=[min(Q,max(0,round(float(v)*Q))) for v in lp.x]
        activity=[sum(a*y for a,y in zip(F[i],Y)) for i in keep]
        scale=min([Fraction(1)]+[Fraction(B[i]*Q,act) for i,act in zip(keep,activity) if act>B[i]*Q])
        Y=[y*scale.numerator for y in Y];den=Q*scale.denominator
        assert all(0<=y<=den for y in Y)
        assert all(sum(a*y for a,y in zip(F[i],Y))<=B[i]*den for i in keep)
        objective=sum(a*y for a,y in zip(F[r],Y))
        nonredundant=objective>B[r]*den
        mu=[max(0,round(float(-v)*Q)) for v in lp.ineqlin.marginals]
        residual=[F[r][j]*Q-sum(m*F[i][j] for i,m in zip(keep,mu)) for j in range(n)]
        upper_numerator=sum(m*B[i] for i,m in zip(keep,mu))+sum(max(0,v) for v in residual)
        redundant=upper_numerator<=B[r]*Q
        assert not (nonredundant and redundant)
        row={'index':r,'capacity':B[r],'approximate_max':-lp.fun,
             'exact_feasible_objective_numerator':objective,'exact_feasible_denominator':den,
             'exact_violation_ratio':float(Fraction(objective,B[r]*den)),
             'exact_nonredundancy_witness':nonredundant,'exact_redundancy_certificate':redundant,
             'safe_upper_numerator':upper_numerator,'safe_upper_denominator':Q,
             'dual_nonzero':{str(i):m for i,m in zip(keep,mu) if m},'dual_denominator':Q,
             'witness_numerators':Y}
        entry['rows'].append(row)
    entry['nonredundant_rows']=sum(row['exact_nonredundancy_witness'] for row in entry['rows'])
    entry['redundant_rows']=sum(row['exact_redundancy_certificate'] for row in entry['rows'])
    entry['unresolved_rows']=d-entry['nonredundant_rows']-entry['redundant_rows']
    results.append(entry)
    print(name,'resources',d,'nonredundant',entry['nonredundant_rows'],'redundant',entry['redundant_rows'],'unresolved',entry['unresolved_rows'],'min violation ratio',min(row['exact_violation_ratio'] for row in entry['rows']),flush=True)
Path(sys.argv[1] if len(sys.argv)>1 else 'resource-redundancy-audit.json').write_text(json.dumps({'names':names,'row_LPs':sum(len(e['rows']) for e in results),'results':results},indent=2)+'\n')
