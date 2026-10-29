"""Exact rational reconstruction; reads model/solution only, launches no LP."""
from pathlib import Path
from fractions import Fraction as F
import hashlib
import json

c=Path(__file__).resolve().parent
name='OR5x100-0.75_1.dat-50'
model=c/(name+'-auto.mps'); solution=c/(name+'-none.sol')
sec=None;cols=[];types={};a={};rhs={};bounds={}
for s in model.read_text().splitlines():
    w=s.split()
    if not w: continue
    if len(w)==1:sec=w[0];continue
    if sec=='ROWS':types[w[1]]=w[0];a[w[1]]={}
    if sec=='COLUMNS':
        if w[0] not in cols:cols.append(w[0])
        for k in range(1,len(w),2):a[w[k]][w[0]]=F(w[k+1])
    if sec=='RHS':
        for k in range(1,len(w),2):rhs[w[k]]=F(w[k+1])
    if sec=='BOUNDS':bounds.setdefault(w[2],[]).append(w)
v=dict(zip(cols,[F(s) for s in solution.read_text().split()]))
assert len(v)==502
assert sum(t != 'N' for t in types.values()) == 206
unknown=['x9','x30','x97']; active=['upper_0','upper_1','upper_2']

def solve(matrix, target):
    n=len(target);m=[list(row)+[b] for row,b in zip(matrix,target)]
    for j in range(n):
        pivot=next(i for i in range(j,n) if m[i][j])
        m[j],m[pivot]=m[pivot],m[j]
        d=m[j][j];m[j]=[x/d for x in m[j]]
        for i in range(n):
            if i==j:continue
            d=m[i][j];m[i]=[x-d*y for x,y in zip(m[i],m[j])]
    return [row[-1] for row in m]

matrix=[[a[r].get(col,F(0)) for col in unknown] for r in active]
target=[rhs[r]-sum(z*v[col] for col,z in a[r].items() if col not in unknown) for r in active]
exact=solve(matrix,target)
for col,z in zip(unknown,exact):v[col]=z;v['y'+col[1:]]=1-z
viol=[]
for r,row in a.items():
    z=sum(z*v[col] for col,z in row.items())-rhs.get(r,F(0))
    bad=z!=0 if types[r]=='E' else z>0 if types[r]=='L' else z<0 if types[r]=='G' else False
    if bad:viol.append((r,str(z)))
assert not viol,viol
for col in cols:
    lo,hi=F(0),None
    for w in bounds.get(col,[]):
        mode=w[0]
        if mode=='LO':lo=F(w[3])
        elif mode=='UP':hi=F(w[3])
        elif mode=='FX':lo=hi=F(w[3])
        elif mode=='FR':lo=hi=None
        elif mode=='MI':lo=None
        elif mode=='PL':hi=None
        else:raise ValueError('unsupported bound '+str(w))
    assert (lo is None or v[col]>=lo) and (hi is None or v[col]<=hi),(col,v[col],lo,hi)
# Exact original-game certificate: all p>0; y is maximum available in every
# component and is resource feasible. Thus y is a true follower optimum.
assert all(v['x'+str(i)]+v['y'+str(i)]==1 for i in range(100))
assert v['lambda_3']==v['lambda_4']==0
row='vector_price_objective_bound';profit=a[row]
assert set(profit)=={'y'+str(i) for i in range(100)} and all(p>0 for p in profit.values())
objective=sum(p*v[col] for col,p in profit.items())
# Independent leader knapsack LP dual: eliminate all follower resource rows.
# The feasible leader optimality certificate proves the same exact objective.
leader_matrix=[[-a[r].get(col,F(0)) for col in unknown] for r in active]
alpha=solve(list(map(list,zip(*leader_matrix))),[profit['y'+col[1:]] for col in unknown])
assert all(z>=0 for z in alpha)
upper=sum(-rhs[r]*z for r,z in zip(active,alpha))
for i in range(100):
    p=profit['y'+str(i)]
    reduced=p-sum(-a[r].get('x'+str(i),F(0))*z for r,z in zip(active,alpha))
    upper+=max(F(0),reduced)
independent_lower=sum(profit.values())-upper
assert independent_lower==objective
output={'instance':name,'method':'Exact Fraction reconstruction from 3 binding leader rows; no LP solves',
        'model_sha256':hashlib.sha256(model.read_bytes()).hexdigest(),
        'none_solution_sha256':hashlib.sha256(solution.read_bytes()).hexdigest(),
        'fractional_leader':{col:str(z) for col,z in zip(unknown,exact)},
        'leader_dual_certificate':[str(z) for z in alpha],
        'exact_feasible_objective':str(objective),'objective_decimal':float(objective),
        'independent_relaxed_lower_equals_feasible_objective':True,
        'all_206_linear_rows_exactly_feasible':True,'all_502_variable_bounds_exactly_feasible':True,
        'follower_response_componentwise_maximum':True,
        'vector_row_dump_rhs':str(rhs[row]),'vector_row_exact_slack':str(objective-rhs[row]),
        'vector_row_exact_slack_decimal':float(objective-rhs[row]),
        'scope':'Exact dumped decimal model; MPS exporter rounds row RHS, but positive slack ~2.9e-9 exceeds its last-place rounding.'}
(c/(name+'-exact-row-certificate.json')).write_text(json.dumps(output,indent=2)+'\n')
(c/(name+'-exact-feasible-rational.json')).write_text(json.dumps({col:str(z) for col,z in v.items()},indent=2)+'\n')
print(json.dumps(output,indent=2))
