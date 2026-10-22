"""Small spatial branch-and-bound demonstration, branching on leader boxes.

This is a diagnostic harness, not a competitive bilevel solver. Incumbents
come from actual follower solves and optimistic response LPs. Cuts generated
in a node are inherited only by its descendants. No oracle optimum is used
by the search. Optional exhaustive cut validation is for small experiments.
"""
from dataclasses import dataclass
import heapq
import itertools
import time
import numpy as np
from scipy.optimize import linprog
from .cuts import (relaxation, solve_relaxation, vertex_envelope_cut,
                   affine_response_cut)
from .direction_minorant import direction_minorant_cut
from .hinges import candidate_splits
from .partition import split_response_cut


@dataclass
class TreeResult:
    lower_bound: float
    upper_bound: float
    incumbent: np.ndarray | None
    nodes: int
    cuts: int
    seconds: float
    status: str
    maximum_depth: int
    numerical_rejections: int = 0


def optimistic_at_x(problem, x):
    follower = problem.follower(x)
    if not follower.success:
        return None
    result = linprog(problem.c[problem.n_x:],
                     A_ub=np.vstack([-problem.B,problem.C[:,problem.n_x:]]),
                     b_ub=np.r_[problem.A@x-problem.b,
                                problem.h-problem.C[:,:problem.n_x]@x],
                     A_eq=(problem.d/follower.follower_objective_scale)[None,:],
                     b_eq=[follower.fun/follower.follower_objective_scale],
                     bounds=[(None,None)]*problem.n_y,method='highs',
                     options={'primal_feasibility_tolerance':1e-9,
                              'dual_feasibility_tolerance':1e-9})
    if result.status == 2:
        return None
    if not result.success:
        raise RuntimeError('Optimistic fixed-x incumbent LP failed')
    z = np.r_[x,result.x]
    if (np.min(problem.follower_slack(x,result.x)) < -1e-7 or
        np.max(problem.C@z-problem.h,initial=0.) > 1e-7 or
        abs((problem.d@result.x-follower.fun)/follower.follower_objective_scale)>1e-7):
        raise ArithmeticError('Incumbent fails independent primal/normalized-optimality check')
    return z


def spatial_branch_and_bound(problem, family='none', local_cuts=True,
                             cut_rounds=3,max_nodes=500,tolerance=1e-6,
                             validate_cuts=False):
    started = time.perf_counter()
    counter = itertools.count()
    queue = []
    incumbent, upper = None, np.inf
    nodes = cuts_added = depth_max = 0
    terminal_bounds = []
    numerical_rejections = 0
    def safe_generate(generator,*args,**kwargs):
        nonlocal numerical_rejections
        try:
            return generator(*args,**kwargs)
        except ArithmeticError:
            numerical_rejections += 1
            return None
    if validate_cuts:
        from .oracle import enumerate_regions,max_cut_violation
        regions = enumerate_regions(problem)

    def update_incumbent(x):
        nonlocal incumbent,upper
        z = optimistic_at_x(problem,x)
        if z is not None and float(problem.c@z)<upper:
            incumbent,upper = z,float(problem.c@z)

    def evaluate(lo,hi,inherited,depth):
        nonlocal nodes,cuts_added,depth_max
        nodes += 1
        depth_max = max(depth_max,depth)
        cuts = list(inherited)
        active_rounds = cut_rounds if (local_cuts or depth==0) else 0
        for iteration in range(active_rounds+1):
            result = solve_relaxation(problem,lo,hi,cuts)
            if result.status==2:
                return
            if not result.success:
                raise RuntimeError('Node relaxation failed: '+result.message)
            if result.fun>=upper-tolerance:
                terminal_bounds.append(float(result.fun))
                return
            z = result.x
            if iteration==0:
                update_incumbent(z[:problem.n_x])
                update_incumbent((lo+hi)/2)
            if iteration==active_rounds or family=='none':
                break
            G,h = relaxation(problem,lo,hi,cuts)
            if family=='value':
                proposed = [safe_generate(vertex_envelope_cut,problem,z,lo,hi)]
            elif family=='response':
                proposed = [safe_generate(affine_response_cut,problem,z,G,h,norm_limit=1000.)]
            elif family=='minorant':
                proposed = [safe_generate(direction_minorant_cut,problem,z,G,h)]
            elif family=='partition':
                proposed = [safe_generate(split_response_cut,problem,z,a,beta,G,h,norm_limit=1000.)
                            for a,beta in candidate_splits(problem,z,max_splits=4)]
                proposed = [max((c for c in proposed if c is not None),
                                key=lambda c:c.violation(z),default=None)]
            else:
                raise ValueError('Unknown cut family '+family)
            proposed = [c for c in proposed if c is not None and c.violation(z)>1e-7]
            if not proposed:
                break
            for cut in proposed:
                if validate_cuts:
                    check = max_cut_violation(problem,cut.alpha,cut.beta,lo,hi,regions)
                    if check.value>1e-7:
                        raise ArithmeticError('Invalid local cut in tree')
            cuts.extend(proposed)
            cuts_added += len(proposed)
        update_incumbent(result.x[:problem.n_x])
        if result.fun < upper-tolerance:
            heapq.heappush(queue,(float(result.fun),next(counter),lo,hi,cuts,depth))
        else:
            terminal_bounds.append(float(result.fun))

    evaluate(problem.x_lower.copy(),problem.x_upper.copy(),[],0)
    while queue and nodes<max_nodes:
        bound,_,lo,hi,cuts,depth = heapq.heappop(queue)
        if bound>=upper-tolerance:
            terminal_bounds.append(bound)
            continue
        width = (hi-lo)/(1.+np.abs(problem.x_upper-problem.x_lower))
        j = int(np.argmax(width))
        if width[j]<1e-9:
            terminal_bounds.append(bound)
            continue
        middle = (lo[j]+hi[j])/2
        for side in (0,1):
            child_lo,child_hi = lo.copy(),hi.copy()
            if side==0:
                child_hi[j] = middle
            else:
                child_lo[j] = middle
            if nodes<max_nodes:
                evaluate(child_lo,child_hi,cuts,depth+1)
            else:
                heapq.heappush(queue,(bound,next(counter),child_lo,child_hi,cuts,depth+1))
    remaining = [entry[0] for entry in queue]+terminal_bounds
    lower = min([upper]+remaining)
    status = ('optimal' if np.isfinite(upper) and upper-lower<=tolerance
              else 'infeasible' if not remaining and not np.isfinite(upper)
              else 'node_limit' if nodes>=max_nodes else 'width_limit')
    return TreeResult(lower,upper,incumbent,nodes,cuts_added,
                      time.perf_counter()-started,status,depth_max,numerical_rejections)
