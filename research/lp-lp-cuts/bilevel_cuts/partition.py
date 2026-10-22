"""Independent affine follower policies on cells with one global cost cap.

For every partition cell choose a robust feasible affine response T_c.
Certify d T_c(z)<=a z+beta on that cell. The shared affine cap is then
an upper bound on the follower value on their union, yielding d y<=a z+beta.
Unlike a hinge, continuity and a concave policy cost are unnecessary.
"""
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix
from .cuts import Cut, relaxation, CERTIFICATE_LP_OPTIONS


def partition_response_cut(problem, point, cells, norm_limit=None,
                            regularize=False,objective_tolerance=1e-7):
    """Cells must cover the intended domain; caller is responsible for cover.

    Each (G_c,h_c) may include auxiliary lifted coordinates, but policies and
    the output inequality depend only on original (x,y). It is unsafe to omit
    a nonempty cell without independently proving its bilevel infeasibility.
    """
    nx, ny = problem.n_x, problem.n_y
    n, nc = len(problem.c), len(cells)
    point = np.asarray(point)
    if nc < 1 or point.shape != (n,):
        raise ValueError('nonempty cover and original-dimensional point required')
    # Global a,beta; each cell: K,k and m+1 nonnegative certificates.
    starts, cursor = [], n+1
    m = problem.n_rows
    for G, h in cells:
        dn, q = G.shape[1], len(h)
        if dn < n:
            raise ValueError('cell has too few columns')
        starts.append((cursor, cursor+ny*n, cursor+ny*n+ny, dn, q))
        cursor += ny*n+ny+(m+1)*q
    size = cursor
    neq = sum((m+1)*dn for _,_,_,dn,q in starts)
    eq = lil_matrix((neq, size))
    beq = np.zeros(neq)
    ub = lil_matrix((nc*(m+1), size))
    bub = np.zeros(nc*(m+1))
    objective = np.r_[point, 1., np.zeros(size-n-1)]
    bounds = [(None, None)]*size
    if norm_limit is not None:
        bounds[:n+1] = [(-norm_limit, norm_limit)]*(n+1)
    erow = 0
    empty_cells = []
    for c, ((G,h),(ks,bs,ls,dn,q)) in enumerate(zip(cells, starts)):
        if norm_limit is not None:
            bounds[ks:ls] = [(-norm_limit,norm_limit)]*(ls-ks)
        bounds[ls:ls+(m+1)*q] = [(0,None)]*((m+1)*q)
        feasibility = linprog(np.zeros(dn),A_ub=G,b_ub=h,
                              bounds=[(None,None)]*dn,method='highs')
        if feasibility.status == 2:
            empty_cells.append(c)
            erow += (m+1)*dn
            bounds[ls:ls+(m+1)*q] = [(0.,0.)]*((m+1)*q)
            continue
        if not feasibility.success:
            raise ArithmeticError('Failed to establish partition-cell feasibility')
        for i in range(m+1):
            lidx = ls+i*q
            for j in range(dn):
                eq[erow, lidx:lidx+q] = G[:,j]
                if i < m:
                    if j < n:
                        for t in range(ny):
                            eq[erow, ks+t*n+j] = problem.B[i,t]
                    if j < nx:
                        beq[erow] = -problem.A[i,j]
                else:
                    if j < n:
                        eq[erow,j] = 1.
                        for t in range(ny):
                            eq[erow,ks+t*n+j] = -problem.d[t]
                erow += 1
            urow = c*(m+1)+i
            ub[urow,lidx:lidx+q] = h
            if i < m:
                ub[urow,bs:ls] = -problem.B[i]
                bub[urow] = -problem.b[i]
            else:
                ub[urow,bs:ls] = problem.d
                ub[urow,n] = -1.
    result = linprog(objective, A_ub=ub.tocsr(), b_ub=bub,
                     A_eq=eq.tocsr(), b_eq=beq, bounds=bounds, method='highs',
                     options=CERTIFICATE_LP_OPTIONS)
    if not result.success:
        return None
    if regularize:
        from .regularization import refine_certificate_lp
        alpha_map=lil_matrix((n,size))
        alpha_map[:,:n]=-np.eye(n)
        beta_vector=np.zeros(size);beta_vector[n]=1.
        result=refine_certificate_lp(result,objective,ub.tocsr(),bub,eq.tocsr(),beq,
                                    bounds,alpha_map.tocsr(),
                                    np.r_[np.zeros(nx),problem.d],beta_vector,
                                    objective_tolerance)
    nonneg_residual = float(max(0.,max(-np.min(result.x[ls:ls+(m+1)*q])
                                      for _,_,ls,_,q in starts)))
    for _,_,ls,_,q in starts:
        result.x[ls:ls+(m+1)*q] = np.maximum(result.x[ls:ls+(m+1)*q],0.)
    eq_residual = float(np.max(np.abs(eq@result.x-beq)))
    ub_residual = float(np.max(ub@result.x-bub))
    if max(eq_residual,ub_residual,nonneg_residual)>1e-8:
        raise ArithmeticError('Partitioned response certificate failed')
    alpha = np.r_[np.zeros(nx),problem.d]-result.x[:n]
    certs = []
    for ks,bs,ls,dn,q in starts:
        certs.append({'K':result.x[ks:bs].reshape(ny,n).tolist(),
                      'k':result.x[bs:ls].tolist(),
                      'multipliers':result.x[ls:ls+(m+1)*q].reshape(m+1,q).tolist()})
    return Cut(alpha,float(result.x[n]),'partition_response',
               {'cells':nc,'empty_cells':empty_cells,'lp_variables':size,'identity_residual':eq_residual,
                'regularized':bool(getattr(result,'refined',False)),
                'primary_optimum':float(getattr(result,'primary_optimum',result.fun)),
                'inequality_residual':ub_residual,'nonneg_residual':nonneg_residual,
                'cell_certificates':certs})


def split_response_cut(problem, point, split_alpha, split_beta=0., G=None,h=None,
                       x_lower=None,x_upper=None,norm_limit=None,
                       regularize=False,objective_tolerance=1e-7):
    if G is None:
        G,h = relaxation(problem,x_lower,x_upper)
    ae = np.r_[split_alpha,np.zeros(G.shape[1]-len(problem.c))]
    cells = [(np.vstack([G,ae]),np.r_[h,-split_beta]),
             (np.vstack([G,-ae]),np.r_[h,split_beta])]
    return partition_response_cut(problem,point,cells,norm_limit,
                                   regularize,objective_tolerance)
