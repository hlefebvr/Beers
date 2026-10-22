"""Two-piece follower response maps with concave follower cost.

For a fixed split ell(z)=a z+beta, synthesize
T(z)=Kz+k+r max(0,ell(z)). Feasibility is certified separately over each
cell, and d r<=0 makes d T the minimum of its affine extensions. Each
extension therefore gives an ordinary linear bilevel-valid inequality.
"""
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix
from .cuts import Cut, relaxation, CERTIFICATE_LP_OPTIONS


def hinge_response_cuts(problem, point, split_alpha, split_beta=0., G=None, h=None,
                         x_lower=None, x_upper=None, norm_limit=None):
    nx, ny = problem.n_x, problem.n_y
    n = nx + ny
    point, a = np.asarray(point, dtype=float), np.asarray(split_alpha, dtype=float)
    if point.shape != (n,) or a.shape != (n,):
        raise ValueError('point and split_alpha must have original x,y dimensions')
    if G is None:
        G, h = relaxation(problem, x_lower, x_upper)
    G, h = np.asarray(G), np.asarray(h)
    dn = G.shape[1]
    if dn < n:
        raise ValueError('domain has too few columns')
    ae = np.r_[a, np.zeros(dn-n)]
    cells = [(np.vstack([G, ae]), np.r_[h, -split_beta]),
             (np.vstack([G, -ae]), np.r_[h, split_beta])]
    m, q = problem.n_rows, len(h)+1
    nk, kstart, rstart = ny*n, ny*n, ny*n+ny
    lstart, size = ny*n+2*ny, ny*n+2*ny+2*m*q
    objective = np.zeros(size)
    objective[:nk] = np.outer(problem.d, point).ravel()
    objective[kstart:rstart] = problem.d
    objective[rstart:lstart] = problem.d * max(0., float(a@point+split_beta))
    eq = lil_matrix((2*m*dn, size))
    beq = np.zeros(2*m*dn)
    ub = lil_matrix((2*m+1, size))
    bub = np.r_[np.tile(-problem.b, 2), 0.]
    empty_cells = []
    for cell, (Gc, hc) in enumerate(cells):
        feasibility = linprog(np.zeros(dn), A_ub=Gc, b_ub=hc,
                              bounds=[(None,None)]*dn, method='highs')
        if feasibility.status == 2:
            empty_cells.append(cell)
            bub[cell*m:(cell+1)*m] = 0.
            continue
        if not feasibility.success:
            raise ArithmeticError('Failed to establish hinge-cell feasibility')
        for i in range(m):
            lidx = lstart + (cell*m+i)*q
            for j in range(dn):
                row = (cell*m+i)*dn+j
                if j < n:
                    for t in range(ny):
                        eq[row, t*n+j] = problem.B[i, t]
                if cell:
                    eq[row, rstart:lstart] = problem.B[i] * ae[j]
                eq[row, lidx:lidx+q] = Gc[:, j]
                if j < nx:
                    beq[row] = -problem.A[i, j]
            row = cell*m+i
            ub[row, kstart:rstart] = -problem.B[i]
            if cell:
                ub[row, rstart:lstart] = -problem.B[i] * split_beta
            ub[row, lidx:lidx+q] = hc
    ub[-1, rstart:lstart] = problem.d
    coef_bounds = (None, None) if norm_limit is None else (-norm_limit, norm_limit)
    bounds = [coef_bounds] * lstart + [(0., None)]*(2*m*q)
    for cell in empty_cells:
        bounds[lstart+cell*m*q:lstart+(cell+1)*m*q] = [(0.,0.)]*(m*q)
    result = linprog(objective, A_ub=ub.tocsr(), b_ub=bub,
                     A_eq=eq.tocsr(), b_eq=beq, bounds=bounds, method='highs',
                     options=CERTIFICATE_LP_OPTIONS)
    if not result.success:
        return []
    K = result.x[:nk].reshape(ny, n)
    k = result.x[kstart:rstart]
    r = result.x[rstart:lstart]
    nonneg_residual = float(max(0.,-np.min(result.x[lstart:])))
    result.x[lstart:] = np.maximum(result.x[lstart:],0.)
    L = result.x[lstart:].reshape(2, m, q)
    eq_residual = float(np.max(np.abs(eq @ result.x-beq)))
    ub_residual = float(np.max(ub @ result.x-bub))
    if max(eq_residual, ub_residual, nonneg_residual) > 1e-8:
        raise ArithmeticError('Hinge response certificate failed')
    metadata = {'K': K.tolist(), 'k': k.tolist(), 'r': r.tolist(),
                'split_alpha': a.tolist(), 'split_beta': float(split_beta),
                'cost_hinge_coefficient': float(problem.d@r),
                'multipliers': L.tolist(), 'empty_cells': empty_cells,
                'identity_residual': eq_residual,
                'inequality_residual': ub_residual, 'lp_variables': size}
    metadata['nonneg_residual'] = nonneg_residual
    result_cuts = []
    for side in (0, 1):
        Ki, ki = K+side*np.outer(r, a), k+side*r*split_beta
        alpha = np.r_[np.zeros(nx), problem.d] - problem.d@Ki
        result_cuts.append(Cut(alpha, float(problem.d@ki), 'hinge_response',
                               {**metadata, 'extension': side}))
    return result_cuts


def candidate_splits(problem, point, max_splits=8):
    """Deterministic inexpensive menu; split selection remains a heuristic.

    Coordinate splits and sums/differences of pairs use leader coordinates.
    Include incumbent and box-midpoint thresholds. No claim of exhaustive
    hinge or partition search is made.
    """
    from itertools import combinations
    n, nx = len(problem.c), problem.n_x
    proposals = []
    for j in range(nx):
        a = np.zeros(n)
        a[j] = 1.
        proposals += [(a, -float(point[j])),
                      (a, -float((problem.x_lower[j]+problem.x_upper[j])/2))]
    for i, j in combinations(range(nx), 2):
        for sign in (1., -1.):
            a = np.zeros(n)
            a[i], a[j] = 1., sign
            proposals.append((a, -float(a@point)))
    unique = []
    for a, beta in proposals:
        if not any(np.max(np.abs(a-v))<1e-9 and abs(beta-b)<1e-9 for v,b in unique):
            unique.append((a, beta))
    return unique[:max_splits]
