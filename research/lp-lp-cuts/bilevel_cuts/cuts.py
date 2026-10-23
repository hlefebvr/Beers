"""Certified cut generators. All inequalities use alpha @ [x,y] <= beta.

Floating point LP certificates are checked numerically, not with exact arithmetic.
"""
from dataclasses import dataclass, field
from itertools import product, combinations
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix

CERTIFICATE_LP_OPTIONS = {'primal_feasibility_tolerance': 1e-9,
                          'dual_feasibility_tolerance': 1e-9,
                          'time_limit':5.0}
BOUND_LP_OPTIONS = {'time_limit':5.0}


@dataclass
class Cut:
    alpha: np.ndarray
    beta: float
    family: str
    metadata: dict = field(default_factory=dict)

    def violation(self, point):
        return float(self.alpha @ point - self.beta)


def relaxation(problem, x_lower=None, x_upper=None, cuts=()):
    """Return G,h for the bounded-x high-point/node relaxation Gz<=h."""
    nx, ny = problem.n_x, problem.n_y
    lo = problem.x_lower if x_lower is None else np.maximum(problem.x_lower, x_lower)
    hi = problem.x_upper if x_upper is None else np.minimum(problem.x_upper, x_upper)
    ex = np.c_[np.eye(nx), np.zeros((nx, ny))]
    matrices = [-np.c_[problem.A, problem.B], problem.C, ex, -ex]
    rhs = [-problem.b, problem.h, hi, -lo]
    if cuts:
        matrices.append(np.array([c.alpha for c in cuts]))
        rhs.append(np.array([c.beta for c in cuts]))
    return np.vstack(matrices), np.concatenate(rhs)


def solve_relaxation(problem, x_lower=None, x_upper=None, cuts=()):
    G, h = relaxation(problem, x_lower, x_upper, cuts)
    return linprog(problem.c, A_ub=G, b_ub=h,
                   bounds=[(None, None)] * len(problem.c), method='highs',
                   options=BOUND_LP_OPTIONS)


def box_vertices(lo, hi):
    """Unique vertices, including boxes with fixed coordinates."""
    lo,hi = np.asarray(lo),np.asarray(hi)
    if lo.shape!=hi.shape or not np.all(np.isfinite(lo)) or not np.all(np.isfinite(hi)):
        raise ValueError('Vertex envelopes require finite matching box bounds')
    if np.any(lo>hi):
        raise ValueError('Empty vertex envelope box')
    return np.array(list(product(*[(float(a),) if a == b else (float(a), float(b))
                                   for a, b in zip(lo, hi)])))


def vertex_envelope_cut(problem, point, x_lower=None, x_upper=None):
    """Strongest affine majorant of follower value on this box at point.x.

    Requires follower feasibility and a finite optimum at every box vertex.
    A failure returns None, never a cut with omitted infeasible vertices.
    """
    nx, ny = problem.n_x, problem.n_y
    lo = problem.x_lower if x_lower is None else np.maximum(problem.x_lower, x_lower)
    hi = problem.x_upper if x_upper is None else np.minimum(problem.x_upper, x_upper)
    vertices = box_vertices(lo, hi)
    values = []
    for x in vertices:
        result = problem.follower(x)
        if not result.success:
            return None
        values.append(result.fun)
    V = np.c_[vertices, np.ones(len(vertices))]
    objective = np.r_[np.asarray(point)[:nx], 1.0]
    result = linprog(objective, A_ub=-V, b_ub=-np.array(values),
                     bounds=[(None, None)] * (nx + 1), method='highs',
                     options=CERTIFICATE_LP_OPTIONS)
    if not result.success:
        return None
    a, beta = result.x[:nx], result.x[-1]
    residual = float(np.max(np.array(values) - V @ result.x))
    if residual > 1e-7:
        raise ArithmeticError('Vertex majorant certificate failed')
    return Cut(np.r_[-a, problem.d], float(beta), 'vertex_envelope',
               {'vertices': len(vertices), 'certificate_residual': residual,
                'x_lower': lo.tolist(), 'x_upper': hi.tolist()})


def affine_response_cut(problem, point, G=None, h=None, x_lower=None,
                        x_upper=None, x_only=False, norm_limit=None,
                        regularize=False,objective_tolerance=1e-7):
    """Optimize a robust feasible affine follower response T(z)=Kz+k.

    Each row has a nonnegative Farkas multiplier over Gz<=h. Certificates imply
    B T(z) >= b-Ax on that entire polyhedron. Upper constraints are used only
    to characterize incumbent z; the alternative T is follower-constrained.

    norm_limit optionally bounds every K,k coefficient for numerical control.
    The caller owns the validity domain if G,h are supplied. None on LP failure.
    """
    nx, ny = problem.n_x, problem.n_y
    n = nx + ny
    if G is None:
        G, h = relaxation(problem, x_lower, x_upper)
    G, h, point = np.asarray(G), np.asarray(h), np.asarray(point)
    domain_n = G.shape[1]
    if domain_n < n or point.shape != (n,):
        raise ValueError('point must contain original x,y; domain may add auxiliary columns')
    m, q = problem.B.shape[0], len(h)
    nk = ny * n
    kstart, lstart = nk, nk + ny
    size = lstart + m * q
    objective = np.zeros(size)
    objective[:nk] = np.outer(problem.d, point).ravel()
    objective[kstart:lstart] = problem.d
    eq = lil_matrix((m * domain_n, size))
    beq = np.zeros(m * domain_n)
    ub = lil_matrix((m, size))
    for i in range(m):
        for j in range(domain_n):
            row = i * domain_n + j
            if j < n:
                for t in range(ny):
                    eq[row, t * n + j] = problem.B[i, t]
            eq[row, lstart + i*q:lstart + (i+1)*q] = G[:, j]
            if j < nx:
                beq[row] = -problem.A[i, j]
        ub[i, kstart:lstart] = -problem.B[i]
        ub[i, lstart+i*q:lstart+(i+1)*q] = h
    coefficient_bounds = (None, None) if norm_limit is None else (-norm_limit, norm_limit)
    bounds = [coefficient_bounds] * lstart + [(0, None)] * (m*q)
    if x_only:
        for t in range(ny):
            for j in range(nx, n):
                bounds[t*n+j] = (0, 0)
    result = linprog(objective, A_ub=ub.tocsr(), b_ub=-problem.b,
                     A_eq=eq.tocsr(), b_eq=beq, bounds=bounds, method='highs',
                     options=CERTIFICATE_LP_OPTIONS)
    if not result.success:
        return None
    if regularize:
        from .regularization import refine_certificate_lp
        alpha_map=lil_matrix((n,size))
        for j in range(n):
            for t in range(ny):
                alpha_map[j,t*n+j]=-problem.d[t]
        beta_vector=np.zeros(size);beta_vector[kstart:lstart]=problem.d
        result=refine_certificate_lp(result,objective,ub.tocsr(),-problem.b,
                                    eq.tocsr(),beq,bounds,alpha_map.tocsr(),
                                    np.r_[np.zeros(nx),problem.d],beta_vector,
                                    objective_tolerance)
    K = result.x[:nk].reshape(ny, n)
    k = result.x[kstart:lstart]
    multipliers = result.x[lstart:].reshape(m, q)
    nonneg_residual = float(max(0., -np.min(multipliers)))
    multipliers = np.maximum(multipliers,0.)
    ex = np.c_[np.eye(nx), np.zeros((nx, domain_n-nx))]
    extended_K = np.c_[K, np.zeros((ny, domain_n-n))]
    identity_residual = float(np.max(np.abs(multipliers @ G + problem.B @ extended_K + problem.A @ ex)))
    rhs_residual = float(np.max(multipliers @ h - problem.B @ k + problem.b))
    if max(identity_residual, rhs_residual, nonneg_residual) > 1e-8:
        raise ArithmeticError('Affine response certificate failed')
    alpha = np.r_[np.zeros(nx), problem.d] - problem.d @ K
    return Cut(alpha, float(problem.d @ k),
               'affine_x_policy' if x_only else 'affine_response',
               {'K': K.tolist(), 'k': k.tolist(),
                'regularized':bool(getattr(result,'refined',False)),
                'primary_optimum':float(getattr(result,'primary_optimum',result.fun)),
                'multipliers': multipliers.tolist(),
                'identity_residual': identity_residual,
                'rhs_residual': rhs_residual,
                'nonneg_residual': nonneg_residual,
                'domain_rows': q, 'lp_variables': size})


def slack_caps(problem, G, h):
    """Safe finite caps over the input relaxation, never just follower optima."""
    rows = np.c_[problem.A, problem.B]
    caps = []
    for row, b in zip(rows, problem.b):
        result = linprog(-row, A_ub=G, b_ub=h,
                         bounds=[(None, None)] * len(row), method='highs',
                         options=BOUND_LP_OPTIONS)
        if not result.success:
            return None
        cap = max(0.0, float(-result.fun - b))
        caps.append(cap+1e-9*(1.+cap) if cap>0. else 0.)
    return np.array(caps)


def improving_directions(problem, max_blockers=3):
    """Enumerate small minimal blocker sets by LP feasibility.

    Exponential research routine; cap blocker cardinality. Direction scaling is
    fixed by d r <= -1. Returned actual blockers are numerically rechecked.
    """
    m, ny = problem.B.shape
    scale = float(np.max(np.abs(problem.d)))
    if scale==0.:
        return []
    scaled_d = problem.d/scale
    found = []
    supports = []
    for count in range(1, min(max_blockers, m) + 1):
        for indices in combinations(range(m), count):
            if any(set(s).issubset(indices) for s in supports):
                continue
            outside = [i for i in range(m) if i not in indices]
            M = np.vstack([-problem.B[outside], scaled_d[None, :]])
            rhs = np.r_[np.zeros(len(outside)), -1.0]
            result = linprog(np.zeros(ny), A_ub=M, b_ub=rhs,
                             bounds=[(None, None)] * ny, method='highs',
                             options=CERTIFICATE_LP_OPTIONS)
            if result.success:
                r = result.x
                support = tuple(np.flatnonzero(problem.B @ r < 0.))
                if not support or float(scaled_d @ r) > -1 + 1e-7:
                    continue
                supports.append(support)
                found.append((r, support))
    return found


def direction_cover_cuts(problem, G, h, directions=None):
    """sum s_i/U_i <= |I|-1 for each improving-direction blocker set I.

    If any blocker is already forced tight by P this disjunction is redundant.
    """
    U = slack_caps(problem, G, h)
    if U is None:
        return []
    if directions is None:
        directions = improving_directions(problem)
    rows = np.c_[problem.A, problem.B]
    cuts = []
    for r, support in directions:
        r = np.asarray(r,dtype=float)
        if r.shape!=(problem.n_y,) or not np.all(np.isfinite(r)):
            raise ValueError('Invalid improving direction')
        if float(problem.d@r)>=0.:
            continue
        # Completeness of the blocker set is a validity condition. Even a
        # tiny negative directional coefficient can be the only active row
        # at an optimum, so never drop it or trust caller-supplied supports.
        support = tuple(np.flatnonzero(problem.B@r<0.))
        if not support:
            continue
        I = np.array(support, dtype=int)
        if np.any(U[I] < 1e-9):
            continue
        alpha = np.sum(rows[I] / U[I, None], axis=0)
        beta = float(len(I) - 1 + np.sum(problem.b[I] / U[I]))
        cuts.append(Cut(alpha, beta, 'direction_cover',
                        {'direction': r.tolist(), 'blockers': list(support),
                         'slack_caps': U[I].tolist()}))
    return cuts
