"""Standard bounded-multiplier KKT/McCormick LP comparison relaxations.

The dual polyhedron is {lambda >= 0: B.T lambda = d}.  Its recession
directions can make arbitrary dual optimal solutions unbounded.  We do
*not* claim to bound all of those solutions.  Instead, an attained finite
follower optimum admits a dual optimal vertex.  Exhaustive dual-basis
enumeration bounds each coordinate over all vertices, so imposing these
bounds preserves at least one certificate for every bilevel feasible pair.
This existential selection argument is needed for valid multiplier caps.

The triangle inequalities convexify each bounded complementary pair
(s_i,lambda_i) independently.  Optionally, aggregate strong duality is
relaxed through McCormick envelopes for q_i=lambda_i*(b_i-A_i x).
All slack/RHS bounds use the current high-point polyhedron (including
supplied cuts and local x bounds).  Consequently supplied local cuts must
only be used in their own validity domain.
"""

from dataclasses import replace

import numpy as np
from scipy.optimize import linprog

from .cuts import relaxation, slack_caps, BOUND_LP_OPTIONS
from .oracle import enumerate_regions


def dual_vertex_caps(problem, regions=None):
    """Coordinate maxima of all dual vertices; not caps on dual rays."""
    regions = enumerate_regions(problem) if regions is None else list(regions)
    if not regions:
        raise ValueError("no dual feasible bases; finite follower optimum is uncertified")
    return np.max(np.array([region.dual for region in regions]), axis=0)


def solve_kkt_relaxation(problem, cuts=(), x_lower=None, x_upper=None,
                         strong_duality=False):
    """Return a SciPy LP result with variables [x,y,lambda,(q)].

    The follower objective is normalized by max(abs(d)) internally.  Thus
    lambda and q certify that normalized objective; the positive scale is
    exposed as result.follower_objective_scale.  This leaves the primal
    feasible set and the mathematical relaxation strength unchanged while
    avoiding numerical dependence on arbitrary follower objective units.

    Requires finite primal slack caps.  Infeasible high-point relaxations
    are returned directly.  Unsupported unbounded slack/RHS caps raise a
    ValueError rather than constructing a potentially invalid relaxation.
    strong_duality=True adds aggregate McCormick constraints to triangles.
    """
    G, h = relaxation(problem, x_lower, x_upper, cuts)
    nz, m, nx = len(problem.c), problem.n_rows, problem.n_x
    preliminary = linprog(np.zeros(nz), A_ub=G, b_ub=h,
                          bounds=[(None, None)] * nz, method="highs",options=BOUND_LP_OPTIONS)
    if preliminary.status == 2:
        preliminary.domain_G = G
        preliminary.domain_h = h
        preliminary.n_z = nz
        return preliminary
    if not preliminary.success:
        raise ValueError(f"high-point feasibility LP failed: {preliminary.message}")
    U = slack_caps(problem, G, h)
    if U is None or not np.all(np.isfinite(U)):
        raise ValueError("KKT triangles require certified finite primal slack caps")
    objective_scale = float(np.max(np.abs(problem.d))) or 1.0
    effective_d = problem.d / objective_scale
    L = dual_vertex_caps(replace(problem, d=effective_d))
    if not np.all(np.isfinite(L)):
        raise ValueError("dual vertex cap enumeration produced a nonfinite value")
    # Small outward rounding limits numerical cap underestimation.  Exact
    # zero caps are kept zero so the degenerate complementary pair is handled
    # directly rather than dividing by a tiny number.
    U = np.where(U > 0.0, U + 1e-9 * (1.0 + U), 0.0)
    L = np.where(L > 0.0, L + 1e-9 * (1.0 + L), 0.0)
    size = nz + m + (m if strong_duality else 0)
    inequalities = []
    rhs = []
    padded_G = np.pad(G, ((0, 0), (0, size - nz)))
    inequalities.extend(padded_G)
    rhs.extend(h)
    M = np.c_[problem.A, problem.B]
    for i in range(m):
        if U[i] > 0.0 and L[i] > 0.0:
            row = np.zeros(size)
            row[:nz] = M[i] / U[i]
            row[nz + i] = 1.0 / L[i]
            inequalities.append(row)
            rhs.append(1.0 + problem.b[i] / U[i])
    stationarity = np.zeros((problem.n_y, size))
    stationarity[:, nz:nz + m] = problem.B.T
    objective = np.r_[problem.c, np.zeros(size - nz)]
    bounds = [(None, None)] * nz + [(0.0, cap) for cap in L]
    rhs_lower = rhs_upper = None
    if strong_duality:
        rhs_lower, rhs_upper = [], []
        bounds.extend([(None, None)] * m)
        for i in range(m):
            t = np.r_[-problem.A[i], np.zeros(problem.n_y)]
            low_lp = linprog(t, A_ub=G, b_ub=h,
                             bounds=[(None, None)] * nz, method="highs",options=BOUND_LP_OPTIONS)
            high_lp = linprog(-t, A_ub=G, b_ub=h,
                              bounds=[(None, None)] * nz, method="highs",options=BOUND_LP_OPTIONS)
            if not low_lp.success or not high_lp.success:
                raise ValueError("McCormick baseline requires finite affine RHS bounds")
            low = float(problem.b[i] + low_lp.fun)
            high = float(problem.b[i] - high_lp.fun)
            # Constant bound rows have an exact constant RHS; retaining this
            # equality avoids almost-duplicate McCormick faces in presolve.
            padding = (1e-9 * (1.0 + max(abs(low), abs(high)))
                       if np.any(problem.A[i] != 0.0) else 0.0)
            low, high = low - padding, high + padding
            rhs_lower.append(low)
            rhs_upper.append(high)
            lcol, qcol = nz + i, nz + m + i
            # q >= low * lambda.
            row = np.zeros(size)
            row[lcol], row[qcol] = low, -1.0
            inequalities.append(row)
            rhs.append(0.0)
            # q >= L*(b-Ax) + high*lambda - L*high.
            row = np.zeros(size)
            row[:nx], row[lcol], row[qcol] = -L[i] * problem.A[i], high, -1.0
            inequalities.append(row)
            rhs.append(L[i] * (high - problem.b[i]))
            # q <= L*(b-Ax) + low*lambda - L*low.
            row = np.zeros(size)
            row[:nx], row[lcol], row[qcol] = L[i] * problem.A[i], -low, 1.0
            inequalities.append(row)
            rhs.append(L[i] * (problem.b[i] - low))
            # q <= high * lambda.
            row = np.zeros(size)
            row[lcol], row[qcol] = -high, 1.0
            inequalities.append(row)
            rhs.append(0.0)
        row = np.zeros(size)
        row[nx:nz] = effective_d
        row[nz + m:] = -1.0
        inequalities.append(row)
        rhs.append(0.0)
    result = linprog(objective, A_ub=np.asarray(inequalities), b_ub=np.asarray(rhs),
                     A_eq=stationarity, b_eq=effective_d, bounds=bounds, method="highs",options=BOUND_LP_OPTIONS)
    result.n_z = nz
    result.slack_caps = U
    result.dual_caps = L
    result.follower_objective_scale = objective_scale
    if strong_duality:
        result.rhs_lower = np.asarray(rhs_lower)
        result.rhs_upper = np.asarray(rhs_upper)
    # A single inequality representation of the entire lifted domain is
    # useful for independent robust-policy/Farkas certificates.  Include
    # equalities as both signs and every finite variable bound explicitly.
    domain_rows = list(inequalities) + list(stationarity) + list(-stationarity)
    domain_rhs = list(rhs) + list(effective_d) + list(-effective_d)
    for j, (lower, upper) in enumerate(bounds):
        if lower is not None and np.isfinite(lower):
            row = np.zeros(size)
            row[j] = -1.0
            domain_rows.append(row)
            domain_rhs.append(-lower)
        if upper is not None and np.isfinite(upper):
            row = np.zeros(size)
            row[j] = 1.0
            domain_rows.append(row)
            domain_rhs.append(upper)
    result.domain_G = np.asarray(domain_rows)
    result.domain_h = np.asarray(domain_rhs)
    return result
