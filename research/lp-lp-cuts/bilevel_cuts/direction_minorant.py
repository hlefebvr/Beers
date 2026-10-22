"""Affine minorants of a fixed improving direction's feasible step length.

For d*r < 0, let I={i:B_i*r<0} and k_i=-B_i*r.  A nonnegative
step t along r preserves follower feasibility precisely when
t <= min_{i in I} (A_i*x+B_i*y-b_i)/k_i.  If q(z) is an affine
minorant of every such normalized slack on P, the response
T(z)=y+r*max(0,q(z)) is follower feasible on P.  Follower optimality
therefore implies q(z)<=0.

The underlying blocker disjunction (one blocking slack must vanish) is a
standard complementarity disjunction.  This module supplies an LP-based
affine-minorant separator for it, with explicit Farkas certificates; it
does not make a novelty claim about the disjunction itself.

For bounded P in original (x,y) variables, each follower-suboptimal vertex
can be separated using r=y*(x)-y.  This follows because the positive
slack-ratio value at that vertex has an affine global minorant tight at
the vertex.  Interior points need not be separated.  When P is lifted,
q remains a function of original (x,y), so a lifted vertex need not enjoy
this completeness property if its projection is an interior point.
"""

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix

from .cuts import Cut, relaxation


def direction_minorant_cut(problem, point, G=None, h=None, x_lower=None,
                            x_upper=None, direction=None, norm_limit=None,
                            tolerance=1e-8):
    """Maximize q(point) subject to q <= every blocker slack ratio on P.

    G may include auxiliary columns after original x,y.  Supplied G,h must
    describe a domain with follower-feasible original projections, and the
    caller owns that domain's validity.  A fixed improving ``direction``
    may be reused at multiple points; otherwise solve the follower at the
    candidate.  Return None if no improving direction is found or if the
    certificate LP fails.  A returned cut may have zero violation.
    """
    n, nx = len(problem.c), problem.n_x
    point = np.asarray(point, dtype=float)
    if point.shape != (n,) or not np.all(np.isfinite(point)):
        raise ValueError("point must contain finite original x,y coordinates")
    if (G is None) != (h is None):
        raise ValueError("supply both G and h, or neither")
    if G is None:
        G, h = relaxation(problem, x_lower, x_upper)
    G, h = np.asarray(G, dtype=float), np.asarray(h, dtype=float)
    if G.ndim != 2 or G.shape[1] < n or h.shape != (G.shape[0],):
        raise ValueError("domain has incompatible shape")
    if not np.all(np.isfinite(G)) or not np.all(np.isfinite(h)):
        raise ValueError("domain coefficients must be finite")
    if norm_limit is not None and norm_limit <= 0:
        raise ValueError("norm_limit must be positive")
    dscale = float(np.max(np.abs(problem.d)))
    if dscale == 0.0:
        return None
    scaled_d = problem.d / dscale
    if direction is None:
        follower = linprog(scaled_d, A_ub=-problem.B,
                           b_ub=problem.A @ point[:nx] - problem.b,
                           bounds=[(None, None)] * problem.n_y, method="highs",
                           options={"primal_feasibility_tolerance": 1e-9,
                                    "dual_feasibility_tolerance": 1e-9})
        if not follower.success:
            return None
        r = follower.x - point[nx:]
    else:
        r = np.asarray(direction, dtype=float)
        if r.shape != (problem.n_y,) or not np.all(np.isfinite(r)):
            raise ValueError("direction has incompatible shape or nonfinite entries")
    improvement = float(scaled_d @ r)
    if improvement >= -tolerance * max(1.0, float(np.linalg.norm(r, ord=np.inf))):
        return None
    Br = problem.B @ r
    blockers = np.flatnonzero(Br < 0.0)
    if not len(blockers):
        return None
    normalizers = -Br[blockers]
    if np.min(normalizers) < 1e-8 * max(1.0, float(np.max(np.abs(Br)))):
        raise ArithmeticError("direction minorant rejected an ill-scaled near-tangent blocker")
    M = np.c_[problem.A, problem.B]
    # Certify the equivalent unnormalized inequalities k_i*q <= slack_i.
    # Dividing by k_i is catastrophically ill-conditioned for a direction
    # tangent to a row up to roundoff (k_i around 1e-17).  Keeping k_i on
    # the affine coefficients retains every blocker without huge numbers.
    blocker_rows, blocker_b = M[blockers], problem.b[blockers]
    qrows, domain_n = G.shape
    k = len(blockers)
    lstart = n + 1
    size = lstart + k * qrows
    eq = lil_matrix((k * domain_n, size))
    beq = np.zeros(k * domain_n)
    ub = lil_matrix((k, size))
    for i in range(k):
        for j in range(domain_n):
            eq[i * domain_n + j, lstart + i*qrows:lstart + (i+1)*qrows] = G[:, j]
            if j < n:
                eq[i * domain_n + j, j] = -normalizers[i]
                beq[i * domain_n + j] = -blocker_rows[i, j]
        ub[i, n] = normalizers[i]
        ub[i, lstart + i*qrows:lstart + (i+1)*qrows] = h
    objective = np.r_[-point, -1.0, np.zeros(k * qrows)]
    coefficient_bound = (None, None) if norm_limit is None else (-norm_limit, norm_limit)
    result = linprog(objective, A_ub=ub.tocsr(), b_ub=-blocker_b,
                     A_eq=eq.tocsr(), b_eq=beq,
                     bounds=[coefficient_bound] * lstart + [(0.0, None)] * (k * qrows),
                     method="highs", options={"primal_feasibility_tolerance": 1e-9,
                                               "dual_feasibility_tolerance": 1e-9})
    if not result.success:
        return None
    a, beta = result.x[:n], float(result.x[n])
    raw_multipliers = result.x[lstart:].reshape(k, qrows)
    nonnegativity_residual = float(max(0.0, -np.min(raw_multipliers)))
    if nonnegativity_residual > 1e-9:
        raise ArithmeticError("direction minorant has a negative Farkas multiplier")
    # Preserve exact nonnegativity in the stored certificate and recheck both
    # Farkas identities after rounding.
    multipliers = np.maximum(raw_multipliers, 0.0)
    extended_a = np.r_[a, np.zeros(domain_n - n)]
    extended_rows = np.pad(blocker_rows, ((0, 0), (0, domain_n - n)))
    identity_errors = multipliers @ G - normalizers[:, None] * extended_a + extended_rows
    rhs_errors = multipliers @ h + normalizers * beta + blocker_b
    identity_residual = float(np.max(np.abs(identity_errors)))
    rhs_residual = float(np.max(rhs_errors))
    normalized_identity_residual = float(np.max(np.abs(identity_errors) / normalizers[:, None]))
    normalized_rhs_residual = float(np.max(rhs_errors / normalizers))
    if max(normalized_identity_residual, normalized_rhs_residual) > 1e-8:
        raise ArithmeticError(f"direction minorant Farkas certificate residual is too large: "
                              f"normalized identity={normalized_identity_residual:g}, "
                              f"normalized rhs={normalized_rhs_residual:g}, "
                              f"minimum normalizer={min(normalizers):g}")
    # Check each complete normalized inequality by a separate robust LP.
    # Small unnormalized residuals alone cannot certify a direction step:
    # dividing by a small k can amplify them into an invalid projected cut.
    direct_residuals = []
    for i, k_i in enumerate(normalizers):
        coefficients = extended_a - extended_rows[i] / k_i
        constant = beta + blocker_b[i] / k_i
        scale = max(1.0, float(np.max(np.abs(coefficients))), abs(constant))
        check = linprog(-coefficients / scale, A_ub=G, b_ub=h,
                        bounds=[(None, None)] * domain_n, method="highs",
                        options={"primal_feasibility_tolerance": 1e-9,
                                 "dual_feasibility_tolerance": 1e-9})
        if not check.success:
            raise ArithmeticError("direction minorant robust validation LP failed")
        violation = float((-check.fun + constant / scale) * scale)
        direct_residuals.append(violation)
        if violation > 1e-8:
            raise ArithmeticError("direction minorant failed normalized robust blocker validation")
    return Cut(a.copy(), -beta, "direction_minorant", {
        "direction": r.tolist(), "blockers": blockers.tolist(),
        "normalizers": normalizers.tolist(), "multipliers": multipliers.tolist(),
        "certificate_form": "k_i*q <= slack_i",
        "beta": beta, "point_minorant": float(a @ point + beta),
        "scaled_objective_improvement": improvement,
        "identity_residual": identity_residual, "rhs_residual": rhs_residual,
        "normalized_identity_residual": normalized_identity_residual,
        "normalized_rhs_residual": normalized_rhs_residual,
        "direct_blocker_residuals": direct_residuals,
        "nonnegativity_residual": nonnegativity_residual,
        "domain_rows": qrows, "domain_columns": domain_n,
        "lp_variables": size,
    })
