"""Cheap classical parametric-LP cuts from one basis valid on a leader box.

A dual-feasible follower basis supplies an optimal affine policy on its
primal critical region.  If that region contains the whole requested box,
the follower value is affine there, including when other optimal responses
exist.  This is standard multiparametric LP reasoning, not a novelty claim.
No upper-level row is imposed on an alternative follower policy.
"""

from itertools import combinations

import numpy as np

from .cuts import Cut


def basis_region_cut(problem, point, x_lower=None, x_upper=None, tolerance=1e-9):
    """Return one exact-value cut if an active optimal basis covers the box.

    ``point`` contains original x,y coordinates; its x is used for a genuine
    follower solve.  Finite intersected leader bounds are required.  The
    output uses normalized follower-objective units to avoid arbitrary unit
    changes amplifying coefficient roundoff.  Its inequality is precisely
    ``[-d K, d] @ [x,y] <= d k``, up to that positive common scaling.

    ``tolerance`` selects active rows only.  Robust feasibility and dual
    acceptance use small arithmetic-error allowances, rather than permitting
    a negative slack of that size.  Unsafe/singular/ill-conditioned bases
    are skipped; no candidate is accepted by dropping follower rows.
    """
    nx, ny = problem.n_x, problem.n_y
    point = np.asarray(point, dtype=float)
    if point.shape != (nx + ny,) or not np.all(np.isfinite(point)):
        raise ValueError("point must contain finite original x,y coordinates")
    if not np.isfinite(tolerance) or tolerance < 0.0:
        raise ValueError("tolerance must be nonnegative and finite")
    lo, hi = problem.x_lower.copy(), problem.x_upper.copy()
    for supplied, original, side in ((x_lower, lo, "lower"), (x_upper, hi, "upper")):
        if supplied is None:
            continue
        supplied = np.asarray(supplied, dtype=float)
        if supplied.shape != (nx,) or np.any(np.isnan(supplied)):
            raise ValueError("local leader bounds have incompatible shape or NaN")
        if side == "lower":
            lo = np.maximum(original, supplied)
        else:
            hi = np.minimum(original, supplied)
    if np.any(lo > hi) or not np.all(np.isfinite(np.r_[lo, hi])):
        return None
    if np.any(point[:nx] < lo - tolerance) or np.any(point[:nx] > hi + tolerance):
        return None
    follower = problem.follower(point[:nx])
    if not follower.success:
        return None
    slack = problem.follower_slack(point[:nx], follower.x)
    active = np.flatnonzero(np.abs(slack) <= max(tolerance, 64.0 * np.finfo(float).eps))
    if len(active) < ny:
        return None
    objective_scale = float(np.max(np.abs(problem.d))) or 1.0
    d = problem.d / objective_scale
    midpoint, radius = (lo + hi) / 2.0, (hi - lo) / 2.0
    eps = np.finfo(float).eps
    for indices in combinations(active.tolist(), ny):
        idx = list(indices)
        block = problem.B[idx]
        if np.linalg.matrix_rank(block) < ny or np.linalg.cond(block) > 1e10:
            continue
        try:
            multipliers = np.linalg.solve(block.T, d)
            k = np.linalg.solve(block, problem.b[idx])
            K = -np.linalg.solve(block, problem.A[idx])
        except np.linalg.LinAlgError:
            continue
        if not np.all(np.isfinite(np.r_[multipliers, k, K.ravel()])):
            continue
        dual_allowance = 128.0 * eps * (1.0 + np.max(np.abs(multipliers)))
        if np.min(multipliers) < -dual_allowance:
            continue
        multipliers = np.maximum(multipliers, 0.0)
        dual_residual = float(np.max(np.abs(block.T @ multipliers - d)))
        if dual_residual > 128.0 * eps * (1.0 + np.max(np.abs(block.T) @ multipliers)):
            continue
        slope = problem.A + problem.B @ K
        constant = problem.B @ k - problem.b
        minimum_slacks = constant + slope @ midpoint - np.abs(slope) @ radius
        # Account for floating-point evaluation, without letting a caller's
        # active-set tolerance admit a genuinely negative critical-region row.
        arithmetic_size = (np.abs(problem.B) @ np.abs(k) + np.abs(problem.b)
                           + np.abs(problem.A) @ (np.abs(midpoint) + radius)
                           + np.abs(problem.B) @ np.abs(K) @ (np.abs(midpoint) + radius))
        allowances = 128.0 * eps * (1.0 + arithmetic_size)
        if np.any(minimum_slacks < -allowances):
            continue
        return Cut(np.r_[-d @ K, d], float(d @ k), "basis_region", {
            "basis": idx, "K": K.tolist(), "k": k.tolist(),
            "dual_multipliers": multipliers.tolist(),
            "dual_residual": dual_residual,
            "objective_scale": objective_scale,
            "x_lower": lo.tolist(), "x_upper": hi.tolist(),
            "box_midpoint": midpoint.tolist(), "box_radius": radius.tolist(),
            "minimum_slacks": minimum_slacks.tolist(),
            "roundoff_allowances": allowances.tolist(),
            "active_rows": active.tolist(),
        })
    return None
