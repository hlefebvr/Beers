"""Select a small output cut among nearly optimal certificate LP solutions.

Only the output inequality is regularized; the auxiliary policy coefficients
and Farkas multipliers keep their original constraints and bounds. This is a
second LP, so it cannot improve the primary objective beyond its optimum and
may sacrifice at most the explicitly allowed primary-objective tolerance.
"""

import numpy as np
from scipy.optimize import OptimizeResult, linprog
from scipy.sparse import csr_matrix, eye, hstack, vstack


_CERTIFICATE_OPTIONS = {"primal_feasibility_tolerance": 1e-9,
                        "dual_feasibility_tolerance": 1e-9,
                        "time_limit":5.0}


def _matrix_and_rhs(matrix, rhs, columns, name):
    if matrix is None:
        if rhs is not None and np.asarray(rhs).size:
            raise ValueError(f"{name} requires both a matrix and right side")
        return csr_matrix((0, columns)), np.empty(0)
    matrix = csr_matrix(matrix, dtype=float)
    rhs = np.asarray(rhs, dtype=float)
    if matrix.shape[1] != columns or rhs.shape != (matrix.shape[0],):
        raise ValueError(f"{name} has incompatible dimensions")
    if not np.all(np.isfinite(matrix.data)) or not np.all(np.isfinite(rhs)):
        raise ValueError(f"{name} must be finite")
    return matrix, rhs


def _variable_bounds(bounds, columns):
    if bounds is None:
        return [(0., None)] * columns
    bounds = list(bounds)
    if len(bounds) == 2 and all(v is None or np.isscalar(v) for v in bounds):
        bounds = [tuple(bounds)] * columns
    if (len(bounds) != columns
            or any(not hasattr(pair, "__len__") or len(pair) != 2 for pair in bounds)):
        raise ValueError("bounds must provide a lower and upper bound per variable")
    return [tuple(pair) for pair in bounds]


def refine_certificate_lp(primary_result, objective, A_ub, b_ub, A_eq, b_eq,
                          bounds, alpha_matrix, alpha_offset, beta_vector,
                          objective_tolerance=1e-7):
    """Minimize ``sum(abs(alpha)) + abs(beta)`` near the primary optimum.

    For the original decision vector ``u``, the delivered cut is
    ``alpha = alpha_offset + alpha_matrix @ u`` and
    ``beta = beta_vector @ u``. The second LP retains all original constraints
    and bounds and imposes ``objective @ u <= primary.fun + allowance``, where
    ``allowance = objective_tolerance * max(1, abs(primary.fun))``.

    Return an OptimizeResult with original-dimensional ``x`` and the ORIGINAL
    objective in ``fun``. ``cut_norm``, ``primary_optimum`` and ``refined``
    describe the selection. On an unsuccessful primary or secondary solve, or
    a failed numerical feasibility check, return a copy of the primary result
    with ``refined=False``. The caller must still validate its cut certificate.
    Input shape errors raise ValueError. Other solver-result fields, when
    refined, belong to the secondary LP; they are not primary LP sensitivities.
    """
    objective = np.asarray(objective, dtype=float)
    alpha_offset = np.asarray(alpha_offset, dtype=float)
    beta_vector = np.asarray(beta_vector, dtype=float)
    alpha_matrix = csr_matrix(alpha_matrix, dtype=float)
    if objective.ndim != 1 or not len(objective):
        raise ValueError("objective must be a nonempty vector")
    if alpha_offset.ndim != 1:
        raise ValueError("alpha_offset must be a vector")
    columns, coefficients = len(objective), len(alpha_offset)
    if (alpha_matrix.shape != (coefficients, columns)
            or beta_vector.shape != (columns,)):
        raise ValueError("output cut maps have incompatible dimensions")
    if (not np.isfinite(objective_tolerance) or objective_tolerance < 0.
            or not np.all(np.isfinite(objective))
            or not np.all(np.isfinite(alpha_offset))
            or not np.all(np.isfinite(alpha_matrix.data))
            or not np.all(np.isfinite(beta_vector))):
        raise ValueError("coefficients and nonnegative objective tolerance must be finite")
    Aub, bub = _matrix_and_rhs(A_ub, b_ub, columns, "A_ub")
    Aeq, beq = _matrix_and_rhs(A_eq, b_eq, columns, "A_eq")
    original_bounds = _variable_bounds(bounds, columns)
    fallback = OptimizeResult(primary_result)
    fallback.refined = False
    fallback.primary_optimum = getattr(primary_result, "fun", None)
    fallback.cut_norm = None
    if not getattr(primary_result, "success", False):
        return fallback
    primary_x = np.asarray(primary_result.x, dtype=float)
    if primary_x.shape != (columns,) or not np.all(np.isfinite(primary_x)):
        return fallback
    fallback.x = primary_x.copy()
    fallback.cut_norm = float(np.sum(np.abs(alpha_offset + alpha_matrix @ primary_x))
                              + abs(beta_vector @ primary_x))
    optimum = float(primary_result.fun)
    fallback.primary_optimum = optimum
    if not np.isfinite(optimum):
        return fallback
    allowance = objective_tolerance * max(1., abs(optimum))

    # The final abs variable belongs to beta; the preceding ones to alpha.
    output_map = vstack([alpha_matrix, csr_matrix(beta_vector[None, :])], format="csr")
    output_offset = np.r_[alpha_offset, 0.]
    auxiliaries = coefficients + 1
    zeros = csr_matrix((Aub.shape[0], auxiliaries))
    absolute_identity = eye(auxiliaries, format="csr")
    secondary_Aub = vstack([
        hstack([Aub, zeros], format="csr"),
        hstack([csr_matrix(objective[None, :]), csr_matrix((1, auxiliaries))], format="csr"),
        hstack([output_map, -absolute_identity], format="csr"),
        hstack([-output_map, -absolute_identity], format="csr"),
    ], format="csr")
    secondary_bub = np.r_[bub, optimum + allowance, -output_offset, output_offset]
    secondary_Aeq = hstack([Aeq, csr_matrix((Aeq.shape[0], auxiliaries))], format="csr")
    secondary_objective = np.r_[np.zeros(columns), np.ones(auxiliaries)]
    result = linprog(secondary_objective, A_ub=secondary_Aub, b_ub=secondary_bub,
                     A_eq=secondary_Aeq if Aeq.shape[0] else None,
                     b_eq=beq if Aeq.shape[0] else None,
                     bounds=original_bounds + [(0., None)] * auxiliaries,
                     method="highs", options=_CERTIFICATE_OPTIONS)
    if not result.success or not np.all(np.isfinite(result.x)):
        return fallback
    # Reject numerical failures rather than silently changing the certificate.
    check_tolerance = 1e-8
    u = np.asarray(result.x[:columns])
    primary_value = float(objective @ u)
    if (np.max(secondary_Aub @ result.x - secondary_bub) > check_tolerance
            or (Aeq.shape[0] and np.max(np.abs(Aeq @ u - beq)) > check_tolerance)):
        return fallback
    for value, (lower, upper) in zip(u, original_bounds):
        if ((lower is not None and value < lower - check_tolerance)
                or (upper is not None and value > upper + check_tolerance)):
            return fallback
    cut_norm = float(np.sum(np.abs(alpha_offset + alpha_matrix @ u))
                     + abs(beta_vector @ u))
    # The primary feasible point is a feasible second-stage competitor, so
    # a substantially worse norm signals a numerical failure or inconsistency.
    if cut_norm > fallback.cut_norm + check_tolerance * max(1., fallback.cut_norm):
        return fallback
    result.x = u.copy()
    result.fun = primary_value
    result.primary_optimum = optimum
    result.cut_norm = cut_norm
    result.refined = True
    return result
