"""Exhaustive small-instance oracle, independent of any cutting-plane code.

Enumerate nonsingular n_y-row subsets I and retain B_I.T lambda_I = d,
lambda_I >= 0.  These are all dual basic feasible certificates.  For each,
follower feasibility and equality of rows with positive lambda define its
whole optimal face.  Optimizing an LP in (x,y) over these faces, intersected
with leader constraints, gives the optimistic bilevel optimum exactly in
exact arithmetic.

Keeping *only* y = inv(B_I)(b_I - A_I x) is insufficient when the follower
has ties: leader constraints can select a nonvertex follower optimum.  The
affine maps are exposed for experiments, but the oracle always optimizes
the whole face, including when d=0.

Assumptions: B has full column rank (in particular, encoded finite follower
bounds suffice), and the relevant follower LPs attain finite optima.  An
empty face is harmless and discarded by its LP.  Exhaustiveness is
combinatorial; numerical calculations use SciPy/HiGHS and floating-point
tolerances, not rational exact arithmetic.  This is intended for small
validation instances, not production-scale solution.
"""

from dataclasses import dataclass
from itertools import combinations

import numpy as np
from scipy.optimize import linprog


@dataclass(frozen=True)
class CriticalRegion:
    basis: tuple
    y_offset: np.ndarray
    y_matrix: np.ndarray
    dual: np.ndarray
    positive_support: tuple
    G: np.ndarray
    h: np.ndarray

    def y(self, x):
        """Affine follower basic solution (only one point of a tied face)."""
        return self.y_offset + self.y_matrix @ np.asarray(x)


@dataclass(frozen=True)
class OracleResult:
    value: float
    x: np.ndarray | None
    y: np.ndarray | None
    region: CriticalRegion | None
    status: str
    regions_checked: int = 0

    @property
    def success(self):
        return self.status == "optimal"

    @property
    def objective(self):
        return self.value


def enumerate_regions(problem, tolerance=1e-9):
    """Return dual feasible bases and their affine primal critical regions.

    G x <= h describes primal feasibility of that basis's affine y(x).
    Its associated optimal *face* instead enforces positive_support rows
    as equalities; it can be nonempty even if this affine region is empty.
    """
    if np.linalg.matrix_rank(problem.B) < problem.n_y:
        raise ValueError("oracle requires B to have full column rank")
    result = []
    objective_scale = float(np.max(np.abs(problem.d)))
    scaled_d = problem.d / objective_scale if objective_scale else problem.d
    for basis in combinations(range(problem.n_rows), problem.n_y):
        idx = list(basis)
        block = problem.B[idx]
        if np.linalg.matrix_rank(block) < problem.n_y:
            continue
        try:
            scaled_multipliers = np.linalg.solve(block.T, scaled_d)
        except np.linalg.LinAlgError:
            continue
        # A rejected tiny negative multiplier would lose a legitimate basis;
        # accepted tiny negatives are set to zero consistently with tolerance.
        if np.min(scaled_multipliers) < -tolerance:
            continue
        dual = np.zeros(problem.n_rows)
        dual[idx] = np.maximum(scaled_multipliers, 0.0) * objective_scale
        if objective_scale:
            residual = np.max(np.abs(problem.B.T @ (dual / objective_scale) - scaled_d))
            if residual > 10.0 * tolerance:
                raise ArithmeticError("enumerated dual basis failed stationarity residual check")
        offset = np.linalg.solve(block, problem.b[idx])
        matrix = -np.linalg.solve(block, problem.A[idx])
        # Positivity is tested before rescaling so changing objective units
        # cannot turn a nonconstant objective into the d=0 case.  Keep even
        # small positive multipliers: their complementary rows are binding.
        support = tuple(i for i, multiplier in zip(basis, scaled_multipliers)
                        if multiplier > 0.0)
        result.append(CriticalRegion(
            basis=basis, y_offset=offset, y_matrix=matrix, dual=dual,
            positive_support=support, G=-problem.A - problem.B @ matrix,
            h=problem.B @ offset - problem.b))
    return result


def _optimize(problem, objective, *, maximize=False, constant=0.0,
              x_lower=None, x_upper=None, regions=None):
    objective = np.asarray(objective, dtype=float)
    if objective.shape != (problem.n_x + problem.n_y,):
        raise ValueError("objective has incompatible shape")
    lower = problem.x_lower.copy()
    upper = problem.x_upper.copy()
    if x_lower is not None:
        candidate = np.asarray(x_lower, dtype=float)
        if candidate.shape != lower.shape:
            raise ValueError("local x_lower has incompatible shape")
        lower = np.maximum(lower, candidate)
    if x_upper is not None:
        candidate = np.asarray(x_upper, dtype=float)
        if candidate.shape != upper.shape:
            raise ValueError("local x_upper has incompatible shape")
        upper = np.minimum(upper, candidate)
    empty_value = -np.inf if maximize else np.inf
    if np.any(lower > upper):
        return OracleResult(empty_value, None, None, None, "infeasible", 0)
    if regions is None:
        regions = enumerate_regions(problem)
    follower_rows = np.hstack((problem.A, problem.B))
    inequalities = np.vstack((-follower_rows, problem.C))
    rhs = np.concatenate((-problem.b, problem.h))
    bounds = list(zip(lower, upper)) + [(None, None)] * problem.n_y
    objective_scale = float(np.max(np.abs(objective))) or 1.0
    lp_objective = (-objective if maximize else objective) / objective_scale
    best = None
    count = 0
    seen_supports = set()
    for region in regions:
        support = region.positive_support
        # Repeated dual bases with the same support define the same face.
        if support in seen_supports:
            continue
        seen_supports.add(support)
        count += 1
        idx = list(support)
        equalities = follower_rows[idx] if idx else None
        equal_rhs = problem.b[idx] if idx else None
        res = linprog(lp_objective, A_ub=inequalities, b_ub=rhs,
                      A_eq=equalities, b_eq=equal_rhs, bounds=bounds, method="highs",
                      options={"primal_feasibility_tolerance": 1e-9,
                               "dual_feasibility_tolerance": 1e-9})
        if res.status == 2:
            continue
        if res.status == 3:
            return OracleResult(np.inf if maximize else -np.inf,
                                None, None, region, "unbounded", count)
        if not res.success:
            raise RuntimeError(f"oracle face LP failed: {res.message}")
        value = float(objective @ res.x + constant)
        if best is None or (value > best[0] if maximize else value < best[0]):
            best = value, res.x.copy(), region
    if best is None:
        return OracleResult(empty_value, None, None, None, "infeasible", count)
    value, z, region = best
    return OracleResult(value, z[:problem.n_x], z[problem.n_x:], region, "optimal", count)


def optimize_bilevel(problem, x_lower=None, x_upper=None, regions=None):
    """Minimize the leader objective over all follower optimal faces."""
    return _optimize(problem, problem.c, x_lower=x_lower, x_upper=x_upper, regions=regions)


def max_cut_violation(problem, alpha, beta, x_lower=None, x_upper=None, regions=None):
    """Maximize alpha @ [x,y] - beta over the bilevel feasible set.

    A value <= numerical tolerance certifies validity on this instance (or
    the specified local box).  Empty bilevel sets return -infinity.
    """
    return _optimize(problem, alpha, maximize=True, constant=-float(beta),
                     x_lower=x_lower, x_upper=x_upper, regions=regions)
