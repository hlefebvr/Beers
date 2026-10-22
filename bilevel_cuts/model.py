"""Small continuous optimistic LP--LP bilevel problem representation.

The follower is ``min d @ y`` subject to ``B @ y >= b - A @ x``.
Every follower bound must be present as a row of B; y is otherwise free.
The leader minimizes ``c @ [x, y]`` with ``C @ [x, y] <= h`` and the
explicit x box.  The representation does not silently add nonnegativity.

Construction automatically divides each inequality by a positive row
scale.  Follower rows use max(abs(B_i)) when nonzero, otherwise max(abs(A_i));
leader rows use max(abs(C_i)).  Constant rows use the absolute RHS or one.
All public matrices and dual certificates refer to these stored normalized
rows.  This prevents a uniformly tiny input row from disappearing within
the LP solver's absolute coefficient/feasibility tolerances.
"""

from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import OptimizeResult, linprog


@dataclass(frozen=True)
class BilevelProblem:
    A: np.ndarray
    B: np.ndarray
    b: np.ndarray
    d: np.ndarray
    x_lower: np.ndarray
    x_upper: np.ndarray
    C: np.ndarray
    h: np.ndarray
    c: np.ndarray
    name: str = "unnamed"
    follower_row_scales: np.ndarray = field(init=False, repr=False)
    upper_row_scales: np.ndarray = field(init=False, repr=False)

    def __post_init__(self):
        for field in ("A", "B", "b", "d", "x_lower", "x_upper", "C", "h", "c"):
            object.__setattr__(self, field, np.array(getattr(self, field), dtype=float, copy=True))
        if self.A.ndim != 2 or self.B.ndim != 2:
            raise ValueError("A and B must be two-dimensional")
        m, nx = self.A.shape
        if self.B.shape[0] != m or self.B.shape[1] < 1 or nx < 1:
            raise ValueError("A and B need matching rows and positive variable dimensions")
        if self.b.shape != (m,) or self.d.shape != (self.n_y,):
            raise ValueError("b and d have incompatible shapes")
        if self.x_lower.shape != (nx,) or self.x_upper.shape != (nx,):
            raise ValueError("x bounds have incompatible shapes")
        if np.any(self.x_lower > self.x_upper):
            raise ValueError("x_lower exceeds x_upper")
        if self.C.ndim != 2 or self.C.shape[1] != nx + self.n_y:
            raise ValueError("C must have n_x + n_y columns (including when empty)")
        if self.h.shape != (self.C.shape[0],) or self.c.shape != (nx + self.n_y,):
            raise ValueError("h and c have incompatible shapes")
        for field in ("A", "B", "b", "d", "C", "h", "c"):
            if not np.all(np.isfinite(getattr(self, field))):
                raise ValueError(f"{field} must be finite")
        if np.any(np.isnan(self.x_lower)) or np.any(np.isnan(self.x_upper)):
            raise ValueError("x bounds must not contain NaN")
        follower_scales = np.max(np.abs(self.B), axis=1)
        a_scales = np.max(np.abs(self.A), axis=1)
        follower_scales = np.where(follower_scales > 0.0, follower_scales, a_scales)
        follower_scales = np.where(follower_scales > 0.0, follower_scales, np.abs(self.b))
        follower_scales = np.where(follower_scales > 0.0, follower_scales, 1.0)
        upper_scales = np.max(np.abs(self.C), axis=1)
        upper_scales = np.where(upper_scales > 0.0, upper_scales, np.abs(self.h))
        upper_scales = np.where(upper_scales > 0.0, upper_scales, 1.0)
        object.__setattr__(self, "follower_row_scales", follower_scales)
        object.__setattr__(self, "upper_row_scales", upper_scales)
        for name in ("A", "B"):
            object.__setattr__(self, name, getattr(self, name) / follower_scales[:, None])
        object.__setattr__(self, "b", self.b / follower_scales)
        object.__setattr__(self, "C", self.C / upper_scales[:, None])
        object.__setattr__(self, "h", self.h / upper_scales)
        if any(not np.all(np.isfinite(getattr(self, name))) for name in ("A", "B", "b", "C", "h")):
            raise ValueError("row normalization overflowed; input coefficient units are unsupported")

    @property
    def n_x(self):
        return self.A.shape[1]

    @property
    def n_y(self):
        return self.B.shape[1]

    @property
    def n_rows(self):
        return self.B.shape[0]

    def follower(self, x):
        """Return scipy's LP result for a fixed leader vector."""
        x = np.asarray(x, dtype=float)
        if x.shape != (self.n_x,):
            raise ValueError("x has incompatible shape")
        rhs = self.A @ x - self.b
        zero_rows = np.all(self.B == 0.0, axis=1)
        if np.any(rhs[zero_rows] < 0.0):
            return OptimizeResult(success=False, status=2, x=None, fun=None,
                                  message="A constant follower row is infeasible at x")
        objective_scale = float(np.max(np.abs(self.d))) or 1.0
        result = linprog(self.d / objective_scale, A_ub=-self.B, b_ub=rhs,
                         bounds=[(None, None)] * self.n_y, method="highs",
                         options={"primal_feasibility_tolerance": 1e-9,
                                  "dual_feasibility_tolerance": 1e-9})
        result.follower_objective_scale = objective_scale
        if result.success:
            result.normalized_fun = float(result.fun)
            result.fun = float(self.d @ result.x)
            # The row matrices already use the stored normalized units.
            # Restore only objective units in SciPy sensitivity attributes.
            for part in ("ineqlin", "eqlin", "lower", "upper"):
                item = result.get(part)
                if item is not None and item.get("marginals") is not None:
                    item.marginals = np.asarray(item.marginals) * objective_scale
        return result

    def follower_slack(self, x, y):
        return self.A @ np.asarray(x) + self.B @ np.asarray(y) - self.b
