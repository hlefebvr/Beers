"""Seven tiny continuous LP--LP examples transcribed from primary BOLIB v2.

See docs/public_benchmarks.md for source, exact expressions, hash and bounds.
Source constraints G,g <= 0 become C z <= h and A x + B y >= b.
The source follower objective's x-only terms are irrelevant to its argmin.
"""

from math import ceil, floor

import numpy as np
from scipy.optimize import linprog

from .model import BilevelProblem

ARCHIVE_URL = "https://biopt.github.io/files/BOLIBver2.zip"
ARCHIVE_SHA256 = "0823535216712569270f3ae00c55c51b411487c0e3ab48940428aaeb0487927c"
REFERENCE_VALUES = {
    "AnandalinghamWhite1990": -49., "Bard1984a": 28 / 9,
    "Bard1984b": -37.6, "Bard1991Ex2": -1.,
    "BenAyedBlair1990a": -2.5, "BenAyedBlair1990b": -6., "LiuHart1994": -16.,
}


def _problem(name, c, d, follower_coefficients, follower_constants,
             upper_coefficients, upper_constants):
    """Convert source value expressions and derive redundant finite x bounds."""
    c, d = np.asarray(c, dtype=float), np.asarray(d, dtype=float)
    nx = len(c) - len(d)
    follower = np.asarray(follower_coefficients, dtype=float)
    constants = np.asarray(follower_constants, dtype=float)
    upper = np.asarray(upper_coefficients, dtype=float).reshape(-1, len(c))
    upper_rhs = -np.asarray(upper_constants, dtype=float)
    G = np.vstack((follower, upper))
    h = np.r_[-constants, upper_rhs]
    lower, higher = [], []
    for j in range(nx):
        objective = np.zeros(len(c))
        objective[j] = 1
        lo = linprog(objective, A_ub=G, b_ub=h,
                     bounds=[(None, None)] * len(c), method="highs")
        hi = linprog(-objective, A_ub=G, b_ub=h,
                     bounds=[(None, None)] * len(c), method="highs")
        if not (lo.success and hi.success):
            raise ValueError(f"{name}: original HPR does not provide finite x bounds")
        lower.append(floor(lo.fun))
        higher.append(ceil(-hi.fun))
    return BilevelProblem(
        A=-follower[:, :nx], B=-follower[:, nx:], b=constants,
        d=d, x_lower=lower, x_upper=higher, C=upper, h=upper_rhs,
        c=c, name=name)


def public_instances():
    """Return fresh faithful models; only redundant finite x boxes are added."""
    common_bard_rows = [[-1, -.5], [-.25, 1], [1, .5], [1, -2], [0, -1]]
    common_bard_constants = [2, -2, -8, -4, 0]
    return [
        _problem("AnandalinghamWhite1990", [-1, -3], [3],
                 [[-1, -2], [1, -2], [2, -1], [1, 2], [-1, 2], [0, -1]],
                 [10, -6, -21, -38, -18, 0], [[-1, 0]], [0]),
        _problem("Bard1984a", [1, 1], [-1], common_bard_rows,
                 common_bard_constants, [[-1, 0]], [0]),
        _problem("Bard1984b", [-5, -1], [1], common_bard_rows,
                 common_bard_constants, [[-1, 0]], [0]),
        _problem("Bard1991Ex2", [-1, 10, -1], [-1, -1],
                 [[1, 1, 0], [1, 0, 1], [0, 1, 1], [0, -1, 0], [0, 0, -1]],
                 [-1, -1, -1, 0, 0], [[-1, 0, 0]], [0]),
        _problem("BenAyedBlair1990a", [-1.5, -6, -1], [-1, -5],
                 [[1, 3, 1], [2, 1, 3], [0, -1, 0], [0, 0, -1]],
                 [-5, -5, 0, 0], [[-1, 0, 0], [1, 0, 0]], [0, -1]),
        _problem("BenAyedBlair1990b", [-1, -1], [1],
                 [[-4, -3], [1, 2], [3, 1], [0, -1]],
                 [19, -11, -13, 0], [[-1, 0]], [0]),
        _problem("LiuHart1994", [-1, -3], [1],
                 [[-1, 1], [1, 2], [4, -1], [0, -1]],
                 [-3, -12, -12, 0], [[-1, 0]], [0]),
    ]


def get_public_instance(name):
    """Look up the unprefixed original BOLIB name."""
    for problem in public_instances():
        if problem.name == name:
            return problem
    raise KeyError(name)
