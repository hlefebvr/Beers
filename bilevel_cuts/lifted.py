"""Exponential reference separator using vertices of the whole relaxation.

This is for tiny instances. It provides a complete hull reference, not a
scalable cutting-plane proposal. Completeness assumes bounded P and finite
follower optima on its projection.
"""
from itertools import combinations
import numpy as np
from scipy.optimize import linprog
from .cuts import Cut


def polytope_vertices(G, h, tolerance=1e-8, max_combinations=250000):
    """Enumerate vertices by active constraints, including degenerate P.

    Raises on excessive combination count, empty P, or unbounded P. Never
    silently returns an incomplete vertex set when a cap is exceeded.
    """
    from math import comb
    G, h = np.asarray(G, dtype=float), np.asarray(h, dtype=float)
    m, n = G.shape
    if comb(m, n) > max_combinations:
        raise ValueError('Vertex enumeration exceeds the configured research cap')
    bounds = [(None, None)] * n
    for j in range(n):
        for sign in (-1, 1):
            direction = np.zeros(n)
            direction[j] = sign
            result = linprog(direction, A_ub=G, b_ub=h, bounds=bounds, method='highs')
            if not result.success:
                raise ValueError('Vertex envelope requires nonempty bounded P')
    result = []
    for active in combinations(range(m), n):
        M = G[list(active)]
        if np.linalg.matrix_rank(M) < n:
            continue
        try:
            vertex = np.linalg.solve(M, h[list(active)])
        except np.linalg.LinAlgError:
            continue
        if np.max(G @ vertex - h) > tolerance:
            continue
        if not any(np.max(np.abs(vertex-v)) < tolerance for v in result):
            result.append(vertex)
    if not result:
        raise ArithmeticError('No vertices found for a nonempty bounded polytope')
    return np.array(result)


def lifted_vertex_cut(problem, point, G, h, vertices=None):
    """Strongest affine majorant of phi(x) over P at candidate z.

    Cut: d y <= a @ [x,y] + beta. Its closure equals conv of the
    bilevel-feasible part of P. All P vertices, not only graph points, are
    evaluated. Their convex combination is essential to the validity proof.
    """
    if vertices is None:
        vertices = polytope_vertices(G, h)
    values = []
    for z in vertices:
        result = problem.follower(z[:problem.n_x])
        if not result.success:
            raise ValueError('Follower lacks finite optimum at a P vertex')
        values.append(result.fun)
    M = np.c_[vertices, np.ones(len(vertices))]
    result = linprog(np.r_[point, 1.], A_ub=-M, b_ub=-np.array(values),
                     bounds=[(None, None)]*M.shape[1], method='highs')
    if not result.success:
        return None
    alpha = np.r_[np.zeros(problem.n_x), problem.d] - result.x[:-1]
    return Cut(alpha, float(result.x[-1]), 'lifted_vertex',
               {'vertices': len(vertices),
                'max_majorant_residual': float(np.max(np.array(values)-M@result.x))})
