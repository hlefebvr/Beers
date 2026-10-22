"""Reproduce rational extreme-point counterexamples for affine response maps.

This deterministic construction supersedes a random search: singleton fibers at
affinely independent lifted box corners force every feasible affine map to be
the identity. Run from the repository root, optionally with --output FILE.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
from functools import reduce
from itertools import product
import json
from math import gcd, lcm
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import ConvexHull

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bilevel_cuts.cuts import affine_response_cut, relaxation, vertex_envelope_cut
from bilevel_cuts.model import BilevelProblem


def rational_hull_rows(vertices):
    """Integer rows (H, offset) satisfying H z + offset <= 0 exactly.

    Qhull proposes facets. Rational reconstruction is independently checked
    against exact rational input points, including facet dimension.
    """
    exact = [[Fraction(str(entry)) for entry in row] for row in vertices]
    array = np.array(vertices, dtype=float)
    dimension = array.shape[1]
    rows = set()
    for equation in ConvexHull(array).equations:
        scale = np.max(np.abs(equation))
        rational = [Fraction(float(value / scale)).limit_denominator(10000)
                    for value in equation]
        denominator = lcm(*(value.denominator for value in rational))
        integers = [int(value * denominator) for value in rational]
        divisor = abs(reduce(gcd, integers))
        row = tuple(value // divisor for value in integers)
        residuals = [sum(Fraction(a) * value for a, value in zip(row[:-1], point))
                     + row[-1] for point in exact]
        assert max(residuals) == 0 and min(residuals) < 0
        active = array[[value == 0 for value in residuals]]
        assert np.linalg.matrix_rank(active[1:] - active[0]) == dimension - 1
        rows.add(row)
    return sorted(rows)


def build_problem(vertices, nx, name):
    vertices = np.asarray(vertices, dtype=float)
    rows = rational_hull_rows(vertices)
    equations = np.array(rows, dtype=float)
    ny = vertices.shape[1] - nx
    objective = np.zeros(vertices.shape[1])
    objective[-1] = -1
    problem = BilevelProblem(
        A=-equations[:, :nx], B=-equations[:, nx:-1],
        b=equations[:, -1], d=np.r_[1., np.zeros(ny - 1)],
        x_lower=np.zeros(nx), x_upper=np.ones(nx),
        C=np.empty((0, nx + ny)), h=np.empty(0), c=objective, name=name)
    return problem, rows


def evaluate(vertices, nx, name):
    problem, rows = build_problem(vertices, nx, name)
    vertices = np.asarray(vertices, dtype=float)
    point = vertices[-1]
    G, h = relaxation(problem)
    result = problem.follower(point[:nx])
    assert result.success
    cut = affine_response_cut(problem, point, G=G, h=h)
    assert cut is not None
    envelope = vertex_envelope_cut(problem, point)
    assert envelope is not None
    corner_rank = int(np.linalg.matrix_rank(
        np.c_[np.ones(len(vertices) - 1), vertices[:-1]]))
    assert corner_rank == 1 + vertices.shape[1]
    assert max(G @ point - h) <= 1e-8
    assert cut.violation(point) <= 1e-7
    assert float(problem.d @ point[nx:] - result.fun) > 1e-2
    assert len(ConvexHull(vertices).vertices) == len(vertices)
    return {
        "name": name, "n_x": nx, "n_y": problem.n_y,
        "vertices": vertices.tolist(),
        "integer_facet_rows_H_and_offset": rows,
        "facet_convention": "H @ [x,y] + offset <= 0; all facets are original follower constraints",
        "follower_objective": problem.d.tolist(),
        "apex": point.tolist(), "apex_follower_value": float(result.fun),
        "apex_follower_gap": float(problem.d @ point[nx:] - result.fun),
        "corner_affine_evaluation_rank": corner_rank,
        "maximum_affine_map_cut_violation": cut.violation(point),
        "map_identity_residual": cut.metadata["identity_residual"],
        "map_rhs_residual": cut.metadata["rhs_residual"],
        "leader_only_envelope_cut_violation": envelope.violation(point),
        "affine_map_K": cut.metadata["K"], "affine_map_k": cut.metadata["k"],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    scalar = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 1], [.5, .5, 2]]
    joint = [[*x, x[0] * x[1], x[1] * x[2]]
             for x in product((0, 1), repeat=3)]
    joint.append([.5, .5, .5, .25, 2])
    data = {
        "scalar_vertex_failure": evaluate(scalar, 2, "scalar_vertex_failure"),
        "combined_map_envelope_failure": evaluate(joint, 3, "combined_map_envelope_failure"),
    }
    assert data["scalar_vertex_failure"]["leader_only_envelope_cut_violation"] > 1
    assert data["combined_map_envelope_failure"]["leader_only_envelope_cut_violation"] <= 0
    text = json.dumps(data, indent=2) + "\n"
    if args.output:
        args.output.write_text(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
