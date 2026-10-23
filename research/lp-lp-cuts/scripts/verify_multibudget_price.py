#!/usr/bin/env python3
"""Independent exact-rational brackets for one-resource/multi-budget bilevel LPs.

SciPy's installed upstream HiGHS selects candidate leader LP multipliers and
points. Every lower certificate is then recomputed with integers, covering
ALL exact rational follower prices. Upper witnesses are repaired inward in
exact arithmetic and their follower is solved by exact greedy ordering.
No native bilevel solver or its objective is used in certification. Run only
outside timing campaigns. JSON is written to stdout.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import json
import math
from pathlib import Path
import time
import warnings

import numpy as np
import scipy
from scipy.optimize import linprog, OptimizeWarning

from verify_critical_price_exact import (
    UnsupportedModel, decimal_string, integer, normalize_stem,
    rational, ratio_order, read_aux, read_mps,
)


def collect(stem: Path):
    aux = Path(str(stem)+".aux")
    mps = Path(str(stem)+".mps.gz")
    if not mps.is_file():
        mps = Path(str(stem)+".mps")
    profits, follower_rows, aux_hash = read_aux(aux)
    rows, matrix, columns, rhs, lower, upper, mps_hash = read_mps(mps)
    followers = list(profits)
    leaders = columns-set(followers)
    objectives = [r for r, sense in rows.items() if sense == "N"]
    n = len(followers)
    if not 0 < n <= 2000 or len(leaders) != n or len(objectives) != 1 or len(follower_rows) != n+1:
        raise UnsupportedModel("requires bounded bijective single follower resource")
    objective = objectives[0]
    if rhs.get(objective, 0):
        raise UnsupportedModel("verification parser refuses objective offsets")
    budgets = sorted(rows.keys()-follower_rows-{objective})
    if not 1 <= len(budgets) <= 64:
        raise UnsupportedModel("requires one to 64 leader budgets")
    for row in budgets:
        if rows[row] != "L" or rhs.get(row, 0) < 0 or any(
                col not in leaders or v < 0 for col, v in matrix.get(row, {}).items()):
            raise UnsupportedModel("leader row must be nonnegative leader-only packing")
    costs = matrix.get(objective, {})
    if any(costs.get(x, 0) for x in leaders) or any(
            p <= 0 or costs.get(y, 0) != p for y, p in profits.items()):
        raise UnsupportedModel("requires zero leader cost and identical positive profits")
    for x in leaders:
        if lower.get(x, 0) != 0 or upper.get(x) != 1:
            raise UnsupportedModel("requires genuine unit leader boxes")
    for y in followers:
        if lower.get(y, 0) != 0 or (upper.get(y) is not None and upper[y] < 1):
            raise UnsupportedModel("unsupported genuine follower bounds")
    partner, resource = {}, None
    for row in follower_rows:
        entries = matrix.get(row, {})
        cx = {c: v for c, v in entries.items() if c in leaders}
        dy = {c: v for c, v in entries.items() if c in profits}
        if rows[row] != "L":
            raise UnsupportedModel("follower row must be <=")
        if cx:
            if (len(cx) != 1 or len(dy) != 1 or list(cx.values()) != [1]
                    or list(dy.values()) != [1] or rhs.get(row, 0) != 1):
                raise UnsupportedModel("requires exact unit item gates")
            x, y = next(iter(cx)), next(iter(dy))
            if y in partner or x in partner.values():
                raise UnsupportedModel("requires bijective gates")
            partner[y] = x
        else:
            if resource is not None or set(dy) != set(followers) or any(v <= 0 for v in dy.values()) or rhs.get(row, 0) < 0:
                raise UnsupportedModel("requires one positive follower resource")
            resource = row
    if resource is None or set(partner) != set(followers):
        raise UnsupportedModel("missing resource or gates")
    for entries in matrix.values():
        if any(abs(integer(v, "coefficient")) > 2**53 for v in entries.values()):
            raise UnsupportedModel("integer coefficient exceeds exact native-double range")
    if any(abs(integer(v, "RHS")) > 2**53 for v in rhs.values()):
        raise UnsupportedModel("integer RHS exceeds exact native-double range")
    return {
        "instance": stem.name, "n": n, "budget_rows": budgets,
        "follower_columns": followers, "leader_columns": [partner[y] for y in followers],
        "p": [integer(profits[y], "profit") for y in followers],
        "a": [integer(matrix[resource][y], "follower weight") for y in followers],
        "W": [[integer(matrix.get(r, {}).get(partner[y], 0), "leader weight") for y in followers] for r in budgets],
        "A": [integer(rhs.get(r, 0), "leader capacity") for r in budgets],
        "B": integer(rhs.get(resource, 0), "follower capacity"),
        "source": {"mps": str(mps), "aux": str(aux), "mps_sha256": mps_hash, "aux_sha256": aux_hash},
    }


def inward_witness(model, point, denominator):
    """Common-denominator boxes plus one exact uniform shrink satisfy Wx<=A."""
    X = [min(denominator, max(0, round(float(x)*denominator))) for x in point]
    activities = [sum(w*x for w, x in zip(row, X)) for row in model["W"]]
    scale = min([Fraction(1)]+[Fraction(a*denominator, activity)
                for a, activity in zip(model["A"], activities) if activity > a*denominator])
    numerators = [x*scale.numerator for x in X]
    denom = denominator*scale.denominator
    if any(sum(w*x for w, x in zip(row, numerators)) > a*denom
           for row, a in zip(model["W"], model["A"])):
        raise ValueError("exact inward repair failed")
    n, p, a, B = (model[k] for k in ("n", "p", "a", "B"))
    remaining = B*denom
    follower = [Fraction(0) for _ in range(n)]
    for i in ratio_order(p, a, range(n)):
        taken = min(Fraction(denom-numerators[i], denom), Fraction(remaining, a[i]*denom))
        follower[i] = taken
        # Full-cap items leave an integer scaled resource remainder; the last
        # fractional item consumes it exactly, so all following items are zero.
        consumed = taken*a[i]*denom
        if consumed.denominator != 1:
            raise ValueError("unexpected noninteger scaled resource consumption")
        remaining -= int(consumed)
        if remaining == 0:
            break
    leader = [Fraction(x, denom) for x in numerators]
    if any(x < 0 or x > 1 or y < 0 or x+y > 1 for x, y in zip(leader, follower)):
        raise ValueError("exact witness violates genuine boxes/gates")
    value = sum(pi*yi for pi, yi in zip(p, follower))
    return value, leader, follower


def certify(model, bits=40):
    n, p, a, W, A, B = (model[k] for k in ("n", "p", "a", "W", "A", "B"))
    prices = sorted({Fraction(0), *(Fraction(pi, ai) for pi, ai in zip(p, a))})
    q = 1 << bits
    lower, upper, best = None, None, None
    bound_records = []
    for price in prices:
        P, Q = price.numerator, price.denominator
        G = [max(0, pi*Q-P*ai) for pi, ai in zip(p, a)]
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="Unrecognized options detected", category=OptimizeWarning)
            lp = linprog(-np.asarray(G, dtype=float), A_ub=W, b_ub=A,
                         bounds=(0, 1), method="highs-ds",
                         options={"threads": 1, "dual_feasibility_tolerance": 1e-9,
                                  "primal_feasibility_tolerance": 1e-9})
        if not lp.success or not all(math.isfinite(float(v)) for v in lp.ineqlin.marginals):
            raise ValueError(f"independent leader LP failed at {price}: {lp.message}")
        M = [max(0, round(-float(v)*q)) for v in lp.ineqlin.marginals]
        # Arbitrary M>=0 is valid: no LP feasibility tolerance enters this sum.
        numerator = B*P*q-sum(ar*mr for ar, mr in zip(A, M))
        for i in range(n):
            numerator += min(G[i]*q, sum(row[i]*mr for row, mr in zip(W, M)))
        certified = max(Fraction(0), Fraction(numerator, q*Q))
        lower = certified if lower is None else min(lower, certified)
        bound_records.append({"price": str(price), "lower": str(certified), "dyadic_dual_numerators": M})
        candidate, x, y = inward_witness(model, lp.x, q)
        if upper is None or candidate < upper:
            upper, best = candidate, {"price": str(price), "leader": [str(v) for v in x],
                                      "follower": [str(v) for v in y]}
    if lower > upper:
        raise ValueError("exact lower certificate exceeds exact feasible upper witness")
    return {"lower": str(lower), "upper": str(upper),
            "lower_decimal": decimal_string(lower), "upper_decimal": decimal_string(upper),
            "absolute_bracket_width": decimal_string(upper-lower),
            "critical_prices_checked": len(prices), "dual_denominator_bits": bits,
            "exact_feasible_follower_optimal_witness": best, "price_bounds": bound_records}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stems", nargs="*", type=Path)
    parser.add_argument("--instance-dir", type=Path)
    parser.add_argument("--names-file", type=Path)
    parser.add_argument("--dual-bits", type=int, default=40)
    args = parser.parse_args()
    stems = [normalize_stem(s) for s in args.stems]
    if args.names_file:
        if args.instance_dir is None:
            parser.error("--names-file requires --instance-dir")
        stems += [args.instance_dir/s.strip() for s in args.names_file.read_text().splitlines() if s.strip()]
    if not stems or not 16 <= args.dual_bits <= 52 or len(set(stems)) != len(stems):
        parser.error("provide distinct instances and16..52 dual bits")
    results = []
    for stem in stems:
        started = time.monotonic()
        model = collect(stem)
        result = certify(model, args.dual_bits)
        result.update({k: model[k] for k in ("instance", "n", "budget_rows", "leader_columns", "follower_columns", "source")})
        result["verification_seconds"] = time.monotonic()-started
        results.append(result)
    print(json.dumps({"method": "complete exact rational price cover, independently selected dyadic duals, integer lower certificates, exact feasible leader/follower upper witnesses",
                      "scipy_version": scipy.__version__, "instances_verified": len(results),
                      "results": results}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
