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
import re
import time
import warnings

import numpy as np
import scipy
from scipy.optimize import linprog, OptimizeWarning

from verify_critical_price_exact import (
    UnsupportedModel, decimal_string, integer, normalize_stem,
    rational, ratio_order, read_aux, read_mps, printed_half_unit,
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


def replay(model, certificate):
    """Verify saved integer certificates and rational witnesses without LPs."""
    n, p, a, W, A, B = (model[k] for k in ("n", "p", "a", "W", "A", "B"))
    if model["source"] != certificate["source"]:
        raise ValueError("certificate input paths/hashes differ from parsed model")
    q = 1 << certificate["dual_denominator_bits"]
    expected = {Fraction(0), *(Fraction(pi, ai) for pi, ai in zip(p, a))}
    seen, bounds = set(), []
    for row in certificate["price_bounds"]:
        price = Fraction(row["price"])
        if price in seen or price not in expected:
            raise ValueError("duplicate or extraneous certified price")
        seen.add(price)
        P, Q = price.numerator, price.denominator
        M = row["dyadic_dual_numerators"]
        if len(M) != len(A) or any(type(v) is not int or v < 0 for v in M):
            raise ValueError("invalid nonnegative dyadic multiplier vector")
        numerator = B*P*q-sum(ar*mr for ar, mr in zip(A, M))
        for i in range(n):
            numerator += min(max(0, p[i]*Q-P*a[i])*q,
                             sum(w[i]*mr for w, mr in zip(W, M)))
        value = max(Fraction(0), Fraction(numerator, q*Q))
        if value != Fraction(row["lower"]):
            raise ValueError("saved price lower bound fails integer replay")
        bounds.append(value)
    if seen != expected or min(bounds) != Fraction(certificate["lower"]):
        raise ValueError("incomplete price cover or incorrect global minimum")
    witness = certificate["exact_feasible_follower_optimal_witness"]
    x, y = ([Fraction(v) for v in witness[key]] for key in ("leader", "follower"))
    if len(x) != n or len(y) != n or any(xi < 0 or xi > 1 or yi < 0 or xi+yi > 1 for xi, yi in zip(x, y)):
        raise ValueError("saved witness violates boxes/gates")
    if any(sum(wi*xi for wi, xi in zip(w, x)) > ar for w, ar in zip(W, A)) or sum(ai*yi for ai, yi in zip(a, y)) > B:
        raise ValueError("saved witness violates resource/budgets")
    remaining, greedy_value = Fraction(B), Fraction(0)
    for i in ratio_order(p, a, range(n)):
        taken = min(1-x[i], remaining/a[i])
        greedy_value += p[i]*taken
        remaining -= a[i]*taken
    upper = Fraction(certificate["upper"])
    if sum(pi*yi for pi, yi in zip(p, y)) != upper or greedy_value != upper or min(bounds) > upper:
        raise ValueError("saved upper witness fails exact follower optimality/bracket")
    return {"prices_replayed": len(seen), "exact_witness_replayed": True}


def audit_native(path, lower, upper):
    text = path.read_text(errors="replace")
    flags = []
    tolerance = Fraction(1, 10000)*max(Fraction(1), abs(lower), abs(upper))
    def token(label):
        values = re.findall(r"^\s*"+re.escape(label)+r"\s+(\S+)", text, re.M)
        return values[-1] if values else None
    statuses = re.findall(r"^\s*Status\s+(.+?)\s*$", text, re.M)
    status = statuses[-1] if statuses else None
    values = {}
    for label in ("Primal bound", "Dual bound"):
        try:
            values[label] = rational(token(label))
        except (UnsupportedModel, AttributeError):
            values[label] = None
    primal, dual = values["Primal bound"], values["Dual bound"]
    if primal is not None and primal < lower-tolerance:
        flags.append("native primal below independent lower certificate")
    if dual is not None and dual > upper+tolerance:
        flags.append("native dual above exact feasible upper witness")
    if status == "Optimal" and (primal is None or not lower-tolerance <= primal <= upper+tolerance):
        flags.append("native Optimal primal outside independent bracket tolerance")
    if status not in {"Optimal", "Time limit reached"}:
        flags.append("unexpected/missing status")
    if not re.search(r"^wall time:\s*[\d.]+s\s*$", text, re.M):
        flags.append("missing runner completion marker")
    for line in re.findall(r"^\[critical-price-bound\].*$", text, re.M):
        match = re.search(r"\btotal_lb=(\S+)", line)
        if match and rational(match[1]) > upper+printed_half_unit(match[1]):
            flags.append("printed critical-price bound exceeds exact upper witness beyond print precision")
    return {"path": str(path), "status": status, "flags": flags}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stems", nargs="*", type=Path)
    parser.add_argument("--instance-dir", type=Path)
    parser.add_argument("--names-file", type=Path)
    parser.add_argument("--dual-bits", type=int, default=40)
    parser.add_argument("--replay", type=Path, help="replay saved certificate JSON without any LP solves")
    parser.add_argument("--native-logs", action="append", type=Path, default=[])
    args = parser.parse_args()
    if args.replay:
        certificates = json.loads(args.replay.read_text())
        results = []
        for certificate in certificates["results"]:
            stem = normalize_stem(Path(certificate["source"]["aux"]))
            model = collect(stem)
            checks = replay(model, certificate)
            checks["instance"] = model["instance"]
            checks["native_logs"] = [audit_native(d/(model["instance"]+".log"), Fraction(certificate["lower"]), Fraction(certificate["upper"])) for d in args.native_logs]
            results.append(checks)
        flags = [r for r in results if any(log["flags"] for log in r["native_logs"])]
        print(json.dumps({"method": "integer certificate and rational witness replay; no LP solves",
                          "instances_replayed": len(results), "native_flags": flags, "results": results}, indent=2))
        return 1 if flags else 0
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
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
