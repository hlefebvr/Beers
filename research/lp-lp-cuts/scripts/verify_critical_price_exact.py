#!/usr/bin/env python3
"""Independently verify continuous bilevel-knapsack optima with exact arithmetic.

This program parses original integer MPS/AUX data and uses integer operations
and fractions.Fraction only. It never imports or invokes a native LP/MIP solver.
Run it when timing campaigns have finished: exact model scans and repeated
sorts are computational work and must not compete with solver measurements.

Examples (templates, not records of executed computations):
  python3 verify_critical_price_exact.py /absolute/path/interKP-500-100-2-2
  python3 verify_critical_price_exact.py --instance-dir /absolute/instances \
      --names-file /absolute/kp30.txt --native-logs /absolute/native-results

JSON is written to stdout. Optional native-log directories are read only.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import cmp_to_key
import gzip
import hashlib
import json
from pathlib import Path
import re
import time


class UnsupportedModel(ValueError):
    pass


def rational(token: str) -> Fraction:
    try:
        return Fraction(token.replace("D", "E").replace("d", "e"))
    except (ValueError, ZeroDivisionError) as error:
        raise UnsupportedModel(f"invalid finite rational input {token!r}") from error


def decimal_string(value: Fraction) -> str:
    with localcontext() as context:
        context.prec = 45
        return str(Decimal(value.numerator) / Decimal(value.denominator))


def integer(value: Fraction, label: str) -> int:
    if value.denominator != 1:
        raise UnsupportedModel(f"{label} must be integer for this verifier, got {value}")
    return value.numerator


def normalize_stem(path: Path) -> Path:
    text = str(path)
    for extension in (".mps.gz", ".mps", ".aux"):
        if text.endswith(extension):
            return Path(text[:-len(extension)])
    return path


def read_aux(path: Path):
    data = path.read_bytes()
    lines = [line.strip() for line in data.decode("utf-8").splitlines() if line.strip()]
    # The selected BOBILib files use the default follower MIN convention;
    # negative AUX coefficients are the positive stored MAX profits.
    if "@SENSE" in lines or "@MINMAX" in lines:
        raise UnsupportedModel("explicit AUX sense is outside this strict default-MIN verifier")

    def scalar(marker):
        try:
            return lines[lines.index(marker) + 1]
        except (ValueError, IndexError) as error:
            raise UnsupportedModel(f"missing AUX marker {marker}") from error

    def block(begin, end):
        try:
            return lines[lines.index(begin)+1:lines.index(end)]
        except ValueError as error:
            raise UnsupportedModel(f"missing AUX block {begin}/{end}") from error

    profits = {}
    for line in block("@VARSBEGIN", "@VARSEND"):
        fields = line.split()
        if len(fields) != 2 or fields[0] in profits:
            raise UnsupportedModel("invalid or duplicate AUX follower column")
        profits[fields[0]] = -rational(fields[1])
    follower_rows = block("@CONSTRSBEGIN", "@CONSTRSEND")
    if len(set(follower_rows)) != len(follower_rows):
        raise UnsupportedModel("duplicate AUX follower row")
    if int(scalar("@NUMVARS")) != len(profits) or int(scalar("@NUMCONSTRS")) != len(follower_rows):
        raise UnsupportedModel("AUX declared counts disagree with named rows/columns")
    return profits, set(follower_rows), hashlib.sha256(data).hexdigest()


def read_mps(path: Path):
    source = path.read_bytes()
    text = gzip.decompress(source).decode("utf-8") if path.name.endswith(".gz") else source.decode("utf-8")
    rows = {}
    coefficients = defaultdict(lambda: defaultdict(Fraction))  # sparse row -> col
    columns = set()
    rhs = {}
    lower, upper = {}, {}  # omitted lower=0, upper=None (infinite)
    section = None
    objective_sense = "MIN"
    rhs_name = None
    bound_name = None
    for line in text.splitlines():
        fields = line.split()
        if not fields or fields[0].startswith("*"):
            continue
        head = fields[0].upper()
        if head == "NAME":
            continue
        if head == "OBJSENSE" and len(fields) == 2:
            if fields[1].upper() not in {"MIN", "MAX"}:
                raise UnsupportedModel("unsupported MPS objective sense")
            objective_sense = fields[1].upper()
            section = "OBJSENSE"
            continue
        if len(fields) == 1 and head in {"ROWS", "COLUMNS", "RHS", "BOUNDS", "RANGES", "ENDATA", "OBJSENSE"}:
            section = head
            continue
        if section == "OBJSENSE":
            if head not in {"MIN", "MAX"}:
                raise UnsupportedModel("unsupported MPS objective sense")
            objective_sense = head
        elif section == "ROWS":
            if len(fields) != 2 or fields[1] in rows or head not in {"N", "L", "G", "E"}:
                raise UnsupportedModel("invalid or duplicate MPS row")
            rows[fields[1]] = head
        elif section == "COLUMNS":
            if "'MARKER'" in fields or '"MARKER"' in fields:
                continue  # integrality is relaxed for this LP-LP verification
            if len(fields) < 3 or len(fields) % 2 != 1:
                raise UnsupportedModel("invalid MPS column line")
            col = fields[0]
            columns.add(col)
            for k in range(1, len(fields), 2):
                if fields[k] not in rows:
                    raise UnsupportedModel("MPS column refers to unknown row")
                coefficients[fields[k]][col] += rational(fields[k+1])
        elif section == "RHS":
            if len(fields) < 3 or len(fields) % 2 != 1:
                raise UnsupportedModel("invalid MPS RHS line")
            if rhs_name is None:
                rhs_name = fields[0]
            if fields[0] != rhs_name:
                raise UnsupportedModel("multiple RHS vectors are unsupported")
            for k in range(1, len(fields), 2):
                if fields[k] not in rows or fields[k] in rhs:
                    raise UnsupportedModel("unknown or duplicate RHS row")
                rhs[fields[k]] = rational(fields[k+1])
        elif section == "BOUNDS":
            if len(fields) not in {3, 4}:
                raise UnsupportedModel("invalid MPS bounds line")
            kind, name, col = fields[:3]
            if bound_name is None:
                bound_name = name
            if name != bound_name or col not in columns:
                raise UnsupportedModel("multiple bound vectors or unknown bounded column")
            value = rational(fields[3]) if len(fields) == 4 else None
            if kind in {"LO", "LI"}:
                if value is None:
                    raise UnsupportedModel("missing lower bound")
                lower[col] = value
            elif kind in {"UP", "UI"}:
                if value is None:
                    raise UnsupportedModel("missing upper bound")
                upper[col] = value
            elif kind == "BV":
                lower[col], upper[col] = Fraction(0), Fraction(1)
            elif kind == "FX":
                if value is None:
                    raise UnsupportedModel("missing fixed bound")
                lower[col] = upper[col] = value
            elif kind == "FR":
                lower[col] = upper[col] = None
            elif kind == "MI":
                lower[col] = None
            elif kind == "PL":
                upper[col] = None
            else:
                raise UnsupportedModel(f"unsupported bound type {kind}")
        elif section == "RANGES":
            raise UnsupportedModel("ranged rows are unsupported")
        elif section not in {None, "ENDATA"}:
            raise UnsupportedModel(f"unrecognized MPS section {section}")
    if objective_sense != "MIN":
        raise UnsupportedModel("leader objective must minimize original positive profits")
    clean = {row: {col: value for col, value in entries.items() if value != 0}
             for row, entries in coefficients.items()}
    return rows, clean, columns, rhs, lower, upper, hashlib.sha256(source).hexdigest()


def collect(stem: Path, max_items: int):
    aux = Path(str(stem) + ".aux")
    mps = Path(str(stem) + ".mps")
    if not mps.is_file():
        mps = Path(str(stem) + ".mps.gz")
    profit_by_col, follower_rows, aux_hash = read_aux(aux)
    rows, matrix, columns, rhs, lower, upper, mps_hash = read_mps(mps)
    followers = list(profit_by_col)
    follower_set = set(followers)
    leaders = columns - follower_set
    objective_rows = [row for row, sense in rows.items() if sense == "N"]
    n = len(followers)
    if n == 0 or n > max_items or len(leaders) != n or len(follower_rows) != n+1 or len(objective_rows) != 1:
        raise UnsupportedModel("requires bounded-size bijective single-resource knapsacks")
    objective = objective_rows[0]
    if rhs.get(objective, 0) != 0:
        raise UnsupportedModel("nonzero MPS objective RHS/offset unsupported in exact model parser")
    if not follower_rows <= rows.keys():
        raise UnsupportedModel("AUX refers to missing MPS follower row")
    leader_rows = rows.keys() - follower_rows - {objective}
    if len(leader_rows) != 1:
        raise UnsupportedModel("requires exactly one leader-only budget")
    leader_row = next(iter(leader_rows))
    leader_entries = matrix.get(leader_row, {})
    if rows[leader_row] != "L" or any(col not in leaders or value < 0 for col, value in leader_entries.items()):
        raise UnsupportedModel("leader row must be a nonnegative packing budget without follower terms")
    if rhs.get(leader_row, 0) < 0:
        raise UnsupportedModel("negative leader capacity")
    costs = matrix.get(objective, {})
    if any(col in leaders and value != 0 for col, value in costs.items()):
        raise UnsupportedModel("nonzero leader x objective")
    for col, profit in profit_by_col.items():
        if profit <= 0 or costs.get(col, 0) != profit:
            raise UnsupportedModel("requires identical positive native leader/follower profits")
    for col in leaders:
        if lower.get(col, Fraction(0)) != 0 or upper.get(col) != 1:
            raise UnsupportedModel("requires explicit genuine [0,1] leader boxes")
    for col in followers:
        if lower.get(col, Fraction(0)) != 0 or (upper.get(col) is not None and upper[col] < 1):
            raise UnsupportedModel("requires genuine follower lower 0 and upper >=1")
    partner, resource = {}, None
    for row in follower_rows:
        if rows[row] != "L":
            raise UnsupportedModel("follower rows must be <=")
        entries = matrix.get(row, {})
        cx = {col: value for col, value in entries.items() if col in leaders}
        dy = {col: value for col, value in entries.items() if col in follower_set}
        if len(cx) + len(dy) != len(entries):
            raise UnsupportedModel("unclassified follower-row variable")
        if cx:
            if len(cx) != 1 or len(dy) != 1 or list(cx.values()) != [1] or list(dy.values()) != [1] or rhs.get(row, 0) != 1:
                raise UnsupportedModel("requires exact single-item unit interdiction gates")
            y, x = next(iter(dy)), next(iter(cx))
            if y in partner or x in partner.values():
                raise UnsupportedModel("non-bijective gate partners")
            partner[y] = x
        else:
            if resource is not None or set(dy) != follower_set or any(value <= 0 for value in dy.values()) or rhs.get(row, 0) < 0:
                raise UnsupportedModel("requires exactly one positive-weight follower resource")
            resource = row
    if resource is None or set(partner) != follower_set:
        raise UnsupportedModel("missing follower resource or item gates")
    return {
        "stem": str(stem), "name": stem.name, "n": n,
        "follower_columns": followers,
        "leader_columns": [partner[y] for y in followers],
        "p": [integer(profit_by_col[y], "profit") for y in followers],
        "a": [integer(matrix[resource][y], "follower weight") for y in followers],
        "w": [integer(leader_entries.get(partner[y], Fraction(0)), "leader weight") for y in followers],
        "A": integer(rhs.get(leader_row, Fraction(0)), "leader capacity"),
        "B": integer(rhs.get(resource, Fraction(0)), "follower capacity"),
        "source": {"aux": str(aux), "mps": str(mps), "aux_sha256": aux_hash, "mps_sha256": mps_hash},
    }


def ratio_order(numerators, denominators, indices):
    def compare(i, j):
        left, right = numerators[i] * denominators[j], numerators[j] * denominators[i]
        return -1 if left > right else 1 if left < right else (i > j) - (i < j)
    return sorted(indices, key=cmp_to_key(compare))


def exact_optimum(model):
    p, a, w, A, B = (model[key] for key in ("p", "a", "w", "A", "B"))
    n = len(p)
    prices = sorted({Fraction(0), *(Fraction(pi, ai) for pi, ai in zip(p, a))})
    optimum = None
    best_x = None
    best_price = None
    for price in prices:
        numerator, denominator = price.numerator, price.denominator
        gains = [max(0, pi*denominator-numerator*ai) for pi, ai in zip(p, a)]
        chosen = [Fraction(0) for _ in range(n)]
        max_gain = Fraction(0)
        for i in range(n):
            if w[i] == 0 and gains[i] > 0:
                chosen[i] = Fraction(1)
                max_gain += gains[i]
        order = ratio_order(gains, w, [i for i in range(n) if w[i] > 0 and gains[i] > 0])
        remaining = A
        for i in order:
            if remaining >= w[i]:
                chosen[i] = Fraction(1)
                max_gain += gains[i]
                remaining -= w[i]
            else:
                chosen[i] = Fraction(remaining, w[i])
                max_gain += gains[i] * chosen[i]
                break
        value = (Fraction(B*numerator + sum(gains)) - max_gain) / denominator
        if optimum is None or value < optimum:
            optimum, best_x, best_price = value, chosen, price
    if optimum is None or best_x is None:
        raise ValueError("empty critical-price enumeration")
    # Independently evaluate the actual follower greedy optimum at the winning
    # leader point. Exact equality verifies a primal bilevel-feasible witness.
    remaining = Fraction(B)
    follower_profit = Fraction(0)
    follower = [Fraction(0) for _ in range(n)]
    for i in ratio_order(p, a, list(range(n))):
        available = 1-best_x[i]
        follower[i] = min(available, remaining/a[i])
        remaining -= a[i]*follower[i]
        follower_profit += p[i]*follower[i]
    if sum(wi*xi for wi, xi in zip(w, best_x)) > A:
        raise ValueError("exact leader witness violates its budget")
    if any(x < 0 or x > 1 or y < 0 or y > 1-x for x, y in zip(best_x, follower)):
        raise ValueError("exact witness violates a genuine box/gate")
    if sum(ai*yi for ai, yi in zip(a, follower)) > B or follower_profit != optimum:
        raise ValueError("critical-price minimum disagrees with exact follower witness")
    return {
        "exact_optimum": str(optimum), "optimum_decimal": decimal_string(optimum),
        "critical_price": str(best_price), "critical_prices_checked": len(prices),
        "zero_leader_weights": sum(wi == 0 for wi in w),
        "leader_budget_used_exact": str(sum(wi*xi for wi, xi in zip(w, best_x))),
        "follower_profit_exact": str(follower_profit), "exact_witness_verified": True,
        "fractional_leader_items": sum(x.denominator != 1 for x in best_x),
    }, optimum


def printed_half_unit(token: str) -> Fraction:
    exponent = Decimal(token).as_tuple().exponent
    return Fraction(10)**exponent / 2


def audit_native(directory: Path, name: str, optimum: Fraction, reltol: Fraction):
    path = directory / (name + ".log")
    if not path.is_file():
        return {"path": str(path), "flags": ["missing native log"]}
    text = path.read_text(errors="replace")
    flags = []

    def last_token(label):
        values = re.findall(r"^\s*" + re.escape(label) + r"\s+(\S+)", text, re.M)
        return values[-1] if values else None

    def finite_fraction(token):
        if token is None:
            return None
        try:
            return rational(token)
        except UnsupportedModel:
            return None

    statuses = re.findall(r"^\s*Status\s+([A-Za-z ]+?)\s*$", text, re.M)
    status = statuses[-1] if statuses else None
    primal_token, dual_token = last_token("Primal bound"), last_token("Dual bound")
    primal, dual = finite_fraction(primal_token), finite_fraction(dual_token)
    tolerance = reltol * max(Fraction(1), abs(optimum))
    primal_within = primal is not None and abs(primal-optimum) <= tolerance
    if primal is not None and primal < optimum-tolerance:
        flags.append("native primal below independent exact optimum beyond gap tolerance")
    if dual is not None and dual > optimum+tolerance:
        flags.append("native dual above independent exact optimum beyond gap tolerance")
    if status == "Optimal" and not primal_within:
        flags.append("native Optimal primal not within gap tolerance of exact optimum")
    if status == "Infeasible":
        flags.append("native infeasible despite exact bilevel-feasible witness")
    if status not in {"Optimal", "Time limit reached", "Infeasible"}:
        flags.append(f"unexpected/missing native status {status!r}")
    if not re.search(r"^wall time:\s*[\d.]+s\s*$", text, re.M):
        flags.append("missing runner completion marker")
    bounds = []
    for line in re.findall(r"^\[critical-price-bound\].*$", text, re.M):
        match = re.search(r"\btotal_lb=(\S+)", line)
        if match:
            token = match.group(1)
            bound = finite_fraction(token)
            if bound is not None:
                allowance = printed_half_unit(token)
                bounds.append({"printed_total_lb": token, "printed_half_unit": str(allowance)})
                if bound > optimum + allowance:
                    flags.append("native critical-price certificate exceeds exact optimum beyond print precision")
            else:
                flags.append("nonfinite/unparseable native critical-price bound")
    timings = re.findall(r"^  Timing\s+([\d.]+)s?(?:\s+total)?\s*$", text, re.M)
    return {"path": str(path), "status": status, "primal": primal_token, "dual": dual_token,
            "primal_within_gap_tolerance": primal_within,
            "solver_seconds": timings[-1] if timings else None,
            "critical_price_bounds": bounds, "flags": flags}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("stems", nargs="*", type=Path, help="instance stems or .aux/.mps(.gz) paths")
    parser.add_argument("--instance-dir", type=Path, help="directory containing names from --names-file")
    parser.add_argument("--names-file", type=Path, help="one selected instance basename per line")
    parser.add_argument("--native-logs", action="append", type=Path, default=[], help="completed native result directory; repeatable")
    parser.add_argument("--reltol", default="0.0001", help="relative-gap check tolerance (default1e-4)")
    parser.add_argument("--max-items", type=int, default=2000)
    args = parser.parse_args()
    stems = [normalize_stem(stem) for stem in args.stems]
    if args.names_file:
        if args.instance_dir is None:
            parser.error("--names-file requires --instance-dir")
        names = [line.split("#", 1)[0].strip() for line in args.names_file.read_text().splitlines()]
        stems.extend(args.instance_dir/name for name in names if name)
    if not stems:
        parser.error("provide instance stems or --names-file with --instance-dir")
    if len({str(stem) for stem in stems}) != len(stems):
        parser.error("duplicate instance stems")
    try:
        reltol = rational(args.reltol)
        if reltol < 0 or args.max_items <= 0:
            raise ValueError("tolerance must be nonnegative and item limit positive")
        results = []
        for stem in stems:
            started = time.monotonic()
            model = collect(stem, args.max_items)
            result, optimum = exact_optimum(model)
            result.update({"instance": model["name"], "items": model["n"], "source": model["source"]})
            result["native_logs"] = [audit_native(directory, model["name"], optimum, reltol) for directory in args.native_logs]
            result["verification_seconds"] = time.monotonic()-started
            results.append(result)
    except (OSError, ValueError, KeyError, UnicodeError) as error:
        parser.error(str(error))
    flags = [{"instance": result["instance"], "path": native["path"], "flags": native["flags"]}
             for result in results for native in result["native_logs"] if native["flags"]]
    print(json.dumps({"method": "exact integer critical prices, fractional leader greedy, exact follower witness; no native solver",
                      "instances_verified": len(results), "relative_gap_tolerance": str(reltol),
                      "native_flags": flags, "results": results}, indent=2, allow_nan=False))
    return 1 if flags else 0


if __name__ == "__main__":
    raise SystemExit(main())
