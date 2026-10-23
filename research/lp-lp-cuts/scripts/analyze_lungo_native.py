#!/usr/bin/env python3
"""Read-only audit of completed native LUNGO cut campaigns.

Use repeated --base/--candidate arguments to combine disjoint historical runs.
Timing comes from evaluation compare_runs.parse_log (last solver Timing), never
silently from parse_results summary.csv. JSON output goes to stdout only.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import math
import re
from pathlib import Path

# Stored native proof/feasible intervals, not exact rational optima. Sources:
# docs/lungo_measurement_plan.md. These remain independent of the new cut code.
REFERENCES = {
    "pb6.dat-0": (289.484042034, 289.509313460),
    "pb6.dat-50": (667.908277775, 667.968889102),
    "sento1.dat-0": (534.325528130, 534.378796457),
    "sento1.dat-50": (1086.80623343, 1086.91423061),
    "OR5x100-0.25_5.dat-0": (19994.2087265, 19996.2009344),
    "OR5x100-0.25_7.dat-0": (20579.4938703, 20581.524921),
}
SOLVED = {"Optimal", "Infeasible"}
NUMBER = r"[-+]?(?:\d*\.\d+|\d+\.?\d*)(?:[eE][-+]?\d+)?"


def last_number(text: str, label: str):
    values = re.findall(r"^\s*" + re.escape(label) + r"\s+(" + NUMBER + r")", text, re.M)
    return float(values[-1]) if values else None


def subset_names(path: Path):
    names = [line.split("#", 1)[0].strip() for line in path.read_text().splitlines()]
    names = [name for name in names if name]
    if not names or len(set(names)) != len(names):
        raise ValueError("subset must be nonempty and contain unique instance names")
    return names


def load_parser(eval_repo: Path):
    path = eval_repo / "compare_runs.py"
    spec = importlib.util.spec_from_file_location("native_lungo_compare_runs", path)
    if spec is None or spec.loader is None:
        raise ValueError(f"could not import evaluation parser: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.parse_log


def read_run(directories, names, parse_log, reltol):
    records, params, flags = {}, [], []
    for directory in directories:
        param_file = directory / "params.json"
        if not param_file.is_file():
            raise ValueError(f"missing parameters: {param_file}")
        params.append({"directory": str(directory), **json.loads(param_file.read_text())})
        for name in names:
            path = directory / (name + ".log")
            if not path.exists():
                continue
            if name in records:
                raise ValueError(f"duplicate selected log {name} in supplied run directories")
            text = path.read_text(errors="replace")
            record = dict(parse_log(str(path)))
            record["path"] = str(path)
            record["complete"] = bool(re.search(r"^wall time:\s*[\d.]+s\s*$", text, re.M))
            record["exit_code"] = last_number(text, "exit code:")
            record["nodes"] = last_number(text, "Nodes")
            record["gap_pct"] = last_number(text, "Gap")
            record["time_source"] = (
                "solver Timing" if re.search(r"^  Timing\s+[\d.]+s?(?:\s+total)?\s*$", text, re.M)
                else "CPLEX Runtime" if re.search(r"^Runtime:\s*[\d.]+s", text, re.M)
                else "runner wall fallback"
            )
            record["packing_summary"] = re.findall(r"^\[packing-cuts\].*$", text, re.M)
            record["response_summary"] = re.findall(r"^\[response-cuts\].*$", text, re.M)
            record["critical_price_summary"] = re.findall(r"^\[critical-price-bound\].*$", text, re.M)
            record["vector_price_summary"] = re.findall(r"^\[vector-price-bound\].*$", text, re.M)
            record["vector_price_added"] = sum(int(x) for x in re.findall(r"^\[vector-price-bound\].*?\badded=(\d+)", text, re.M))
            record["packing_aggregate_added"] = sum(int(x) for x in re.findall(r"^\[packing-cuts\].*?\baggregate=(\d+)", text, re.M))
            record["critical_price_added"] = sum(int(x) for x in re.findall(r"^\[critical-price-bound\].*?\badded=(\d+)", text, re.M))
            record["packing_policy_added"] = sum(int(x) for x in re.findall(r"^\[packing-cuts\].*?\bpolicies=(\d+)", text, re.M))
            record["packing_precedence_added"] = sum(int(x) for x in re.findall(r"^\[packing-cuts\].*?\bprecedence=(\d+)", text, re.M))
            record["response_added"] = sum(int(x) for x in re.findall(r"^\[response-cuts\].*?\badded=(\d+)", text, re.M))
            if not record["complete"]:
                flags.append(f"{name}: missing runner completion marker")
            if record["status"] is None or record["time"] is None:
                flags.append(f"{name}: missing final status/time")
            if record["time_source"] == "runner wall fallback":
                flags.append(f"{name}: solver clock missing; runner wall fallback")
            if record["status"] not in {"Optimal", "Infeasible", "Time limit reached"}:
                flags.append(f"{name}: unexpected final status {record['status']!r}")
            if record["status"] == "Infeasible" and name in REFERENCES:
                flags.append(f"{name}: infeasible but reference is feasible")
            if name in REFERENCES:
                lower, upper = REFERENCES[name]
                tolerance = reltol * max(1., abs(lower), abs(upper))
                record["reference_lower"] = lower
                record["reference_upper"] = upper
                primal, dual = record["primal"], record["dual"]
                if primal is not None and math.isfinite(primal) and primal < lower - tolerance:
                    flags.append(f"{name}: primal beats stored proven lower bound")
                if dual is not None and math.isfinite(dual) and dual > upper + tolerance:
                    flags.append(f"{name}: dual exceeds stored feasible incumbent")
            if record["status"] == "Optimal" and any(record[k] is None for k in ("primal", "dual")):
                flags.append(f"{name}: Optimal without both finite bounds")
            records[name] = record
    missing = sorted(set(names) - records.keys())
    if missing:
        raise ValueError(f"missing selected instances: {missing}")
    for key in ("time_limit", "jobs", "solver_threads", "solver_args", "env_knobs", "git_commit"):
        values = [p.get(key) for p in params]
        if any(value != values[0] for value in values[1:]):
            flags.append(f"combined run directories differ in parameter {key}")
    return {"params": params, "records": records, "flags": flags}


def shifted_geo(values, shift):
    if not values:
        return None
    return math.exp(sum(math.log(max(0., v) + shift) for v in values) / len(values)) - shift


def analyze(base, candidate, names, reltol):
    common = [n for n in names if all(run["records"][n]["status"] in SOLVED and
              run["records"][n]["time"] is not None for run in (base, candidate))]
    summary = {"expected_instances": len(names), "common_solved": common,
               "gained_solves": [], "lost_solves": [], "pair_flags": []}
    for label, run in (("base", base), ("candidate", candidate)):
        statuses = {}
        for record in run["records"].values():
            statuses[record["status"] or "NO_SUMMARY"] = statuses.get(record["status"] or "NO_SUMMARY", 0) + 1
        summary[label] = {"status_counts": statuses, "solved": sum(r["status"] in SOLVED for r in run["records"].values()),
                          "complete": sum(r["complete"] for r in run["records"].values()),
                          "common_shift1": shifted_geo([run["records"][n]["time"] for n in common], 1),
                          "common_shift10": shifted_geo([run["records"][n]["time"] for n in common], 10)}
    for key in ("common_shift1", "common_shift10"):
        b, c = summary["base"][key], summary["candidate"][key]
        summary[key + "_candidate_over_base"] = c / b if b is not None and b > 0 and c is not None else None
    for key in ("time_limit", "jobs", "solver_threads", "solver_args"):
        if base["params"][0].get(key) != candidate["params"][0].get(key):
            summary["pair_flags"].append(f"configuration mismatch: {key}")
    base_commits = {p.get("git_commit") for p in base["params"]}
    candidate_commits = {p.get("git_commit") for p in candidate["params"]}
    base_paths = {p.get("solver") for p in base["params"]}
    candidate_paths = {p.get("solver") for p in candidate["params"]}
    summary["same_recorded_commit"] = len(base_commits) == 1 and base_commits == candidate_commits
    summary["same_recorded_solver_path"] = len(base_paths) == 1 and base_paths == candidate_paths
    summary["recorded_solver_paths"] = {"base": sorted(base_paths), "candidate": sorted(candidate_paths)}
    summary["pin_identity_note"] = "Commit/path agreement does not replace executable and library hash verification."
    for n in names:
        b, c = base["records"][n], candidate["records"][n]
        if c["status"] in SOLVED and b["status"] not in SOLVED:
            summary["gained_solves"].append(n)
        if b["status"] in SOLVED and c["status"] not in SOLVED:
            summary["lost_solves"].append(n)
        for first, second in ((b, c), (c, b)):
            p, d = first["primal"], second["dual"]
            if p is not None and d is not None and math.isfinite(p) and math.isfinite(d):
                if p < d - reltol * max(1., abs(p), abs(d)):
                    summary["pair_flags"].append(f"{n}: one run's primal beats the other's dual")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", action="append", type=Path, required=True)
    parser.add_argument("--candidate", action="append", type=Path, required=True)
    parser.add_argument("--subset", type=Path, required=True)
    parser.add_argument("--eval-repo", type=Path, default=Path("/home/tkleinert/repositories/bilevel-benchmarks"))
    parser.add_argument("--reltol", type=float, default=1e-4)
    parser.add_argument("--reference-json", type=Path, help="mapping instance to recorded reference intervals")
    args = parser.parse_args()
    try:
        if args.reference_json:
            reference_rows = json.loads(args.reference_json.read_text())
            for name, rows in reference_rows.items():
                usable = [r for r in rows if r.get("status") in {"Optimal", "Time limit reached"}]
                lower = [r["dual"] for r in usable if r.get("dual") is not None and math.isfinite(r["dual"])]
                upper = [r["primal"] for r in usable if r.get("primal") is not None and math.isfinite(r["primal"])]
                if lower and upper: REFERENCES[name] = (max(lower), min(upper))
        names = subset_names(args.subset)
        parse_log = load_parser(args.eval_repo)
        base = read_run(args.base, names, parse_log, args.reltol)
        candidate = read_run(args.candidate, names, parse_log, args.reltol)
        summary = analyze(base, candidate, names, args.reltol)
    except (ValueError, OSError, json.JSONDecodeError) as error:
        parser.error(str(error))
    print(json.dumps({"summary": summary, "base": base, "candidate": candidate}, indent=2, allow_nan=False))
    return 1 if base["flags"] or candidate["flags"] or summary["pair_flags"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
