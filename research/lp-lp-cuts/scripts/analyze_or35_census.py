#!/usr/bin/env python3
"""Audit the frozen OR35 census and emit JSON plus a complete Markdown table."""
import argparse
import hashlib
import json
import math
import re
from pathlib import Path

import analyze_lungo_native as audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    campaign, output = args.campaign, args.output
    evaluation = campaign / "evaluation-worktree"
    names = audit.subset_names(campaign / "subset-or35.txt")
    assert len(names) == 35
    reference = json.loads((campaign / "or35-reference-intervals.json").read_text())
    for name, rows in reference.items():
        usable = [r for r in rows if r.get("status") in {"Optimal", "Time limit reached"}]
        lower = [r["dual"] for r in usable if r.get("dual") is not None and math.isfinite(r["dual"])]
        upper = [r["primal"] for r in usable if r.get("primal") is not None and math.isfinite(r["primal"])]
        assert lower and upper, name
        audit.REFERENCES[name] = (max(lower), min(upper))
    parse_log = audit.load_parser(evaluation)
    arms = {arm: {"params": [], "records": {}, "flags": []} for arm in ("off", "on")}
    cohorts = {}
    for cohort in ("or13", "or22"):
        selected = audit.subset_names(campaign / f"subset-{cohort}.txt")
        cohort_runs = {}
        for arm in arms:
            directory = evaluation / "results" / f"lp-objective-census-{cohort}-{arm}-s0-300"
            run = audit.read_run([directory], selected, parse_log, 1e-4)
            cohort_runs[arm] = run
            assert not run["flags"], run["flags"]
            params = run["params"][0]
            assert (params["time_limit"], params["jobs"], params["solver_threads"]) == (300, 3, 1)
            assert params["solver_args"] == ["-r", "lp-lp", "-t", "300", "-j", "1", "--seed", "0"]
            expected = {"HBS_CRITICAL_PRICE_BOUND": str(int(arm == "on" and cohort == "or13")),
                        "HBS_VECTOR_PRICE_BOUND": str(int(arm == "on" and cohort == "or22")),
                        **{k: "0" for k in ("HBS_RESPONSE_CUTS", "HBS_PACKING_STRATEGY_CUTS",
                                            "HBS_PACKING_PRECEDENCE", "HBS_PACKING_AGGREGATE")}}
            assert params["env_knobs"] == expected, params["env_knobs"]
            for name, record in run["records"].items():
                assert name not in arms[arm]["records"]
                expected_scalar = int(arm == "on" and cohort == "or13")
                expected_vector = int(arm == "on" and cohort == "or22")
                assert record["critical_price_added"] == expected_scalar, name
                assert record["vector_price_added"] == expected_vector, name
                assert not any(record[k] for k in ("response_added", "packing_aggregate_added",
                                                    "packing_policy_added", "packing_precedence_added")), name
                assert record["exit_code"] == (3 if record["status"] == "Time limit reached" else 0), name
            arms[arm]["params"].extend(run["params"])
            arms[arm]["records"].update(run["records"])
        cohorts[cohort] = audit.analyze(cohort_runs["off"], cohort_runs["on"], selected, 1e-4)
    assert set(arms["off"]["records"]) == set(names) == set(arms["on"]["records"])
    summary = audit.analyze(arms["off"], arms["on"], names, 1e-4)
    assert not summary["pair_flags"], summary["pair_flags"]
    assert summary["same_recorded_commit"] and summary["same_recorded_solver_path"]
    common = summary["common_solved"]
    summary["common_faster"] = sum(arms["on"]["records"][n]["time"] < arms["off"]["records"][n]["time"] for n in common)
    summary["common_slower"] = sum(arms["on"]["records"][n]["time"] > arms["off"]["records"][n]["time"] for n in common)
    summary["total_solver_seconds"] = {arm: sum(r["time"] for r in run["records"].values())
                                       for arm, run in arms.items()}
    dimensions = {}
    for name, record in arms["on"]["records"].items():
        vector = record["vector_price_summary"]
        dimension = int(re.search(r"dimensions=(\d+)", vector[0])[1]) if vector else 1
        dimensions.setdefault(dimension, []).append(name)
    resource_groups = {}
    for dimension, selected in sorted(dimensions.items()):
        grouped = {arm: {**run, "records": {n: run["records"][n] for n in selected}}
                   for arm, run in arms.items()}
        group = audit.analyze(grouped["off"], grouped["on"], selected, 1e-4)
        group["common_faster"] = sum(arms["on"]["records"][n]["time"] < arms["off"]["records"][n]["time"]
                                     for n in group["common_solved"])
        group["common_slower"] = sum(arms["on"]["records"][n]["time"] > arms["off"]["records"][n]["time"]
                                     for n in group["common_solved"])
        resource_groups[str(dimension)] = group
    pin = Path(next(iter(summary["recorded_solver_paths"]["base"]))).parent
    pin_manifest = json.loads((pin / "manifest.json").read_text())
    for filename, digest in pin_manifest.items():
        assert hashlib.sha256((pin / filename).read_bytes()).hexdigest() == digest, filename
    inputs = json.loads((campaign / "or35-census-input-manifest.json").read_text())
    for filename, entry in inputs.items():
        assert hashlib.sha256(Path(entry["target"]).read_bytes()).hexdigest() == entry["sha256"], filename
    preflight = json.loads((campaign / "or35-census-preflight/summary.json").read_text())
    assert len(preflight) == 18 and all(r["pass"] for r in preflight)
    output.mkdir(parents=True, exist_ok=True)
    result = {"summary": summary, "cohorts": cohorts, "resource_groups": resource_groups, **arms,
              "integrity": {"pin_hashes_unchanged": True, "input_hashes_unchanged": True,
                            "known_objective_preflights": 18, "expected_completed_logs": 70,
                            "single_row_delivery_checked": True},
              "combination_note": "Disjoint cohorts intentionally use different on-arm gates; each cohort's exact env is asserted before combining."}
    (output / "analysis.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    lines = ["# Full LUNGO OR census: seed0, 300 seconds", "",
             "All35 instances; off/on use the same binary and private library, jobs3/thread1.",
             "Times include cut preparation. TL denotes a 300-second time limit.",
             "Gap columns are percentages printed by the main solver. Exactly one new objective row is added in every on log.", "",
             "| Instance | Status off/on | Time off/on (s) | Incumbent off/on | Lower bound off/on | Gap off/on (%) |",
             "|---|---|---:|---:|---:|---:|"]
    for name in names:
        b, c = (arms[a]["records"][name] for a in ("off", "on"))
        def pair(key, fmt):
            return " / ".join(format(r[key], fmt) if r[key] is not None else "—" for r in (b, c))
        status = " / ".join("TL" if r["status"] == "Time limit reached" else r["status"] for r in (b, c))
        lines.append(f"| {name} | {status} | {pair('time', '.2f')} | {pair('primal', '.6f')} | {pair('dual', '.6f')} | {pair('gap_pct', '.6g')} |")
    (output / "per-instance-table.md").write_text("\n".join(lines) + "\n")
    print(json.dumps({"summary": summary, "integrity": result["integrity"]}, indent=2))


if __name__ == "__main__":
    main()
