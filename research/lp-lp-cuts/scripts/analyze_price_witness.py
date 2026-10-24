#!/usr/bin/env python3
"""Audit matched price-row/primal ablations and the frozen higher-resource screen."""
import argparse
import hashlib
import itertools
import json
import math
import re
from pathlib import Path

import analyze_lungo_native as audit

ARMS = {"plain": (0, 0), "row": (1, 0), "primal": (0, 1), "both": (1, 1)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    campaign, output = args.campaign, args.output
    evaluation = campaign / "evaluation-worktree"
    parse_log = audit.load_parser(evaluation)
    references = json.loads((campaign / "or35-reference-intervals.json").read_text())
    for name, rows in references.items():
        usable = [r for r in rows if r.get("status") in {"Optimal", "Time limit reached"}]
        lower = [r["dual"] for r in usable if r.get("dual") is not None and math.isfinite(r["dual"])]
        upper = [r["primal"] for r in usable if r.get("primal") is not None and math.isfinite(r["primal"])]
        assert lower and upper, name
        audit.REFERENCES[name] = max(lower), min(upper)
    pin = Path((campaign / "witness-pin.txt").read_text().strip())
    pin_manifest = json.loads((pin / "manifest.json").read_text())
    assert all(hashlib.sha256((pin / f).read_bytes()).hexdigest() == h for f, h in pin_manifest.items())
    inputs = json.loads((campaign / "or-high14-input-manifest.json").read_text())
    assert all(hashlib.sha256(Path(v["target"]).read_bytes()).hexdigest() == v["sha256"] for v in inputs.values())
    preflight = json.loads((campaign / "witness-preflight/summary.json").read_text())
    assert len(preflight) == 72 and all(r["pass"] for r in preflight)
    table = ["# Higher-resource price-row/primal comparisons", "",
             "Times include all preparation and certification; gaps are percentages.", "",
             "| Cohort | Seed | Arm | Instance | Status | Seconds | Incumbent | Lower bound | Gap (%) | New rows | Injected | Witness |",
             "|---|---:|---|---|---|---:|---:|---:|---:|---:|---:|---|"]

    def read(cohort, seed, arm, names, jobs):
        directory = evaluation / "results" / f"lp-price-witness-{cohort}-{arm}-s{seed}-300"
        assert {p.stem for p in directory.glob("*.log")} == set(names)
        run = audit.read_run([directory], names, parse_log, 1e-4)
        assert not run["flags"], run["flags"]
        params = run["params"][0]
        assert params["solver"] == str(pin / "highs-bilevel")
        assert params["git_commit"] == (pin / "highs-bilevel.git-commit").read_text().strip()
        assert (params["time_limit"], params["jobs"], params["solver_threads"]) == (300, jobs, 1)
        assert params["solver_args"] == ["-r", "lp-lp", "-t", "300", "-j", "1", "--seed", str(seed)]
        bound, primal = ARMS[arm]
        expected = {"HBS_VECTOR_PRICE_BOUND": str(bound), "HBS_VECTOR_PRICE_PRIMAL": str(primal),
                    "HBS_VECTOR_PRICE_SECONDS": "30", **{k: "0" for k in (
                        "HBS_CRITICAL_PRICE_BOUND", "HBS_RESPONSE_CUTS", "HBS_PACKING_STRATEGY_CUTS",
                        "HBS_PACKING_PRECEDENCE", "HBS_PACKING_AGGREGATE")}}
        assert params["env_knobs"] == expected, params["env_knobs"]
        for name, record in run["records"].items():
            text = Path(record["path"]).read_text()
            assert record["exit_code"] == (3 if record["status"] == "Time limit reached" else 0)
            assert record["vector_price_added"] == bound, name
            assert not any(record[k] for k in ("critical_price_added", "response_added", "packing_policy_added",
                                                "packing_precedence_added", "packing_aggregate_added")), name
            starred = re.findall(r"^  \* vector-price-primal\s+(\S+)", text, re.M)
            record["price_primal_injected"] = bool(starred)
            record["price_primal_injected_objective"] = float(starred[-1]) if starred else None
            record["price_primal_submissions"] = re.findall(r"^\[vector-price-primal\].*$", text, re.M)
            assert primal or not record["price_primal_submissions"], name
            price = record["vector_price_summary"]
            assert len(price) == int(bool(bound or primal)), name
            record["private_search"] = dict(re.findall(r"\b(\w+)=([^\s]+)", price[0].split(" reason=", 1)[0])) if price else {}
            signature = record["private_search"]
            record["price_search_gap_closed"] = bool(price and "reason=resource price gap closed" in price[0])
            def fmt(key, form):
                return format(record[key], form) if record[key] is not None else "—"
            table.append(f"| {cohort} | {seed} | {arm} | {name} | {record['status']} | {fmt('time', '.2f')} | {fmt('primal', '.6f')} | {fmt('dual', '.6f')} | {fmt('gap_pct', '.6g')} | {bound} | {int(bool(starred))} | {signature.get('witness', 'none')} |")
        return run

    names4 = audit.subset_names(campaign / "subset-or4-2.txt")
    assert len(names4) == 2
    primary = {}
    signatures = {n: set() for n in names4}
    for seed in range(3):
        runs = {arm: read("or4", seed, arm, names4, 2) for arm in ARMS}
        pairs = {arm: audit.analyze(runs["plain"], run, names4, 1e-4) for arm, run in runs.items()}
        assert not any(pair["pair_flags"] for pair in pairs.values())
        all_pair_checks = {}
        for left, right in itertools.combinations(ARMS, 2):
            checked = audit.analyze(runs[left], runs[right], names4, 1e-4)
            assert not checked["pair_flags"], checked["pair_flags"]
            all_pair_checks[left + "_vs_" + right] = checked["pair_flags"]
        for name in names4:
            for arm in ("row", "primal", "both"):
                r = runs[arm]["records"][name]
                p = r["private_search"]
                assert all(k in p for k in ("lower", "upper", "witness", "lp_solves", "splits")), p
                assert re.fullmatch(r"[0-9a-f]{16}", p["witness"]), p
                signatures[name].add(tuple(p.get(k) for k in ("lower", "upper", "witness", "lp_solves", "splits")))
        primary[str(seed)] = {"runs": runs, "versus_plain": pairs, "all_six_pair_checks": all_pair_checks}
    names14 = audit.subset_names(campaign / "subset-or-high14.txt")
    assert len(names14) == 14 and set(names4) <= set(names14)
    secondary = {arm: read("high14", 0, arm, names14, 3) for arm in ("plain", "both")}
    secondary["comparison"] = audit.analyze(secondary["plain"], secondary["both"], names14, 1e-4)
    assert not secondary["comparison"]["pair_flags"]
    identities = {name: {"same_fingerprint_and_printed_bounds_counts_across_nine_searches": len(sig) == 1,
                          "signatures": [list(s) for s in sorted(sig)]} for name, sig in signatures.items()}
    completed = sum(len(run["records"]) for entry in primary.values() for run in entry["runs"].values())
    completed += sum(len(secondary[arm]["records"]) for arm in ("plain", "both"))
    assert completed == 52
    integrity = {"expected_logs": 52, "completed_logs": completed,
                 "preflights_pass": 72, "pin_and_inputs_unchanged": True,
                 "all_status_reference_pair_checks_pass": True, "primary_search_identity": identities}
    integrity["search_identity_limit"] = "The fingerprint is diagnostic. Lower bounds are rounded in logs; matching signatures do not prove bit-identical delivered cut coefficients."
    output.mkdir(parents=True, exist_ok=True)
    (output / "analysis.json").write_text(json.dumps({"primary": primary, "secondary": secondary,
                                                     "integrity": integrity}, indent=2, allow_nan=False) + "\n")
    (output / "per-instance-table.md").write_text("\n".join(table) + "\n")
    print(json.dumps({"primary": {s: {arm: pair["candidate"]["status_counts"] for arm, pair in r["versus_plain"].items()}
                                  for s, r in primary.items()}, "secondary": secondary["comparison"],
                      "integrity": integrity}, indent=2))


if __name__ == "__main__":
    main()
