#!/usr/bin/env python3
"""Read-only census of conservative SD-row delivery refusals in OR810 logs.

This launches no solver, build, database write or benchmark controller. Run
only while native timing runs are idle. The analysis paths and log hashes
are checked so the output cannot silently summarize substituted logs.
"""
import argparse
import collections
import hashlib
import json
import re
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def audit(campaign):
    source = campaign / "or810-corrected-full/final-audit/analysis.json"
    inventory = campaign / "full-or-inventory.json"
    data = json.loads(source.read_text())
    metadata = {x["stem"]: x for x in json.loads(inventory.read_text())["records"]}
    runs = {}
    for arm in ("none", "auto", "density_only"):
        label = f"lp-or810-corrected-full-{arm}-s0-300"
        records = data["runs"][label]["records"]
        assert len(records) == len(metadata) == 810
        rows = []
        for stem, record in sorted(records.items()):
            path = Path(record["path"])
            assert sha(path) == record["log_sha256"], path
            text = path.read_text()
            verdicts = [line.strip() for line in text.splitlines()
                        if "SD root block" in line or "SD row batch REFUSED" in line]
            root = text[text.find("\nRoot\n"):text.find("\nBranch-and-bound\n")]
            match = re.search(r"Relaxation\s+([-+0-9.eE]+)", root)
            row = {
                "instance": stem,
                "resources": metadata[stem]["raw_resource_count_estimate_aux_constraints_minus_vars"],
                "items": metadata[stem]["follower_items_from_aux_numvars"],
                "status": record["status"], "exit_gap_pct": record["gap_pct"],
                "exit_primal": record["primal"], "exit_dual": record["dual"],
                "nodes": record["nodes"],
                "root_relaxation_printed": float(match.group(1)) if match else None,
                "sd_refused": "SD row batch REFUSED" in text,
                "sd_verdicts": verdicts,
                "log_path": str(path), "log_sha256": record["log_sha256"],
            }
            rows.append(row)
        refused = [x for x in rows if x["sd_refused"]]
        runs[arm] = {
            "label": label, "records": rows,
            "refusal_count": len(refused),
            "refusal_status_counts": dict(collections.Counter(x["status"] for x in refused)),
            "refusal_cases": [x["instance"] for x in refused],
            "zero_exit_dual_refusal_cases": [x["instance"] for x in refused if x["exit_dual"] == 0],
        }

    auto = {x["instance"]: x for x in runs["auto"]["records"]}
    density = {x["instance"]: x for x in runs["density_only"]["records"]}
    # Post-baseline diagnostic selection only. This does not support any
    # unbiased estimate of gains on the full 810-case population.
    pilot_reasons = collections.defaultdict(list)
    cells = collections.defaultdict(list)
    for stem, row in auto.items():
        if row["status"] == "Time limit reached":
            rho = re.search(r"-(0\.[0-9]+)_", stem).group(1)
            cells[(row["resources"], row["items"], rho)].append(stem)
        if row["sd_refused"]:
            pilot_reasons[stem].append("AUTO SD refusal; includes solved regression controls")
        if density[stem]["sd_refused"] and not row["sd_refused"]:
            pilot_reasons[stem].append("packing-only SD refusal absent in AUTO")
        if row["status"] == "Time limit reached" and row["nodes"] == 0:
            pilot_reasons[stem].append("AUTO root heuristic exhausts wall allowance")
    for cell, stems in sorted(cells.items()):
        pilot_reasons[min(stems)].append(f"lexical representative of unresolved resource/item/rho cell {cell}")

    return {
        "scope": "read-only audit of all 2430 corrected primary logs; no native reruns",
        "analysis_path": str(source), "analysis_sha256": sha(source),
        "inventory_path": str(inventory), "inventory_sha256": sha(inventory),
        "runs": runs,
        "proposed_diagnostic_pilot": {
            "selection": "one lexical case per unresolved resource/item/rho cell, union all AUTO SD refusals, all density-only additional SD refusals and root-only timeouts",
            "postselected": True,
            "population_performance_claim": False,
            "cell_count": len(cells), "cases": len(pilot_reasons),
            "records": [{"instance": stem, "reasons": reasons} for stem, reasons in sorted(pilot_reasons.items())],
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = audit(args.campaign)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({arm: {k: v for k, v in run.items() if k not in ("records",)}
                      for arm, run in result["runs"].items()}, indent=2))
    print("Proposed diagnostic pilot:", result["proposed_diagnostic_pilot"]["cases"], "cases")


if __name__ == "__main__":
    main()
