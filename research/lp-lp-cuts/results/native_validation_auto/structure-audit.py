#!/usr/bin/env python3
"""Read original LUNGO knapsack structures without invoking a solver.

Run from any working directory. Override --selection and --instance-root when
the evaluator and BOBILib repositories live elsewhere. JSON goes to stdout.
Eligibility is the independent exact verifier's strict parser admission; it
does not by itself establish native C++ admission or a performance benefit.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import importlib.util
import io
import json
from pathlib import Path


FAMILIES = (
    "knapsack-interdiction/kp",
    "knapsack-interdiction/inter-kp",
    "knapsack-interdiction/cclw",
    "multidimensional-knapsack-interdiction/or",
)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--selection", type=Path,
        default=Path("/home/tkleinert/repositories/bilevel-benchmarks/instance-sets/lungo.csv"),
    )
    parser.add_argument(
        "--instance-root", type=Path,
        default=Path("/home/tkleinert/repositories/bobilib/collection/interdiction"),
    )
    args = parser.parse_args()
    verifier_path = Path(__file__).resolve().parents[2] / "scripts/verify_critical_price_exact.py"
    spec = importlib.util.spec_from_file_location("exact_price_verifier", verifier_path)
    verifier = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(verifier)

    source = args.selection.read_bytes()
    selected = [
        row for row in csv.DictReader(io.StringIO(source.decode("utf-8")))
        if row["family"] in FAMILIES
    ]
    if len({row["instance"] for row in selected}) != len(selected):
        raise ValueError("duplicate selected instance name")
    records = []
    for selected_row in selected:
        family, name = selected_row["family"], selected_row["instance"]
        stem = args.instance_root / family / name
        aux_path = Path(str(stem) + ".aux")
        mps_path = Path(str(stem) + ".mps.gz")
        if not mps_path.is_file():
            mps_path = Path(str(stem) + ".mps")
        follower_objective, follower_rows, aux_hash = verifier.read_aux(aux_path)
        rows, matrix, columns, _, _, _, mps_hash = verifier.read_mps(mps_path)
        follower_columns = set(follower_objective)
        leader_columns = columns - follower_columns
        leader_rows = {
            row for row, sense in rows.items()
            if sense != "N" and row not in follower_rows
        }
        follower_resources = {
            row for row in follower_rows
            if not (set(matrix.get(row, {})) & leader_columns)
        }
        leader_rows_with_follower_terms = {
            row for row in leader_rows
            if set(matrix.get(row, {})) & follower_columns
        }
        eligible, reason = True, "accepted by independent strict collect(max_items=2000)"
        try:
            verifier.collect(stem, 2000)
        except verifier.UnsupportedModel as error:
            eligible, reason = False, str(error)
        records.append({
            "instance": name,
            "family": family,
            "leader_variables": len(leader_columns),
            "follower_variables": len(follower_columns),
            "leader_rows": len(leader_rows),
            "leader_only_rows": len(leader_rows - leader_rows_with_follower_terms),
            "leader_rows_with_follower_terms": len(leader_rows_with_follower_terms),
            "follower_rows": len(follower_rows),
            "follower_resource_rows": len(follower_resources),
            "follower_rows_touching_leader": len(follower_rows - follower_resources),
            "strict_parser_eligible": eligible,
            "strict_parser_reason": reason,
            "inputs": {
                "aux": {"path": str(aux_path), "sha256": aux_hash},
                "mps": {"path": str(mps_path), "sha256": mps_hash},
            },
        })

    groups = []
    for family in FAMILIES:
        members = [row for row in records if row["family"] == family]
        resource_counts = Counter(
            (row["follower_resource_rows"], row["leader_rows"], row["leader_only_rows"])
            for row in members
        )
        groups.append({
            "family": family,
            "instances": len(members),
            "strict_parser_eligible": sum(row["strict_parser_eligible"] for row in members),
            "structure_counts": [
                {"follower_resource_rows": key[0], "leader_rows": key[1],
                 "leader_only_rows": key[2], "instances": count}
                for key, count in sorted(resource_counts.items())
            ],
        })
    print(json.dumps({
        "audit_kind": "independent read-only raw MPS/AUX structure audit",
        "limitations": [
            "No native solver, native detector, optimization, or timing was run.",
            "Independent strict parser eligibility alone does not prove native admission.",
            "No performance claim follows from structural eligibility.",
            "A follower resource row means a follower row with no leader coefficients; "
            "the audit does not infer exact-unit gates from the touching-row count alone.",
        ],
        "selection": {"path": str(args.selection), "sha256": hashlib.sha256(source).hexdigest()},
        "instance_root": str(args.instance_root),
        "verifier": {"path_relative_to_research": "scripts/verify_critical_price_exact.py",
                     "sha256": sha256(verifier_path)},
        "audit_script_sha256": sha256(Path(__file__)),
        "selected_instances": len(records),
        "strict_parser_eligible": sum(row["strict_parser_eligible"] for row in records),
        "groups": groups,
        "instances": records,
    }, indent=2))


if __name__ == "__main__":
    main()
