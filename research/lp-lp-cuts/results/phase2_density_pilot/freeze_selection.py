#!/usr/bin/env python3
"""Freeze the prospective pilot using inventory metadata, never solver outcomes."""
import argparse
import collections
import hashlib
import json
from pathlib import Path
import re

NAMESPACE = "phase2-density-pilot-v1"


def digest(payload):
    return hashlib.sha256(payload).hexdigest()


def selection(inventory, manifest):
    groups = collections.defaultdict(list)
    records = inventory["records"]
    assert len(records) == 810
    assert len({r["stem"] for r in records}) == 810
    for r in records:
        name = re.fullmatch(r"OR(\d+)x(\d+)-(0\.25|0\.50|0\.75)_(\d+)\.dat-(0|50|100)", r["stem"])
        assert name, r["stem"]
        items = r["follower_items_from_aux_numvars"]
        resources = r["raw_resource_count_estimate_aux_constraints_minus_vars"]
        budgets = r["leader_budget_row_count_from_mps_minus_aux_rows"]
        assert items == int(name[2])
        assert r["raw_resource_estimate_matches_KF_and_one_I_per_item"]
        assert r["all_aux_rows_exist_in_mps"]
        assert 1 <= int(name[4]) <= 10
        for extension, field in [(".aux", "aux_sha256"), (".mps.gz", "mps_sha256")]:
            assert manifest["or810"][r["stem"] + extension] == r[field]
        key = (resources, items, budgets, name[3])
        payload = "\0".join([NAMESPACE, r["stem"], r["aux_sha256"], r["mps_sha256"]]).encode("utf-8")
        groups[key].append({
            "stem": r["stem"], "selection_sha256": digest(payload),
            "aux_sha256": r["aux_sha256"], "mps_sha256": r["mps_sha256"],
            "generator_row_group": int(name[1]), "replica": int(name[4]),
            "budget_suffix": int(name[5]),
        })
    assert len(groups) == 81
    result = []
    for (resources, items, budgets, rho), candidates in sorted(groups.items()):
        assert len(candidates) == 10
        winner = min(candidates, key=lambda r: (r["selection_sha256"], r["stem"]))
        result.append({"resource_count": resources, "items": items,
                       "leader_budget_rows": budgets, "rho": rho,
                       "source_cell_size": 10,
                       "cohort": "lower_resources" if resources <= 5 else "higher_controls",
                       **winner})
    assert sum(r["cohort"] == "lower_resources" for r in result) == 54
    assert sum(r["cohort"] == "higher_controls" for r in result) == 27
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inventory", type=Path, required=True)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    directory = Path(__file__).resolve().parent
    source = directory.parent / "or810_auto_census_setup"
    inventory_bytes = args.inventory.read_bytes()
    manifest_bytes = (source / "or810-input-manifests.json").read_bytes()
    original_freeze = json.loads((source / "or810-auto-census-freeze.json").read_text())
    assert digest(inventory_bytes) == original_freeze["inventory_sha256"]
    assert digest(manifest_bytes) == original_freeze["input_manifest_sha256"]
    selected = selection(json.loads(inventory_bytes), json.loads(manifest_bytes))
    output = {
        "status": "PROSPECTIVE SELECTION ONLY; no outcomes read and no solver work launched",
        "namespace": NAMESPACE,
        "inventory_sha256": digest(inventory_bytes),
        "input_manifest_sha256": digest(manifest_bytes),
        "cell_fields": ["resource_count", "items", "leader_budget_rows", "rho"],
        "selection_rule": "Within each ten-replica cell, minimize SHA256 of UTF-8 NUL-joined namespace, stem, aux_sha256, mps_sha256; tie-break by stem.",
        "selected_count": len(selected), "lower_resources_count": 54, "higher_controls_count": 27,
        "records": selected,
    }
    encoded = (json.dumps(output, indent=2) + "\n").encode("utf-8")
    names = ("\n".join(r["stem"] for r in selected) + "\n").encode("utf-8")
    artifacts = {"selection.json": encoded, "selected-instances.txt": names}
    for filename, content in artifacts.items():
        path = directory / filename
        if args.verify:
            assert path.read_bytes() == content, filename
        else:
            assert not path.exists(), "Refuse to overwrite frozen selection"
            path.write_bytes(content)
    print(json.dumps({"selected": 81, "lower": 54, "higher": 27,
                      "sha256": {k: digest(v) for k, v in artifacts.items()},
                      "verified": args.verify}))


if __name__ == "__main__":
    main()
