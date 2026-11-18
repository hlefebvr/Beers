#!/usr/bin/env python3
"""The default search policies fire where they were measured to fire.

Each mode runs one short deterministic solve (-j 1) and asserts that a
default-on rule actually took effect, from its own counter, so a refactor
that silently disables one fails here instead of in a campaign:

  face       the "auto" branching-point selector turns the face rule on, logs
             its decision exactly once, the face points are used
             (HBS_FACE_CANON_STATS), and the optimum equals the node-point
             run's (HBS_FACE_CANON=0).
  dense      the root dense intersection-cut rule refuses cuts.
  anchor     anchored scans of long rows answer lookups, and every lookup
             equals a full scan of its row (HBS_PROP_ROW_ANCHOR_SHADOW); the
             shadow leaves the solve unchanged.
  survivor   the probe's survivor skip skips candidates
             (HBS_LAMBDA_PROBE_STATS survivor-skips).
  gated-cap  an evaluation explored while the probe's yield gate is closed
             probes at most kGatedCandCap (256) of its candidates, on an
             instance whose gated evaluations find far more
             (HBS_LAMBDA_PROBE_STATS gated-*).
  root-padm  root PADM finds the optimum 1089.5 of nursesched-sprint02 on seed
             0 (a PADM work measure that overcharges its first block loses it).

usage: check_policy_gates.py <mode> <highs-bilevel> <instance-root>
"""
import os
import re
import subprocess
import sys
from pathlib import Path

FIELDS = ("Status", "Primal bound", "Dual bound", "Nodes", "LP iterations",
          "Synthetic ticks")


def solve(instance, env=None, args=(), time_limit=60):
    full_env = {k: v for k, v in os.environ.items()
                if not k.startswith(("HBS_FACE_CANON", "HBS_PROP_",
                                     "HBS_LAMBDA_PROBE"))}
    full_env.update(env or {})
    proc = subprocess.run([solver, "-i", str(instance), "-r", "lp-lp", "-j", "1",
                           "-t", str(time_limit), *args],
                          env=full_env, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, timeout=600)
    # 0 optimal, 3 time limit, 4 other limit (the node limit)
    assert proc.returncode in (0, 4), (proc.returncode, proc.stdout)
    return proc.stdout


def outcome(text):
    out = {}
    for name in FIELDS:
        found = re.findall(rf"^\s*{name}\s+(\S.*?)\s*$", text, re.M)
        assert found, (name, text)
        out[name] = found[-1]
    return out


def counter(text, pattern):
    found = re.search(pattern, text, re.M)
    assert found, (pattern, text)
    return int(found.group(1))


def face_mode():
    inst = root / "benchmark-interdiction" / "OR10x100-0.50_10.dat-50"
    on = solve(inst, {"HBS_FACE_CANON_STATS": "1"})
    decisions = re.findall(r"^Face-canonical branching \(auto\): (\w+)", on, re.M)
    assert decisions == ["on"], (decisions, on)
    used = counter(on, r"^\[face-canon\] .*\bused (\d+)")
    assert used > 0, on
    off = solve(inst, {"HBS_FACE_CANON": "0"})
    assert "Face-canonical branching" not in off, off
    assert outcome(on)["Status"] == outcome(off)["Status"] == "Optimal", (on, off)
    a, b = float(outcome(on)["Primal bound"]), float(outcome(off)["Primal bound"])
    assert abs(a - b) <= 1e-6 * (1 + abs(b)), (a, b)
    print(f"face: auto on once, {used} face points used, optimum {a}")


def dense_mode():
    inst = root / "benchmark-mixed-integer" / "bmilplib_410_8"
    text = solve(inst, args=["--highs-option", "mip_max_nodes=200"])
    refused = counter(text, r"^\s*(\d+) intersection \(dense, refused\)")
    assert refused > 0, text
    print(f"dense: {refused} root intersection cuts refused")


def anchor_mode():
    # nexp-150-20-8-5_0_100 has model rows of 1024 entries or more whose
    # scanned sides each have one infinite contribution
    inst = root / "benchmark-mixed-integer" / "nexp-150-20-8-5_0_100"
    args = ["--highs-option", "mip_max_nodes=300"]
    plain = solve(inst, args=args)
    shadow = solve(inst, {"HBS_PROP_ROW_ANCHOR_SHADOW": "1"}, args)
    assert outcome(shadow) == outcome(plain), (outcome(shadow), outcome(plain))
    lookups = counter(shadow, r"^\[prop-row-anchor-shadow\] lookups (\d+)")
    mismatches = counter(shadow, r"^\[prop-row-anchor-shadow\] .*mismatches (\d+)")
    assert lookups > 0 and mismatches == 0, shadow
    print(f"anchor: {lookups} anchored lookups, all equal to a full scan")


def survivor_mode():
    # general20-20-20-20-20-2 skipped 45 candidates under the getPropWork
    # unit and none in the scan unit (R128): its mean deep work per deep
    # probe sits below kSurvivorMinDeepWork there.
    inst = root / "benchmark-interdiction" / "OR10x100-0.50_10.dat-50"
    text = solve(inst, {"HBS_LAMBDA_PROBE_STATS": "1"},
                 ["--highs-option", "mip_max_nodes=2000"])
    skips = counter(text, r"^\[lambda-probe-stats\] .*survivor-skips (\d+)")
    assert skips > 0, text
    print(f"survivor: {skips} candidates skipped")


def gated_cap_mode():
    # h80x6320d_0_100's gated evaluations find ~2400 candidates; the cap
    # binds from the first one (5 gated evaluations in 300 nodes)
    inst = root / "benchmark-mixed-integer" / "h80x6320d_0_100"
    text = solve(inst, {"HBS_LAMBDA_PROBE_STATS": "1"},
                 ["--highs-option", "mip_max_nodes=300"])
    stats = r"^\[lambda-probe-stats\] .*"
    gated = counter(text, stats + r"\bgated (\d+)")
    capped = counter(text, stats + r"\bgated-capped (\d+)")
    found = counter(text, stats + r"\bgated-found-max (\d+)")
    probed = counter(text, stats + r"\bgated-probed-max (\d+)")
    assert gated > 0 and found > 256, ("the cap never had to bind", text)
    assert probed <= 256, ("a gated evaluation probed past the cap", text)
    assert 0 < capped <= gated, text
    print(f"gated-cap: {capped} of {gated} gated evaluations capped, "
          f"up to {found} candidates found, at most {probed} probed")


def root_padm_mode():
    inst = root / "benchmark-pure-integer" / "nursesched-sprint02_0_100"
    # -t 300: the PADM cap, and with it the first-alternation probe, scales
    # with the time limit; the measured case is the 300 s run's root.
    text = solve(inst, args=["--seed", "0", "--highs-option", "mip_max_nodes=1"],
                 time_limit=300)
    found = re.search(r"^\s*\*?\s*PADM\s+(\S+)\s+\S+\s*$", text, re.M)
    assert found and found.group(1) == "1089.5", (found and found.group(0), text)
    print("root-padm: root PADM found 1089.5")


if __name__ == "__main__":
    mode, solver, root = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    {"face": face_mode, "dense": dense_mode, "anchor": anchor_mode,
     "survivor": survivor_mode, "gated-cap": gated_cap_mode,
     "root-padm": root_padm_mode}[mode]()
