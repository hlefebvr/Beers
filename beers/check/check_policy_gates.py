#!/usr/bin/env python3
"""The default search policies fire where they were measured to fire.

Each mode runs one short deterministic solve (-j 1) and asserts that a
default-on rule actually took effect, from its own counter, so a refactor
that silently disables one fails here instead of in a campaign:

  dense      the root dense intersection-cut rule refuses cuts.
  anchor     anchored scans of long rows answer lookups, and every lookup
             equals a full scan of its row (BEERS_PROP_ROW_ANCHOR_SHADOW); the
             shadow leaves the solve unchanged.
  survivor   the probe's survivor skip skips candidates
             (BEERS_LAMBDA_PROBE_STATS survivor-skips).
  gated-cap  an evaluation explored while the probe's yield gate is closed
             probes at most kGatedCandCap (256) of its candidates, on an
             instance whose gated evaluations find far more
             (BEERS_LAMBDA_PROBE_STATS gated-*).
  root-padm  root PADM on nursesched-sprint02 (seed 0, -t 300) gets past the
             first solves of its two blocks into the alternation and returns a
             point (a PADM work measure that overcharges its first block ends
             the run after them, with no point).

usage: check_policy_gates.py <mode> <beers> <instance-root>
"""
import os
import re
import subprocess
import sys
from pathlib import Path

FIELDS = ("Status", "Primal bound", "Dual bound", "Nodes", "LP iterations",
          "Synthetic ticks")


def solve(instance, env=None, args=(), time_limit=60):
    # Only the arms' own variables: none of the caller's solver variables
    # (diagnostic knobs, old names that would stop the run) reaches a run.
    full_env = {k: v for k, v in os.environ.items()
                if not k.startswith(("BEERS_", "HIGHS_", "PADM_",
                                     "HBS_"))}  # rename-to-beers: keep
    full_env.update(env or {})
    proc = subprocess.run([solver, "-i", str(instance), "-r", "lp-lp", "-j", "1",
                           "-t", str(time_limit), "-V", *args],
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
    shadow = solve(inst, {"BEERS_PROP_ROW_ANCHOR_SHADOW": "1"}, args)
    assert outcome(shadow) == outcome(plain), (outcome(shadow), outcome(plain))
    lookups = counter(shadow, r"^\[prop-row-anchor-shadow\] lookups (\d+)")
    mismatches = counter(shadow, r"^\[prop-row-anchor-shadow\] .*mismatches (\d+)")
    assert lookups > 0 and mismatches == 0, shadow
    print(f"anchor: {lookups} anchored lookups, all equal to a full scan")


def survivor_mode():
    # general20-20-20-20-20-2 skipped 45 candidates under the getPropWork
    # unit and none in the scan unit: its mean deep work per deep
    # probe sits below kSurvivorMinDeepWork there.
    inst = root / "benchmark-interdiction" / "OR10x100-0.50_10.dat-50"
    text = solve(inst, {"BEERS_LAMBDA_PROBE_STATS": "1"},
                 ["--highs-option", "mip_max_nodes=2000"])
    skips = counter(text, r"^\[lambda-probe-stats\] .*survivor-skips (\d+)")
    assert skips > 0, text
    print(f"survivor: {skips} candidates skipped")


def gated_cap_mode():
    # h80x6320d_0_100's gated evaluations find ~2400 candidates; the cap
    # binds from the first one (5 gated evaluations in 300 nodes)
    inst = root / "benchmark-mixed-integer" / "h80x6320d_0_100"
    text = solve(inst, {"BEERS_LAMBDA_PROBE_STATS": "1"},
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
    # The gate: the work charged for the first solves of the two blocks must
    # leave the root run its budget for the alternation.  An overcharged
    # first block (or a smaller budget: at -t 60 and -t 120 on the base) ends
    # the run after the two first solves, with no point.  Which point the
    # alternation then reaches depends on the blocks' optimal vertices
    # (1089.5, the optimum, or 1090.5 on the same budget), so the check is the
    # alternation and its point, not the vertex.
    # The run keeps the cold route off (the case was measured from the
    # standard solver's root vertex); from the cold route's root vertex root
    # PADM ends at 1091 on seeds 0 to 3 (the root does not depend on the seed).
    text = solve(inst, args=["--seed", "0", "--highs-option", "mip_max_nodes=1",
                             "-o", "bilevel_node_lp_cold_solves=off"],
                 time_limit=300)
    found = re.search(r"^\s*\*?\s*PADM\s+(\S+)\s+\S+\s*$", text, re.M)
    assert found and found.group(1) != "--", (found and found.group(0), text)
    blocks = counter(text, r"^\s*padm block: (\d+) offered")
    assert blocks > 2, ("the root run stopped after the blocks' first solves", blocks, text)
    dual = float(outcome(text)["Dual bound"])
    assert float(found.group(1)) >= dual - 1e-6 * (1 + abs(dual)), (found.group(0), dual)
    print(f"root-padm: root PADM found {found.group(1)} after {blocks} block solves")


if __name__ == "__main__":
    mode, solver, root = sys.argv[1], sys.argv[2], Path(sys.argv[3])
    {"dense": dense_mode, "anchor": anchor_mode,
     "survivor": survivor_mode, "gated-cap": gated_cap_mode,
     "root-padm": root_padm_mode}[mode]()
