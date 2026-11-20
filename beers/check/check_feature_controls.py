#!/usr/bin/env python3
"""
CTest helper: the feature controls on the beers command line.

  * a retired environment variable stops the run (exit 1) with an error that
    names its replacement option; a removed one says it was removed;
  * -o / --option / --highs-option / --options-file settings reach the
    banner's Features block with their source, the last setting of a name
    wins, and the preset's settings sit in front of the command line's,
    whatever the argument order (an explicit setting is named as an
    override in the Preset row);
  * an options file with a malformed line, a missing file, an unknown
    option name and a value HiGHS refuses are usage errors (exit 1),
    reported before the banner; an indented '#' line is a comment;
  * an explicit `on` of a parallel control in a one-thread run is a usage
    error, `off` is accepted, and the banner lists the controls that have
    no effect in the run, with the reason;
  * the option reaches the MIP solver: lambda probing evaluates nodes by
    default and none with bilevel_lambda_probing=off.

usage: check_feature_controls.py <beers> <instance-stem> <scratch-dir>
"""
import os
import re
import subprocess
import sys
from pathlib import Path

solver, instance, scratch = sys.argv[1], sys.argv[2], Path(sys.argv[3])
scratch.mkdir(parents=True, exist_ok=True)
BASE_ENV = {k: v for k, v in os.environ.items()
            if not k.startswith(("BEERS_", "HIGHS_", "PADM_",
                                 "HBS_"))}  # rename-to-beers: keep
BASE_ENV["BEERS_DETERMINISTIC"] = "1"


def run(args, env=None, code=0):
    full_env = dict(BASE_ENV)
    full_env.update(env or {})
    p = subprocess.run([solver, "-i", instance, "-r", "lp-lp", "-j", "1",
                        "-t", "30", *args], env=full_env, text=True,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    out = p.stdout + p.stderr
    assert p.returncode == code, (args, env, p.returncode, out)
    return out


def features(out):
    """The Features block of the banner, one entry per row."""
    m = re.search(r"^(  Features +)(.*)$", out, re.M)
    assert m, out
    rows = [m.group(2).strip()]
    cont = re.compile(r"^ {%d}\S" % len(m.group(1)))
    for line in out[m.end():].splitlines()[1:]:
        if not cont.match(line):
            break
        rows.append(line.strip())
    return rows


def settings(out):
    """The Features rows without the no-effect rows."""
    return [r for r in features(out) if not r.startswith("no effect")]


def preset_row(out):
    m = re.search(r"^  Preset +(.*)$", out, re.M)
    return m.group(1).strip() if m else None


# Retired and removed environment variables.
out = run([], env={"HBS_LAMBDA_PROBE": "0"}, code=1)
assert "HBS_LAMBDA_PROBE is no longer read" in out, out
assert "option bilevel_lambda_probing" in out, out
out = run([], env={"HBS_PLUNGE": "100"}, code=1)
assert "HBS_PLUNGE was removed" in out, out
# rename-to-beers: off
out = run([], env={"HBS_DETERMINISTIC": "0"}, code=1)
assert ("HBS_DETERMINISTIC is no longer read: environment variables now use "
        "the prefix BEERS_; HBS_DETERMINISTIC would be BEERS_DETERMINISTIC"
        in out), out
# rename-to-beers: on

# Defaults, explicit settings, last setting wins.
assert settings(run([])) == ["all defaults"]
assert settings(run(["-o", "bilevel_lambda_probing=off"])) == \
    ["bilevel_lambda_probing=off (explicit)"]
assert settings(run(["--highs-option", "bilevel_lambda_probing=off"])) == \
    ["bilevel_lambda_probing=off (explicit)"]
assert settings(run(["--option", "bilevel_lambda_probing=off",
                     "-o", "bilevel_lambda_probing=on"])) == ["all defaults"]

# The preset in front of the command line, whatever the argument order.
out = run(["--preset", "literature"])
assert preset_row(out) == "literature", out
assert "bilevel_lambda_probing=off (preset)" in features(out), out
for args in (["--preset", "literature", "-o", "bilevel_lambda_probing=on"],
             ["-o", "bilevel_lambda_probing=on", "--preset", "literature"]):
    out = run(args)
    assert preset_row(out) == \
        "literature (overridden: bilevel_lambda_probing)", out
    assert not any(r.startswith("bilevel_lambda_probing")
                   for r in features(out)), out

# The paper-1 preset must select the node point in the actual MIP, not merely
# list an option. An explicit override still wins irrespective of order.
out = run(["--preset", "literature", "-V"])
assert re.search(r"^\[config\] cuts .*\bpoint=node\b", out, re.M), out
for args in (["--preset", "literature", "-o", "mip_complementarity_branching_point=face", "-V"],
             ["-o", "mip_complementarity_branching_point=face", "--preset", "literature", "-V"]):
    out = run(args)
    assert "overridden: mip_complementarity_branching_point" in preset_row(out), out
    assert re.search(r"^\[config\] cuts .*\bpoint=face\b", out, re.M), out

# Exercise successful node PADM, not just the absence of a message on a run
# where the heuristic never fired. Both runs keep the same solve options.
padm_env = {"BEERS_NODE_HEUR_START": "0", "BEERS_TEST_PADM_NODE_FREQ": "1",
            "BEERS_NODE_HEUR_DRY_MAX": "1"}
padm_args = ["--preset", "literature", "--no-builtin-root-heur"]
quiet = run(padm_args, env=padm_env)
verbose = run(padm_args + ["-V"], env=padm_env)
assert "[padm-node] run " not in quiet, quiet
assert re.search(r"\[padm-node\] run \d+: certified candidate", verbose), verbose
# Force the built-in dry-streak switch to fire as well: its routine status
# belongs to the same verbose trace, while the switch itself still runs.
assert "[node-heur] no improvement in " not in quiet, quiet
assert ("[node-heur] no improvement in 1 consecutive node passes -- disabling "
        "node heuristics for the rest of the solve" in verbose), verbose

# Options files.
good = scratch / "good.opt"
good.write_text("# lambda probing off\n\n  bilevel_lambda_probing = off\n")
assert settings(run(["--options-file", str(good)])) == \
    ["bilevel_lambda_probing=off (explicit)"]
assert settings(run(["--options-file", str(good),
                     "-o", "bilevel_lambda_probing=on"])) == ["all defaults"]
assert settings(run(["-o", "bilevel_lambda_probing=on",
                     "--options-file", str(good)])) == \
    ["bilevel_lambda_probing=off (explicit)"]
bad = scratch / "bad.opt"
bad.write_text("bilevel_lambda_probing off\n")
out = run(["--options-file", str(bad)], code=1)
assert "Invalid line 1 of the options file" in out, out
run(["--options-file", str(scratch / "missing.opt")], code=1)
# An indented comment line is a comment.
commented = scratch / "commented.opt"
commented.write_text("  # an indented comment\n\t# a tab\n"
                     "bilevel_lambda_probing = off\n")
assert settings(run(["--options-file", str(commented)])) == \
    ["bilevel_lambda_probing=off (explicit)"]
# A setting HiGHS rejects stops the run before the banner and the load.
for bad_setting in ("bilevel_no_such_control=off",
                    "bilevel_lambda_probing=maybe",
                    "bilevel_compl_propagation=8"):
    out = run(["-o", bad_setting], code=1)
    assert "HiGHS rejected '" + bad_setting + "'" in out, out
    assert "Configuration" not in out and "Instance" not in out, out


# Parallel controls: an explicit on in a one-thread run is a usage error
# naming what would enable it; off (explicit or from a preset) is accepted,
# and the banner lists the parallel controls as having no effect.
for name in ("bilevel_parallel_tree", "bilevel_root_lp_race",
             "bilevel_parallel_root_probe", "bilevel_padm_lanes"):
    out = run(["-o", name + "=on"], code=1)
    assert name + "=on has no effect in a run with one thread" in out, out
    assert "-j >= 2 and BEERS_DETERMINISTIC=0" in out, out
    run(["-o", name + "=off"])
out = run(["-j", "2", "-o", "bilevel_parallel_tree=on"], code=1)  # deterministic
assert "bilevel_parallel_tree=on has no effect" in out, out
rows = features(run([]))
assert rows[0] == "all defaults", rows
assert any(r.startswith("no effect (one thread): ") and
           "bilevel_parallel_tree" in r for r in rows), rows
# The cut-use detector acts without node cuts at more than one worker, so it
# is never listed; globalization and bound-product cuts are.
needs_node_cuts = [r for r in rows
                   if r.startswith("no effect (needs bilevel_compl_node_cuts): ")]
assert len(needs_node_cuts) == 1, rows
assert "bilevel_node_cut_globalization" in needs_node_cuts[0], rows
assert "bilevel_cut_use_detector" not in needs_node_cuts[0], rows
rows = features(run(["-C", "both"]))
assert not any("needs bilevel_compl_node_cuts" in r for r in rows), rows
rows = features(run(["--preset", "literature"]))
assert any("no effect (needs bilevel_root_probing): bilevel_leverage_branching"
           in r for r in rows), rows

# The option reaches the MIP solver.
def probe_evals(out):
    m = re.search(r"\[lambda-probe-stats\] evals (\d+)", out)
    return int(m.group(1)) if m else 0


stats = {"BEERS_LAMBDA_PROBE_STATS": "1"}
assert probe_evals(run([], env=stats)) > 0
assert probe_evals(run(["-o", "bilevel_lambda_probing=off"], env=stats)) == 0

print("OK")
