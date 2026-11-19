#!/usr/bin/env python3
"""
CTest helper: the feature controls on the highs-bilevel command line.

  * a retired environment variable stops the run (exit 1) with an error that
    names its replacement option; a removed one says it was removed;
  * -o / --option / --highs-option / --options-file settings reach the
    banner's Features block with their source, the last setting of a name
    wins, and the preset's settings sit in front of the command line's,
    whatever the argument order (an explicit setting is named as an
    override in the Preset row);
  * an options file with a malformed line, a missing file and an unknown
    option name are usage errors (exit 1);
  * the option reaches the MIP solver: lambda probing evaluates nodes by
    default and none with bilevel_lambda_probing=off.

usage: check_feature_controls.py <highs-bilevel> <instance-stem> <scratch-dir>
"""
import os
import re
import subprocess
import sys
from pathlib import Path

solver, instance, scratch = sys.argv[1], sys.argv[2], Path(sys.argv[3])
scratch.mkdir(parents=True, exist_ok=True)
BASE_ENV = {k: v for k, v in os.environ.items()
            if not k.startswith(("HBS_", "HIGHS_", "PADM_"))}
BASE_ENV["HBS_DETERMINISTIC"] = "1"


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


def preset_row(out):
    m = re.search(r"^  Preset +(.*)$", out, re.M)
    return m.group(1).strip() if m else None


# Retired and removed environment variables.
out = run([], env={"HBS_LAMBDA_PROBE": "0"}, code=1)
assert "HBS_LAMBDA_PROBE is no longer read" in out, out
assert "option bilevel_lambda_probing" in out, out
out = run([], env={"HBS_PLUNGE": "100"}, code=1)
assert "HBS_PLUNGE was removed" in out, out

# Defaults, explicit settings, last setting wins.
assert features(run([])) == ["all defaults"]
assert features(run(["-o", "bilevel_lambda_probing=off"])) == \
    ["bilevel_lambda_probing=off (explicit)"]
assert features(run(["--highs-option", "bilevel_lambda_probing=off"])) == \
    ["bilevel_lambda_probing=off (explicit)"]
assert features(run(["--option", "bilevel_lambda_probing=off",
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

# Options files.
good = scratch / "good.opt"
good.write_text("# lambda probing off\n\n  bilevel_lambda_probing = off\n")
assert features(run(["--options-file", str(good)])) == \
    ["bilevel_lambda_probing=off (explicit)"]
assert features(run(["--options-file", str(good),
                     "-o", "bilevel_lambda_probing=on"])) == ["all defaults"]
assert features(run(["-o", "bilevel_lambda_probing=on",
                     "--options-file", str(good)])) == \
    ["bilevel_lambda_probing=off (explicit)"]
bad = scratch / "bad.opt"
bad.write_text("bilevel_lambda_probing off\n")
out = run(["--options-file", str(bad)], code=1)
assert "Invalid line 1 of the options file" in out, out
run(["--options-file", str(scratch / "missing.opt")], code=1)
out = run(["-o", "bilevel_no_such_control=off"], code=1)
assert "HiGHS rejected 'bilevel_no_such_control=off'" in out, out
out = run(["-o", "bilevel_lambda_probing=maybe"], code=1)
assert "HiGHS rejected 'bilevel_lambda_probing=maybe'" in out, out


# The option reaches the MIP solver.
def probe_evals(out):
    m = re.search(r"\[lambda-probe-stats\] evals (\d+)", out)
    return int(m.group(1)) if m else 0


stats = {"HBS_LAMBDA_PROBE_STATS": "1"}
assert probe_evals(run([], env=stats)) > 0
assert probe_evals(run(["-o", "bilevel_lambda_probing=off"], env=stats)) == 0

print("OK")
