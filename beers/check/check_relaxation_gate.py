#!/usr/bin/env python3
"""
CTest helper: the relaxation gate of the beers command line (issue #105).

  * `-r mip-lp` without BEERS_ALLOW_MIP_LP (unset, and set to 0) is a usage
    error: exit 1, the refusal message, and no instance load;
  * the switch fails closed: the empty string and an unrecognised value
    refuse the same way, and the message says the value was not understood;
  * the matched control: the same command with BEERS_ALLOW_MIP_LP=1 runs
    the mip-lp relaxation to Optimal;
  * an explicit `-r lp-lp` (the evaluation harness passes it) still runs;
  * an unknown `-r` value, the empty one included, is a usage error, with
    and without the switch (it used to mean lp-lp silently);
  * the help text does not list -r, and --help wins over a refused -r.

usage: check_relaxation_gate.py <beers> <instance>
"""
import os
import re
import subprocess
import sys

solver, instance = sys.argv[1], sys.argv[2]
ENV = {k: v for k, v in os.environ.items() if not k.startswith("BEERS_")}
# The refusal is "Error: -r mip-lp: " + [what was not understood; ] +
# the reason, on one line.
REFUSAL = re.compile(r"^Error: -r mip-lp: (BEERS_ALLOW_MIP_LP='[^']*' is not "
                     r"understood; )?the mip-lp relaxation is internal and "
                     r"experimental .*; set BEERS_ALLOW_MIP_LP=1 to run it$",
                     re.M)


def run(relaxation, allow=None):
    env = dict(ENV)
    if allow is not None:
        env["BEERS_ALLOW_MIP_LP"] = allow
    p = subprocess.run([solver, "-i", instance, "-r", relaxation, "-t", "30"],
                       env=env, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=120)
    return p.returncode, p.stdout


for allow in (None, "0", "", "garbage"):
    code, out = run("mip-lp", allow)
    assert code == 1, (allow, code, out)
    assert REFUSAL.search(out), (allow, out)
    assert "Instance" not in out and "Status" not in out, (allow, out)
    understood = allow in (None, "0")
    assert (("BEERS_ALLOW_MIP_LP='%s' is not understood" % allow) in out
            ) != understood, (allow, out)
    assert "[env] warning" not in out, (allow, out)

for value in ("lp-lpp", ""):
    for allow in (None, "1"):
        code, out = run(value, allow)
        assert code == 1, (value, allow, code, out)
        assert ("Invalid relaxation mode (-r): '%s' (lp-lp is the only "
                "relaxation)" % value) in out, (value, allow, out)
        assert "Instance" not in out and "Status" not in out, (value, allow,
                                                               out)

for relaxation, allow in (("mip-lp", "1"), ("lp-lp", None)):
    code, out = run(relaxation, allow)
    assert code == 0, (relaxation, code, out)
    assert re.search(r"^  Relaxation +" + relaxation + r"$", out, re.M), out
    assert re.search(r"^  Status +Optimal$", out, re.M), out

help_text = subprocess.run([solver, "--help"], env=ENV, text=True,
                           stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, timeout=30).stdout
assert "-i, --instance" in help_text, help_text
assert "--relaxation" not in help_text and "mip-lp" not in help_text, help_text
for relaxation in ("mip-lp", "lp-lpp"):
    p = subprocess.run([solver, "-r", relaxation, "--help"], env=ENV,
                       text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=30)
    assert p.returncode == 0 and "-i, --instance" in p.stdout, (relaxation,
                                                                 p.stdout)
print("relaxation gate: refused without the switch (unset, =0, ='', "
      "=garbage), unknown value refused, mip-lp runs with it, -r lp-lp runs, "
      "help silent and wins over -r")
