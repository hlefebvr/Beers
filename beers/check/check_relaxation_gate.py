#!/usr/bin/env python3
"""
CTest helper: the relaxation gate of the beers command line (issue #105).

  * `-r mip-lp` without BEERS_ALLOW_MIP_LP (unset, and set to 0) is a usage
    error: exit 1, the refusal message, and no instance load;
  * the matched control: the same command with BEERS_ALLOW_MIP_LP=1 runs
    the mip-lp relaxation to Optimal;
  * an explicit `-r lp-lp` (the evaluation harness passes it) still runs;
  * an unknown `-r` value is a usage error, with and without the switch
    (it used to mean lp-lp silently);
  * the help text does not list -r.

usage: check_relaxation_gate.py <beers> <instance>
"""
import os
import re
import subprocess
import sys

solver, instance = sys.argv[1], sys.argv[2]
ENV = {k: v for k, v in os.environ.items() if not k.startswith("BEERS_")}
REFUSAL = ("Error: -r mip-lp: the mip-lp relaxation is internal and "
           "experimental")


def run(relaxation, allow=None):
    env = dict(ENV)
    if allow is not None:
        env["BEERS_ALLOW_MIP_LP"] = allow
    p = subprocess.run([solver, "-i", instance, "-r", relaxation, "-t", "30"],
                       env=env, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=120)
    return p.returncode, p.stdout


for allow in (None, "0"):
    code, out = run("mip-lp", allow)
    assert code == 1, (allow, code, out)
    assert REFUSAL in out and "BEERS_ALLOW_MIP_LP=1" in out, (allow, out)
    assert "Instance" not in out and "Status" not in out, (allow, out)

for allow in (None, "1"):
    code, out = run("lp-lpp", allow)
    assert code == 1, (allow, code, out)
    assert ("Invalid relaxation mode (-r): 'lp-lpp' (lp-lp is the only "
            "relaxation)") in out, (allow, out)
    assert "Instance" not in out and "Status" not in out, (allow, out)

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
print("relaxation gate: refused without the switch (unset, =0), unknown "
      "value refused, mip-lp runs with it, -r lp-lp runs, help silent")
