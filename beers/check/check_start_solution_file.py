#!/usr/bin/env python3
"""
CTest helper: a start solution through the HiGHS option read_solution_file
on a bilevel model (issue #273), under -r lp-lp and -r mip-lp.

  * the solver writes its optimal point (solution_file); handed back
    through read_solution_file, the MIP solver takes it as a feasible start
    with the same objective, and the run ends Optimal at the same value;
  * the same file with a column moved outside its bounds is not completed
    (that would solve a model with pairs as an LP): one warning says the
    point is not used, and the run ends Optimal at the same value.

usage: check_start_solution_file.py <beers> <instance> <work dir>
"""
import os
import re
import subprocess
import sys

solver, instance, work = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(work, exist_ok=True)
ENV = {k: v for k, v in os.environ.items() if not k.startswith("BEERS_")}
ENV["BEERS_ALLOW_MIP_LP"] = "1"
NOT_USED = ("WARNING: User-supplied solution is infeasible and is not used: "
            "a model with complementarity pairs takes only a complete point "
            "that satisfies the bounds, rows and integrality")


def run(relaxation, *options):
    # The pair model's start-point path is under test (under -r mip-lp the
    # instance would otherwise get the exact strong-duality formulation).
    cmd = [solver, "-i", instance, "-r", relaxation, "-t", "60",
           "-o", "bilevel_sd_exact_row=off"]
    for o in options:
        cmd += ["-o", o]
    p = subprocess.run(cmd, env=ENV, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=300)
    assert p.returncode == 0, (cmd, p.returncode, p.stdout)
    assert re.search(r"^  Status +Optimal$", p.stdout, re.M), p.stdout
    m = re.search(r"^ +(\S+) [(]objective[)]$", p.stdout, re.M)
    assert m, p.stdout
    return float(m.group(1)), p.stdout


for relaxation in ("lp-lp", "mip-lp"):
    sol = os.path.join(work, "start-%s.sol" % relaxation)
    bad = os.path.join(work, "start-%s-outside.sol" % relaxation)
    for f in (sol, bad):
        if os.path.exists(f):
            os.remove(f)
    opt, _ = run(relaxation, "solution_file=" + sol)
    text = open(sol).read()
    # The first column value of the primal section, moved below any
    # column's lower bound.
    outside, n = re.subn(r"(# Columns \d+\n\S+) \S+\n", r"\1 -1e6\n", text,
                         count=1)
    assert n == 1, text[:400]
    with open(bad, "w") as f:
        f.write(outside)

    obj, out = run(relaxation, "read_solution_file=" + sol)
    m = re.search(r"^MIP start solution is feasible, objective value is "
                  r"(\S+)$", out, re.M)
    assert m, (relaxation, out)
    assert abs(float(m.group(1)) - opt) <= 1e-6 * max(1.0, abs(opt)), (
        relaxation, m.group(1), opt)
    assert abs(obj - opt) <= 1e-6 * max(1.0, abs(opt)), (relaxation, obj, opt)
    assert NOT_USED not in out, (relaxation, out)

    obj, out = run(relaxation, "read_solution_file=" + bad)
    assert out.count(NOT_USED) >= 1, (relaxation, out)
    assert "MIP start solution is" not in out, (relaxation, out)
    assert abs(obj - opt) <= 1e-6 * max(1.0, abs(opt)), (relaxation, obj, opt)
    print("%s: start point taken (objective %.10g), point outside its bounds "
          "not used, Optimal at %.10g both times" % (relaxation, opt, obj))
