"""Shared support of the Python checkers in this directory.

The checkers import it by name: Python puts the directory of the script it
runs first on the module path.

  reference_optimum(instance, relaxation)
                                    the instance's entry of reference_optima.txt
                                    for the relaxation (lp-lp or mip-lp)
  environ_without(prefixes)         the caller's environment without the
                                    variables whose names start with a prefix
  solver_parser()                   argparse with --solver, --instance and
                                    --time-limit
  run_solver(cmd, env, time_limit)  a solve's exit code and its stdout and
                                    stderr in one string
  report_row / report_word / primal_bound
                                    the first report row of a label
  SOLVE_FIELDS, last_values(text, fields)
                                    the last value of each report field
  solving_report_values(text, fields)
                                    the values of the fields in the last
                                    "Solving report"
"""
import argparse
import os
import re
import subprocess

# Reference optima of the check instances per relaxation, next to this
# module (its header says where each group of entries comes from).
REFERENCE_OPTIMA = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "reference_optima.txt")

# The fields of the solving report that identify a solve.
SOLVE_FIELDS = ("Status", "Primal bound", "Dual bound", "Nodes",
                "LP iterations", "Synthetic ticks")


def reference_optimum(instance, relaxation):
    """The known optimum of `instance` (by its basename) under
    `relaxation`, or None."""
    name = os.path.basename(instance)
    with open(REFERENCE_OPTIMA) as f:
        for line in f:
            parts = line.split("#", 1)[0].split()
            if parts and (len(parts) != 3 or
                          parts[1] not in ("lp-lp", "mip-lp")):
                raise ValueError("%s: malformed line %r"
                                 % (REFERENCE_OPTIMA, line))
            if parts[:2] == [name, relaxation]:
                return float(parts[2])
    return None


def environ_without(prefixes):
    """os.environ without the variables whose names start with one of
    `prefixes` (a string or a tuple of strings)."""
    return {k: v for k, v in os.environ.items() if not k.startswith(prefixes)}


def solver_parser():
    """An ArgumentParser with --solver and --instance (both required) and
    --time-limit (int, default 60)."""
    ap = argparse.ArgumentParser()
    ap.add_argument("--solver", required=True)
    ap.add_argument("--instance", required=True)
    ap.add_argument("--time-limit", type=int, default=60)
    return ap


def run_solver(cmd, env, time_limit):
    """Runs `cmd` with a timeout of four times `time_limit` plus 60 s; its
    exit code and its stdout followed by its stderr."""
    p = subprocess.run(cmd, capture_output=True, text=True, env=env,
                       timeout=time_limit * 4 + 60)
    return p.returncode, p.stdout + p.stderr


def report_row(out, label):
    """The rest of the first report row of `label`, trailing blanks
    stripped, or None."""
    m = re.search(r"^\s+%s\s+(.+?)\s*$" % label, out, re.M)
    return m.group(1) if m else None


def report_word(out, label):
    """The first word after the first report row's `label`, or None."""
    m = re.search(r"^\s+%s\s+(\S+)" % label, out, re.M)
    return m.group(1) if m else None


def primal_bound(out):
    """The first Primal bound row as a float, or None."""
    value = report_word(out, "Primal bound")
    return float(value) if value is not None else None


def last_values(text, fields):
    """{field: the value of its last row} for each of `fields`; every field
    must have a row."""
    out = {}
    for name in fields:
        found = re.findall(rf"^\s*{name}\s+(\S.*?)\s*$", text, re.M)
        assert found, (name, text)
        out[name] = found[-1]
    return out


def solving_report_values(text, fields):
    """The values of `fields`, in order, from the rows of the last
    "Solving report"; every field must have a row."""
    report = text.rsplit("Solving report", 1)[-1]
    values = []
    for name in fields:
        m = re.search(r"^  " + re.escape(name) + r" +(.*)$", report, re.M)
        assert m, (name, text)
        values.append(m.group(1))
    return values
