#!/usr/bin/env python3
"""Prove the opt-in trace gate captures actual tree solves and preserves outcomes."""
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from check_kkt_bounds import load_reference_optimum

# Optional 4th argument: an LP backend other than the tuned `highs` one.
# Capture is a feature of that backend only, so the check is then that the
# request is refused clearly, writes no file and leaves the solve intact.
solver, replay, instance = sys.argv[1:4]
backend = sys.argv[4] if len(sys.argv) > 4 else "highs"
base_env = dict(os.environ)
# Capture records native simplex arithmetic. Its trajectory-identity control
# must use the same engine when the surrounding suite enables experiments.
for name in ("HBS_NODE_LP_TRACE", "HBS_PIN_NODE_LP", "HBS_PIN_NODE_LP_REPORT"):
    base_env.pop(name, None)
base_env["HBS_PIN_NODE_LP"] = "0"  # the engine is on by default; capture needs native


def run(args, env):
    proc = subprocess.run(args, env=env, text=True, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, timeout=120)
    if proc.returncode:
        raise AssertionError(f"command failed ({proc.returncode}): {' '.join(args)}\n{proc.stdout}")
    return proc.stdout


def outcome(text):
    status = re.findall(r"^\s*Status\s+(\S.*?)\s*$", text, re.M)
    obj = re.findall(r"^\s*Primal bound\s+(\S+)\s*$", text, re.M)
    nodes = re.findall(r"^\s*Nodes\s+(\d+)\s*$", text, re.M)
    assert status and status[-1] == "Optimal", text
    assert obj, text
    return status[-1], float(obj[-1]), int(nodes[-1]) if nodes else None


if backend != "highs":
    with tempfile.TemporaryDirectory(prefix="hbs-node-lp-trace-") as tmp:
        trace = Path(tmp) / "refused.trace"
        args = [solver, "-i", instance, "-t", "60", "-j", "1", "-r", "lp-lp",
                "--lp-backend", backend]
        output = run(args, dict(base_env, HBS_NODE_LP_TRACE=str(trace)))
        assert re.search(rf"LP backend\s+{re.escape(backend)}\b", output), output
        assert ("[node-lp-trace] disabled: requires the highs LP backend "
                f"(selected: {backend})") in output, output
        assert not trace.exists(), "a non-highs backend wrote a trace"
        status, objective, _ = outcome(output)
        reference = load_reference_optimum(instance)
        assert reference is not None and math.isclose(
            objective, reference, rel_tol=1e-6, abs_tol=1e-6), (objective, reference)
        print(f"trace refused on {backend}; outcome {status} {objective}")
    sys.exit(0)

with tempfile.TemporaryDirectory(prefix="hbs-node-lp-trace-") as tmp:
    trace = Path(tmp) / "nodes.trace"
    args = [solver, "-i", instance, "-t", "60", "-j", "1", "-r", "lp-lp"]
    control = outcome(run(args, base_env))
    assert not trace.exists()
    capture_env = dict(base_env, HBS_NODE_LP_TRACE=str(trace))
    captured = outcome(run(args, capture_env))
    assert trace.exists() and trace.stat().st_size > 1000, "trace gate never fired"
    reference = load_reference_optimum(instance)
    assert reference is not None and math.isclose(control[1], reference, rel_tol=1e-6, abs_tol=1e-6)
    assert control[0] == captured[0] and math.isclose(control[1], captured[1], abs_tol=1e-7)
    assert control[2] == captured[2], (control, captured)
    report = run([replay, str(trace)], base_env)
    warm = re.search(r"^tree_warm: solves=(\d+)", report, re.M)
    assert warm and int(warm.group(1)) > 0, report
    assert "mismatches=0" in report, report
    # A parallel request must refuse capture clearly, without a partial file.
    refused = Path(tmp) / "parallel.trace"
    # HBS_DETERMINISTIC=1 (the default) schedules -j 2 serially, which the
    # trace accepts; the parallel schedule is the =0 arm.
    parallel_env = dict(base_env, HBS_NODE_LP_TRACE=str(refused),
                        HBS_DETERMINISTIC="0")
    output = run([solver, "-i", instance, "-t", "60", "-j", "2", "-r", "lp-lp"], parallel_env)
    assert "[node-lp-trace] disabled: requires threads=1" in output, output
    assert not refused.exists()
    print(f"trace gate fired; control/capture outcome and nodes agree: {control}")
    print(report)
