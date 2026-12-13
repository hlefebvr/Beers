#!/usr/bin/env python3
"""
CTest helper: the ThreadSanitizer smoke test (issue #154;
parallel_tree_search.md, "Checking for data races").

  run       K5050W12.KNP under -r mip-lp at -j 4 with the parallel tree and
            a node limit (mip_max_nodes=8000).  The run passes only if all
            three hold:
              * the exit code is 0 or 8 (8 = node or solution limit,
                solver_options.md); a signal or any other code fails it,
                66 included (TSAN_OPTIONS exitcode=66);
              * the status line reads Optimal or Solution limit reached;
              * no line of stdout or stderr names ThreadSanitizer.
            The output is collected and printed only on a failure.  So that
            a hang still leaves a log, the script stops the run itself after
            570 s, below the test's TIMEOUT of 600 s, and fails it with the
            tails of both streams; killed by CTest, it would print nothing.
            Until issue #154 the test was judged by a PASS_REGULAR_EXPRESSION,
            which makes CTest ignore the exit code: a run that printed the
            status line and then crashed or aborted passed.
            The environment (BEERS_ALLOW_MIP_LP, TSAN_OPTIONS) comes from
            the test's ENVIRONMENT property.
  selftest  The same judge on stand-in commands that print a canned log
            (no solver run): a clean log with exit 0 and with exit 8 must
            pass; exit 66, death by SIGABRT, a ThreadSanitizer line (on
            stdout or stderr) and a missing status line must each fail, and
            each for the right reason; so must a status word outside the
            status line, and a run that outlives the script's own limit.
            Runs in every build.

usage: check_tsan_smoke.py run <beers> <instance-root> [<solver>]
       check_tsan_smoke.py selftest

In run mode an optional <solver> replaces <beers> as the program started
(a wrapper for a manual control); the arguments stay the same.
"""
import re
import signal
import subprocess
import sys
from pathlib import Path

CODES = (0, 8)
STATUS_RE = re.compile(r"^\s*Status +(Optimal|Solution limit reached)\s*$", re.M)
TAIL = 40
# Below TIMEOUT of beers_tsan_smoke in CMakeLists.txt: see the docstring.
RUN_LIMIT = 570


def judge(cmd, limit=RUN_LIMIT):
    """Run cmd; return (failed conditions, finished process, output)."""
    failed = []
    # errors="replace": a stray byte must not cost the log.
    with subprocess.Popen(cmd, text=True, errors="replace",
                          stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE) as proc:
        try:
            stdout, stderr = proc.communicate(timeout=limit)
        except subprocess.TimeoutExpired:
            proc.kill()
            stdout, stderr = proc.communicate()
            failed.append(f"timeout: still running after {limit} s, killed")
    p = subprocess.CompletedProcess(cmd, proc.returncode, stdout, stderr)
    out = p.stdout + p.stderr
    if failed:
        pass  # the kill's signal is not the run's own end
    elif p.returncode not in CODES:
        if p.returncode < 0:
            what = f"killed by signal {-p.returncode}"
        else:
            what = f"exit code {p.returncode}"
        failed.append(f"exit: {what}, expected one of {CODES}")
    if not STATUS_RE.search(p.stdout):
        failed.append("status: no 'Status  Optimal' or "
                      "'Status  Solution limit reached' line on stdout")
    if "ThreadSanitizer" in out:
        failed.append("tsan: 'ThreadSanitizer' in stdout or stderr")
    return failed, p, out


def tail(p):
    lines = (p.stdout.splitlines()[-TAIL:], p.stderr.splitlines()[-TAIL:])
    return ("--- stdout (tail) ---\n" + "\n".join(lines[0]) +
            "\n--- stderr (tail) ---\n" + "\n".join(lines[1]))


def run(beers, root, solver):
    cmd = [solver or beers,
           "-i", str(Path(root) / "benchmark-interdiction/K5050W12.KNP"),
           "-r", "mip-lp", "-j", "4", "--parallel-tree",
           # the parallel pair tree is under test: with the exact
           # strong-duality rows of the declared-binary leader the run
           # ends at the root
           "-o", "bilevel_sd_exact_row=off",
           "-o", "mip_max_nodes=8000"]
    failed, p, _ = judge(cmd)
    if failed:
        print("beers_tsan_smoke FAILED:")
        for f in failed:
            print("  " + f)
        print(tail(p))
        sys.exit(1)
    status = STATUS_RE.search(p.stdout).group(1)
    print(f"beers_tsan_smoke: exit {p.returncode}, Status {status}, "
          "no ThreadSanitizer report")


GOOD = "Solving report\n  Status            Optimal\n  Primal bound      1\n"
LIMIT = "Solving report\n  Status            Solution limit reached\n"
REPORT = ("WARNING: ThreadSanitizer: data race (pid=1)\n"
          "SUMMARY: ThreadSanitizer: data race x.cpp:1 in f\n")


def standin(stdout, stderr="", code=0, sig=None, sleep=0, raw=b""):
    """A python command that prints a canned log and ends as told."""
    end = (f"os.kill(os.getpid(), {int(sig)})" if sig is not None
           else f"sys.exit({code})")
    src = ("import os, sys, time\n"
           f"sys.stdout.write({stdout!r}); sys.stdout.flush()\n"
           f"sys.stdout.buffer.write({raw!r}); sys.stdout.flush()\n"
           f"sys.stderr.write({stderr!r}); sys.stderr.flush()\n"
           f"time.sleep({sleep})\n" + end)
    return [sys.executable, "-c", src]


def selftest():
    # (name, command, expected failed conditions by prefix[, time limit])
    cases = [
        ("clean, exit 0", standin(GOOD), []),
        ("clean, solution limit, exit 8", standin(LIMIT, code=8), []),
        ("good status, exit 66", standin(GOOD, code=66), ["exit"]),
        ("good status, SIGABRT", standin(GOOD, sig=signal.SIGABRT), ["exit"]),
        ("good status, SIGSEGV", standin(GOOD, sig=signal.SIGSEGV), ["exit"]),
        ("ThreadSanitizer on stderr, exit 0",
         standin(GOOD, stderr=REPORT), ["tsan"]),
        ("ThreadSanitizer on stdout, exit 0",
         standin(GOOD + REPORT), ["tsan"]),
        ("ThreadSanitizer, exit 66",
         standin(GOOD, stderr=REPORT, code=66), ["exit", "tsan"]),
        ("no status line, exit 0", standin("Solving report\n"), ["status"]),
        ("status Time limit reached, exit 3",
         standin("Solving report\n  Status            Time limit reached\n",
                 code=3), ["exit", "status"]),
        ("status line on stderr only, exit 0",
         standin("", stderr=GOOD), ["status"]),
        ("status word outside the status line, exit 0",
         standin("Solving report\n  Model status      Optimal\n"
                 "  Status            Optimal (sub-MIP)\n"), ["status"]),
        ("good status, then hangs past the limit",
         standin(GOOD, sleep=60), ["timeout"], 2),
        ("bytes that are not UTF-8, exit 0",
         standin(GOOD, raw=b"\xff\xfe\n"), []),
    ]
    bad = 0
    for name, cmd, want, *limit in cases:
        failed, p, _ = judge(cmd, *limit)
        got = sorted(f.split(":", 1)[0] for f in failed)
        ok = got == sorted(want)
        bad += not ok
        print(f"{'ok  ' if ok else 'BAD '} {name}: failed={got} "
              f"expected={sorted(want)} (exit {p.returncode})")
    if bad:
        sys.exit(f"{bad} self-test case(s) judged wrongly")


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "run" and len(sys.argv) in (4, 5):
        run(sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) == 5 else None)
    elif mode == "selftest" and len(sys.argv) == 2:
        selftest()
    else:
        sys.exit(__doc__)
