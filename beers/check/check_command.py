#!/usr/bin/env python3
"""
CTest helper: run one command and judge it on its exit code and its output.

  check_command.py [--expect-exit N] [--require RE]... [--forbid RE]...
                   -- <command> [<argument>...]

The test passes only if all three hold:
  * the command exits with code N (default 0); death by a signal always
    fails the test;
  * every --require pattern matches the output (stdout and stderr together);
  * no --forbid pattern matches it.
The patterns are Python regular expressions searched with re.MULTILINE.
CTest's PASS_REGULAR_EXPRESSION ignores the exit code; this judge does not.
The output is printed only on a failure.
"""

import argparse
import re
import subprocess
import sys


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--expect-exit", type=int, default=0)
    p.add_argument("--require", action="append", default=[])
    p.add_argument("--forbid", action="append", default=[])
    p.add_argument("command", nargs=argparse.REMAINDER)
    args = p.parse_args()
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if not command:
        p.error("no command after --")

    proc = subprocess.run(command, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True)
    output = proc.stdout
    failures = []
    if proc.returncode < 0:
        failures.append(f"killed by signal {-proc.returncode}")
    elif proc.returncode != args.expect_exit:
        failures.append(f"exit code {proc.returncode}, expected "
                        f"{args.expect_exit}")
    for pat in args.require:
        if not re.search(pat, output, re.MULTILINE):
            failures.append(f"output does not match required pattern {pat!r}")
    for pat in args.forbid:
        m = re.search(pat, output, re.MULTILINE)
        if m:
            failures.append(f"output matches forbidden pattern {pat!r}: "
                            f"{m.group(0)!r}")
    if failures:
        print(output[-4000:])
        for f in failures:
            print(f"FAIL: {f}")
        return 1
    print(f"PASS: exit code {proc.returncode}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
