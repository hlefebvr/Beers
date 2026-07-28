#!/usr/bin/env python3
"""
Bound/runtime comparison sweep for the SD-bounding work (task-brief Section 6
test 5 / Section 8 deliverable): baseline vs. HBS_SD_CUT vs.
HBS_SD_CUT+HBS_BRANCH_LINKING_FIRST vs. HBS_SD_EXACT (the persistent exact SD
row + binarized leader + dropped complementarity), across all tree*/rndgraph*
(inter-fire) instances -- all through the one highs-bilevel binary (the
earlier standalone Stage-D reference binary was folded into HBS_SD_EXACT and
removed).

Runs instances in parallel (each solve itself pinned to --threads-per-run,
default 1, matching "1 thread" from the brief); results are written
incrementally to a CSV (safe to interrupt/resume: rows already in the CSV are
skipped) and a final Markdown summary table is emitted at the end.

Usage:
  bound_report.py --instance-dir <dir> --highs-bilevel-bin <path>
                   [--time-limit 600] [--early-time-limit 5]
                   [--parallel 2] [--out results.csv] [--summary summary.md]
                   [--limit N]
"""

import argparse
import csv
import glob
import os
import re
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor, as_completed


def parse_field(text, label):
    m = re.search(re.escape(label) + r"\s*[:]?\s*([-+0-9.eE]+)", text)
    if m:
        try:
            return float(m.group(1))
        except ValueError:
            return None
    return None


def parse_status(text):
    m = re.search(r"Status\s+(.+)", text)
    return m.group(1).strip() if m else None


def run_bnb(binary, instance, time_limit, threads, env_extra):
    env = dict(os.environ)
    env.update(env_extra)
    cmd = [binary, "-i", instance, "-r", "lp-lp", "-t", str(time_limit),
           "-j", str(threads)]
    t0 = time.time()
    try:
        out = subprocess.run(cmd, env=env, capture_output=True, text=True,
                              timeout=time_limit + 60).stdout
    except subprocess.TimeoutExpired as e:
        out = e.stdout or ""
        if isinstance(out, bytes):
            out = out.decode("utf-8", errors="replace")
    wall = time.time() - t0
    return {
        "status": parse_status(out),
        "primal": parse_field(out, "Primal bound"),
        "dual": parse_field(out, "Dual bound"),
        "nodes": parse_field(out, "Nodes"),
        "pd_integral": parse_field(out, "P-D integral"),
        "wall": wall,
    }


def one_instance(args_tuple):
    (instance, bnb_bin, time_limit, early_tl, threads) = args_tuple
    name = os.path.basename(instance)
    row = {"instance": name}

    early_base = run_bnb(bnb_bin, instance, early_tl, threads, {})
    row["hpr_early_dual"] = early_base["dual"]

    early_sd = run_bnb(bnb_bin, instance, early_tl, threads, {"HBS_SD_CUT": "1"})
    row["sdcut_early_dual"] = early_sd["dual"]

    base = run_bnb(bnb_bin, instance, time_limit, threads, {})
    row["baseline_status"] = base["status"]
    row["baseline_primal"] = base["primal"]
    row["baseline_dual"] = base["dual"]
    row["baseline_nodes"] = base["nodes"]
    row["baseline_pd_integral"] = base["pd_integral"]
    row["baseline_wall"] = base["wall"]

    sdcut = run_bnb(bnb_bin, instance, time_limit, threads, {"HBS_SD_CUT": "1"})
    row["sdcut_status"] = sdcut["status"]
    row["sdcut_primal"] = sdcut["primal"]
    row["sdcut_dual"] = sdcut["dual"]
    row["sdcut_nodes"] = sdcut["nodes"]
    row["sdcut_pd_integral"] = sdcut["pd_integral"]
    row["sdcut_wall"] = sdcut["wall"]

    both = run_bnb(bnb_bin, instance, time_limit, threads,
                    {"HBS_SD_CUT": "1", "HBS_BRANCH_LINKING_FIRST": "1"})
    row["sdcut_branch_status"] = both["status"]
    row["sdcut_branch_primal"] = both["primal"]
    row["sdcut_branch_dual"] = both["dual"]
    row["sdcut_branch_nodes"] = both["nodes"]
    row["sdcut_branch_pd_integral"] = both["pd_integral"]
    row["sdcut_branch_wall"] = both["wall"]

    exact = run_bnb(bnb_bin, instance, time_limit, threads, {"HBS_SD_EXACT": "1"})
    row["sd_exact_status"] = exact["status"]
    row["sd_exact_primal"] = exact["primal"]
    row["sd_exact_dual"] = exact["dual"]
    row["sd_exact_nodes"] = exact["nodes"]
    row["sd_exact_pd_integral"] = exact["pd_integral"]
    row["sd_exact_wall"] = exact["wall"]

    return row


FIELDNAMES = [
    "instance",
    "hpr_early_dual", "sdcut_early_dual",
    "baseline_status", "baseline_primal", "baseline_dual", "baseline_nodes",
    "baseline_pd_integral", "baseline_wall",
    "sdcut_status", "sdcut_primal", "sdcut_dual", "sdcut_nodes",
    "sdcut_pd_integral", "sdcut_wall",
    "sdcut_branch_status", "sdcut_branch_primal", "sdcut_branch_dual",
    "sdcut_branch_nodes", "sdcut_branch_pd_integral", "sdcut_branch_wall",
    "sd_exact_status", "sd_exact_primal", "sd_exact_dual",
    "sd_exact_nodes", "sd_exact_pd_integral", "sd_exact_wall",
]


def load_done(out_path):
    done = set()
    if os.path.exists(out_path):
        with open(out_path, newline="") as f:
            for row in csv.DictReader(f):
                done.add(row["instance"])
    return done


def write_summary(out_path, summary_path):
    rows = []
    with open(out_path, newline="") as f:
        rows = list(csv.DictReader(f))

    def fnum(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return None

    lines = []
    lines.append("# SD-bounding sweep summary\n")
    lines.append(f"{len(rows)} instances.\n")
    lines.append("\n## Root/early bound lift (HBS_SD_CUT, early cap)\n")
    lines.append("| instance | HPR-ish early dual | SD-cut early dual | lift |")
    lines.append("|---|---|---|---|")
    for r in rows:
        hpr = fnum(r["hpr_early_dual"])
        sd = fnum(r["sdcut_early_dual"])
        lift = (sd - hpr) if (hpr is not None and sd is not None) else None
        lines.append(f"| {r['instance']} | {hpr} | {sd} | {lift} |")

    lines.append("\n## Final bounds / runtime (time-limit run)\n")
    lines.append("| instance | baseline (P/D/nodes/s) | sd_cut (P/D/nodes/s) | "
                  "sd_cut+branch (P/D/nodes/s) | sd_exact (P/D/nodes/s) |")
    lines.append("|---|---|---|---|---|")
    for r in rows:
        b = f"{r['baseline_primal']}/{r['baseline_dual']}/{r['baseline_nodes']}/{fnum(r['baseline_wall']):.1f}" if fnum(r['baseline_wall']) is not None else "n/a"
        s = f"{r['sdcut_primal']}/{r['sdcut_dual']}/{r['sdcut_nodes']}/{fnum(r['sdcut_wall']):.1f}" if fnum(r['sdcut_wall']) is not None else "n/a"
        sb = f"{r['sdcut_branch_primal']}/{r['sdcut_branch_dual']}/{r['sdcut_branch_nodes']}/{fnum(r['sdcut_branch_wall']):.1f}" if fnum(r['sdcut_branch_wall']) is not None else "n/a"
        se = f"{r['sd_exact_primal']}/{r['sd_exact_dual']}/{r['sd_exact_nodes']}/{fnum(r['sd_exact_wall']):.1f}" if fnum(r['sd_exact_wall']) is not None else "n/a"
        lines.append(f"| {r['instance']} | {b} | {s} | {sb} | {se} |")

    with open(summary_path, "w") as f:
        f.write("\n".join(lines) + "\n")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--instance-dir", required=True)
    p.add_argument("--highs-bilevel-bin", required=True)
    p.add_argument("--time-limit", type=int, default=600)
    p.add_argument("--early-time-limit", type=int, default=5)
    p.add_argument("--threads-per-run", type=int, default=1)
    # Conservative default: this machine is often shared with other work
    # (colleagues' benchmark runs, other worktrees) -- raise explicitly with
    # --parallel N if you know the machine is free.
    p.add_argument("--parallel", type=int, default=2)
    p.add_argument("--out", default="bound_report_results.csv")
    p.add_argument("--summary", default="bound_report_summary.md")
    p.add_argument("--limit", type=int, default=0)
    args = p.parse_args()

    instances = sorted(
        glob.glob(os.path.join(args.instance_dir, "tree-*.aux")) +
        glob.glob(os.path.join(args.instance_dir, "rndgraph-*.aux"))
    )
    instances = [i[:-4] for i in instances]  # strip .aux
    if args.limit:
        instances = instances[: args.limit]

    done = load_done(args.out)
    todo = [i for i in instances if os.path.basename(i) not in done]
    print(f"{len(instances)} instances total, {len(done)} already done, "
          f"{len(todo)} to run.")

    write_header = not os.path.exists(args.out)
    with open(args.out, "a", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDNAMES)
        if write_header:
            writer.writeheader()
        f.flush()

        with ProcessPoolExecutor(max_workers=args.parallel) as ex:
            futs = {
                ex.submit(one_instance,
                          (inst, args.highs_bilevel_bin,
                           args.time_limit, args.early_time_limit,
                           args.threads_per_run)): inst
                for inst in todo
            }
            for i, fut in enumerate(as_completed(futs)):
                inst = futs[fut]
                try:
                    row = fut.result()
                except Exception as e:
                    print(f"[{i+1}/{len(todo)}] {os.path.basename(inst)}: ERROR {e}")
                    continue
                writer.writerow(row)
                f.flush()
                print(f"[{i+1}/{len(todo)}] {row['instance']}: "
                      f"baseline={row['baseline_status']}/{row['baseline_dual']} "
                      f"sdcut={row['sdcut_status']}/{row['sdcut_dual']} "
                      f"sd_exact={row['sd_exact_status']}/{row['sd_exact_dual']}")

    write_summary(args.out, args.summary)
    print(f"Done. Results: {args.out}  Summary: {args.summary}")


if __name__ == "__main__":
    main()
