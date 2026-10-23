# LUNGO packing-cut measurement plan

Read-only reference audit, 23 October 2026. No solver runs, builds, evaluation
repository edits, database ingestion, or dashboard operations were performed
for this document. The evaluator's current AGENTS.md, curated-benchmark skill,
measurement reference, BENCHMARKING.md, and CURATED_RUN_HOWTO.md were read.

The frozen six-instance cohort is
`/home/tkleinert/bench-campaigns/lp-response-lungo-20261023/subset.txt`.
The instance pairs are under that directory's `instances/` child. Selection
preceded native results; retain all six in reported tables, including losses.

## Reference lineage

The live database was queried through SQLite read-only URI
`file:/home/tkleinert/repositories/bilevel-benchmarks/results/runs.db?mode=ro`.
The newest tagged ordinary baseline remains `fbbt-dualfix2-300`, dated
2026-10-07, 300 seconds, three single-threaded jobs, defaults. **None of the
six cohort names is present in that run.** It is not a compatible reference
for this experiment, despite being the latest tagged curated baseline.

The applicable recorded default studies are:

| Run | Date | Solver commit | Limit/jobs/threads | Configuration |
|---|---|---|---|---|
| studies-default-300 | 2026-10-10 | 2d5e3a82c2fd0ee2b1556f3e607ce7c0440821c7 | 300/3/1 | defaults, env `{}` |
| studies-default-300-tl | 2026-10-11 | same | 300/3/1 | defaults, env `{}` |

The first holds pb6/sento1; the second holds the two OR targets. Their logs
live at `/home/tkleinert/repositories/bilevel-benchmarks/results/<run>/<name>.log`.
The original study pins remain at `/home/tkleinert/bench-pins/<run>/highs-bilevel`.
These studies locate difficulty and provide historical context. They use an
older solver than this branch's 237ecd43d integration base, so a difference
against them alone cannot isolate the new cuts.

For direct feature attribution, use **the same immutable candidate executable
and library pin** for a fresh all-three-knobs-off control and for each new-cut
configuration, with sequential runs. This avoids attributing intervening
upstream changes to the cuts. It is a narrowly necessary matched control,
not a re-run of the entire existing baseline set.

## Stored correctness intervals

For minimization, the table gives [proven lower bound, feasible incumbent].
An `Optimal` label means relative gap tolerance, not an exact rational optimum.

| Instance | Native proved interval | Reference |
|---|---|---|
| pb6.dat-0 | [289.484042034, 289.509313460] | studies-default-300 |
| pb6.dat-50 | [667.908277775, 667.968889102] | studies-default-300 |
| sento1.dat-0 | [534.325528130, 534.378796457] | studies-default-300 |
| sento1.dat-50 | [1086.80623343, 1086.91423061] | studies-default-300 |
| OR5x100-0.25_5.dat-0 | [19994.2087265, 19996.2009344] | studies-lit-3600 (435.52 s) |
| OR5x100-0.25_7.dat-0 | [20579.4938703, 20581.524921] | rejleaf-base-lungo-lit-300 (254.51 s) |

Independent CPLEX SOS1-KKT evidence is strongest for pb6.dat-0:
`studies-sos1-300/pb6.dat-0.log` proves [289.480519, 289.509313] in
100.3105 seconds (the 3600-second study also solves it). The other five
remain time limited even in `studies-sos1-3600`. Its sento1 incumbents match
the native incumbents to printed precision; this is useful feasible-solution
agreement, not independent proof of optimality. The corresponding independent
3600-second intervals are:

| Instance | CPLEX interval at its limit |
|---|---|
| pb6.dat-50 | [568.790697, 668.477394] |
| sento1.dat-0 | [380.947780, 534.378796] |
| sento1.dat-50 | [567.594448, 1086.914231] |
| OR5x100-0.25_5.dat-0 | [5415, 20374.510807] |
| OR5x100-0.25_7.dat-0 | [5640, 21133.995736] |

A candidate primal below a stored proven lower bound is a soundness flag.
A candidate dual above a known feasible incumbent is another. Compare using
the solver's 1e-4 relative gap tolerance plus printed precision; time-limited
incumbents are allowed to differ. Check numerical statuses and infeasibility
flips explicitly. Analytic native cut tests and `mip-lp` controls supplement
these stored references; on/off agreement alone is not independent proof.

## Sequential configurations

After a successful source build, nonempty native test suite, and actual-pin
correctness smoke checks, record the clean source commit, wrapper path,
library hashes, `ldd` resolution, CMake source, branch, and all flags. Pin both
executable and required shared libraries; an `LD_LIBRARY_PATH` wrapper must
force the private pin over the executable's build-tree RUNPATH.

Each configuration uses the exact frozen six instances, `-r lp-lp`, a 300 s
limit, three jobs, and one thread per solver. Keep broad verbose logging off;
the new family summaries should prove which gates fired and how many rows
were installed.

| Configuration | HBS_RESPONSE_CUTS | HBS_PACKING_STRATEGY_CUTS | HBS_PACKING_PRECEDENCE |
|---|---:|---:|---:|
| current control | 0 | 0 | 0 |
| packing policy | 0 | 1 | 0 |
| packing exchanges | 0 | 0 | 1 |
| packing combined | 0 | 1 | 1 |
| generic response (if diagnostics justify it) | 1 | 0 | 0 |

Run one configuration at a time. No competing builds or exploratory solver
processes on motherbase during measurements. Check actual runner/solver PIDs
and machine load before each launch; never disturb unrelated tmux panes.
Keep result names unique and never resume a directory with changed settings.

An example single-configuration launch from the evaluation repository is:

```bash
./run_benchmark.py response-packing-combined-300 \
  --solver /absolute/immutable/pin/highs-bilevel \
  --instances /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/instances \
  --time-limit 300 --jobs 3 --solver-threads 1 \
  --env HBS_RESPONSE_CUTS=0 \
  --env HBS_PACKING_STRATEGY_CUTS=1 \
  --env HBS_PACKING_PRECEDENCE=1
```

This is a command template, not a record of a launched run. The evaluator
owns execution/results and publication; inspect all ingestable result dirs
before finalize so unrelated work is not accidentally published.

## Completion and comparison

Require exactly six expected names, every runner completion marker, no actual
solver or runner for the pin, and a parseable final main report for each.
A `wall time:` marker exists after crashes too. Do not substitute a log count
for completed coverage.

Use the evaluator's `compare_runs.py` (it reads the last solver `Timing` line,
not merely the runner's wall time). The CSV emitted by `parse_results.py`
currently stores runner wall time, so do not silently use that column as
solver time in custom analysis. Disclose any legacy clock fallbacks.

```bash
./compare_runs.py --subset /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/subset.txt \
  --shift 1 --cap 300 cand=response-packing-combined-300 base=response-control-300
./compare_runs.py --subset /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/subset.txt \
  --shift 10 --cap 300 cand=response-packing-combined-300 base=response-control-300
```

Report all-six status/solved counts, named gained/lost solves, common-solved
shifted geometric means at shifts one and ten, per-instance times, and
matched-limit final primal/dual/gaps. Preserve root preparation cost,
policy/exchange cut counts, and nodes as mechanism diagnostics. A better root
bound or smaller node count alone does not establish end-to-end value.

A strong first signal would be a gained solve or a substantial speedup on
multiple members of a clear mechanism-based family; small one-run timing
moves require repeats. For trajectory-sensitive wins, use paired seeds zero,
one and two on the same predeclared cohort or a newly frozen validation
cohort, sequentially alternating off/on configurations on an idle box.
Describe noise and regressions instead of erasing them from the cohort.
Significance here is practical and empirically repeated; do not claim a
formal statistical guarantee from three seeds or a representative full-LUNGO
improvement from six selected packing examples.

The task-local read-only helper
[`analyze_lungo_native.py`](../scripts/analyze_lungo_native.py) emits a JSON
audit containing exact selected coverage, runner completion markers, final
statuses and bounds, solver-clock source, native cut counters, pairwise
soundness flags, and common-solved shifted means. It imports the evaluation
repository's current `compare_runs.parse_log` rather than inventing another
solver-time rule. It never launches a solver or writes to a result directory.

```bash
python3 research/lp-lp-cuts/scripts/analyze_lungo_native.py \
  --base /absolute/off/results \
  --candidate /absolute/on/results \
  --subset /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/subset.txt
```

Repeated `--base` or `--candidate` arguments combine disjoint historical run
directories; duplicate selected names are rejected. A self-comparison of the
two recorded default-study directories read six completed logs, found four
optimal and two time-limited cases, and returned no flags. Their common-solved
shifted geometric means were 19.1683782688 seconds (shift one) and
24.2419826218 seconds (shift ten), with self-ratios exactly one. This validates
reference parsing only; it is not new computational evidence about the cuts.
