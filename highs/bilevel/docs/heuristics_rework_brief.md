# Brief: make the bilevel root heuristics first-class

> Note 2026-09-29: FJ, the PADM portfolio and the `-j >= 2` greedy lanes
> (`greedy_first_`, `fj-root`) were removed; see `heuristics.md`.

## Target

Two things, in this order:

1. **The bilevel root heuristics must run on the FIRST root LP solution**, before
   root cut separation, the way the native HiGHS heuristics already do.
2. **They must be driven from inside the solver**, at solver-chosen call points,
   instead of being reachable only through the external-solution callback.

(1) is a bug fix with a concrete acceptance test.  (2) is the design change that
makes (1) natural rather than a special case.  Do not skip (2) and leave (1) as
a bolt-on: the call-point problem is the reason (1) exists.

## Where things are

### The native pattern to mirror

`HighsMipSolverData::evaluateRootNode` runs heuristics at three points:

* **before the separation loop**, on `firstlpsol` -- the plain root LP optimum,
  no cuts applied (`HighsMipSolverData.cpp`, search for `heuristics.ziRound`,
  `heuristics.randomizedRounding(worker, firstlpsol)`, `heuristics.shifting`);
* **once per separation round**, inside `rootSeparationRound`, after the LP
  re-solve, on the current LP solution, gated on
  `mipsolver.submip || incumbent.empty()`.  Note there is NO cadence throttle --
  the gate is the throttle;
* **after the loop**: the reduced-cost heuristic and RENS.

### What the bilevel side does today

The bilevel heuristics (PADM, greedy, rounding, FJ) live in
`highs/bilevel/core/kkt_heuristics.h` and are reached ONLY through
`kCallbackMipUserSolution`.  `heuristics_callback` dispatches on
`data_out->external_solution_query_origin` and handles exactly two origins:
`kExternalMipSolutionQueryOriginEvaluateRootNode4` and
`...OriginDive`.  Everything else falls through and does nothing.

`HighsMipSolverData::queryExternalSolution` publishes a SEED for only those same
two origins: origin 4 publishes `rootlpsol` (plus the `bilevel_plain_optimum_seed`
alternate), Dive publishes the current node LP solution.  Origins 0-3 leave
`publish_src == nullptr`.  Every producer behind the callback warm-starts from a
vertex, so an unseeded query can COLLECT a solution but never CAUSE one.

`rootlpsol` is captured AFTER the separation loop (`rootlpsol = getLp()...` in
`evaluateRootNode`), so origin 4's seed is the cut-strengthened root point, and
if the loop never terminates origin 4 never fires at all.

There is also a run-once latch inside the origin-4 branch (`heur_root_done_`),
whose comment says "root run: once (a restart re-fires this origin)".  Decide
deliberately whether "once" should mean once per solve or once per seed.

### Why it is outside the solver at all

`highs/mip/` includes exactly two leaf headers from `highs/bilevel/`
(`det_effort.hpp`, `env_flag.hpp`) and `highs/bilevel/` includes nothing from
`highs/mip/`.  The bilevel layer is a consumer of HiGHS through its public API,
and the callback is the only inversion point.  On top of that, PADM needs the
BILEVEL decomposition -- leader/follower split and the follower LP to alternate
against -- which the MIP core does not have; it holds only the KKT-reformulated
MIP plus the annotations on `HighsLp::bilevel_`.

So "move PADM into `highs/mip/`" is a port of the problem representation, not a
file move.  The shape worth building is: keep the implementation in
`highs/bilevel/`, but own the INVOCATION in the core -- a small abstract
interface declared in `highs/mip/`, implemented by the bilevel layer, called at
the same timings the native heuristics use.  The callback then becomes one
implementation detail rather than the mechanism.

## The acceptance test

`neos-934278_0_100`, run as `-i <inst> -C root -r lp-lp -t 300 -j 1` with
the root cut cap at 30 cuts per call (now fixed in the code,
`kRootCutLimit`).

Today it hits the 300s time limit with **primal bound `inf`** while holding
dual bound **259.5** -- the true optimum -- from its FIRST root LP.  The same
instance without root cuts solves in **31.3s** with **0 nodes**: the root LP is
exact, and the native+bilevel heuristics find 259.5 in ~2.5s.  With root cuts on,
root separation consumes the whole budget, origin 4 is never reached, and no
incumbent is ever produced.

After the fix it must solve in roughly 31s, which also takes the `-C root`
arm from 351 to 352 solved.  If it does NOT, the diagnosis in this brief is
wrong and you should say so rather than tuning around it.

## Constraints

* **Determinism.** No wall-clock quantity may enter any decision. Heuristic
  budgets must be tick-based -- a wall-clock budget on the PADM root lane
  previously produced a genuine coin-flip on the `xu*` family, fixed by moving
  to ticks.  Do not reintroduce that.
* **Do not regress the default path.** Root cuts are OFF by default, so the
  acceptance instance runs a non-default configuration; the change must be
  measured at defaults too.  The current default-path fingerprints are
  `lotsize_0_100` 3053 nodes / 282 pooled companions and `2AP05-1` 21433 / 424
  (`-r lp-lp -t 120 -j 1`, count the `intersection (global companion, pooled)`
  line).  If those move, understand exactly why before proceeding.
* **These must still solve**: `mushroom-best_0_100`, `mushroom-best_50_50`,
  `neos-2978193-inde_50_50`, `n3seq24_0_100`, `lotsize_0_100`.
* **Seeding is not a free variable.** `bilevel_plain_optimum_seed` (default on) publishes a
  SECOND root point at origin 4 and the bilevel side re-runs its seed-dependent
  producers from both, keeping the better objective. Whatever you build must
  preserve that, or measure its removal.
* **Threading gates.** At `-j 1` `greedy_first_` makes greedy run first and
  `fj-root` is off entirely. "Run the heuristics" therefore means different
  things at `-j 1` and `-j >= 2`; the benchmark convention is `-j 1`.

## Known consequences worth designing for

* Heuristic-built duals live outside the KKT model, so dual-side pins can be
  silently discarded and have to be re-derived MIP-side via
  `HighsLambdaCleanup`. A first-class internal path is the opportunity to fix
  that class properly rather than compensate for it.
* Once heuristics run BEFORE separation, the primal bound is known when the root
  separation loop starts. That unlocks a rule the measurements support but which
  is unreachable today: **skip root separation when the gap is already closed.**
  Of the eight worst root-cut regressions, five solve at the root with ZERO
  nodes even without cuts -- there is no tree to prune and separation is pure
  overhead. Treat this as a follow-up, not part of the rework, but do not design
  the rework in a way that forecloses it.

## Measurement setup

Build from a clean worktree of the branch:

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBILEVEL=ON
cd build && gmake -j8 && ctest        # must be 40/40
```

Pin the binary before measuring -- copying `libhighs.so*` next to the executable
does NOT pin it, `DT_RUNPATH` still points at the build tree. Use an
`LD_LIBRARY_PATH` wrapper and verify with `ldd`.

Benchmarks (`~/repositories/bilevel-benchmarks`, see its `curated-benchmark`
skill for the full protocol):

```
./run_benchmark.py <name> --solver $PIN/hb \
  --instances ~/repositories/bobilib/curated-test-set \
  --time-limit 300 --jobs 3 --solver-threads 1
./compare_runs.py --shift 1  base=<baseline> new=<name>
./compare_runs.py --shift 10 base=<baseline> new=<name>
```

Baselines on the curated 434 at the current tip: defaults and `-C none` both
**351 solved**; `-C root` with the root cut cap at 30 also 351 but ~13% slower
(`rootcap30-300`). Report solved counts, geomean and shifted geomean at both
shifts, and the objective-disagreement line.

## Scope

The two targets above, plus whatever is needed to make them true. NOT in scope:
retuning cut selection or cut limits, the root separation stall criterion, or
the skip-when-gap-closed rule -- those are queued separately and depend on the
outcome here.
