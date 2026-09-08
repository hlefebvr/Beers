# Brief: cut-pool validity scope for node-local cuts

> **STATUS: superseded -- the mechanism was DELETED instead of reworked.**
> A 434-instance benchmark with node-local delivery switched off scored
> 351 solved vs 351 with 0 objective disagreements, so the whole store
> (`addLocalCut` / `removeLocalCutsAfter` / `numLocalCutRows` /
> `LpRow::Origin::kLocal` / `NodeData::localCutStart`) is gone.
> (`HighsSdProjectedCuts`, made root-only by the same change, was itself
> DELETED 2026-09.)  Node complementarity cuts are still
> built, scored and selected exactly as before; the globally valid
> shifted-apex variant of each accepted candidate still goes to the cut
> pool.  Kept below as the record of what the mechanism was.

## Target

Node-local complementarity cuts are delivered through a row store that is
separate from the cut pool.  Replace it: give `HighsCutPool` a validity scope
(depth or subtree), so locally derived cuts live in the pool and are removed
when the search leaves the region they are valid in.  The parallel store
should be gone at the end, not special-cased further.

## Where things are

* `HighsLpRelaxation::addLocalCut` / `removeLocalCutsAfter` /
  `numLocalCutRows`, rows tagged `LpRow::Origin::kLocal`; per-node bookkeeping
  in `HighsSearch`'s `NodeData::localCutStart`.
* Callers of `addLocalCut`: `HighsComplementarityCuts` and
  `HighsSdProjectedCuts`.
* The pool: `HighsCutPool` (`addCut`, `separate`, `performAging`) and
  `HighsLpRelaxation::performAging` / `removeObsoleteRows`, both of which
  currently skip `kLocal` rows.
* Round accounting: `HighsSeparation::separationRound`.

Establish the current behaviour yourself rather than trusting this list.

## Constraints

* **Soundness.** A locally derived cut must never be applied outside its
  validity region.  `HIGHS_COMPL_CUT_CHECK_SOL=<file>` makes the separator
  evaluate every generated cut against a reference point and report
  violations; `HBS_WRITE_SOL=<file>` dumps a KKT-space solution to use as one.
* **Determinism.** No wall-clock quantity may enter any decision.
* **No objective changes.** Check every objective against the baseline run;
  treat any difference as a stop-and-report, not a rounding detail.
* **These must still solve**: `mushroom-best_0_100`, `mushroom-best_50_50`,
  `neos-2978193-inde_50_50`, `n3seq24_0_100`, `lotsize_0_100`.

## Setup

Branch `cut-and-sd-fixes`.  Build from a clean worktree of it — the main repo
working tree carries another session's uncommitted changes:

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBILEVEL=ON
cd build && gmake -j8 highs-bilevel-bin
ctest
```

Pin the binary before measuring.  Copying `libhighs.so*` next to the
executable does **not** pin it — `DT_RUNPATH` still points at the build tree.
Use a wrapper exporting `LD_LIBRARY_PATH` and verify:

```
LD_LIBRARY_PATH=$PIN ldd $PIN/highs-bilevel | grep highs   # must show $PIN
```

Benchmarks (`~/repositories/bilevel-benchmarks`):

```
./run_benchmark.py <name> --solver $PIN/hb \
  --instances ~/repositories/bobilib/curated-test-set \
  --time-limit 300 --jobs 3 --solver-threads 1
./compare_runs.py --shift 1  base=<baseline> new=<name>
./compare_runs.py --shift 10 base=<baseline> new=<name>
```

Baseline: the branch tip at defaults, 351 of 434 solved.  Report solved
counts, geomean and shifted geomean at both shifts, and the objective checks.

Two measurement notes that are properties of the harness, not of this problem:
synthetic ticks count simplex work only, so they do not capture propagation or
LP re-pricing; and `pgrep -f "run_benchmark.py NAME"` inside a wait loop
matches the wait loop's own command line — write `NAM[E]`.

## Scope

Structural only.  Do not retune cut selection, the cut-usefulness detector,
cut limits, or root-vs-node cut modes as part of this — those are queued
separately and depend on the outcome here.
