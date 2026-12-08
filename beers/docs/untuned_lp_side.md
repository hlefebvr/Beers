# In-tree LP side

The in-tree HiGHS LP solver (`simplex/`, `lp_data/` and `util/` of `third_party/highs/highs/`,
with the forked `beers/forked/Highs.h` and `beers/forked/lp_data/`) is pristine HiGHS 1.15.1 (`04024d701f`) plus exactly the
fork code below. It carries none of the fork's former simplex tuning. Every
LP of the solver is a solver object of its own, solved through the
per-solve recipe `BeersObjectLp`; the
LPs that carry routed hints are by default answered in part by Beers LP, the
node engine on top ([beers_lp.md](beers_lp.md)), and
`bilevel_simplex_solver=highs` (`--simplex highs`, or `--preset literature`) leaves every LP to this
solver alone.

## What the fork adds to 1.15.1

| group | kept | where |
|---|---|---|
| (i) work counters the solver reads | `HEkk::cumulative_synthetic_tick_` (pristine's per-INVERT tick accounting summed without the reset), `cumulative_build_synthetic_tick_`, `cumulative_scan_work_` with `addScanWork` / `priceScanWork` at the pristine kernels' PRICE / CHUZC / CHUZR / update sites; the presolve / postsolve work counters and `setPresolveWorkLimit`; `HighsCallbackOutput::synthetic_ticks` | `HEkk.{h,cpp}`, `HEkkDual.cpp`, `HEkkPrimal.cpp`, `HEkkDualMulti.cpp`, `Highs.{h,cpp}`, `HighsCallback.h` |
| (ii) correctness fixes | `callSolveMip` row activities by `calculateRowValuesQuad`; `HEkk::setBasis` asserts accepting `kNonbasic` (debug builds); the time limit inside `HEkkDual::chooseColumn`'s small-pivot retry loop (read only on a retry pass after a rejected pivot: pristine 1.15.1 runs one iteration of about 145 s against a 20 s limit on the presolved root LP of `core2536-691_0_100`, 14526 pivots removed from the pack; an iteration that is not stopped is unchanged) | `Highs.cpp`, `HEkk.cpp`, `HEkkDual.cpp` |
| debug-level gate | `HSimplexNla::debugCheckData` runs only at `highs_debug_level >= cheap`. Pristine 1.15.1 runs it on every `HEkk::solve`: it deep-copies the LP, compares it with the factor's copy, and when the comparison fails `HEkk::solve` logs "Error in simplex NLA data" and returns an error. With the gate, a solve at `highs_debug_level` 0 (`kHighsDebugLevelNone`, the default in every build type) skips the check and therefore also that error exit; a solve whose check would pass is unchanged | `HSimplexNla.cpp` |
| scheduler default | `initialize_scheduler` computes its default thread count `(hardware_concurrency() + 1) / 2` once per process and reuses it (pristine calls `hardware_concurrency()` on every call); the header also adds `attached_num_threads()`, which `beers/mip/HighsAuxiliarySolve.h` reads | `parallel/HighsParallel.h` |
| (iii) bilevel / MIP functionality | `HighsLp::bilevel_` and its remap, the pair / SD / driver setters, `kMemoryStop`, `HighsMemoryProbe`, the callback additions, the fork options, log shaping for the bilevel driver, the withheld-candidate branch, the MPS reader speed-up, `BeersLayoutPad`, the `HighsHash` helper `HPresolve` needs | `lp_data/`, `util/`, `Highs.h` |

**Agreement check.** `beers_untuned_lp_agreement_{run,optimizelp}`
compiles one LP solve sequence (`beers/check/LpSequenceDriver.cpp`: cold solve,
six bound tightenings, a batched bound edit (`changeColsBounds` by set), a
warm solve under an objective bound just above the current objective and
the same LP without it, a cost edit, an appended cut, a re-installed basis,
a primal-simplex solve, a row deletion, a cold re-solve) against the
in-tree HiGHS and against pristine 1.15.1, over 27 LPs and LP relaxations
of `third_party/highs/check/instances`, and requires identical output lines: status,
objective to 17 digits, iterations, basis and value hashes. The tuned fork
failed it (control). The driver sets no time limit, so the time-limit fix
cannot act in it. The pristine side is a test fixture only: CMake
`BEERS_PRISTINE_LP_REFERENCE=ON` fetches the 1.15.1 archive by its SHA-256
(or reads `BEERS_PRISTINE_LP_REFERENCE_ARCHIVE`) and builds it as a separate
CMake project with nothing but the driver linked against it
(`beers/cmake/pristine-lp-reference.cmake`); CI configures with it. Without the
option the two tests are not registered.

## What this means outside the LP side

- `BeersObjectLp` uses `optimizeLp()` for an LP with that entry and
  `setOptionValue` for options; `HighsBasis` carries no payload, so
  `fromHighsBasis` returns none and `toHighsBasis` drops any.
- There are no simplex tuning options or environment knobs: `simplex/`, `lp_data/` and `util/` of
  `third_party/highs/highs/`, `beers/forked/lp_data/` and `beers/lp_iface` read no environment
  variable, and the node LP's HiGHS-only set-up writes only pristine HiGHS
  options (`HighsLpRelaxation::applyRelaxationTuning` forwards five of the
  MIP's; the feasibility pump zeroes
  `primal_simplex_bound_perturbation_multiplier`). The removed
  ones with a measured verdict are listed in
  [solver_options.md, Removed options](solver_options.md#removed-options).
  `BEERS_NODE_PROFILE` prints MIP-side lines only.
- One compile flag of the fork's build is not part of pristine 1.15.1's
  build: `-fno-semantic-interposition` on the shared library
  (`beers/CMakeLists.txt`, FAST_BUILD `highs` target, Unix, GCC or Clang).
  It is a setting of the library build as a whole and names no HiGHS source
  file. Building without it costs 2.0 % of total time at default settings
  and 2.5 % under the literature preset (434 instances, 300 s, one thread,
  2026-11-19; identical trees). The loop alignment the fork once set on
  `util/HighsSparseMatrix.cpp` (`-falign-loops=32`) is removed: it tuned
  the code layout of one HiGHS source file. Its removal changed total time
  by 0.5 % and 0.3 % on the same set, inside the run-to-run noise, and no
  tree. With the node-LP engine the library link also carries
  `-Bsymbolic-functions` (Linux, GCC or Clang): it binds the library's own
  function calls locally for the engine's cross-unit calls and changes no
  arithmetic ([beers_lp_design.md](beers_lp_design.md)).
- The engine-only Beers LP fixture cases read a pre-captured fixture directory
  (CMake `BEERS_LP_FIXTURE_SOURCE`; not registered without it): the node-LP
  trace that captured them was a tuned-simplex instrument.
- Tests that store a trajectory store this side's: `beers_user_heur_primal{,deadline}`
  query the follower at the all-zero leader (the rounded root-LP leader
  breaks the interdiction budget row on this side's root vertex); the PADM
  clamp tests bound the last step by the largest callback step as well as
  the mean, since per-iteration work is lumpier than the tuned kernels'.
  The auto face selector does not turn on on any shipped instance here, so
  there is no policy-gate case for it.

## Start tags without a HighsBasis payload

The tuned `HighsBasis` carried the engine's checkpoint tags in its DSE
slots, both in the MIP's `HighsBasis` store and across the standard
backend's own basis (abandon hands the engine basis to the standard
backend; a later `getBasis` returns it). Here `HighsBasis` has no payload,
so the engine's routes (then the composite `BeersLpBackend`, now
`BeersLpRoutes`) keep the tag themselves (`rememberHanded` /
`restampHanded`): it remembers the statuses and tag of the last tagged basis
it handed to the standard backend and stamps the tag back on what
`getBasis` returns while the standard basis still has exactly those
statuses. No field is added to `HighsBasis`; the tag of a basis stored in the
MIP's `HighsBasis` store (`firstrootbasis` and the other `HighsBasis`
copies) is still lost there, and those restores go by status hash. A
standard backend that keeps payloads returns its own and is left alone.

## Calibrations fitted on the former tuned trajectories

These constants were fitted while the simplex was tuned and are kept as
they are; a refit is a measured change of its own.

| constant | value | read at | fitted on |
|---|---|---|---|
| `kBeersLpTickScale` | 0.59 | `lp_iface/BeersLpEditLog.h`, `BeersLpRoute.cpp` `chargeEffort` | native wall per tick |
| `kBeersLpTickCap`, `kBeersLpTickCapMinIterations` | see header | `BeersLpEditLog.h`, `BeersLpRoute.cpp` `chargeEffort` (cap against the backend's observed native ticks per iteration) | tuned native ticks per iteration |
| cleanup-lane charge (`WorkMeter`, unscaled) | -- | `BeersLpCleanupLane.cpp` | tuned native ticks per wall second on the median cleanup tree |
| `kAuxTicksPerScanEntry`, `kAuxTicksPerPresolveWork`, `kAuxTicksPerPostsolveWork`, `kAuxTicksPerLoadEntry`, `kAuxTicksPerLoadCall` | 0.36, 39, 0.85, 15, 980 | `BeersObjectLp.h` (`effort`, `noteLoad`) | tuned ticks the auxiliary LPs book per wall second |
| PADM policy weights (`kBuildTicksPerPolicyTick`, `kPolicyTicksPerScanEntry`, `kPolicyTicksPerPresolveWork`, `kPolicyTicksPerPostsolveWork`) | 64, 0.25, 26, 0.73 | `beers/lp_iface/BeersObjectLp.h` (`blockWorkOf`) | tuned PADM block-solve wall |
| `det_ticks_per_sec()` (`BEERS_TICKS_PER_SEC`) | 2.1e8 | `beers/core/det_effort.hpp`: every deterministic budget | historical HEkk calibration |
| DVS tick weight and the λ-probe work units | 0.23, see source | `beers/core/dual_vertex_search.cpp`, `beers/mip/HighsLambdaProbe.cpp` | tuned trajectories |
