# In-tree LP side

The in-tree HiGHS LP solver (`highs/simplex`, `highs/lp_data`, `highs/util`
and `highs/Highs.h`) is pristine HiGHS 1.15.1 (`04024d701f`) plus exactly the
fork code below. It carries none of the fork's former simplex tuning. Every
LP of the solver runs on it through the HiGHS adapter `HighsLpBackend`; the
LPs that carry routed hints are by default answered in part by the pinlp
node engine on top ([pin_node_lp.md](pin_node_lp.md)), and
`--lp-node-engine none` (or `--preset literature`) leaves every LP to this
solver alone.

## What the fork adds to 1.15.1

| group | kept | where |
|---|---|---|
| (i) work counters the solver reads | `HEkk::cumulative_synthetic_tick_` (pristine's per-INVERT tick accounting summed without the reset), `cumulative_build_synthetic_tick_`, `cumulative_scan_work_` with `addScanWork` / `priceScanWork` at the pristine kernels' PRICE / CHUZC / CHUZR / update sites; the presolve / postsolve work counters and `setPresolveWorkLimit`; `HighsCallbackOutput::synthetic_ticks` | `HEkk.{h,cpp}`, `HEkkDual.cpp`, `HEkkPrimal.cpp`, `HEkkDualMulti.cpp`, `Highs.{h,cpp}`, `HighsCallback.h` |
| (ii) correctness fixes | `callSolveMip` row activities by `calculateRowValuesQuad`; `HEkk::setBasis` asserts accepting `kNonbasic` (debug builds); the time limit inside `HEkkDual::chooseColumn`'s small-pivot retry loop (read only on a retry pass after a rejected pivot: pristine 1.15.1 runs one iteration of about 145 s against a 20 s limit on the presolved root LP of `core2536-691_0_100`, 14526 pivots removed from the pack; an iteration that is not stopped is unchanged) | `Highs.cpp`, `HEkk.cpp`, `HEkkDual.cpp` |
| debug-level gate | `HSimplexNla::debugCheckData` runs only at `highs_debug_level >= cheap`: pristine deep-copies and compares the LP on every `HEkk::solve` (read-only, so solves are unchanged) | `HSimplexNla.cpp` |
| (iii) bilevel / MIP functionality | `HighsLp::bilevel_` and its remap, the pair / SD / driver setters, `kMemoryStop`, `HighsMemoryProbe`, the callback additions, the fork options, log shaping for the bilevel driver, the withheld-candidate branch, the MPS reader speed-up, `HbsLayoutPad`, the `HighsHash` helper `HPresolve` needs | `lp_data/`, `util/`, `Highs.h` |

**Agreement check.** `hbs_untuned_lp_agreement_{run,optimizelp}`
compiles one LP solve sequence (`check/LpSequenceDriver.cpp`: cold solve,
six bound tightenings, a cost edit, an appended cut, a re-installed basis,
a primal-simplex solve, a row deletion, a cold re-solve) against the
in-tree HiGHS and against pristine 1.15.1, over 27 LPs and LP relaxations
of `check/instances`, and requires identical output lines: status,
objective to 17 digits, iterations, basis and value hashes. The tuned fork
failed it (control). The driver sets no time limit, so the time-limit fix
cannot act in it. The pristine side is a test fixture only: CMake
`HBS_PRISTINE_LP_REFERENCE=ON` fetches the 1.15.1 archive by its SHA-256
(or reads `HBS_PRISTINE_LP_REFERENCE_ARCHIVE`) and builds it as a separate
CMake project with nothing but the driver linked against it
(`cmake/pristine-lp-reference.cmake`); CI configures with it. Without the
option the two tests are not registered.

## What this means outside the LP side

- `HighsLpBackend` uses `optimizeLp()` for every `kOptimizeLp` request and
  `setOptionValue` for options; `HighsBasis` carries no payload, so
  `fromHighsBasis` returns none and `toHighsBasis` drops any.
- There are no simplex tuning options or environment knobs. The removed
  ones with a measured verdict are listed in
  [solver_options.md, Removed options](solver_options.md#removed-options).
  `HBS_NODE_PROFILE` prints MIP-side lines only.
- The engine-only pin fixture cases read a pre-captured fixture directory
  (CMake `HBS_PIN_FIXTURE_SOURCE`; not registered without it): the node-LP
  trace that captured them was a tuned-simplex instrument.
- Tests that store a trajectory store this side's: `hbs_plain_mip_identity`
  stores its node and iteration counts; `hbs_user_heur_primal{,deadline}`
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
so `PinlpBackend` keeps the tag itself (`rememberHanded` /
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
| `kPinTickScale` | 0.59 | `lp_iface/PinEditLog.h`, `PinlpRoute.cpp` `chargeEffort` | native wall per tick |
| `kPinTickCap`, `kPinTickCapMinIterations` | see header | `PinEditLog.h`, `PinlpRoute.cpp` `chargeEffort` (cap against the backend's observed native ticks per iteration) | tuned native ticks per iteration |
| cleanup-lane charge (`WorkMeter`, unscaled) | -- | `PinCleanupLane.cpp` | tuned native ticks per wall second on the median cleanup tree |
| `kAuxTicksPerScanEntry`, `kAuxTicksPerPresolveWork`, `kAuxTicksPerPostsolveWork`, `kAuxTicksPerLoadEntry`, `kAuxTicksPerLoadCall` | 0.36, 39, 0.85, 15, 980 | `HighsLpBackend.h` (`auxiliaryExtraWork`, `noteLoad`) | tuned ticks the auxiliary LPs book per wall second |
| PADM policy weights (`kBuildTicksPerPolicyTick`, `kPolicyTicksPerScanEntry`, `kPolicyTicksPerPresolveWork`, `kPolicyTicksPerPostsolveWork`) | 64, 0.25, 26, 0.73 | `bilevel/padm/padm_reformulation.cpp` (`padm_work`) | tuned PADM block-solve wall |
| `det_ticks_per_sec()` (`HBS_TICKS_PER_SEC`) | 2.1e8 | `bilevel/core/det_effort.hpp`: every deterministic budget | historical HEkk calibration |
| DVS tick weight and the λ-probe work units | 0.23, see source | `bilevel/core/dual_vertex_search.cpp`, `mip/HighsLambdaProbe.cpp` | tuned trajectories |
