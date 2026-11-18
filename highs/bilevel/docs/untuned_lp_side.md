# Untuned LP side (experimental branch `exp/untuned-lp-side`, R142 stage 3)

This branch is a measurement arm, not a landing candidate. It answers one
question: does the fork's tuning of HiGHS's LP code still matter once the
pinlp node engine answers the node, probe, cleanup and face LPs? The tuned
code is not removed from `feat/lp-backend-composition`; this branch carries
the untuned arm beside it.

## What the in-tree LP side is here

`highs/simplex`, `highs/lp_data`, `highs/util` and `highs/Highs.h` are
pristine HiGHS 1.15.1 (`04024d701f`) plus exactly three groups of fork code
(classification: R142 report, Stage 2b):

| group | kept | where |
|---|---|---|
| (i) work counters the solver reads | `HEkk::cumulative_synthetic_tick_` (pristine's per-INVERT tick accounting summed without the reset), `cumulative_build_synthetic_tick_`, `cumulative_scan_work_` with `addScanWork` / `priceScanWork` at the pristine kernels' PRICE / CHUZC / CHUZR / update sites; the presolve / postsolve work counters and `setPresolveWorkLimit`; `HighsCallbackOutput::synthetic_ticks` | `HEkk.{h,cpp}`, `HEkkDual.cpp`, `HEkkPrimal.cpp`, `HEkkDualMulti.cpp`, `Highs.{h,cpp}`, `HighsCallback.h` |
| (ii) correctness fixes | `callSolveMip` row activities by `calculateRowValuesQuad`; `HEkk::setBasis` asserts accepting `kNonbasic` (debug builds) | `Highs.cpp`, `HEkk.cpp` |
| borderline one (commit 3) | the `debugCheckData` debug-level gate: upstream deep-copies and compares the LP on every `HEkk::solve` | `HSimplexNla.cpp` |
| (v) bilevel / MIP functionality | `HighsLp::bilevel_` and its remap, the pair / SD / driver setters, `kMemoryStop`, `HighsMemoryProbe`, the callback additions, the fork options, log shaping for the bilevel driver, the withheld-candidate branch, the MPS reader speed-up, `HbsLayoutPad`, the `HighsHash` helper `HPresolve` needs | `lp_data/`, `util/`, `Highs.h` |

Everything else of the fork's LP side is gone: the warm re-solve reuse and
caches, row-wise dual PRICE, cutoff-price reuse, position maps, frozen random
vectors and their guard, density and DSE carries (and the `HighsBasis`
payload fields), the exact-objective changes, the infeasibility-proof noise
gate (borderline hunk two: it does not apply to the pristine proof, see the
R142 report), the scale-space and large-value caches, the
KKT-check and debug-gate skips, the node-resolve fast lane, the `set*Fast`
setters, the node-LP trace and timing scopes and `HighsNodeProfile`.

**Completeness check.** `hbs_untuned_lp_agreement_{run,optimizelp}`
compiles one LP solve sequence (`check/LpSequenceDriver.cpp`: cold solve,
six bound tightenings, a cost edit, an appended cut, a re-installed basis,
a primal-simplex solve, a row deletion, a cold re-solve) against the
in-tree HiGHS and against pristine 1.15.1, over 27 LPs and LP relaxations
of `check/instances`, and requires identical output lines: status,
objective to 17 digits, iterations, basis and value hashes. The tuned fork
fails it (control). The pristine side is a test fixture only: CMake
`HBS_PRISTINE_LP_REFERENCE=ON` fetches the 1.15.1 archive by its SHA-256
(or reads `HBS_PRISTINE_LP_REFERENCE_ARCHIVE`) and builds it as a separate
CMake project with nothing but the driver linked against it
(`cmake/pristine-lp-reference.cmake`); CI configures with it. Without the
option the two tests are not registered.

## What changed outside the LP side

- `HighsLpBackend`: `optimizeLp()` for every `kOptimizeLp` request (no
  node-resolve lane), options set by `setOptionValue` (no `set*Fast`), no
  frozen-randvec guard, no node-LP trace; `HighsBasis` carries no payload, so
  `fromHighsBasis` returns none and `toHighsBasis` drops any.
- The three option names `simplex_freeze_random_vectors`,
  `simplex_carry_densities`, `simplex_carry_dse_weights` do not exist; their
  call sites (`applyRelaxationTuning`, `make_aux_lp`, the λ-cleanup worker
  LP, `hgs_init`, `pin-cleanup-replay`) are deleted.
- Removed environment knobs (the code they switched is gone):
  `HBS_DSE_CARRY`, `HBS_EKK_*` (`AR_POSITION_UPDATE`, `AR_REPARTITION`,
  `CUTOFF_PRICE_REUSE`, `CUTOFF_PRICE_SHADOW`, `CUTOFF_ROW_PRICE`,
  `DUAL_PERTURBED_REUSE`, `DUAL_REUSE`, `DUAL_ROW_PRICE`,
  `DUAL_ROW_PRICE_SHADOW`, `INFEAS_ROWMAX`, `OBJBOUND_FIRSTCHECK`,
  `PERSIST_CHECK`, `PERSIST_CHECK_CORRUPT`, `PRIMAL_DELTA`, `PRIMAL_REUSE`,
  `SOLVE_ERROR_CACHE`), `HBS_FREEZE_GUARD_TREE`, `HBS_NODE_LP_TRACE`,
  `HBS_NODE_LP_TRACE_PROBE`, `HBS_NO_FROZEN_RANDVEC`. `HBS_NODE_PROFILE`
  keeps the MIP-side lines; its HEkk and node-resolve lines are gone.
- Tools and tests removed with the code they exercised:
  `highs-node-lp-replay`, `pin-trace-bases`, `pin-lp-bench`,
  `hbs_unit_node_lp_trace`, `hbs_node_lp_trace_integration`,
  `hbs_node_lp_trace_refusal_*`, `hbs_ekk_persist_integration`,
  `hbs_ekk_ar_position_integration`, `hbs_unit_ekk_gates`, the pin fixture
  capture chain. The engine-only fixture cases read a pre-captured fixture
  directory instead (CMake `HBS_PIN_FIXTURE_SOURCE`; not registered without
  it).
- Unit tests of the removed kernels go back to their 1.15.1 form
  (`TestLpSolvers.cpp`, `TestFactor.cpp`, `TestSort.cpp`,
  `TestAlienBasis.cpp`); `TestLpSolverInterface.cpp` loses the
  frozen-randvec guard case and the DSE payload checks (the basis carries no
  payload here).
- Tests that pinned a tuned trajectory: `hbs_plain_mip_identity` stores this
  side's node and iteration counts; `hbs_user_heur_primal{,deadline}` query
  the follower at the all-zero leader (the rounded root-LP leader breaks the
  interdiction budget row on this side's root vertex); the PADM clamp tests
  bound the last step by the largest callback step as well as the mean; the
  `hbs_policy_gate_face` case is gone (the auto face selector stays off on
  its instance here: 34 violated pairs at first branching and at the
  canonical point, against 30 and 34 tuned, and on no other shipped
  instance does it turn on).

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

## Calibrations fitted on tuned trajectories (watch, do not retune here)

| constant | value | read at | fitted on |
|---|---|---|---|
| `kPinTickScale` | 0.59 | `lp_iface/PinEditLog.h`, `PinlpRoute.cpp` `chargeEffort` | native wall per tick (R125) |
| `kPinTickCap`, `kPinTickCapMinIterations` | see header | `PinEditLog.h`, `PinlpRoute.cpp` `chargeEffort` (cap against the backend's observed native ticks per iteration) | tuned native ticks per iteration |
| cleanup-lane charge (`WorkMeter`, unscaled) | -- | `PinCleanupLane.cpp` | tuned native ticks per wall second on the median cleanup tree |
| `kAuxTicksPerScanEntry`, `kAuxTicksPerPresolveWork`, `kAuxTicksPerPostsolveWork`, `kAuxTicksPerLoadEntry`, `kAuxTicksPerLoadCall` | 0.36, 39, 0.85, 15, 980 | `HighsLpBackend.h` (`auxiliaryExtraWork`, `noteLoad`) | tuned ticks the auxiliary LPs book per wall second |
| PADM policy weights (`kBuildTicksPerPolicyTick`, `kPolicyTicksPerScanEntry`, `kPolicyTicksPerPresolveWork`, `kPolicyTicksPerPostsolveWork`) | 64, 0.25, 26, 0.73 | `bilevel/padm/padm_reformulation.cpp` (`padm_work`) | tuned PADM block-solve wall |
| `det_ticks_per_sec()` (`HBS_TICKS_PER_SEC`) | 2.1e8 | `bilevel/core/det_effort.hpp`: every deterministic budget | historical HEkk calibration |
| DVS tick weight (R139) and the λ-probe work units (R128) | 0.23, see source | `bilevel/core/dual_vertex_search.cpp`, `mip/HighsLambdaProbe.cpp` | tuned trajectories |
