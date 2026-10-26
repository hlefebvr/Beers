# Late radial floor with the frozen global menu

Source-only review, 2026-10-26. All source references below are to immutable
commit `552052116`, not the concurrently edited automatic-policy draft.
No native changes, build, LP, solver run or campaign launch accompanied this review.

The existing flags support a two-arm comparison without a new API. Both
arms explicitly enable `HBS_RADIAL_POLICY_BOUND=1` and
`HBS_RADIAL_POLICY_BOUND_LATE=1`. The treatment additionally enables
`HBS_CONIC_EXCHANGE_CUTS=1`, `HBS_CONIC_EXCHANGE_SLACK_CUTS=1` and
`HBS_CONIC_EXCHANGE_GLOBAL_MENU=1`. Rank remains explicitly off. This is
mathematically compatible; efficacy and runtime remain unmeasured.

## Delivery and proof checks

- `highs/bilevel/core/solver.cpp:373,409` computes/registers the radial bound
  before preparing the conic menu. Explicit RP=1 selects the manual verified
  bound, rather than the unset-parent automatic exact-gap policy
  (`kkt_reformulation.cpp:987-999`). LATE only changes delivery; it does not
  enable its parent or alter the repaired radial certificate.
- `radial_policy_bound.cpp:314-329` checks that the full target minimization
  objective equals the detected profit vector, includes its offset, and calls
  `Highs::setDeferredObjectiveFloor`. It returns queued=1, added=0. Registration
  changes annotation metadata, without an early experimental row or objective
  bound. Existing baseline construction and root processing remain active.
- `conic_exchange_cuts.cpp:774-827` copies `target.getModel()` into its private
  worker. Consequently the worker retains the deferred-floor annotation and
  its objective snapshot. The separate Highs-owned menu registry is never
  inherited by model/options copies. Worker-appended conic rows are extracted
  by initial row count; only those rows become the main owner's registry.
  The main model receives no early conic row (`main_added=0`).
- Annotated probes copy the worker LP including its floor and complementarity
  annotations (`conic_exchange_cuts.cpp:100-133`). The probe's dedicated
  observer captures **first root LP**, before late floor delivery
  (`:93-98`). A probe may later consume its copied floor, within its existing
  deadline; that does not replace the captured point. The fallback simplex
  probe explicitly clears annotations, including the floor. These points are
  guidance only: every unit/slack direction is independently re-certified
  from raw follower resources, profit and original unit gates. No floor,
  incumbent, leader row or probe optimality becomes an exchange proof premise.
  Late delivery therefore changes guidance relative to an early radial row;
  this comparison cannot assume the same prepared supports or row counts.
- The registered menu nevertheless conservatively snapshots the complete
  original deferred floor, SD/capacity premises, objective and row prefix
  (`highs/mip/HighsGlobalCutMenu.cpp:45-150`). The main original model already
  has the same floor at registration. Unchanged objective/annotations and
  tighter bounds/appended rows are supported. Model changes that remove or
  alter those premises explicitly refuse mapping. Heuristic-hook setup only
  installs the normal owner hook (`kkt_reformulation.cpp:1246-1328`); it neither
  clears these annotations nor replaces the registry.
- Main delivery order is ordinary root cuts/heuristics and RootDone hook,
  then `applyDeferredObjectiveFloor`, then `seedGlobalCutMenu`
  (`HighsMipSolverData.cpp:6785-6794`). The floor uses its guarded reduced
  objective recovery, pools/inserts one row and performs the existing bounded
  root re-evaluation (`:6097-6320`). Menu seeding itself adds no LP solve.
  If the floor finishes the root or hits a limit, menu seeding can be skipped;
  that is safe and must be reported as an inactive mechanism, not hidden.
- Every restart invokes `finalizeRootModel` again (`:4802-4807`), remapping
  the menu serially from the immutable original registration (`:3309-3319`).
  Floor attempts are guarded once per `numRestarts` epoch (`:6097-6105`);
  menu seed/reinsert requires the current `numRestarts+1` generation
  (`HighsGlobalCutMenu.cpp:205-276`). Strict identity/support refusal still
  applies. No stale pool IDs or local-node premises are used. The normal
  branch, plunge, aging and heuristic policies are unchanged; do not set
  the test-only `HBS_PLUNGE` override in a timing arm.

## Proposed queued screen

Reuse the current frozen 552 pin, exact seven-case high-packing manifests
(OR15 five plus imkp two), common environment/CLI and numerical settings.
Run seed 0, 300 seconds including all preparation, one solver thread,
at most three concurrent jobs, after the existing queued MENU comparison.
Use the same per-instance pairing/order policy and preserve all 14 logs.

| Explicit flag | late-RP control | late-RP + slack menu |
|---|---:|---:|
| HBS_RADIAL_POLICY_BOUND | 1 | 1 |
| HBS_RADIAL_POLICY_BOUND_LATE | 1 | 1 |
| HBS_CONIC_EXCHANGE_CUTS | 0 | 1 |
| HBS_CONIC_EXCHANGE_SLACK_CUTS | 0 | 1 |
| HBS_CONIC_EXCHANGE_GLOBAL_MENU | 0 | 1 |
| HBS_CONIC_EXCHANGE_RANK_THREE_CUTS | 0 | 0 |

Keep conic limits 5 seconds / 3 rounds / 20 total rows and all other
experimental flags explicitly matched/off, as in the current seven-case
plan. Neither arm changes a default. Do not reuse the early-RP arm as this
control. Match the radial lower bound/queued status, then record actual late
floor pooled/delivered counts per epoch; treatment prepared/registered,
map/refusal, seed/reinsert and **actual positive-depth LP selection** counts.
Retain zero-generation/refusal/skipped-root cases and every regression.
Compare solved counts and total time first, then PAR2/geometric mean and
final gap on timeouts. This is an exploratory screen, not automatic-policy
approval or a runtime claim.

Historical evidence remains negative/mixed: the earlier OR15 late-floor
screen solved 4/5 versus the plain control's 5/5. OR15_7 improved
299.45 to178.57 seconds, while OR15_5 regressed from139.78 seconds to the
300-second limit. See `results/or15_deferred/per-instance-table.md` and
`highs/bilevel/docs/solver_options.md` at 552. The new late-floor + menu
combination is distinct and has no result yet. Broader RP-only-in-worker
preparation is outside this proposal and requires a separate design review.
