# Passive global conic menu: source-only integration proposal

Status: native validation checkpoint, 2026-10-26. The initial
source-only investigation was on 2026-10-25; its line references below refer
to that base source. Native source changes are now prepared, but no builds,
LP calls, or timing runs have been made for this extension. The first design uses a finite menu
of independently certified global unit/slack rows and adds no dedicated
node LP, branching rule, propagation rule, or external node callback.
Runtime value remains a hypothesis. Earlier static and deferred-floor
results are mixed; moving delivery does not establish a gain.

## Publication and delivery stage

The bilevel publisher should retain all useful certified row candidates,
including rows currently unviolated, as an immutable ORIGINAL-column menu.
The existing raw detector and continuous-follower/type gates remain
mandatory. Each row must be certified against original follower data and
original unit gates; node bounds, row-active pins, incumbents, and a
node-local follower problem cannot enter its proof. The node LP only tells
the ordinary cut pool which already-global row is violated.

The implementation stores an immutable caller-certified menu on the owning
`Highs` instance, explicitly OUTSIDE `HighsLp`, `HighsModel`, and
`HighsOptions`. `setGlobalCutMenu` validates rows and captures the original
proof-domain prefix; the top-level MIP solver receives an explicit shared
const registration. Model/option copies cannot inherit it, new models clear
it, and sub-MIPs refuse handoff. The immutable registration lives through
the solve and all restart epochs. It does not make an ordinary LP route to
MIP. No node-dependent numerical premise enters it.

Build an immutable mapped menu serially after each presolve, near
`HighsMipSolverData::finalizeRootModel` (`HighsMipSolverData.cpp:3309`). This
prepares data and does not add model rows. Two controlled delivery timings
are possible without changing initial presolve:

- Before ordinary root separation, after the first root LP is available.
  The normal root rounds may immediately select the menu rows.
- After ordinary root cuts/heuristics, near the existing deferred-floor
  consumer (`HighsMipSolverData.cpp:6792`). Register into the pool without
  `selectCutForLp`, direct `addCuts`, or an extra root re-solve. Subsequent
  ordinary node separation can select them.

Use the second timing as the cleaner first experiment. Log the exact stage
and epoch. Active cuts can enter a later restart's presolve through the
ordinary restart machinery; do not claim all future presolves are unchanged.

## Identity proof and safe refusal

An in-range original index is insufficient. The current conservative
identity template already exists:

- `PresolvedColMap::identityMapped`, `HighsMipSolverData.h:928`, checks the
  inverse round trip and rejects `origColTransformed`.
- The deferred consumer, `HighsMipSolverData.cpp:6174–6204`, additionally
  checks the restricted affine recovery: present, not poisoned/chosen,
  constant exactly zero, exactly one coefficient equal to one, unique
  destination, and `getOrigColIndex(destination)==original`.

Require that complete test for every nonzero original column in the first
implementation. A scaling with zero shift still preserves the zero set but
changes a cut coefficient: `origColZeroSetChanged` is therefore too weak.
`linearTransform` marks all scalings/shifts (`HighsPostsolveStack.h:362`);
duplicate absorption marks both columns transformed (`:637`). The affine
mapper flags forcing/duplicate recovery as poisoned and optimality-based
recoveries as chosen (`:907` onward). Do not use its rounded composed
substitution coefficients for this first route.

Build maps on the serial owner before workers start. `buildAffinePrimalMap`
replays the shared reduction-value stack (`HighsPostsolveStack.cpp:1418`);
node workers must not replay that stack concurrently. Publish immutable
mapped vectors with a generation equal to the presolve/restart epoch.
Initially reject user bound/objective scaling, following the deferred
consumer, while normal LP-internal scaling stays behind its model-space API.
Log original support size, strict identity survivors, transformed/chosen/
poisoned/missing refusals, and mapped rows. Dense OR15 primal survival has
not yet been measured; auxiliary-column removal alone proves nothing.

A later safe weakening can omit an unmapped original unit-box coordinate.
For `sum c_j z_j>=r`, `0<=z_j<=1`, retaining identity set K gives

```
sum_(j in K) c_j z_j >= r - sum_(j not in K) max(c_j,0).
```

This uses original global unit bounds only and remains valid even for an
unmapped shifted/aggregated/chosen variable. Round the compensation down
on the RHS and apply the same repair to backend tiny-term omission. Missing
positive unit terms usually make sparse conic cuts weak; keep strict
identity delivery as the first route and count refusals explicitly.

## Existing node delivery and aging

`HighsSeparation::separationRound` runs separators, separates worker/global
pools, adds the selected cut set, and resolves normally
(`HighsSeparation.cpp:307–337`). Its node entry refreshes depth from the
search path and fires only for an optimal fractional/complementarity-
violating point (`:355–383`). A genuine feasible follower optimum cannot
violate a correctly certified conic row, so that gate is appropriate.
Rows go directly to `HighsCutPool::addCut(..., kGe, false, false, false)`;
the sole sense conversion is in `HighsCutPool.cpp:590`. They need no
`HighsTransformedLp` transformation: their identity-mapped coefficients
already use the LP model's column space. The complementarity separator's
global sink (`HighsComplementarityCuts.cpp:738`) is the reference plumbing.

One-shot pool seeding is genuinely passive, but does not promise menu
persistence: new pool rows start at age `agelim-5`
(`HighsCutPool.cpp:711`), and unused rows can age out (`:197`). Rows in the
active LP have their own normal aging (`HighsLpRelaxation.cpp:999`). Do not
disable or globally retune aging to hide this limitation. Record registration,
selection, aging-out, and depth-of-first-use separately.

If persistence proves necessary, retain the immutable menu and add a cheap
cached-menu separator to the EXISTING separation interface: scan only
pre-certified mapped rows, and reinsert a row only when actually violated
and absent. This adds no new callback API or LP solve, changes no branching,
and preserves ordinary aging. It is a second step, rather than an implicit
promise that passive seeding lasts throughout the tree.

## Restarts and validation prerequisites

Rebuild only from the immutable original menu after EVERY presolve; cache
by generation, never dimensions or link counts. Active LP cuts are carried
into restart presolve at `HighsMipSolverData.cpp:4691`; finalization runs
again at `:4806`. The existing cap-link remapper rebuilds from original and
stamps `numRestarts+1` (`:7036` onward), providing the lifetime pattern.
Worker separator objects are recreated by `HighsMipWorker::resetSepa`
(`HighsMipWorker.cpp:48`), but a shared menu still needs explicit generation
checks. Never retain old pool row IDs across aging/restart; pool slots are
reused and have slot generations (`HighsCutPool.cpp:700`).

Required live tests before timing:

- Actual non-root selection of a globally certified row, plus a sibling
  branch's independently known optimum retained. Check selected depth,
  row coefficients/RHS, and unchanged annotation/type/branch-policy setup.
- Identity renumbering succeeds; same-index scaling, affine shift,
  duplicate absorption, chosen recovery, and missing columns refuse.
  An optional omission test must prove the weakened row and retain optima.
- Restart changes the mapping while keeping dimensions equal; the new
  epoch uses fresh columns and never reuses stale pool IDs.
- Root-before/root-after timings have explicit counters; after-root passive
  registration must not trigger an extra solve or preempt ordinary hooks.
  Aging and reinsertion, if implemented, require live controls.
- All bilevel tests, relevant ordinary presolve/MIP tests
  (`check/TestPresolve.cpp`, `check/TestPresolveRules.cpp`), and ordinary
  LP/MIP controls with the feature gate on but no metadata. LP-LP and
  MIP-LP controls must retain the existing conservative integrality scope.

`TestDeferredObjectiveFloor.cpp` is the nearby native test pattern for
post-root registration, pool accounting, signed/tiny coefficients, and
presolve-space refusal. These tests establish safety and activation;
matched end-to-end timing must establish any claimed runtime gain.


## Prepared implementation and validation boundary

The new files are `highs/lp_data/HighsGlobalCutMenu.h`,
`highs/mip/HighsGlobalCutMenu.{h,cpp}`, and
`check/bilevel/TestGlobalCutMenu.cpp`. Registration is a C++ caller-certified
API: it does not prove an arbitrary caller's mathematics. The conic
publisher supplies independently certified rows from the existing raw
packing proof and continuous-follower gate.

`conic_exchange_cuts::prepare_global_menu` makes a private worker model,
runs the existing bounded preparation only there, suppresses worker
`added` diagnostics, and extracts the rows after its initial row count.
Names are not used as evidence of certification. The main model gets only
an immutable registration, and its reported main-added count is zero.
Preparation, copying, extraction, and registration all share the original
five-second/user allowance. Static rank/slack children continue to determine
which independently certified rows the clone prepares.

The proof-domain snapshot contains original columns, row coefficients and
bounds, names/types, and complementarity-pair prefixes. Later appended rows
and tightened bounds are safe; removed/replaced columns or pair premises,
changed coefficients, or relaxed bounds refuse use. The complete SD
and capacity templates/links and deferred-floor premise are retained and
field-compared; their removal/change refuses use. Objective sense/cost/offset
are conservatively snapshot-checked too, because generic callers may rely
on an objective-based annotation. Reporting and scope-only fields are ignored. The initial mapper refuses missing support rather than
using the optional unit-bound weakening. Tiny or excessive mapped
coefficients are refused, never silently dropped. The initial MIP consumer
requires explicit `threads=1`; no parallel worker replays the shared
postsolve stream.

Passive seeding occurs after ordinary root-done and deferred-floor handling,
without direct LP insertion or a new solve. The cached-menu separator uses
the existing separation interface and scans only already-certified mapped
rows; when violated, normal pool deduplication decides whether reinsertion
is needed. Aging policy is unchanged. No pool slot ID is cached across
aging/restarts. Mapping is rebuilt per epoch from original registration,
and every node read checks the generation. Diagnostics count passive
pool registrations separately from actual positive-depth LP selections.

The native test's independent LPCC fixture has u+v=1, s+t=1/4,
u*v=s*t=0, z>=u,v, w>=4s,4t, w+u>=3/2, and objective min 2z+w.
Its exact optimum is three. The root LP has u=v=1/2,z=1/2,w=1, so the
menu w>=1 is unviolated there. In the u=1 child, fractional s=t=1/8
allows w=1/2 and the global row must be selected into a non-root LP.
The test asserts actual positive-depth delivery and the known optimum,
not merely registration. All arms use the existing test-only `HBS_PLUNGE=1`
override to expose an ordinary node-separation boundary: without that
override this four-node tree finishes inside one full plunge, with one
mapped/seeded menu row but no node-separator calls. The test does not alter
production search cadence. The fixed public API arm selects the row at
depth two; the forced-aging arm removes one pooled row, reinserts it once
and selects it at depth two, retaining the independently known optimum
three. No production activation change was needed to fix the fixture.

Additional source tests cover main-model/pair/type preservation during
clone preparation; registry isolation for passModel/passOptions/sub-MIPs;
clear/new-model lifetime; strict identity renumbering across restart
mapping generations after a genuine auxiliary-column removal; explicit scaling/shift/duplicate/chosen/missing
refusals; proof-prefix relaxation/change refusal; appended constraints;
and coefficient omission thresholds. Configure and full Release build pass.
The five focused conic/menu tests and all 222 bilevel tests pass. The
ordinary eight-tag MIP/presolve/data/callback/scaling scope passes with
2,071 assertions in 116 cases; `capi_unit_tests` passes too. Logs, the
original failing focused control, source hashes and binary hashes are
archived in `global-menu-fix-validation-20261026` under the campaign
archive. The old restart test incorrectly passed a cyclic permutation to
the in-place monotone compression API; its replacement tests actual
column removal and original-to-current remapping at generation two.
No runtime or novelty claim follows from these native checks.
