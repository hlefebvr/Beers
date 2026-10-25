# Passive global conic menu: source-only integration proposal

Status: design only, 2026-10-25. No native edits, builds, LP calls, or timing
runs were made for this investigation. The first design uses a finite menu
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

A small annotation should contain original sparse row coefficients/RHS,
family/support identifiers, and a metadata version. It must neither make an
ordinary LP route to MIP nor rely on the mutable presolved annotation as
its source of truth. Keep this registration on `orig_model_` for the whole
solve, like the deferred floor registration in `HighsLp.h:326`. Do not copy
node-dependent numerical premises into it. Refuse sub-MIPs initially.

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
