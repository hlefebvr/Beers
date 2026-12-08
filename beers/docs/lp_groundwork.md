# LP and simplex groundwork

Changes this fork makes **below** the MIP layer — in `Highs`, `HEkk`, the simplex NLA, the
build, the MPS reader and the LP relaxation's cut handling. Most are active on **every**
model this fork solves, including plain LPs and MIPs.

The in-tree LP solver (`simplex/`, `lp_data/` and `util/` of `third_party/highs/highs/`, with the forked `beers/forked/Highs.h` and `beers/forked/lp_data/`) is
pristine HiGHS 1.15.1 plus work counters, three correctness fixes, a debug-level gate and the
bilevel/MIP functionality. [untuned_lp_side.md](untuned_lp_side.md) lists every one of those
changes and the agreement check against pristine 1.15.1; it is the file to read when auditing
the LP solver for divergence from upstream. This note covers the pieces around it.

The fork's former simplex tuning (the node re-solve fast lane `optimizeLpNodeResolve`,
carried density estimates and DSE weights, partitioned row-matrix reuse, fresh-dual reuse,
frozen random vectors with their adaptive guard, and the dual phase 2 proof-noise and
same-state objective-bound rules) was removed. Its narratives remain in the `node_lp_*.md`
notes, which are records of removed code, and in git history.

---

## 1. Work counters

- **`cumulativeSyntheticTick()`** — exposes cumulative simplex work (HFactor's
  `count_pivot*20 + count_entry*10`, pristine's per-INVERT tick accounting summed without
  the reset) so callbacks can gate on "how far has the search got" without consulting the
  wall clock. This is the unit the whole deterministic mode is built on; see
  [`determinism.md`](determinism.md) for why ticks beat LP iterations by ~13× as a time
  proxy. The scan, presolve and postsolve work counters beside it are listed in
  [untuned_lp_side.md](untuned_lp_side.md).

## 2. Debug-check cost

`HSimplexNla::debugCheckData` deep-copies the LP (`O(nnz)`) and compares the whole matrix
against the factor's copy. It is called from every `HEkk::solve()`, which for a MIP means
every node re-solve, so it now returns immediately below `kHighsDebugLevelCheap`. In
pristine 1.15.1 a failed check makes `HEkk::solve` return an error; at the default debug
level 0 the gate skips that exit too
([untuned_lp_side.md](untuned_lp_side.md)).

## 3. Cut lifetime in the LP relaxation — `HighsLpRelaxation.{h,cpp}`, `HighsCutPool.{h,cpp}`

The complementarity separators add and retract cuts far more dynamically than upstream
separators do, which exposed lifetime gaps:

- **Node-local cuts — REMOVED.** `addLocalCut` / `removeLocalCutsAfter` installed cuts owned by
  a subtree and unwound them on backtrack; the mechanism was deleted after measuring parity with
  it switched off (`internal/local_cut_rework_brief.md`). `removePoolCuts` survives.
- **Deferred retraction** (`HighsCutPool`). A separator may retract a cut that is still in the
  LP. An in-LP cut has age `-1` and is never selected, so marking it takes it out of
  circulation immediately; the actual deletion is deferred to `lpCutRemoved` or
  `performAging`.
- **`rowBoundsLocallyModified`.** Not a performance change but a correctness guard that lives
  here: a dual proof built while a row bound is pinned node-locally (row-active
  complementarity branching) must not be stored globally. Without it, the search prunes the
  whole tree. See [`implementation_details.md`](implementation_details.md).

## 4. Build-level: `-fno-semantic-interposition`

**`beers/CMakeLists.txt`**, applied to the `highs` target under GCC/Clang on Unix.

Shared `libhighs` defaults to semantic interposition on GCC, which forces calls to exported
functions through the PLT and blocks inlining and optimizing them — LTO respects it too. The
node-LP hot path is call- and branch-bound (`HVector`/`HFactor` method calls across
translation units), so allowing intra-library inlining is the right-shaped win.

This is **FP-safe**: it enables inlining, not fast-math, and produces no FMA contraction
without `-march`, so results are **bit-identical** — unlike `-march=native`. Measured on the
434-instance set (300 s, one thread, 2026-11-19): building without it costs 2.0 % of total time
at default settings and 2.5 % under the literature preset, and every instance solved in both
builds has the same node and LP iteration counts. Clang accepts it as a no-op.

## 5. MPS reading — `third_party/highs/highs/io/HMpsFF.cpp`, `third_party/highs/highs/util/stringutil.cpp`

Free-format MPS parsing, unrelated to bilevel except that large instances made it visible:

- Scan for a word and its end position **once** rather than twice.
- Reject words that cannot be section keywords cheaply, before the full keyword comparison
  sequence in `checkFirstWord`.
- Look up each row name of the COLUMNS section **once**.
- Read the clock every 1024 lines rather than per line — reading it costs more than parsing a
  line. The time limit can be overrun by the time to read 1024 lines, which for the largest
  files seen so far is under a millisecond.
- A character-membership table for whitespace scanning (`stringutil.cpp`).

---

## Auditing this layer

The LP solver itself is audited through [untuned_lp_side.md](untuned_lp_side.md). The
surfaces here, in rough order of risk:

| Change | Risk | Argument for result-preservation |
|---|---|---|
| Debug-check gate (§2) | Low | Skips a check (and pristine's error exit when it fails); a solve whose check passes is unchanged |
| `-fno-semantic-interposition` (§4) | Low | Inlining only; bit-identical measured |
| MPS reader (§5) | Low | Parsing only; no numerical path |
| Work counters (§1) | None for the LP | Counted only; the MIP's deterministic budgets read them |

The LP agreement tests `beers_untuned_lp_agreement_{run,optimizelp}` compare the in-tree LP
solver with pristine 1.15.1 on a sequence of LP solves (CI configures with
`BEERS_PRISTINE_LP_REFERENCE=ON`). No automated check compares the fork's MIP solver with
upstream HiGHS on a non-bilevel MIP benchmark — see "Before this is published" in
[`../../UPSTREAM_DIFF.md`](../../UPSTREAM_DIFF.md), item 7.

## Related

- [`untuned_lp_side.md`](untuned_lp_side.md) — the in-tree LP solver against pristine 1.15.1.
- [`node_lp_fast_lanes.md`](internal/node_lp_fast_lanes.md) — record of removed code: the original
  narratives for the fast lane, DSE weights, and frozen randvecs.
- [`determinism.md`](determinism.md) — the tick unit, and why wall-clock budgets are irreproducible.
- [`dense_kernel.md`](internal/dense_kernel.md) — a dense-resolve experiment that was measured and
  **removed**; `HEkkDenseResolve.cpp` no longer exists.
- [`lambda_cleanup.md`](lambda_cleanup.md) — the MIP-side answer to dual degeneracy.
