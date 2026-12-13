# The raw-index / presolve-off contract

> HISTORICAL NOTE (2026-09): the `bilevel_.product` channel and everything
> that consumed it (`remapProductTriples`, `propagateProductTriples`,
> `HighsProductMcCormickCuts`, the `beers_remap_live_product` mutation oracle)
> was DELETED with the model-resident z machinery. The contract itself, and
> the lessons below, still govern every surviving publisher.

Standalone record. Everything needed to pick this up cold is here; no prior
conversation required.

**STATUS: CLOSED.** Every bilevel publisher is remapped through presolve, every
consumer refuses on a column-space mismatch, and the `presolve=off` /
`mip_allow_restart=false` branch in `KktReformulation::run_mip()` is gone along
with the `presolve_forced_off_` flag. What remains below is the contract new
publishers must meet, plus the audit record for the two that closed it.

## The problem this solved

Several bilevel features published **raw column indices** onto the solved model
and then relied on a single `if (...) { presolve=off; restarts=off; }` branch in
`run_mip()` to keep those indices meaningful. Presolve permutes and removes
columns, so an index published against the original model addresses a
*different* column in the presolved one. The failure is **silent**: the index is
still in range, the row still looks plausible, and the solver reports a wrong
"proven optimal" rather than crashing. The invariant lived in prose and one
if-statement, not in a type or an assertion, so any new publisher — or any new
option path — could break it again.

## Final state

| publisher | flag | remap | presolve | consumer-side guard |
|---|---|---|---|---|
| `bilevel_.sd_capbound` | `bilevel_sd_capacity_bounds` | `HighsMipSolverData::remapCapBoundLinks()` | **ON** | `published_num_col` width check + `submip` refusal |
| `bilevel_.product` (deleted) | the product propagator switch / auto-SD mode 3 | `HighsMipSolverData::remapProductTriples()` | **ON** | `published_num_col` width check (both consumers) |
| `bilevel_.sd_template` mapped column-list | `setup_sd_aggregate_root_template` (`-R`, the only producer since 2026-09) | `remapSdTemplate()` affine transform | **ON** | reads the solving model only |
| ~~`bilevel_.sd_template` row-carried~~ | ~~lazy-SD mode 3~~ | was maintained inside presolve (protected carrier rows) | **DELETED** | producer deleted 2026-09, the channel itself 2026-10: `base_row`, `base_shift`, `expr_row`, the carrier protection, the in-place remap, the scale exemption and `sdCarrierShift` are gone |

The legacy `sd_template` column-list mode (lazy-SD mode 5) is **deleted**, not
remapped — see the audit below.

## The contract for new publishers

1. **Publish into `HighsLp::bilevel_`**, not as a loose `HighsLp` field. See the
   comment block above `BilevelAnnotations` in `beers/forked/lp_data/HighsLp.h`.
   The migration is complete: the pairs, the row pairs and the SD template sit
   there as `bilevel_.pairs`, `bilevel_.row_pairs` and `bilevel_.sd_template`
   (history at the end of this file).

   Publishing into `bilevel_` also buys the sub-MIP fix for free:
   `HighsLpRelaxation::loadModel()` clears `bilevel_` wholesale, so annotations
   cannot ride into a sub-MIP — whose incumbent is only a *local* bound — or
   into `presolvedModel` at a restart.

2. **Write a remap** next to `remapCapBoundLinks()` /
   `remapProductTriples()` in `beers/forked/mip/HighsMipSolverData.cpp`, and call it
   from `runMipPresolve()`. That single call site covers the root presolve,
   every restart, and the presolve-only path.
   * Map **always from `orig_model_`**, never from `presolvedModel`.
     `postSolveStack` is cumulative and initialised exactly once in `init()`;
     after a restart `presolvedModel` holds the *previous* round's indices, so
     re-mapping those composes the map twice.
   * Start with the **identity-only** mapping —
     `postSolveStack.getOrigColsIndex()` for the inverse, plus
     `postSolveStack.origColTransformed(oc)` to reject anything presolve
     substituted, aggregated, complemented, or merged as a duplicate (it flags
     *both* members of a duplicate merge). Copy `seedCutPool()`'s pattern.
   * Only escalate to affine forms via `postSolveStack.buildAffinePrimalMap()`
     if the identity-survival rate is poor. **Instrument the survival rate
     before writing the harder version.** It has never yet been necessary:
     76/77 for the capacity bound, 25/25 for the product links.
   * **Enforce the round trip, do not assert it.** Release builds are
     `-DNDEBUG`, so an `assert` is compiled out of exactly the builds that run
     the benchmarks — it could never catch the bug it was written for. Both
     `remapProductTriples()` and `remapCapBoundLinks()` now check
     `orig_col[pc] == oc` inline and DROP on mismatch, which they can afford
     because dropping is sound for both.

   * **Copy the struct, then overwrite only the index-bearing fields.**
     Naming the carried-over fields one by one is how `remapCapBoundLinks()`
     silently lost `obj_ratio` when that field was added later: the remap kept
     compiling, and the omission surfaced only as a wrong bound (see the audit
     record). `dst = src; dst.<indexfield>.clear();` makes a newly added field
     carry by default, so forgetting one stops being expressible.

     `remapSdTemplate()` deliberately does NOT use this idiom, and the
     asymmetry is the point: it carries index-bearing data in
     `base_index`/`base_value` and `links`, which are conditionally dropped
     when their transform fails. Copying first would
     leave ORIGINAL-space data in place on the failure path — trading a
     missing-scalar bug for a stale-index bug, which is strictly worse. Use
     copy-then-overwrite only where the index-bearing fields are few and
     unconditionally rebuilt.

3. **Decide whether dropping one item is sound**, *before* designing the
   fallback. It is for the capacity bound (each link independently strengthens a
   McCormick row that stays installed with its globally valid `M_reach`) and for
   the product links (each triple only ever tightens `z`, which otherwise keeps
   its weaker static bounds). It is **false** for `bilevel_.sd_template`, whose channels
   partition a single summed identity, so losing one term invalidates the whole
   inequality.

   For product links the identity-only restriction is not a shortcut but a
   necessity: a triple asserts the **nonlinear** identity `z = u * (a'x)`, which
   only a pure column renaming preserves. No affine escalation is possible even
   in principle.

4. **Guard on the consuming side. Do not range-check; refuse.**
   * A `published_num_col` stamp compared against the model being read.
   * `mipsolver.submip` where the feature depends on a global bound.
   * **Do NOT use `model_ != orig_model_` as the guard.**
     `HPresolve::okSetInput` repoints `model_` at `presolvedModel`
     *unconditionally* (HPresolve.cpp:299), even for a no-op presolve, so that
     test rejects every run and silently disables the feature. Both product-link
     consumers used exactly this and were therefore fail-safe but dead under
     presolve; that is why the doc's original table recorded "no guard".

5. **Validate with a mutation test — and calibrate it.** A remap bug is silent,
   so a passing run proves nothing unless a deliberately-wrong map provably
   changes behaviour. Read the calibration notes below before trusting a green
   corpus: a mutation that does not bite proves nothing at all.

## Audit record

### `product_triples_` → `bilevel_.product`

The original table said "no consumer-side guard". That was **wrong**: both
consumers (`HighsDomain::propagateProductTriples` and
`HighsProductMcCormickCuts::separateLpSolution`) guarded with
`model_ != orig_model_`. That guard is over-conservative rather than unsound —
it refuses every presolved model — so the feature was fail-safe, not
wrong-answer-prone. The real hole was elsewhere: `loadModel()` cleared
`complementarity_pairs_`, `complementarity_row_pairs_` and `bilevel_` but **not**
`product_triples_`, so the triples rode into sub-MIPs, where `model_ ==
orig_model_` holds again and the guard re-opens. Not exploitable in practice (a
sub-MIP is a bound-tightened copy in the same column space), but a landmine.
Migrating the field into `bilevel_` closed it via the existing clear.

Measured, `2AP05` family, `-r lp-lp -R`, product propagation on:
* **25/25 triples survive** the identity-only remap, on every instance tried.
* Restarts now work: `2AP05-2` shows `gen 2`, a second presolve round
  re-deriving the map from `orig_model_` — previously unreachable.
* The feature is live under presolve, not silently disabled: 39870 nodes with
  product propagation and product cuts on vs 54074 with both off
  (`2AP05-1`).

### Mutation-test calibration (read this before trusting a green corpus)

The index mutation (a shift, set through an environment variable of the
deleted code) rotated every mapped index; the z-only mutation rotated only
`z_col`, so a *correct* interval
product for `u*(a'x)` gets clamped onto the *wrong* column. Both are applied
**after** the round-trip check, or the check would simply drop them.

Both mutations demonstrably **bite** — node counts swing widely
(`2AP05-1`: ref 39870; MUT 49744 / 54496 / 38364; MUT_Z 26564 / 44909 / 53000),
and MUT=7 degrades to almost exactly the propagator-off count, i.e. a fully
scrambled map is worth nothing. So the map is definitely being read.

But **neither mutation ever produced a wrong answer** — 14/14 `2AP05` and 7/7
under the sharp z-only variant, all proven optimal at the identical objective.
This is structural, not luck: the `z` columns are contiguous
(`first_aux_var_idx_ + p`) and structurally interchangeable, so a rotated clamp
lands on a near-identical valid range. **The corpus is a weak soundness oracle
for this feature.** The load-bearing protection is the inline round-trip check
plus the `published_num_col` stamp, not the benchmark sweep.

One trap worth recording: a sweep over `general*` initially showed two apparent
mismatches where the mutated run reported a *better* "proven optimal" than the
reference. Both were false alarms — the reference had merely **timed out** with a
worse incumbent, and the plain default solver proves optimality at exactly the
mutated values (84.6206428248, 524.806826689). Always compare against a *proven*
optimum, never against a timed-out incumbent.

Contrast the capacity bound, where `BEERS_SD_CAPBOUND_MUT=<scale>` *did* yield
wrong optima, but only once calibrated: at 0.9 the corpus still agreed (the
deployed bound carries real slack), and it only bit at 0.7 and 0.5.

### Legacy `sd_template_` column-list (lazy-SD mode 5) — deleted, not remapped

Audited first, per the original suggestion to check for dead code. It was
effectively dead: `setup_lazy_sd_projected`'s `!row_carried` branch builds the
**same** template for mode 1 and mode 4, and the only difference was
`t.presolve_transform = sd_mode == 4`. Mode 5 was therefore "the default with
the remap switched off, and presolve and restarts disabled for the whole solve"
— the A/B baseline that justified writing `remapSdTemplate`, never a
configuration worth shipping. Deleted, along with `sd_template_legacy_installed_`.
The `presolve_transform` flag, which every template set from then on, was
removed later: every template is remapped.

Its consumer-side fallback in `HighsSdProjectedCuts` went with it, and that was
the genuinely unsound half: it read the template from `orig_model_` whenever the
solving model's copy was empty, admitted by a `num_col` **equality** check. Equal
width does not imply an identity mapping — presolve can complement or rescale a
column in place — so that path could read unrelated columns. It also meant a
template *dropped* by `remapSdTemplate` silently fell back to raw indices instead
of separating nothing. The separator now reads the solving model only.

Verified: lazy-SD mode 5 then produced results identical to the default
(`normalClique40-90-8`: 24 nodes both, vs 18 for the still-distinct mode 3), and
the mapped path is healthy (`normalClique50-70-3`: 857 links kept, USABLE under
presolve, 3 root cuts, 0 invalid).

## Soundness note (settled, do not re-litigate)

Composing an optimality-valid bound with presolve's optimality-valid dual
reductions **is** sound. Both preserve the optimal *value*, and they apply
sequentially: the bound goes on first, then presolve reasons about the
already-bounded model as a plain MIP. The reversed (lazy) order holds too — a cut
that removes only points with `phi(y) > Z` cannot touch an optimum, since every
optimum has `phi = OPT <= Z`. The real preconditions are that `Z` is a valid
**global** upper bound (a sub-MIP's local incumbent is not) and that the mapping
is correct. This was briefly treated as a blocking concern; it is not.

## Earlier symptom fixes (do not redo)

Commit `1dbcac2b3` closed the immediate exposure while the branch still existed:
* `run_mip()` forced `presolve=off` *before* parsing the environment's HiGHS
  option string (a route removed 2026-09-11), so `presolve=on` there silently
  re-enabled presolve with raw indices live. Moot now — nothing forces presolve off, and nothing is re-asserted after
  the experiment hook.
* `HighsLpRelaxation::loadModel()` copies `*mipsolver.model_` wholesale and
  cleared only `integrality_` and the complementarity pairs, so `bilevel_` leaked
  into sub-MIPs and into `presolvedModel` at restart. It now clears `bilevel_`
  too — which is what makes `bilevel_` the safe home for new annotations.
* `HighsLp::clear()` did not clear `bilevel_`. Fixed.

## Where to look

* `beers/core/kkt_reformulation.h` — `run_mip()` (the branch is gone),
  `publish_capbound_links()`, `register_product_triples()`.
* `beers/forked/mip/HighsMipSolverData.cpp` — `remapCapBoundLinks()`,
  `remapProductTriples()`, `remapSdTemplate()`, `remapComplementarityPairs()`,
  `seedCutPool()`, and the `runMipPresolve()` call site.
* `beers/forked/presolve/HighsPostsolveStack.h` — `getOrigColsIndex()`,
  `origColTransformed()`, `buildAffinePrimalMap()`.
* `beers/mip/SdCapBoundCuts.cpp`, `highs/mip/HighsProductMcCormickCuts.cpp`,
  `beers/forked/mip/HighsDomain.cpp` — consumer-side guards.
* `beers/forked/lp_data/HighsLp.h` — `BilevelAnnotations` and its index-space
  contract comment.

---

# Migrated from source comments (2026-08-14)

# presolve_raw_index_contract narrative moved from core lp_data source comments

## Bilevel annotations struct: migration history (from beers/forked/lp_data/HighsLp.h, BilevelAnnotations)

The migration into the bilevel annotations struct is COMPLETE.
complementarity_pairs_, complementarity_row_pairs_, product_triples_ and
sd_template_ all used to sit loose on HighsLp, accreted one field per feature
-- each with its own index-space contract, its own (or missing) presolve-remap
story, and its own set of places needing to be kept in sync.  That divergence
is exactly what produced the silent bugs the struct exists to prevent: a
scalar a remap forgot to copy, and annotations riding into a sub-MIP because
one clear site listed three names out of four.  They are now `pairs`,
`row_pairs`, `product` and `sd_template`.

## product mapped_generation: why the diagnostic field exists (from beers/forked/lp_data/HighsLp.h, HighsProductTripleData)

Unlike sd_capbound's identically-named field, no consumer gates on the product
links' mapped_generation, because neither product-link consumer caches
anything across rounds that a stale generation could misalign.  It earns its
place by making restart behaviour observable in the debug log (a second round
reports gen 2), which is how the restart path was verified at all.  It is not
a guard: published_num_col is the guard.
# Presolve / raw-index contract — notes on the MIP-layer code

## Why loadModel clears bilevel annotations, and the SD-template measurement (from HighsLpRelaxation.cpp, loadModel)

Bilevel annotations are indexed against the model that published them. The
loadModel copy feeds sub-MIPs and the restart presolve, whose column spaces
differ, so carrying them over would let a consumer address unrelated
columns. They are dropped with the pairs; the root solve re-derives the
presolved-space copies from orig_model_ in runMipPresolve, and a sub-MIP
must not use them at all (its incumbent is only a LOCAL bound).

This includes the SD template. It DID ride into sub-MIPs before it moved
into bilevel_ (as a loose HighsLp field nothing here cleared), so that was
preserved through the migration rather than dropped silently -- and then
measured. No path was found on which the template and sub-MIPs coexist:

* A template exists only on the lazy-SD path, which registers
  complementarity pairs -- and complementarityPresent() disables EVERY
  primal heuristic wholesale (HighsPrimalHeuristics.cpp), which is where
  sub-MIPs come from. Measured: max sub-MIP depth 0, and 0 sub-MIP separator
  calls across clique / xuLarge / general / 2AP05.
* Sub-MIPs do run on a model with the exact strong-duality rows (the stock
  heuristics run next to the pairs there) -- but the exact rows replace the
  root block, so no template is installed on such a model (solver.cpp: the
  template setup is skipped when `problem_.sd_exact_rows_present()`). A
  sub-MIP of such a model also runs without the generic separators
  (`genericSeparation` in HighsSeparation.cpp).

This is MEASURED, not proved. Leg (b) is structural, but leg (a) leans on
the pairs staying registered, and presolve DOES release pairs
(remapComplementarityPairs drops a pair whose side did not survive -- on
OR30x100-0.75_4.dat-0, 100 of 200 column pairs are released). If every
column AND row pair were ever released while a template was installed,
complementarityPresent() would go false, heuristics would switch on, and
sub-MIPs would appear. Not observed -- that instance still keeps 100 column
and 100 row pairs -- but not excluded either.

Clearing is the safe direction if that ever happens: a sub-MIP that does not
separate SD cuts is weaker, never wrong. And the submip_calls / submip_cuts
counters added alongside make the case detectable rather than silent, which
is why they stay.

## The obj_ratio omission (from HighsMipSolverData.cpp, remapCapBoundLinks)

remapCapBoundLinks originally named the carried fields one by one, which
silently dropped obj_ratio when that field was added later: the remap kept
compiling and the omission only showed up as a wrong bound. The separator
then divided the incumbent by a defaulted 1.0 (Z = leader_obj / ratio).
Since the zero-sum certificate admits any ratio > 0, a ratio below 1 made Z
too small, M' tighter than justified, and could remove the optimum. The
copy-then-overwrite idiom (full copy, then clear-and-rebuild every
index-bearing field) makes a newly added field carry by default, so
forgetting one is not expressible. remapProductTriples adopted the same
idiom; remapSdTemplate deliberately does NOT (it carries several
conditionally-dropped index-bearing fields, where a stale-index bug is worse
than a missing-scalar bug -- see the NOTE at the mapped-template branch).
