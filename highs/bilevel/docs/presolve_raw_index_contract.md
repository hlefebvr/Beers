# The raw-index / presolve-off contract, and how to remove it

Standalone handoff. Everything needed to pick this up cold is here; no
prior conversation required.

## The problem in one paragraph

Several bilevel features publish **raw column indices** onto the solved
model and then rely on a single `if (...) { presolve=off; restarts=off; }`
branch in `KktReformulation::run_mip()` to keep those indices meaningful.
Presolve permutes and removes columns, so an index published against the
original model addresses a *different* column in the presolved one. The
failure is **silent**: the index is still in range, the row still looks
plausible, and the solver reports a wrong "proven optimal" rather than
crashing. The invariant lives in prose and one if-statement, not in a type
or an assertion, so any new publisher — or any new option path — can break
it again.

## Current state

| publisher | flag | remapped? | presolve | consumer-side guard |
|---|---|---|---|---|
| `sd_capbound` | `HBS_SD_CAPBOUND_LAZY` | **yes** — `HighsMipSolverData::remapCapBoundLinks()` | **ON** | `published_num_col` width check + `submip` refusal |
| `product_triples_` | `HBS_PRODUCT_PROP` / auto-SD mode 3 | no | forced OFF | **none** |
| `sd_template_` legacy column-list | `HBS_LAZY_SD=5` | no (the mapped/row-carried variants *are* handled) | forced OFF | partial (`num_col` equality inside the separator) |

The capacity bound was fixed first and is the working template. The other
two are untouched and **unaudited**.

## Why it is worth finishing

Turning presolve back on for the capacity bound was not merely a tax
saving: on the 24 `rndgraph-50/80` inter-fire stems it went from 23/24 to
**24/24 proven optimal at 60s**, closing the last open instance. There is no
reason to assume the other two publishers pay a smaller tax; nobody has
measured them.

Finishing it also lets the whole `presolve=off` branch be **deleted**,
which is the actual fix. Today's state is a band-aid (see "What is already
fixed" below).

## The recipe, as used for `sd_capbound`

Reference commit: `05ef5b30e` ("remap the capacity-bound links through
presolve"). Read it first — it is the smallest complete example.

1. **Publish into `HighsLp::bilevel_`**, not as a loose `HighsLp` field.
   See `highs/bilevel/docs/` and the comment block above
   `HighsBilevelAnnotations` in `highs/lp_data/HighsLp.h`: that struct is the
   intended home for all bilevel side-data, and migrating the loose fields
   into it is a separate, deliberately incremental refactor (~235 references
   across 25 files, one field per commit). The two remaining publishers are
   exactly the fields that still need migrating, so **the migration and this
   cleanup are the same work from two directions**.

2. **Write a remap** next to `remapCapBoundLinks()` in
   `highs/mip/HighsMipSolverData.cpp`, and call it from `runMipPresolve()`
   beside `remapSdTemplate()`. That single call site covers the root
   presolve, every restart, and the presolve-only path.
   * Map **always from `orig_model_`**, never from `presolvedModel`.
     `postSolveStack` is cumulative and initialised exactly once in `init()`;
     after a restart `presolvedModel` holds the *previous* round's indices,
     so re-mapping those composes the map twice.
   * Start with the **identity-only** mapping —
     `postSolveStack.getOrigColsIndex()` for the inverse, plus
     `postSolveStack.origColTransformed(oc)` to reject anything presolve
     substituted, aggregated, complemented, or merged as a duplicate
     (it flags *both* members of a duplicate merge). Copy `seedCutPool()`'s
     pattern in the same file.
   * Only escalate to affine forms via
     `postSolveStack.buildAffinePrimalMap()` if the identity-survival rate is
     poor. For the capacity bound it was 76/77, so the escalation was never
     needed. **Instrument the survival rate before writing the harder
     version.**

3. **Decide whether dropping one item is sound.** For the capacity bound it
   is: each link independently strengthens a McCormick row that stays
   installed with its globally valid `M_reach`, so a dropped link merely
   leaves that node weaker. For `sd_template_` this is **false** — its
   channels partition a single summed identity, so losing one term
   invalidates the whole inequality (see the comment in `remapSdTemplate`).
   Establish which case you are in *before* designing the fallback.

4. **Guard on the consuming side.** Do not range-check; refuse.
   * `mipsolver.submip` — a sub-MIP is a different model and its incumbent
     is a *local* bound.
   * A `published_num_col` stamp compared against the model being read.
   * **Do NOT use `model_ != orig_model_` as the guard.**
     `HPresolve::okSetInput` repoints `model_` at `presolvedModel`
     *unconditionally* (HPresolve.cpp:299), even for a no-op presolve, so that
     test rejects every run and silently disables the feature. This cost real
     debugging time.

5. **Validate with a mutation test.** A remap bug is silent, so a passing run
   proves nothing unless a deliberately-wrong bound provably *fails*.
   `HBS_SD_CAPBOUND_MUT=<scale>` does this for the capacity bound. Calibrate
   it: at 0.9 the corpus still agreed (the deployed bound has slack), and it
   only bit at 0.7 and 0.5. Find the scale that actually breaks things, then
   assert that it does.

## What is already fixed (do not redo)

Commit `1dbcac2b3` closed the immediate exposure:
* `run_mip()` forced `presolve=off` *before* parsing `HBS_HIGHS_OPTS`, so
  `HBS_HIGHS_OPTS="presolve=on"` silently re-enabled presolve with raw
  indices live. The forced settings are now re-asserted *after* the
  experiment hook, behind a `presolve_forced_off_` flag.
* `HighsLpRelaxation::loadModel()` copies `*mipsolver.model_` wholesale and
  cleared only `integrality_` and the complementarity pairs, so `bilevel_`
  leaked into sub-MIPs and into `presolvedModel` at restart. It now clears
  `bilevel_` too.
* Neither `HighsLp::clear()` nor `Highs::clearComplementarityData()` cleared
  `bilevel_`, though both already reset `sd_template_` beside it. Both fixed.

These are symptom fixes. The cause — an invariant enforced by one
if-statement — is what this document is about.

## Soundness note (settled, do not re-litigate)

Composing an optimality-valid bound with presolve's optimality-valid dual
reductions **is** sound. Both preserve the optimal *value*, and they apply
sequentially: the bound goes on first, then presolve reasons about the
already-bounded model as a plain MIP. The reversed (lazy) order holds too —
a cut that removes only points with `phi(y) > Z` cannot touch an optimum,
since every optimum has `phi = OPT <= Z`. The real preconditions are that
`Z` is a valid **global** upper bound (a sub-MIP's local incumbent is not)
and that the mapping is correct. This was briefly treated as a blocking
concern; it is not.

## Suggested order

1. `product_triples_` — live consumer, no remap, no guard. Highest value.
2. `sd_template_` legacy column-list path — but **check whether it is dead
   code first**. `highs/bilevel/docs/` notes a suspicion that it is
   removable; deleting it beats remapping it, and the mapped and row-carried
   variants already survive presolve.
3. Once both are handled, delete the `presolve=off` / `mip_allow_restart=false`
   branch in `run_mip()` and the `presolve_forced_off_` flag with it.

## Where to look

* `highs/bilevel/core/kkt_reformulation.hpp` — `run_mip()` (the branch),
  `publish_capbound_links()` (a publisher done right).
* `highs/mip/HighsMipSolverData.cpp` — `remapCapBoundLinks()`,
  `remapSdTemplate()`, `remapComplementarityPairs()`, `seedCutPool()`,
  and the `runMipPresolve()` call site.
* `highs/presolve/HighsPostsolveStack.h` — `getOrigColsIndex()`,
  `origColTransformed()`, `buildAffinePrimalMap()`.
* `highs/mip/HighsSdCapBoundCuts.cpp` — consumer-side guards.
* `highs/lp_data/HighsLp.h` — `HighsBilevelAnnotations` and its index-space
  contract comment.
