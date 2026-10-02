# Brief: move λ presolve into HPresolve, and the model into one phase

## Target

Two concerns are currently interleaved in the front end, and the split is
historical rather than designed:

* **model content** — the dual block, the dual zero-pins, the complementarity
  pairs and the SD template — is partly built in `build_model()` and partly in
  `configure_cuts()`;
* **presolve** — the λ/µ bound minting (C3, the closed form) — runs in the
  front end, on raw boxes, even though the solver's own presolve runs
  afterwards on tighter ones and is already complementarity-aware.

The target state:

1. **The reformulation model owns model content, in one phase.**
   `build_model()` ends with: HPR rows → dual block → dual zero-pins → pair
   registration → SD template install. Nothing model-shaped is created after
   it.
2. **HPresolve owns λ bound minting and pin discovery.** C3's stationarity
   FBBT and the closed-form λ bounds move there and run on presolved boxes.
   Pairs decided by those commits are retired through the path that already
   exists for `complementarityBoundTighten`'s own `λ := 0` commits.
3. **The root owns SD row construction** (it already does). Links whose λ box
   is live-`[0,0]` are pruned there instead of at template-install time.
4. **The heuristics get the tighter bounds** through a back-map from presolved
   space into the original-space KKT model, intersected into the wholesale
   bound copy they already perform.

Item 4 is the prerequisite for 2 being a strict improvement rather than a
trade: without it, bounds minted in presolved space never reach PADM or
greedy, and the heuristics get *looser* duals than today.

## Why each piece is believed safe

Recorded because each one was the objection that had to be cleared, and the
next reader will raise them again in the same order.

* **Pairs must be registered before presolve** — not negotiable, and not what
  this brief changes. Complementarity is a statement about where *zero* is;
  presolve's shifting transforms relocate it (`HighsPostsolveStack`'s
  `origColZeroSetChanged_`: any annotation depending on a column's zero set
  "must drop the annotation when this is set"). Registration is also what
  arms the `colComplMember` / `rowComplMember` guards and disables dual
  reductions, and it is what the whole complementarity-presolve layer operates
  on. Register conservatively, let presolve prune — the existing contract.
* **The SD template may be installed before the pins exist.** The template is
  a recipe plus boxes; the root intersects its stored intervals with the live
  presolved boxes, and a pinned λ is trivially-finite `[0,0]`, hence trivially
  covered. Carrying a link whose λ is provably 0 costs remap work per presolve
  round and a corner box per root rebuild — work, not validity. Pruning moves
  to `deriveSdBlockAndCorners`, which already reads the live boxes. NOTE the
  distinction `sd_row_contributes_nothing()`'s comment draws: dropping a term
  that is *identically zero* is not the forbidden term drop (that rule is
  about terms we cannot *estimate*).
* **Pair retirement needs no new machinery.** `releaseResolvedComplementarity-`
  `Pairs` / `dropResolvedComplementarityPairs` are live today, driven by
  `complementarityBoundTighten`. A λ ub minted in HPresolve lands after
  registration, so the pair exists and is retired rather than never created:
  the same Δk through a different accounting line.
* **Bound classes do not block the heuristics.** Every source in play retains
  an *optimum* (the most aggressive, the capacity/SD-exact `M_v`, is
  explicitly optimality-valid, not globally valid), and PADM's output is a
  candidate `addIncumbent` re-certifies. A bound that retains an optimum
  retains one for the alternation too; the split into two blocks is a solution
  method, not a change of feasible set. Tightening here is measured as
  *helping*: the wholesale copy took `OR30x250-0.25_9.dat-0` from 7 injection
  pin violations to 0 and eliminated its repair LPs. The standing caveat in
  `heuristics.md` — do not reuse this copy where duals must be valid at every
  KKT point — binds propagation and cut derivation, not a certified heuristic.

## What must NOT move

* **C1.d (`apply_dominated`) stays in the reformulation model.** Its
  certificate is a dual shift, `λ_r' = λ_r ± µ_j/a`, over *follower-LP
  structure*: a singleton follower row as witness, that witness's λ free, the
  leader box. Running it late means re-deriving the certificate against a
  transformed follower system — soundness surface, not plumbing. Running it
  early inside HPresolve gains nothing: the boxes there are the same raw boxes
  it already sees. It also carries the stand-down against the capacity-bound
  provider (two independent "some optimal dual …" claims must not compose).
* **`apply_dual_side`'s zero pins stay** (they are model content: they decide
  which pairs exist at all). Folding them into `ModelBuilder::dual_lower_level`
  so the columns are *created* pinned is optional cleanup, not required here.

## Where things are

* `highs/bilevel/core/kkt_reformulation.cpp` — `build_model()` (~168),
  `presolve_reformulation_model()` and `mint_lambda_bounds()` (~51/96, the
  phase to be split), `setup_sd_aggregate_root_template()` (~1200),
  `first_uncovered_sd_link()` (~1328), `prepare_sd_corners()` (~1661).
* `highs/bilevel/core/solver.cpp` — `setup_model` calls
  `add_complementarity_pairs()` (~104); `configure_cuts` (~182) currently
  owns `prepare_sd_corners` / the gate / the template install (~210–233).
* `highs/bilevel/core/ll_presolve.cpp` — `apply_dual_side` (~71),
  `lambda_fbbt_commit`, `apply_dominated`.
* `highs/presolve/HPresolve.cpp` — the `compl*` routines, the
  `releaseResolvedComplementarityPairs` / `drop…` retirement path.
* `highs/presolve/HighsPostsolveStack.{h,cpp}` — the affine map, the
  three-pass column-expression composition, `origColTransformed` /
  `origColZeroSetChanged_`.
* `highs/mip/HighsSdRootAggregate.cpp` — `deriveSdBlockAndCorners`, the
  presolved-space coverage gate (~276–306) and the live-box intersection
  (`intersectBox`, ~255/262).
* `highs/mip/HighsMipSolverData.cpp` — `remapSdTemplate` (~7419),
  `finalizeRootModel`.
* `highs/bilevel/core/kkt_heuristics.cpp` / `heur_manager.cpp` — the
  wholesale bound copy at PADM-build time (the dual-space alignment).
* Dual-block layout: `InstanceData::num_ll_duals() / lb_dual_pos() /
  ub_dual_pos()` — use these, never hand-rolled offset arithmetic.

Establish current behaviour yourself rather than trusting this list.

## Suggested order

Each step is separately measurable; do not bundle them.

0. **Measure first, decide second.** Add a counter comparing the presolved
   λ/µ column boxes against the committed original-space ones (count of
   columns where presolve is strictly tighter, and by how much). No behaviour
   change. If presolve finds essentially nothing beyond C3 and the closed
   form, steps 2 and 4 are correct but pointless, and the brief reduces to
   steps 1 and 3 — say so and stop.
1. **Consolidate model content** (pure refactor, zero behaviour change):
   move `prepare_sd_corners` + the template install out of `configure_cuts`
   into the tail of `build_model()`, after the pins; fold
   `add_complementarity_pairs()` in as its closing step. Expect bit-identical
   runs; any difference is a bug in the move.
2. **Delete the build-time coverage gate** (`first_uncovered_sd_link`), always
   install the template, and let the presolved-space gate decide. The
   build-time gate is a one-way veto evaluated on *looser* boxes: it can only
   suppress a block the root would have accepted, and coverage is a
   conjunction, so one wrongly-vetoed link discards every link. Move
   `sd_row_contributes_nothing()`'s pruning to the root. Expect block
   coverage to go up on some instances; verify every objective.
3. **Move C3 + the closed form into HPresolve**, keeping the original-space
   commit as well until step 4 lands (belt and braces: the bounds are
   intersections, so committing in both places cannot loosen anything).
4. **Build the back-map** and extend the heuristics' bound copy with
   presolved-space bounds, intersection-only. Then, and only then, remove the
   original-space mint if step 0 showed it is redundant.

## Constraints

* **Soundness.** A dual bound that retains only *some* optimum must not reach
  a consumer that needs validity at every KKT point. If you add a bound
  source or a new copy path, state its validity class in the code at the
  point of commit.
* **Determinism.** No wall-clock quantity may enter any decision
  (`HBS_DETERMINISTIC` is default on; budgets are tick-denominated).
* **No objective changes** in steps 1 and 3. Step 2 may change dual bounds and
  node counts; it must not change any optimum. Treat any objective difference
  as stop-and-report, not a rounding detail.
* **Δk is the currency.** Report pairs registered and pairs retired, not just
  rows and columns removed. A step that moves a reduction from
  "never registered" to "registered then retired" must show the same final
  pair count.
* **These must still solve**: `mushroom-best_0_100`, `neos-476283_50_50` (the
  one instance whose SD block flips on the coverage rule), `lotsize_0_100`,
  plus the six known-good objectives the ctest suite pins.

## Setup

Branch off `bilevel`. Build from a clean worktree — the main working tree
carries uncommitted doc edits.

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j8
ctest --test-dir build -R hbs          # 64 tests, all must pass
```

Pin the binary before measuring. Copying `libhighs.so*` next to the
executable does **not** pin it — `DT_RUNPATH` still points at the build tree.
Use a wrapper exporting `LD_LIBRARY_PATH` and verify:

```
LD_LIBRARY_PATH=$PIN ldd $PIN/highs-bilevel | grep highs   # must show $PIN
```

Benchmarks live in the sibling repo `bilevel-benchmarks`, with instances in
`bobilib/curated-test-set` — neither is present on every machine this repo is
checked out on, so locate them before planning a measurement:

```
./run_benchmark.py <name> --solver $PIN/hb \
  --instances ~/repositories/bobilib/curated-test-set \
  --time-limit 300 --jobs 3 --solver-threads 1
./compare_runs.py --shift 1  base=<baseline> new=<name>
./compare_runs.py --shift 10 base=<baseline> new=<name>
```

Report solved counts, geomean and shifted geomean at both shifts, and the
objective checks. `pgrep -f "run_benchmark.py NAME"` inside a wait loop
matches the wait loop's own command line — write `NAM[E]`.

## Scope

Structural only, plus the one new capability in step 4. Do not retune C3's
fixpoint caps, the closed form's applicability flags, SD facet selection, or
the heuristics' budgets as part of this. Do not touch C1.d. Do not attempt
the removal of the statically-dead template channels (`col_links`,
`pair_links`, `base_row`/`expr_row` and the row-carried mode) here — it is a
real cleanup, but it is a separate, purely mechanical one.

## Reading

* `architecture_flow.html` — the solver flow; the extension overlay carries
  the items this brief formalises.
* `ll_presolve_spec.md` — C1.a–C1.e, C3, the regime rule, and the C1.d
  dual-shift certificate in full.
* `lambda_bound_tightening.md` — every λ-bound source, its validity class and
  its one-off/refreshable status.
* `heuristics.md` — the dual-space alignment section: why the wholesale bound
  copy exists, what replaying the pins fails to cover, and the `M_v`
  soundness-scope caveat.
* `sd_architecture.md` — why SD derivation is post-presolve and delivery is
  permanent model rows; the open fronts this brief's step 2 touches.
* `presolve_raw_index_contract.md` — **read before touching `HPresolve.cpp`**:
  how each annotation channel survives presolve.
