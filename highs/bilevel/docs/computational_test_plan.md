# Computational test plan

Running list of configurations we want measured, and why. One bullet per
configuration; add to it rather than rewriting.

Methodology notes that apply to every entry are at the bottom -- they are there
because ignoring them has already produced several false conclusions.

## Configurations to test

* **Product-link propagation: ON vs OFF** (OBSOLETE 2026-09: the product
  machinery was deleted with the model-resident z columns; kept for the
  record.)
  (`HBS_PRODUCT_PROP=1` to register the links, `HIGHS_PRODUCT_PROP=0/1` for the
  node-local propagator; both require `-R`.)
  Currently DEFAULT OFF. It was disabled because it appeared to report wrong
  proven optima -- that attribution has since been **disproved**: the wrong
  answer came from an invalid globalized complementarity cut, and the
  propagator only perturbed the search into reaching it. So the reason recorded
  for its default is wrong and the question is open again.
  What we know: 42 instances across 2AP05 / K50* / bmilplib / general20, all
  registering links and solving to optimality, geomean node ratio **1.03x** --
  7 clearly better, 4 clearly worse, 29 neutral, and exactly 1.00x on every
  bmilplib instance. On that evidence it is not worth enabling; the point of
  re-testing is to decide with the cut bug fixed and the false attribution
  removed.
  Note it is structurally inert on the inter-fire family (`tree-*`,
  `rndgraph-*`): `HBS_SD_EXACT` skips `-R` there, so the links never register
  and prop=0 vs prop=1 is bit-identical. Do not include those instances as
  evidence for this flag.

* **Complementarity cut globalization: ON vs OFF**
  (`HIGHS_COMPL_GLOBALIZE`: 0 = off, 1 = pool every built candidate, 2 = pool
  only accepted candidates. DEFAULT 2.)
  Shifted-apex globalization promotes node-local intersection cuts into the
  persistent global pool. It is **proven unsound** in its current form: the
  validity gate checks only that the pair's own two margins stay positive after
  the apex shift, and never that unrelated node-local restrictions (row-active
  pins, branching fixings) are absent from the cut's other coefficients. On
  general20-30-10-20-20-4 this produces a global cut violated by 0.179 at the
  true optimum, and a final "Optimal" 525.505655878 against a true 524.806826689.
  `HIGHS_COMPL_GLOBALIZE=0` fixes that instance.
  Two things to measure: (a) what globalization is worth when the gate is
  fixed, since a stricter gate promotes fewer cuts; (b) what mode 1 vs mode 2
  costs, since mode 2 already restricts pooling to accepted candidates. If the
  fixed gate promotes almost nothing, the feature is effectively dead and that
  is the answer.

## Suggested additions (this session motivated them; not yet agreed)

* **Complementarity propagation mask** (`HIGHS_COMPL_PROP`: 1 = column pairs,
  2 = row-residual-nonbinding, 4 = dual-positive-pin-row; default 5 = 1+4).
  Masks 1 and 4 each alone give the correct answer on the repro instance while
  the default 5 does not -- the mask changes which chains form. Mask 6 (2+4) is
  documented as a sound alternative, best on general20-20-20-20-20-8. Mask 7 is
  documented as not recommended (three-way cascade exceeds the pairwise-tuned
  trigger margins). Worth a corpus measurement of 5 vs 6 rather than relying on
  the single-instance notes.

* **Feasibility tolerance** (`mip_feasibility_tolerance` 1e-6 vs 1e-9).
  On general30-20-20-20-20-7 the default returns -207.514285714 while CPLEX
  proves -207.495652; tightening to 1e-9 reproduces CPLEX exactly. The accepted
  point passes every internal check (0 bound violations, 0 complementarity
  violations), so this is a tolerance-vs-truth gap, not a contract violation --
  but in bilevel an eps-violated KKT system means the follower is not actually
  best-responding. Measure what a tighter tolerance costs in time/nodes and how
  many instances change answer.

* ~~**Lazy-SD mode**~~ (DELETED 2026-09 with the lazy separator; the
  measurement below is no longer possible and the axis no longer exists.)
  (`HBS_LAZY_SD`: default mapped template, `=3` row-carried,
  `=2` root-Kelley, `=0` off). Mode 5 (legacy column-list) was deleted. Mode 3
  is still a genuinely distinct configuration (18 vs 24 nodes on
  normalClique40-90-8) and has never been measured against the current default
  at corpus scale.

* **`HBS_SD_EXACT` ON vs OFF.** Default-on since 2026-07-30 and it changes the
  reformulation wholesale on the inter-fire family (binary leader,
  complementarity registration dropped, `-R` and `HBS_LAZY_SD` skipped -- both
  of those knobs are deleted as of 2026-09). Any
  benchmark recorded before that date is not comparable there.

## Methodology (learned the hard way -- please keep)

* Use `check/bilevel/ab_compare.py`. It classifies per instance: both Optimal ->
  compare objectives (a mismatch is REAL); both time-limited -> **NO VERDICT**,
  never counted as agreement; status differs -> re-run both sides to measure
  self-variance before blaming the change. Comparing primal bounds of two
  time-limited runs is meaningless -- the incumbent is a wall-clock artefact,
  and doing so produced two false regressions in one day.
* Build the baseline in a SEPARATE git worktree and verify with `ldd` that each
  binary resolves its own `libhighs.so.1`. They are shared-linked, so two
  binaries can silently share one library and the comparison measures nothing.
* Ground truth for correctness comes from the independent CPLEX SOS1-KKT
  validator, `/home/tkleinert/repositories/bilevel-solvers/build/sos1_kkt_solver`
  (continuous-LL only, needs `-r lp-lp`). Internal agreement is not evidence:
  a 197-instance sweep against it found a wrong answer that every internal
  check passed.
* Before believing a quiet result from any diagnostic, prove the instrument
  would have fired had the code been wrong. Several confident conclusions in
  this area came from instruments that silently never fired.
