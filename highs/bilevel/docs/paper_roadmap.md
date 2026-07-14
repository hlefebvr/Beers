# Paper roadmap: two papers out of the HBS line of work

Working split: a **methods paper** carrying the four genuinely novel
components with their validity theory and ablations, and a **solver paper**
describing the complete big-M-free branch-and-cut system with the full
benchmark story. The methods paper is the citation anchor; the solver paper
references it for the components and adds the system-level engineering,
completeness/correctness methodology, and the broad computational study.

---

## Paper 1 (methods): Optimality-based dual-bound generation and globally valid intersection cuts for big-M-free bilevel branch-and-cut

### One-sentence pitch

The big-M literature treats finite dual bounds as something you must certify
*before* solving (with hardness results saying that is as hard as the problem
itself); we invert this and *generate* bounds and cut validity **during** the
search from optimality reasoning — and show the pieces compose into large
speedups on interdiction-type LP-LP bilevel instances.

### Components (each with a validity statement + ablation)

1. **Cutoff-driven reduced-cost tightening for complementarity pairs.**
   Root snapshot + replay on every incumbent improvement; node-level variant
   with a strength filter. The headline capability: inf→finite flips on the
   dual (λ) bounds — the bounds the big-M approach needs a priori appear
   dynamically, validity-by-cutoff. Formalize the validity class
   (optimality-valid: preserves at least one optimal solution) and its
   consequences (what such bounds may and may not be used for).
2. **LP-backed pair probing against the cutoff.** Probe one side of a pair
   on a private domain/LP copy under temporarily applied unfiltered
   reduced-cost caps; a refuted side applies the opposite side globally.
   Relation to (and delta from) feasibility-based LPCC preprocessing
   (Hu–Mitchell–Pang line): ours is optimality-driven and replayed
   mid-search.
3. **Slater-type dual bounds as the static complement.** Sound a-priori
   bounds from a Slater point (report / apply / aggregate certificate row).
   Positioning against the big-M validity hardness results: Slater bounds
   are the sound-but-possibly-loose static source; components 1–2 are the
   dynamic sharpeners. Together they form a "bound ecosystem" with several
   consumers: propagation, tilt strengthening, McCormick/bound-product
   cuts, probing caps.
4. **Shifted-apex globalization of node intersection cuts.** Derive a second,
   globally valid cut from the node basis by moving the cone apex to
   globally valid bounds with margin adjustment (validity = corner
   polyhedron over the global domain; no lifting-coefficient condition
   needed, settling the classic worry about lifting local cuts). Includes:
   - the **margin-death rate** as an empirically sharp transferability
     diagnostic (0–8% on every winning instance, >25% on every losing one),
   - the **buffered probing window** regime decision (nothing enters the
     pool before the regime is known — a handful of weak far-shifted cuts
     froze the bound for 1.2M nodes on a knife-edge instance),
   - the pathology analysis itself (pool efficacy selection vs
     most-violated-pair targeting) as a finding about cut reuse in
     disjunction-driven B&B.

   Supporting role: **dynamic bound-product cuts** s/s̄ + λ/λ̄ ≤ 1 as the
   cheapest consumer of generated bounds (novelty rides on component 1; the
   cut family itself is the LPCC "simple cut" made dynamic). Verdict
   (2026-07-04 sweeps): **ungated they reproduce the general* churn exactly
   (8 losses, 2 fresh TLs vs 4 wins); regime-gated they are 1 win / 0
   losses / time-neutral**, and emit nothing on the mixed/pure families
   (trees close before λ bounds materialize). Role in the paper: not a
   headline component but a *second independent confirmation* of the
   margin-death gate story — two different cut families, same failure mode,
   same cure — which strengthens the Section-4 narrative considerably.

### Theory items to write down

- Shifted-apex validity lemma: apex displacement Δv = Σ shift·τ; cut valid
  for the global corner polyhedron whenever both adjusted margins stay
  positive; treatment of entities without finite global bounds
  (must-not-affect rule) and of locally valid LP rows.
- Optimality-validity semantics: which components produce
  feasibility-valid vs optimality-valid objects, and the correct empirical
  validity oracle (a reference optimum may be legitimately
  `excluded-by-domain` once an incumbent exists — only violations inside
  the current global domain indicate bugs).
- Tilt strengthening re-anchored on globally valid bounds (one-sided
  Balas–Jeroslow-type argument).

### Experiments

- Per-component ablations on the three families (pure-integer,
  interdiction, mixed-integer), TL sweeps in the established style
  (`scripts/results/`-reproducible).
- Headline table: interdiction family 49/69 vs 36/69 solved; 13 instances
  from time limit to ≤ 2.7 s; zero losses with the gates.
- Root-gap decomposition on the unsolved set and the zero-closure
  experiments: see **Paper 3** below — used here as the honest scoping of
  what root cutting can and cannot deliver for Paper 1's families.
- Validity-harness methodology as a reusable contribution
  (reference-solution cut checking with domain-awareness).

### Related work to cite (verified) and to verify

- Verified: Balas 1971; Balas–Jeroslow 1975; Audet–Haddad–Savard 2006;
  Audet–Savard–Zghal 2007; Fischetti–Ljubić–Monaci–Sinnl 2016/2018;
  Yu–Mitchell–Pang 2019 (+ Hu et al. 2008); Fischer–Pfetsch SOS1 2018;
  big-M line (Pineda–Morales 2019; Kleinert–Labbé–Plein–Schmidt 2020);
  survey Kleinert–Labbé–Ljubić–Schmidt 2021; dual proofs
  (Witzig–Berthold–Heinz).
- **Novelty checks still owed** (targeted searches before claiming):
  reduced-cost fixing for MPCC/LPCC pairs; dynamic big-M tightening during
  search; MPCC/LPCC presolve literature; anything on globalizing node
  intersection cuts (also outside bilevel — general MIP local-cut
  literature).

### Risks / open items

- Presolve-on validity has no direct oracle yet (CHECK_SOL is presolve-off
  only); wiring `HighsDebugSol` (named columns + option plumbing) would
  harden the empirical claims.
- Characterize *why* the general* family's local cones do not transfer
  (deeply tightened node domains) — even a partial structural explanation
  strengthens the margin-death story.

### Venue

MPC or INFORMS JoC (method + computation weight); Math Programming A only
if the theory section grows real teeth.

---

## Paper 2 (solver): A big-M-free branch-and-cut solver for LP-LP bilevel programs inside a modern MIP framework

### One-sentence pitch

Complementarity as a first-class citizen in **every** component of a
state-of-the-art MIP solver — presolve, propagation, branching, cutting,
conflict analysis, heuristics, restarts — yielding a big-M-free, SOS1-native
exact solver for LP-LP bilevel programs, benchmarked against the CPLEX
SOS1-KKT approach.

### System description (the full inventory)

- KKT reformulation & modeling tiers (var-bound no-slack pairs, row-based
  pairs; model-shrink tiers).
- **Pair-safe presolve**: guarding a production LP presolve (HPresolve)
  against pair corruption; pair release; fresh-interval fixpoint
  tightening; restart interactions. (Likely novel as a documented
  treatment — the MPCC presolve literature is thin; this is the solver
  paper's own methodological highlight.)
- Branching: max-product and pseudocost rules on pairs, sibling mechanics,
  row-active branching (pin the row, no slack column), completeness
  pitfalls (the three-bug postmortem as a correctness-methodology section:
  integer-flip on continuous columns, candidate-gap pruning, subtree-local
  dual proofs — each with its guard/diagnostic).
- Propagation: pair rules with scale-aware margins; interaction with
  redcost caps.
- Cuts: complementarity intersection cuts (+ tilts), globalized node cuts,
  bound-product cuts, linearized strong-duality cut + McCormick (`-R`/`-I`)
  — with the gating discipline from Paper 1. **SD/McCormick: the full
  three-act story (2026-07-04/05, `sweep_sd*.csv`, `root_matrix.csv`,
  `sweep_combo.csv`)** — a section the solver paper should tell, since it
  reconciles the published primal-dual-inequality results with this
  solver's design:
  1. *The cuts are strong*, exactly as published: on the general* family
     they lift the true root bound massively (−455.8 → −272.2 alone), and
     they SYNERGIZE with root intersection cuts (−222 → −3.86 on
     general20-30-10-1 — neither component alone comes close; the SD rows
     destroy the degenerate 0-structure that makes root ICs impotent).
     Notably, nothing else in the stack moves the true root bound at all.
  2. *They still lose end-to-end in every configuration*: full stack +R
     95 vs 104 solved; minimal (paper-like) stack +R 67 vs 86 — including
     1 win / 25 losses on general* despite the bound gains; `-C both` +R
     83; `-C root` +R 67 with 0/19 on the interdiction wins (node-IC
     targeting is irreplaceable). Zero objective mismatches anywhere.
  3. *The mechanism*: the dense lin_sd row + z-block tax every node LP,
     and in a pair-branching B&B solving ms-scale nodes, throughput — not
     bound strength — is the binding constraint. With CPLEX SOS1-KKT the
     economics were reversed, which is why the same (strong) cuts shone
     there. Exception worth a portfolio note: the general20-30-10-*
     subfamily runs 2–7× faster under `-C both -R`.
  **UPDATE (2026-07-06, fresh pass): the correct-sign separator WORKS.**  The SD VI is base+Σλ(Cx) ≤ 0 (the duality gap), linearized with McCormick UNDERestimators; the cut base+ΣUE ≤ 0 fires and is valid (checked at a bilevel-feasible reference, invalid=0) and REDUCES nodes on the target family (general20-30-10-1 1125->749 nodes, -5 377->301, etc.).  So there is NO impossibility -- the earlier negative conclusions were a sign bug.  z-variable and correctly-projected cuts are equivalent, as expected.  Remaining engineering: the per-link bound-LP setup cost on instances where nothing fires (gate it), and combining with static -R's root-lifting (overestimator) mechanism -- the two are complementary (node vs root).  The SD-in-HBS story is now POSITIVE and open for a proper benchmark.

  **RETRACTED (2026-07-06).** The paragraphs below on the z-free projection being "weak-duality-dominated / vacuous / a structural impossibility" were built on a BUGGY separator (garbage base form: the SD expression measured +7.9e7 at a root point where it must be ~0) and are withdrawn.  Reliable facts: static -R genuinely lifts the bound (-219.70 -> -26.97); its lift comes from the per-term McCormick caps z_p <= OE_p in lifted space, which the projection I wrote does not capture.  z-variable and correctly-projected cuts are equivalent (no impossibility).  The SD-in-HBS question is REOPENED and needs a correct implementation validated against a known bilevel-feasible point before any paper claim.

  **Definitive (2026-07-05): the z-free projection is weak-duality-dominated -- vacuous, not merely weak.**  Verified the separator adds ZERO cuts (553 calls, 553 already-satisfied): base+Σ OE_i ≥ 0 with OE_i ≥ λ_i(C_i x) is implied by base+Σλ(Cx) ≥ 0 = weak duality, which the KKT relaxation enforces via dual feasibility.  A projection onto (x,λ) that substitutes z=OE loses the joint z-tension; only the z-lifted formulation cuts (static -R: this root -219.70→-26.97).  This is the clean impossibility for the paper: SD's strong-duality tightening cannot be delivered by any z-free cut -- it is intrinsic to the lifted space -- and the lifted space is incompatible with the solver's presolve/throughput regime.  (Prior 'churn'/'branching-perturbation' readings were measurement artifacts -- wrong runtime guard + restarts-disabled confound -- now retracted.)

  **Final correction (2026-07-05, measured root bounds): the z-free projection is provably weaker.** On general20-30-10-8: base root -219.70, lazy z-free SD -219.70 (NO lift), static -R -26.97 (large lift).  The lazy cuts are objective-bound-NEUTRAL, which is why they double the tree for no payoff -- a bound-neutral valid cut only perturbs the search.  The z-lifted McCormick relaxation is strictly stronger than any polynomial set of its projections, so a z-free separator cannot reproduce SD's bound lift.  Dilemma with no resolution: SD's strength needs the z-lifted envelope; z variables blow up with presolve off; z-free can't reproduce the bound.  Every SD architecture failed for this structural reason -- the clean impossibility result the paper should state, not a tuning failure.

  **Correction (2026-07-05): the branching-driven mechanism.**  A registration bug had the z-free separator silently disabled; once fixed, the honest picture is sharper than "churn".  The separator self-gates cleanly (neutral on easy instances -- a fixed-bound McCormick cut is not re-violated at children), but on the bound-limited general20-30-10-8 the cuts DOUBLE the node count (5561->10547): SD lifts the root bound (composition matrix confirms only SD does) yet HBS's search is BRANCHING-driven, so the bound lift does not prune and the LP-vertex perturbation misleads complementarity branching into a bigger tree.  This -- not density or churn -- is the unifying reason SD cuts lose end-to-end in HBS, and it is the paper's real thesis: bound-strengthening pays in a bound-driven solver (CPLEX SOS1-KKT) and hurts in a branching-driven one.

  Prerequisite fixes that made the measurement honest are part of the
  story: the -R bound solves were silently full MIP solves (131s → 0.075s
  after relaxing integrality, presolve-off warm primal LPs, block split),
  plus the fork's stale-partition crash.
  **Follow-up shipped (2026-07-05): the auto-SD probe** (`HBS_AUTO_R`,
  default on) — measure the SD lift on a plain-LP side copy; above
  threshold, seed the projected z-free SD cut (pointwise-tighter
  overestimator per term substituted into lin_sd — valid for any
  selection) through the fork's new seeded-cuts channel (original-space
  cuts remapped through presolve with conservative drops) and enable root
  IC separation.  The pool's selection/aging replaces the static rows'
  per-node tax; probe decisions reproduce the composition matrix exactly.
  **A/B verdict (2026-07-05): default OFF.**  Both modes tie-or-lose
  end-to-end (mode 1: 105 vs 107 solved, +51% time; mode 2 at the 0.75
  gate: 107=107 solved, +53% time, 4 losses / 1 win).  The probe fires
  reliably only on general20-30-10-*, and its side-LP overhead plus
  mis-fires on xuLarge sink the aggregate.  The probe/seed machinery ships
  as an opt-in knob, not a default; the paper's honest line remains that
  generic SD cutting does not pay automatically in a throughput-bound
  complementarity B&B, with the auto-probe a documented negative that even
  per-instance targeting does not rescue.  The seeded-cuts channel stays
  as infrastructure (dynamic re-emission below, and any measure-then-seed
  cut family).
  **Lazy McCormick separator built + measured (2026-07-05): the designed dynamic form, and it underperforms the static block.**  A generic in-fork separator (HighsProductMcCormickCuts) adds each product link's violated McCormick overestimators on demand with live domain bounds — no permanent rows, sharpening as bounds move, no bilevel data (only product_triples_).  Valid (presolve-off ref check clean, exact optima, 32/32).  But on the fired family it loses to the static block and sometimes to off (general20-30-10-8: 70s vs static 6.7s vs off 9s): the live INTERVAL bound on Cᵢx (column box) is far looser than static -R's LP-MAXIMIZED Cix⁺, so the lazy cuts are weak and churn.  The strength lived in the expensive LP bounds, not the box — the liveness trade was net-negative.  A hybrid (LP-tight Cix bounds stored per link + live λ bounds) is the only remaining lever, but the payoff ceiling is low: the probe already confines SD to general20-30-10-*, where static already wins, and mode-2's aggregate loss was probe overhead on large xuLarge instances, not the cuts.  Net: the McCormick separator is a clean generic HiGHS feature and a documented negative; SD cutting does not pay automatically in HBS, lazy or static.

  **Remaining step (designed, not built): dynamic re-emission.**  The
  projected cut's OE2 coefficients contain λ̄ᵢ, which redcost tightening
  improves on every incumbent — re-emitting the tighter cut needs the
  PARAMETRIC template (λ column, C_i expression, Cix±/λ⁻ scalars) inside
  the fork.  The product-triples channel already carries (λ, C_i x) pairs
  but lacks presolve remapping; composing it with the seeded-channel
  remap (transform flags + survivor mapping) gives a fork-side separator
  that re-selects overestimators per point with CURRENT global bounds —
  the same regime gate as globalization/BPC applies.  Build only if the
  auto-probe A/B confirms the seeded static version pays.
- Bounds: Slater (static) + redcost/probing (dynamic), as consumers-side
  summary referencing Paper 1.
- PADM root heuristic integration: warm start from the root LP duals via
  the user-solution callback (method published — Kleinert–Schmidt PADM;
  here: the in-tree integration).
- Safety rails: dual-proof guards under row-active branching, conflict
  analysis gated off for pair disjunctions, restart resync of pair vectors
  and row bounds.
- Diagnostics as engineering methodology: reference-solution cut checker,
  B&B trace, per-component stats/env-hook A/B harness, reference-optima
  regression suite.

### Experiments

- Full three-family benchmark + (decision) the LP-LP relevant subset of a
  public bilevel library, vs: CPLEX SOS1-KKT (`sos1_kkt_solver`), CPLEX
  indicator variant, Gurobi SOS1 (if licensed), Yu–Mitchell–Pang LPCC code
  (if runnable). Node-throughput analysis vs CPLEX (the ~5 ms/node HEkk
  story) as an honest engineering discussion.
- Ablation matrix at the component level (each env hook off) — the sweep
  infrastructure already exists.

### Open decisions / prerequisites

- **Open-sourcing the fork** (the solver paper is much stronger with an
  artifact; MPC effectively requires it). Related: the HiGHS 1.15 parallel
  MIP upstream — port now or state single-threaded scope.
- Solver name for publication.
- Whether the root-bound weakness on rndgraph/tree-KNP (root gap ≈ 100%)
  gets addressed pre-submission (root CGLP / stronger root reformulation)
  or scoped as future work.

### Venue

MPC (solver + artifact) as primary; EURO J. Comput. Optim. as fallback.

---

## Paper 3 (short note candidate): The level-1 convexification gap of interdiction KKT relaxations

### One-sentence pitch

On knapsack/network-interdiction bilevel programs, the LP relaxation of the
big-M-free KKT reformulation has root bound exactly 0 — and **every generic
level-1 convexification leaves it there**: we verify this computationally
across the full standard toolbox and conjecture it is provable, explaining
why these instances resist disjunctive cutting, SD/McCormick linearization,
and RLT alike.

### The measured claim (all on rndgraph/tree-KNP instances, 2026-07-04)

Root bound of the KKT LP relaxation vs. known optima 28–71 — every row
below yields **exactly 0**:

| mechanism | scope | notes |
|---|---|---|
| plain LP relaxation | all 20 unsolved instances | tree search closes ≤ 19% of the gap in 60 s |
| root intersection cuts (Balas, + tilts) | default separator | active in every run |
| Slater dual bounds | `HBS_SLATER=apply` | bounds are *tight* here (λ̄ ∈ [16, 49] on tree-50) — not a loose-big-M artifact |
| linearized SD cut + McCormick | `-R`, `-R -I`, `-R`+Slater, `-R -I`+Slater | the aggregated "flagship" RLT product |
| single-pair disjunctive **closure** | CGLP-optimal cuts to saturation: 600 verified cuts (tree-50), 357 (rndgraph-50) | vertex migrates along the 0-face; violated pairs spread 49 → ~120 |
| level-1 RLT, primal-row products | 34k product vars / 32k rows, McCormick from Slater bounds | all bounded pair-multipliers × all upper/lower rows + complementarity products as equalities |
| level-1 RLT, **all**-row products | 77k product vars / 43.6k rows | additionally products with the stationarity and slack-definition equality rows, per-row boxability |

Positive controls: the CGLP separator's cuts are re-verified violated at
their spawning points; the RLT builder provably closes a synthetic LPCC
(−2 → −1). Tooling: `scripts/cglp_root_prototype.py`,
`scripts/rlt_root_probe.py`, on `HBS_WRITE_MODEL`/`HBS_WRITE_PAIRS` dumps.

Honest scope limits (state in the note): 98 of 332 pair multipliers have no
finite Slater bound and are excluded from RLT products; 34.6k row-products
skipped where a support column has no finite box. A complete treatment of
the unbounded part needs machinery beyond level-1 boxes.

### Development (2026-07-05): strategy-value cuts move the bound off 0 — but the gap is structural

The "every generic level-1 convexification = 0" claim above is about
*generic* machinery. A **family-structural** cut family finally bites: the
strategy-value cuts (`HBS_STRATCUTS`, `incl/highs_bilevel/strategy_cuts.hpp`)
— LL-optimality value-function minorants `Σ w_v a_v ≥ Σ_i W(R_i)(1−y(R_i))`
over gate-budgeted shield regions, separated by exact tree DP — lift the
root bound from 0 to **17.9 / 20 / 23.8 (tree-50), 34–56 (tree-80)** in
≤ 27 ms. This is the positive contribution and reframes the note: it is not
that *nothing* works, but that the working cut must encode the follower's
value function, and even then a residual gap remains that is genuinely
structural. Measured characterization of that residual (all diagnostics
since removed from the shipped code; numbers reproducible):

- **The closure is the ceiling.** The root Kelley loop uses an exact
  separation oracle, so it reaches the family's full LP closure. Forcing up
  to 40 edge rows active (the row-active side of complementarity branching)
  leaves the bound at exactly the closure; the B&B moves the dual bound by
  **0 over 248k–275k nodes / 300 s** (tree-50 015: pinned at 23.806742,
  incumbent 27; 008: pinned at 20, incumbent 26). Node-level re-separation
  is therefore bound-neutral and was not built.
- **The gap is concave-side cheating, not a primal weakness.** At the
  closure the leader strategy y* is **40–50 % fractional**, and the
  follower's *true* best response to it is **F(y*) = 41.3 / 38.9 / 45.4** —
  far above both the closure and the incumbent. The relaxation attains its
  low bound by pairing a fractional leader with an LL-*suboptimal* follower
  (exactly the concave-side nonconvexity the removed value-function cuts
  could not express). So the ~23.8→27 gap is a real relaxation gap; the
  incumbent is near the true optimum and no cut in (a,x,y) closes it.

This upgrades the note's arc: level-1 *generic* convexification = 0;
family-structural value-function cuts = a nontrivial but **capped** bound;
the residual cap is the concave-side gap that only branching on the
interdiction combinatorics (absent from the KKT complementarity structure)
or value-function/interdiction cuts could close.

### Branching-dimension study (2026-07-05): two looseness sources, follower-optimality is the essential one

CORRECTION to an earlier framing here ("the leader is the productive
dimension"): that overstated the case. Leader branching is NOT a
follower-optimality mechanism and does not by itself close the pure LP-LP
bound; fixing the leader (continuous or bisected) leaves the relaxed
complementarity intact, so the follower stays inexact. The bound gap
decomposes into TWO distinct sources, both live here (measured):

```
17.9   fractional leader, relaxed follower   (root strategy closure)
  |  (Source 1) outer concave-minimization: fractional-leader looseness
 ~S*   integer/vertex leader, relaxed follower
  |  (Source 2) complementarity / value-function: follower inexactness
 opt   vertex leader, exact follower
```

- **Source 2 (the essential one).** phi(y) = max follower is what must be
  enforced; the strategy cuts are a convex minorant of it and are NOT
  follower-exact even at an integer leader vertex (leaderprobe: 004 S = 34
  vs phi = 45; 015 29 vs 39; 008 37 vs 38). Only complementarity branching,
  value-function/SD cuts, or a direct follower-LP solve closes this. Leader
  branching does nothing for it.
- **Source 1 (real but secondary).** phi(y) is CONCAVE in the leader y (LP
  value function in the RHS via caps a_v <= 1 - y_v), so the outer problem
  is a concave minimization whose optimum is at a leader-polytope vertex;
  its relaxation is loosened by fractional-leader points. The F(y*) test
  showed the closure leader y* is 40-50% FRACTIONAL, and at an integer
  vertex the same (still complementarity-relaxed) relaxation jumps 17.9 ->
  34 -- that jump is pure fractional-leader looseness, present in the
  continuous LP-LP problem independent of the IP origin (it is concavity,
  not integrality). Removing it needs outer/vertex branching, not
  complementarity.
- **Why complementarity branching is pinned (the real obstruction).** The
  strategy cuts leave a large PLATEAU of relaxation optima all valued at
  17.9 that violate DIFFERENT complementarity pairs -- the same
  "vertex migrates along the face" phenomenon measured on the 0-face
  (49 -> ~120 violated pairs). Complementarity branching whack-a-moles
  across the plateau; the fix is a STRONGER follower-optimality object
  (monotone interdiction / value-function cuts a la
  Fischetti-Ljubic-Monaci-Sinnl, or level-2 complementarity products) that
  breaks the face, not spatial branching of any dimension.
- **On mip-lp.** mip-lp (binary leader + LL complementarity) does lift the
  bound over lp-lp (015 23.807 -> 25.0, 008 20 -> 21, 004 17.91 -> 19.76,
  TL 60) -- but that combines Source-1 removal (integer leader) with
  Source-2 branching, and the vertices being 0/1 leans on the knapsack
  leader polytope. It is a valid tighter-bounding route (lp-lp and mip-lp
  share the optimum by concavity) but NOT evidence that leader branching
  alone is the lever.
- **Symmetry is real but shallow (provable AHU analysis, all 17 trees).**
  The decision-dominating large components (15-41 nodes) are NEVER pairwise
  isomorphic; exploitable orbits are tiny (109 leaf-twin groups, 23 two-node,
  6 three-node, none >=4) and the high raw iso counts are inflated by
  irrelevant isolated singletons (Lambda=1 / 2-2-2 instances carry 4-6).
  Orbital / symmetry-breaking branching on y (collapse interchangeable leaf
  children, dedup identical tiny components) would give incremental, not
  transformative, trimming -- and it is only exposed under LEADER branching,
  another reason the productive engine is leader-branching. Secondary
  refinement, not the main lever.

### The conjecture (the note's theorem target)

The level-1 RLT closure (and a fortiori the per-pair disjunctive closure it
is interlaced with) of the KKT relaxation is 0-valued for this interdiction
structure. Proof strategy: exhibit an explicit feasible point of the lifted
relaxation with objective 0 — a scaling/averaging construction that spreads
dual mass so every complementarity product and McCormick envelope is
satisfied while the follower keeps its un-interdicted response. The
uniformity of the measured 0 across normalizations, bounds, and product
sets strongly suggests such a closed-form point exists.

### Consequences (why the note is useful)

- Explains WHY the family resists the entire published single-level cutting
  toolbox (ours, Audet-style disjunctive cuts, SD/McCormick — all of it).
- Redirects effort: for these families the productive mechanisms are
  value-function/interdiction cuts (Fischetti–Ljubić–Monaci–Sinnl monotone
  interdiction cuts) or level-2 products of complementarities; generic
  level-1 root work is provably (conjecturally) wasted.
- Sharpens Papers 1–2: the solver's wins on the *sibling* instances (13 ×
  TL → seconds) came from tree pruning by globalized cuts, not root
  strength — the note makes that division of labor principled rather than
  anecdotal.

### Venue

Short note: Operations Research Letters / Optimization Letters if the
conjecture is proven; otherwise absorbed as a section of Paper 1.

---

## Sequencing

1. ~~Finish BPC verdict + root-gap decomposition~~ (done: BPC regime-gated,
   neutral-to-positive; root gap = Paper 3's zero-closure story).
2. Novelty-check searches for the four Paper-1 claims; drop/reframe
   anything that surfaces prior art.
3. Paper 3: attempt the zero-closure proof (an explicit lifted feasible
   point); the computational side is complete and scripted.
4. Paper 1 draft: components exist and are benchmarked; main writing work
   is the validity lemmas and the ablation tables.
5. Paper 2 blocks on the open-sourcing decision and the external-solver
   benchmark runs; everything else is documentation of what exists.
