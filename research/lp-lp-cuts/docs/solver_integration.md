# Integration plan for HiGHS-Bilevel

This is a read-only source review and a proposed implementation sequence,
not an integrated solver feature or a performance claim. The inspected
checkout was `/home/tkleinert/repositories/highs-bilevel`, revision
`237ecd43d`. No C++ files were changed and no solver build was run.

The controlling references are [AGENTS.md](../../../AGENTS.md), the
[module map](../../../highs/bilevel/README.md), the
[development skill](../../../.agents/skills/bilevel-development/SKILL.md),
the [raw-index contract](../../../highs/bilevel/docs/presolve_raw_index_contract.md),
the [follower presolve specification](../../../highs/bilevel/docs/ll_presolve_spec.md),
and [measured negatives](../../../highs/bilevel/docs/measured_negatives.md).

## Recommended first subset

Start with **rank-one improving-direction minorants at the root**, using
only original primal columns. Limit the first prototype to linear,
continuous followers, a small number of blocking rows, bounded certificate
domains, and well-scaled directions. Retain the laboratory's explicit
near-tangent rejection and independently checked Farkas certificates.
There is no need for follower dual upper bounds, dual enumeration, KKT
product variables, or a big-M reformulation.

Use **two-cell partition responses as an optional second separator** when
the cheap direction separator does not separate. They can separate points
missed by one fixed direction or one affine response, including the XOR
interior example, but their synthesis LP has substantially more variables.
Choose one or two deterministic leader-coordinate splits before trying
more splits. There is no evidence here for enabling a large split menu by
default or for an end-to-end solver speedup.

The strongest laboratory examples use leader rows to restrict the domain
over which responses are certified. That requires the explicit regime-rule
decision below. A first implementation that obeys the current rule literally
must use follower rows and admissible variable boxes only. Its measured
strength can consequently be weaker than the laboratory's full-domain cuts.

## Translate data once, without changing instance indices

The source's actual representation is

```
follower: maximize dl' y, subject to C x + D y <= b and follower bounds
primal columns: [leader x | follower y], in original instance order
```

`InstanceData::dl` stores **global primal column indices**, and
`build_ll_row_view(data)` returns local follower-row indices but keeps
**global primal column indices** in both its `C` and `D` entries. Subtract
`ul_num_primal_vars` only when assembling a compact follower-only vector or
matrix. The implementation of
`BilevelHeuristicContext::follower_objective_min()` in
[`bilevel_heuristic.cpp`](../../../highs/bilevel/core/bilevel_heuristic.cpp)
is the existing sign/index example: it returns `-dl` on the follower block.
`ll_obj_sense` describes the file's original sense; do not apply that sense
again after consuming stored `dl`.

An adapter to this laboratory's notation is:

| Laboratory quantity | Solver source quantity |
|---|---|
| `A` in `A x+B y>=b` | `-C` |
| `B` | `-D` |
| follower `b` | `-b` |
| minimizing objective `d` | `-dl`, restricted to follower columns |
| leader objective | `cu`, `du`, plus `ul_obj_const` for objective reporting |
| follower lower bound | an extra row `y_j>=lb_j` in the adapter |
| follower upper bound | an extra row `-y_j>=-ub_j` in the adapter |

Read inequality senses from `constraint_sense`, at global row
`ul_num_primal_constraints+r`. Equality follower rows must be enforced as
equalities in every comparison LP and response certificate. An adapter may
represent one equality by both signs; it may not omit it because equality
rows have no complementarity row-pair registration. Keep a separate record
of whether a row came from a genuine follower row, lower bound, upper bound,
or equality side. The adapter's appended bound rows do not change
`InstanceData`, pair IDs, or KKT dual-block offsets.

Make positively scaled **scratch copies** for auxiliary LPs. Do not rescale
`InstanceData` or the KKT model in this feature: their dual columns and
existing certificates already have fixed units. Store each scratch row's
scale and check certificates in normalized and original units. Normalize
the comparison objective too; restore actual units in diagnostics.

For reference, in the solver's native maximize/`<=` signs, a direction `r`
improves the follower if `dl' r>0`. Its blocking rows satisfy `D_i r>0`, with
slacks `s_i=b_i-C_i x-D_i y`. Put `k_i=D_i r`. An affine function
`q(z)=a'z+beta` satisfying `k_i q(z)<=s_i(z)` on the certificate domain gives
the feasible response `y+r max(0,q(z))`; follower optimality implies
`q(z)<=0`. If that domain is `Gz<=h`, its unnormalized Farkas conditions are

```
lambda_i >= 0
lambda_i G = k_i a' + [C_i, D_i]
lambda_i h <= b_i - k_i beta.
```

Both rows of an equality and all finite genuine follower bounds participate.
Recompute the complete blocker set from the direction; never trust a caller's
partial support. The laboratory's scale-sensitive counterexamples show why
neither tiny blockers nor small residuals may be discarded silently.

For partition cuts, it is simplest to use minimizing coefficients `-dl`
throughout the auxiliary formulation and return the laboratory's ordinary
`alpha'z<=rhs` inequality. Equivalently, a native maximize formulation
constructs a shared affine **lower** cap on each response cost and delivers
`dl'y>=cap(z)`. Swapping upper and lower caps without swapping objective
sense would install the wrong inequality.

## Explicit regime-rule decision

The current repository says **leader rows cannot enter a follower
certificate**. Do not reinterpret that rule silently. There are two
mathematically different objects here:

1. A follower comparison LP, dual stationarity/optimality certificate,
   follower bound reduction, or actual alternative response feasibility
   condition. These use only genuine follower rows and follower bounds at
   fixed `x`. Adding leader rows would change the follower problem and is
   forbidden.
2. An **outer domain for incumbent coordinates** `z=(x,y)`. A policy
   certificate proves, for every candidate `z` in that outer domain, that
   `T(z)` satisfies the genuine follower constraints. Leader rows can restrict
   candidate `z` mathematically without restricting alternative `T(z)`.
   `T(z)` is allowed to violate leader rows. This does not insert a leader
   row into a dual optimality certificate for the follower.

The second use is mathematically valid when the outer domain contains every
original bilevel-feasible point under consideration, but it still falls
under the repository's current broadly worded prohibition. It needs a
separate reviewed specification and a clearly typed distinction between
`FollowerComparisonModel` and `CandidateOuterDomain` before enabling it.
Record leader-row multipliers in diagnostics and test that alternatives may
violate leader rows while candidates must satisfy them. Do not import these
outer-domain certificates into `LLPresolve`, `DualColumnFacts`, lambda-bound
derivation, or follower-response LP construction.

Until that specification is accepted, certify over regime-1 follower rows
plus admissible boxes and keep leader rows out of the multipliers. Also
keep alternative follower bounds distinct from candidate-domain bounds:
an upper-level implication or node-local restriction on incumbent `y` is
not automatically a genuine bound on an alternative follower response.

## Concrete root implementation path

The existing analogue is
`KktReformulation::add_strategy_value_root_cuts()` in
[`kkt_reformulation.cpp`](../../../highs/bilevel/core/kkt_reformulation.cpp),
called from `HiGHSBilevelSolver::add_root_cuts()` in
[`solver.cpp`](../../../highs/bilevel/core/solver.cpp). It constructs an
original-order HPR with `ModelBuilder::hpr`, relaxes its integrality in the
auxiliary model, performs a bounded Kelley loop, and appends ordinary
original-column rows to the target model. Its contract requires placement
after complementarity-pair registration and `configure()`, preserving
existing row indices.

Add a separate concrete `.h`/`.cpp` module in `highs/bilevel/core`, rather
than extending the network-specific strategy detector or creating templates.
Suggested responsibilities are:

1. Build a checked original-index follower view and a separately tagged
   global certificate domain. Return a refusal reason for unsupported
   quadratic terms, integer follower semantics, missing bounds, dimensions,
   bad row scaling, or an unbounded auxiliary LP.
2. At the HPR point, solve the genuine follower at its leader `x`; choose
   `r=y*(x)-ybar`. A follower tie is harmless: any true optimum is usable.
   It need not satisfy leader rows. Check primal feasibility and objective
   improvement independently before synthesizing a cut.
3. Try a rank-one minorant only for a small blocker support and a meaningful
   normalized follower gap. Use deterministic work/iteration caps, a warm
   auxiliary LP where practical, and rejection counters. Add a partition
   attempt only under a separately measured size/effort budget.
4. Deliver a violated, certified `<=` row to the auxiliary closure and to
   the target through `util::hgs_add_constr(...,hgs_less_equal(),...)`, then
   `hgs_update` as required. Report attempted, certified, rejected, added,
   and duplicate counts, follower solves, auxiliary iterations/work, and
   actual bound movement. A generated cut need not improve the objective.
5. Keep the target's integrality untouched. Only the auxiliary HPR is
   relaxed; the same continuous-follower cut is valid for both `lp-lp` and
   `mip-lp`. There is no claim for a genuinely integer follower.

Use the solver-neutral auxiliary interface in
[`data/aux_lp.h`](../../../highs/bilevel/data/aux_lp.h):
`aux_lp_backend(target)`, `aux_lp_settings`, `make_aux_lp`, `aux_lp_load`,
`aux_lp_add_constr`, and explicit solve/status handling. Follow the existing
strategy loop's `LpSolveRequest` work deadlines, wall safety cap, and
`aux_lp_exit_code` handling. New settings or defaults require a same-commit
update to [solver_options.md](../../../highs/bilevel/docs/solver_options.md).

Appending ordinary primal rows **before MIP presolve** avoids a new raw-index
publisher altogether: normal HiGHS presolve/postsolve owns these model rows.
Do not disable presolve/restarts to protect indices. The existing
`BilevelHeuristic` registration and `BilevelCandidateSink` only submit primal
candidates; they do not provide a cut-submission interface.

## Node use: global targeting first; local delivery is separate work

The current cut pool has no subtree-validity scope.
[The old local-cut rework brief](../../../highs/bilevel/docs/local_cut_rework_brief.md)
explicitly says `addLocalCut`, `removeLocalCutsAfter`, and local-cut row tags
were deleted. Existing node complementarity separation pools only its
globally valid shifted-apex companions. Do not copy the laboratory's simple
descendant-inheritance list into this pool or infer locality support from
historical comments.

The safe next step is to **target a node point but certify over the global
domain**. Its new primal cut is globally valid even if the direction was
chosen from a deep node. The certificate may not use local leader boxes,
local follower boxes, node-specific complementary-side pins, local cuts,
or cutoff-conditional bounds while claiming unconditional global validity.
This loses some strength but needs no local-cut lifetime mechanism.

A real node separator belongs in the `HighsSeparator` / `HighsSeparation`
registration path. A raw `InstanceData` index is not a current node-LP
column index. Publish any new side data inside `HighsLp::bilevel_`, with
width/generation guards and a remap from the immutable original model at
every presolve/restart. Begin with identity-surviving columns, using
`buildPresolvedColMap`, `PresolvedColMap::identityMapped`, and
`remapCapBoundLinks` in `HighsMipSolverData.{h,cpp}`; refuse
transformed/merged columns rather than guessing. The raw-index document's
older `seedCutPool` reference is historical, not a current callable API.
Escalate to `buildAffinePrimalMap()` only after measuring refusal
rates. The entire parameterized follower/domain representation, not just
the final coefficient vector, needs a consistent index map.

`HighsCutPool::addCut` requires `HighsCutSense::kLe` for laboratory-form
cuts and normalizes sense internally. `HighsCutGeneration::finalizeAndAddCut`
is a distinct entry point that already expects `<=`; it supplies numerical
postprocessing and efficacy checks. Follow the existing root call in
`HighsComplementarityCuts.cpp`, including `extractCliques=false` for these
continuous rows. Never negate a row twice. Tiny-coefficient cleanup must
weaken against **global** bounds; use the shared `HighsCutSafety` routines,
and reject a required compensation involving an infinite bound.

True local response cuts require a separately reviewed lifetime design:
subtree ownership, sibling exclusion, backtracking, propagation, restarts,
worker sharing, cut aging, and any LP-row reconstruction. Until that exists,
a certificate depending on local assumptions must not enter the global
pool. The prior removal's neutral measurement is evidence against assuming
this infrastructure will pay for itself.

## Existing related cuts and prior negatives

| Existing mechanism | Relationship to this proposal |
|---|---|
| `HighsComplementarityCuts` Balas intersection cuts | Already uses complementarity disjunctions and LP geometry; direction blockers are a related multirow primal optimality disjunction, not a new general disjunctive principle. No claim of independence from their closure or dominance is established. |
| Bound-product cuts `s/U+lambda/L<=1` | Already implemented with finite globally valid bounds; root emission is deliberately disabled after measured inertness. The research triangle baseline is an equivalent comparison formulation, not a new solver contribution. Direction/partition cuts avoid these dual bounds. |
| `strategy_cuts::add_root_cuts` | Already constructs follower-strategy/value cuts for the gated-network family and has a Kelley root loop. General robust response maps extend the feasible-strategy idea beyond that structural detector; use its plumbing without claiming the idea of strategy cuts is new. |
| SD root aggregation / exact SD / capacity cuts | Existing stronger competitors on their supported families. Keep enabled in later comparisons; an HPR-only improvement does not show added value over the shipped solver. No new dual-M block is proposed. |
| Removed `HBS_VF_CUTS` dual-Benders cuts | The options record says never to re-propose that measured inert family. Do not resurrect its tangent cuts or name. These proposed cuts certify upper bounds on the minimizing follower value through feasible responses; they are not the removed dual lower supports. Their subset counterexamples do not justify a universal convex-hull or performance claim. |
| Complementarity-substituted SD candidates | An earlier wrong-optimum incident remains in measured negatives. This proposal should use true follower feasibility directly, avoiding unreviewed row-pair/dual substitutions. |

## Faithful small validation before any campaign

No test below was built or run against the C++ solver in this read-only
review. These are acceptance criteria for a later implementation.

1. Port the laboratory's **coupled tent** exactly to MPS/AUX: original
   columns `(x,u,v)`, follower minimizes `u`, rows `x-u<=0` and
   `-x-u<=-1`, `0<=v<=1`; leader rows `u<=1`, `v<=x`, `2v<=u`,
   objective `x/4-v`, `0<=x<=1`. HPR is `-3/8`, true optimum is `-1/4`.
   The laboratory rank-one separator at `(1/2,1,1/2)` returns the valid
   inequality `-x+u+2v<=1`. Requiring the new feature's own nonzero cut
   count prevents a solver that closes the gap by other means from passing
   the feature test vacuously. This example's full-domain certificate is
   gated by the leader-row policy decision above.
2. Port **XOR response**, preserving its leader rows, follower objective,
   and the known interior point. Check that partition responses separate
   where a fixed direction or one affine response can fail. Do not require
   rank-one completeness at projected interior points.
3. Include analytic tiny-row scales `1e-10` through `1e10`, follower objective
   scales, the near-tangent blocker counterexample, equality rows, free
   follower variables, fixed leader coordinates, empty partition cells,
   and an optimistic tie with leader constraints selecting a nonvertex
   follower optimum. An unsafe certificate must refuse, never disappear
   within a permissive residual threshold.
4. Reuse vendored `synthetic/synth_signs`, `synth_optimistic`, `synth_emptyd`,
   `synth_nolink`, `synth_gatemix`, and `synth_uh_response` for loader signs,
   ties, rows with no follower variables, no-link followers, and index
   layouts. They have independently derived reference optima. They are
   correctness controls, not claims that this new family fires on each.
5. Extend the nonvacuous checks in `check/bilevel/TestCutValidity.cpp` and
   the `hbs_unit_cut_validity` / `hbs_unit_cut_validity_rowpair` arms.
   They use `miblp_20_20_50_0110_15_5` and `bmilplib_110_10` respectively.
   Check every new-family cut at analytically feasible points; arm
   `HIGHS_COMPL_CUT_CHECK_SOL` as an additional instrument, not a substitute
   for an exhaustive small-instance oracle or independent known solutions.
6. A new live MIP separator needs presolve on/off and restart tests, a
   deliberately transformed/merged-column refusal, stale-generation
   refusal, and sibling-node locality tests. A global-domain node cut
   should remain valid in a sibling where the generating node's bounds
   fail. A genuinely local certificate must refuse global pooling.
7. After implementation, follow the development skill's CMake and
   nonempty `hbs_*` checks, validate both `lp-lp` and `mip-lp`, and add
   ordinary HiGHS checks if shared MIP/annotation code changes. Only then
   propose matched immutable-pin measurements under the evaluation repo's
   own rules. Report LP separation work and wall time alongside root
   bounds and nodes; synthetic gap closure alone is insufficient.

The concrete first deliverable should therefore be a gated, original-index,
root-only rank-one separator with explicit refusal diagnostics and analytic
tests. Partition responses and node targeting can then be justified by
measured incremental benefit. Stronger local certificates remain dependent
on an explicit domain contract and safe local-cut delivery.


## Implemented native phase

Default-off root hooks deliver generic response, packing policy and
individual/aggregate exchange rows. Critical-price objective bounds now
activate automatically on a strict coefficient match;
HBS_CRITICAL_PRICE_BOUND=0 opts out.
The first four use raw follower constraints and boxes only. Critical pricing
is separately identified as a whole-problem bound: its leader budget enters
that global objective proof, never alternative-follower feasibility.
Private continuous KKT copies clear both integrality and bilevel annotations;
the target keeps its original types, pairs and primal indices. A raw snapshot
is taken before bilevel presolve only for a matching automatic price model
or an explicitly enabled experimental cut family.

All 166 native tests pass, including actual automatic/on/off/refusal CLI
LP–LP/MIP–LP controls. The
critical-price family shows repeated value on the complete LUNGO knapsack
cohort; initial policy/exchange timing was negative. See the
[native measurement report](NATIVE_LUNGO_REPORT.md). The global-only pool
restriction remains; no truly node-local cut is silently pooled.

The multiple-leader-budget extension now shows a repeated3.57x shift1
speedup on all13 eligible LUNGO OR instances (three paired seeds,all39
comparisons faster). See the [native report](NATIVE_LUNGO_REPORT.md).

The vector-price root objective row adapts existing internal spatial search
and gives a repeated3.35–3.83x shift1 speedup on the eight two-resource
LUNGO OR instances (22/24 comparisons faster). That strict structure now
activates automatically; the tested four-resource pair remains negative
for solve counts, and higher dimensions remain experimental. See the
[vector report](NATIVE_VECTOR_PRICE_REPORT.md).

The subsequent [full OR35 census](OR35_CENSUS_REPORT.md), seed0/300s,
solves31/35 in both arms. Common-solved sgm1 improves1.759x with25 faster
and6 slower, while total solver time is essentially flat. Higher-dimensional
regressions include the29-resource case9.88→108.17s. Broad vector activation
remains experimental; this census changes no defaults.

The subsequent [certified-candidate study](HIGHER_RESOURCE_REPORT.md)
resolves both four-resource OR models at the root in all three seeds
(11.35–11.36 s and 8.19–8.21 s), versus six plain 300-second timeouts.
It combines the objective row with normal certified cached-candidate
delivery and a 30-second preparation ceiling; row-only solves 2/6 and
candidate-only 0/6. The all-14 higher-resource screen remains negative
overall, with two gained four-resource solves and two lost fifteen-resource
solves. Automatic cuts remain limited to one/two resources; the new
combined path stays experimental. All 169 native tests pass.
