# Higher-resource OR continuation

Research remains active on the five fifteen-resource cases. This report records
completed evidence; it does not claim useful cuts for every OR instance.
All new methods currently operate at the root. Main branching policies remain
unchanged. Preparation, probes, certificates and optional primal submission
are included in the 300-second instance limit.

## Repeated positive subsets

The compact price formulation plus the normally certified cached primal solves
all six five-resource LUNGO OR instances at the root, for each of three paired
seeds. Plain solves five of six in each seed. All fifteen common-solved
comparisons improve. This is a combined bound/heuristic result, not cut-only.

| Paired seed | Plain solved | Compact+primal solved | Common sgm(1) speedup | Common sgm(10) speedup |
|---:|---:|---:|---:|---:|
| 0 | 5/6 | 6/6 | 3.616 | 3.723 |
| 1 | 5/6 | 6/6 | 3.806 | 3.870 |
| 2 | 5/6 | 6/6 | 3.772 | 3.832 |

The seed-1 times, representative of the stable preparation-dominated new arm:

| Instance | Plain seconds | Compact+primal seconds |
|---|---:|---:|
| OR10x250-0.50_1.dat-50 | 21.31 | 9.65 |
| OR10x250-0.50_2.dat-50 | 21.77 | 10.76 |
| OR10x500-0.50_10.dat-50 | 300.01 TL | 50.45 |
| OR10x500-0.50_2.dat-50 | 227.53 | 38.47 |
| OR10x500-0.50_8.dat-50 | 177.38 | 29.41 |
| OR10x500-0.50_9.dat-50 | 151.00 | 30.20 |

The hard instance's timeout comparison is censored. The new method uses the
two-lower-plane projected price relaxation, a 60-second preparation ceiling,
and bounded work scale10. It adds one objective row and offers one cached
candidate through ordinary bilevel certification; no private dual bypasses
that certification. The earlier two four-resource positives remain in
[their separate report](HIGHER_RESOURCE_REPORT.md); those repeated runs used
the original price formulation and a 30-second ceiling.

For the29-resource instance `OR30x500-0.50_5.dat-0`, the radial-policy bound
alone closes the problem at the root. Seed0 in the three-job OR12 cohort takes
0.56s versus9.84s plain. Two additional isolated matched pairs (one job each)
confirm speedups17.930x and17.825x. Compare each isolated pair internally;
its contention setting differs from the earlier three-job cohort. The radial
method injects no primal candidate. It solves one availability LP and one
Charnes–Cooper LP per resource, and certifies every branch before adding its
single objective row.

## Complete fifteen-resource comparison remains mixed/negative

All five cases were included in every configuration, one paired seed0,
300seconds, jobs3/thread1, one immutable3a4c263e6 executable/private library.

| Configuration | Solved | Common sgm(1) candidate/plain | Common sgm(10) candidate/plain |
|---|---:|---:|---:|
| Plain | 4/5 | 1 | 1 |
| Uniform radial | 5/5 | 1.0061 | 1.0077 |
| Optimized weighted radial | 5/5 | 1.0770 | 1.0777 |
| Uniform radial + leader CGLP | 4/5 | 1.0432 | 1.0446 |
| Optimized radial + uniform/weighted leader CGLP | 4/5 | 1.0855 | 1.0876 |

Both radial bounds gain the `_7` solve, but other cases regress. The optimized
bound solves `_7` in269.70s; the weighted leader-CGLP version instead times
out. Weighted CGLP slows `_9` from194.37 to279.58s. No family-wide runtime
improvement is established, and no regression was filtered out. See the
[complete table and all-pair audit](../results/or15_continuation/screen25-report.md).
All25 timing logs pass status/reference/all-ten-pair checks.

The full-five-case local-policy comparison completed on a separately
validated/pinned b31dbe8de build. It compares uniform/global/local policy
directions at captured root leaders; selecting a follower-optimal local
policy matches the follower value at that point in exact arithmetic, but
this does not guarantee convex-hull separation or better runtime. Its source
passed189 native tests, including actual valid-policy generation and LP/MIP
controls. All three arms solved4/5. Uniform/local CGLP common ratios are0.98644/0.98726
(sgm1/sgm10), with two cases faster and two slower; adding the optimized
policy gives ratios1.09757/1.09957. No convincing family-wide gain is established.
All15 logs/18 preflights and pairwise checks pass; the three campaigns are finalized.

An objective-lifted CGLP is implemented separately and passed193 native tests. The first two20-point screens
passed exact replay, but every real-instance cut had beta=0: these were
leader-only directions. Only the analytic control established a nonzero
objective coefficient. Bounded-width normalization removes the objective coordinate's scale bias in
the prototype: all20 floor-lifted cuts and10 of20 captured-coordinate cuts now
have nonzero beta, with all certificates exactly replayed. Native `_6` preparation
adds three nonzero-beta rows whose diagnostic requirements exceed the known
floor at the sampled leaders. Its60s final gap is5.92%, versus4.92% for the
previous local leader-CGLP mechanism diagnostic; these are not matched runtime
verdicts. The complete four-configuration native sweep has finished: all arms solve4/5.
Uniform value lifting has common candidate/plain sgm1/sgm10 ratios0.98423/0.98503,
local value lifting0.99132/0.99210, and optimized/local value lifting
1.06288/1.06345. The small aggregate changes do not establish a useful
family-wide improvement. Neither point separation nor an analytic strictness
example establishes actual root closure or runtime.
See [the formulation and prerequisites](value_lifted_radial_design.md).

## Deferred delivery is being measured

A default-off experimental path computes the same uniform radial floor but
adds it after ordinary root cuts and heuristics, immediately before root
queue creation. It preserves the existing cut pool and delivers one tracked
global objective row without changing branching or heuristic policies. This
isolates whether early insertion loses useful ordinary cuts. Preparation and
the extra LP solve remain charged to the instance deadline.

The source89b03d637 implementation passes198 bilevel tests and116 ordinary
HiGHS test cases (2071 assertions). Tests exercise offset transfer, negative
right-hand sides, stale-registration refusal, parallel-row pool handling,
and safe refusal of unsupported presolve objective recovery. On the actual
`OR30x100-0.50_6.dat-50`60-second diagnostic, insertion retains119 baseline
pooled cuts and243 rows, raises the immediate relaxation objective from
17625.84 to22991.09 in0.0023seconds, and finishes with a4.56% gap. This is a
mechanism diagnostic, not a matched speedup claim.

The predefined complete five-case plain/early/late comparison finished on
seed0,300seconds,jobs3/thread1, one immutable private pin. All18 preflights
and15 logs pass status/reference/all-three-pair checks; all three runs are
finalized. Plain and early each solve5/5; late solves4/5. Late improves `_7`
from299.45 to178.57seconds but loses `_5` (139.78seconds to300-second timeout
with0.748% gap). Three other common solves are slower. Thus its favorable
common-solved sgm1/sgm10 ratios0.92037/0.91899 exclude a lost solve and do not
justify blanket activation. Early has common ratios0.99523/0.99631 and is
also mixed. Every case and regression is in the
[full table](../results/or15_deferred/per-instance-table.md).
Automatic activation remains unchanged; the `_7` result needs repeats.
See [delivery contract and safeguards](deferred_objective_floor_design.md).

## Automatic detection and current activation

The shared raw-model detector recognizes zero-sum unit-cap packing
interdiction from coefficients: nonnegative leader-only budgets, positive
follower profits and resource capacities, and a bijection of unit caps
`x_partner+y_i<=1`. It refuses unsupported linking rows, signs, dimensions,
bounds and index layouts. No instance name identifies a supported case.

The current radial certificates additionally require dense positive follower
resource coefficients and a positive residual availability budget to bound
the Charnes–Cooper scale. Each resource branch must certify; incomplete
coverage installs no row. The scalar/vector global bounds remain relaxation
bounds for MIP–LP, while continuous-leader cached-primal registration and
incumbent-dependent CGLP preparation are refused for integer target leaders.

Automatic price activation now includes the repeatedly positive LP-LP
four/five-resource presets, with ordinary cached-primal certification. A
single-budget larger-resource radial path activates only on guarded gap
closure. The complete automatic35-case census is positive,35/35versus32/35.
Fifteen-resource experimental paths remain off by default.
Mathematical eligibility is detectable; eligibility alone does not predict
runtime improvement on the fifteen-resource family. An exact redundancy
audit found all134 resource rows across the remaining12 OR models genuinely
nonredundant, so exact row removal does not reduce those models to the easy
one/two-resource setting.

## Provenance and literature

The completed OR12 screen has30 logs/18 passing known-objective preflights.
Its follow-up has53 logs/66 passing actual-configuration/seed preflights,
unchanged executable/library/input hashes and zero status/reference/all-pair
flags. The13 follow-up campaigns are finalized with raw logs and parameters
in the evaluation feature branch; all previously available live run names
remain in its database. See [OR12 artifacts](../results/or12_continuation/)
and [follow-up artifacts](../results/or15_continuation/).

These methods use established continuous-knapsack price theory,
Charnes–Cooper transformation, McCormick relaxation and disjunctive programming.
No general-principle or first-in-literature novelty is claimed. Sources and
precise distinctions are in [the literature review](literature.md),
[radial formulation](radial_policy_bound.md), and
[objective-lifted design](value_lifted_radial_design.md).

## Joint primal maximality diagnostic

The necessary follower-optimality union “all gates tight, or a follower
resource tight” gives16 terms on these models and cuts in actual leader
availability/follower coordinates. A standalone observation harness preserves
the full solver driver and captures first-public-root and exact native
end-of-ordinary-root points. On all five cases, both captured points separate:
all10 cuts have exact repaired violations0.162–0.185 under unit L1 scaling.
All160 term certificates replay exactly against raw input hashes. No
incumbent cutoff or radial approximation enters their validity.

This establishes separation, not runtime value or native closure. The native
producer passes all202 bilevel tests behind a default-off gate. A20-second
OR15_6 diagnostic adds3 joint rows with48/48 repaired term certificates in
8.94seconds. This is a mechanism check, not a matched runtime result. See
[proof, prerequisites and prototype](primal_maximality_cuts.md).

## Compact fifteen-resource follow-up is negative

The full five-case compact60-second/workscale10 plus certified cached-primal
screen also finished on the same89b03d637 pin, seed0,300seconds,jobs3/thread1.
It solves4/5 against the immediately preceding plain5/5. Every common solve
is slower; common sgm1/sgm10 candidate/plain ratios1.37926/1.37958. It loses
`_7` at1.26% gap. All10 paired logs and12 actual-configuration preflights
(six reused controls) pass; none of the regressions is discarded. See the
[complete table](../results/or15_compact/per-instance-table.md).

A new competitive-price simplex mixing relaxation improves allfive initial
price LP bounds by roughly15–17%, with all10 exact finite-box certificates
replayed. This alone does not establish runtime; the resulting bounds remain
below uniform radial floors. See the [proof and direct-KKT extension](price_simplex_mixing.md).

## Joint maximality timing remains mixed

The full native three-arm seed0screen and predeclared full-cohort paired
seed1/2repeats completed35logs/42preflights, all audited and finalized.
Jointcutsalone are negative. Joint+radial solves14/15 versus14/15 controls,
exchangingseed0_7gainfor_5loss. The13common-solved ratio0.95246 omits both
failures; theall15capped-time ratio1.00793 is slightlyworse. No reliable
structural activation criterion is established. The ten-second allowance
installs2rows in3runs and3rows in17runs, so actual row counts are retained.
See[allcases,seeds,bounds,nodes andlimits](MAXIMALITY_TIMING_REPORT.md).

Direct KKT competitive-price mixing and per-price-box mixing are now being
implemented and tested separately. Automatic activation for already
repeated positive four/five-resource price methods is being validated;
15-resource experimental methods remain off by default.

## Automatic policy census is complete and positive

All70logs/12preflights pass. The automatic arm solves35/35 versus32/35,
gaining the four-resource pair and hard five-resource case, losing none.
Common32 shifted mean ratios are0.385326/0.525139 (candidate/control), with
29faster and3tiny slower cases. All30expected objective rows fire; all8
higher-resource cached candidates pass ordinary certification and receive
credit. The five15-resource models have no new default producer and identical
paired node trajectories. No manual per-instance flag is needed. See the
[full census and prerequisites](AUTO_HIGHER_OR35_CENSUS_REPORT.md).

The separate20log/24preflight direct-mixing comparison is negative: direct
4/5 versuscontrol5/5, commonratio1.20087; direct+radial5/5 butratio1.12926.
See[allfourarms and root/probe diagnostics](DIRECT_PRICE_MIXING_TIMING_REPORT.md).
Combined price/leaderRLT exactly improves its constituent LP relaxations,
but allfive resulting bounds remain below the much cheaper radial floor;
[complete saved diagnostic](../results/or15_joint_price_rlt/) includes the
initial_7timeout and separate exact completion. No native integration follows.

Conic multi-donor conflicts are the next experiment. All31violations across
all10actual OR15 root points certify exactly, with2–6donors and no individually
profitable donor overlap on those supports. The native implementation passes
221bilevel tests, including live bad-face fathoming and continuous-follower
guards; actual native timing remains pending. This specializes established
improving-direction disjunctions and makes no general novelty claim.


## Complete conic exchange repeats and next ablation

The original conic unit-cut experiment is now complete across all five
OR15 cases and seeds0–2:60logs/72known-objective preflights, zero auditflags.
Conic/control solves14/15 each, with13common (11faster/2slower), common
sgm1 ratio0.9211 and all15capped ratio0.9346. Gainedseed0_7 and lostseed1_7
are both retained. Conic+radial solves13/15 versus14/15control; broad
automatic activation remains unsupported. Case_5 conic/control is faster
in all3seeds (pooledratio0.7536), while case_6 is effectivelyflat and_7
remainsunstable. See [complete report](CONIC_EXCHANGE_TIMING_REPORT.md).

Rank-three Release source passes221hbs/4focusedtests and tenactual mechanism
checks; incremental unit/rank × radial off/on five-case300s timing is
running on immutable35f939862. A separate slack-assisted direction child
is under implementation; its exact prototype mines72directions with1–5
donors, but real runtime value is unmeasured. No new automatic15 policy
has been installed.
