# Slack-clause hull: positive geometry, no native performance result yet

All six fixed CGLPs produced exactly certified separating cuts in 2.061
seconds total, within the ten-second allowance. Both old slack positive
controls separated. These cuts add geometry beyond the saved unit/slack
rows, their floor-capped variants and the common-resource slack-rank rows.
This differs from the earlier unit-only CGLP screen, which recovered only
the original box-sum rows. A small root-only native experiment is justified.
There is still no native bound, solve-time or all-family dominance result.

The independent audit replays all 34 disjunction terms using only Python's
standard library, with zero LP calls. It checks the exact Farkas combinations,
outward represented coefficients/RHS, original rational witness feasibility,
old-family evaluations and coordinate comparisons. All pass. Native
implementation and automatic activation remain separate decisions.

## Fixed experiment and proof

The [predeclared plan](slack_clause_hull_plan.md) uses exactly four saved
OR_6 rank-face points and two old OR_6 slack witnesses, one already certified
slack clause per point, at most six CGLPs and one solver thread. There was
no new clause/witness search or objective optimization. Every attempt
returned numerical status 0; the independent cut validity proof does not
depend on that status. The six calls and all exact work finished within
the budget, with no skipped or structurally nonseparable case.

The common domain P is the original primal packing polytope in `(a,y)`:
leader budgets transformed with `x=1-a`, all follower resources, `y<=a`,
and unit boxes. Original MPS/AUX parsing verified item names, gate partners,
profits, and each resource coefficient row **together with its capacity**
in the saved raw row order before optimization. The CGLP has no dual
variables, objective floor or incumbent cutoff.

For each term `A_t z<=b_t`, exact nonnegative multipliers imply
`(-mu_t A_t)z>=-mu_t b_t`. Set each common coefficient to the maximum of
the exact term coefficients and the common RHS to their minimum. Since
`z=(a,y)>=0`, this row is valid on every term. The final binary64 row
rounds coefficients upward and RHS downward. Hexadecimal binary64
multipliers, exact common rows and the represented rows are retained.
This is standard disjunctive/Farkas separation applied to the certified
slack clause; no mathematical novelty is claimed.

## Six results

All clauses use zero-based native follower-item and raw-resource indices.
Each clause is `a_i-y_i=0 OR some y_j=0 OR b_s-F_s y=0`.
Violations below use exact arithmetic and are displayed as decimals after
division by the row's coefficient L1 norm; positive means separated.

| Fixed point | Receiver / donors / resource | Terms | Selected plain slack | New CGLP | Best old unit rank | Best old floor-capped slack |
|---|---|---:|---:|---:|---:|---:|
| Rank low | 28 / 2,26,35,56,59 / 0 | 7 | −0.026442 | 0.043951 | 0.035714 | −0.016079 |
| Rank high | same | 7 | −0.039987 | 0.031739 | 0.035714 | −0.032744 |
| Rank profit 26000 | same | 7 | −0.028184 | 0.037223 | 0.035714 | −0.018223 |
| Rank profit 26400 | same | 7 | −0.029203 | 0.033492 | 0.035714 | −0.019476 |
| Slack control 0 | 54 / 30 / 3 | 3 | 0.050100 | 0.151328 | 0 | 0.057686 |
| Slack control 1 | 21 / 55 / 14 | 3 | 0.074021 | 0.168726 | −0.058943 | 0.085754 |

The two control violations are 3.021 and 2.279 times their selected plain
slack-row violations after L1 normalization. This is a substantial geometric
change, rather than a floating-point identity discrepancy. All six exact
new coefficient/RHS pairs fail the positive-multiple test against **every**
one of the 82 saved old rows: 6 units, 23 plain slack, 46 floor-capped
slack, 2 unit-rank, 1 common-slack-rank, 2 floor-capped common-slack-rank
and 2 global floors. Nonproportionality alone does not prove nonimplication.

The new rows are dense: their exact `(a,y)` support sizes are respectively
83, 82, 85, 81, 82 and 85. Tiny exact residual coefficients are retained.
The audit artifact gives every exact coordinate, the follower/gate-partner
names, and the translated original `(x,y)` row. For
`gamma_a a+gamma_y y>=delta`, that translation is
`-gamma_a x_partner+gamma_y y>=delta-sum(gamma_a)`.
No displayed or delivered row was sparsified to obtain these results.

## What is stronger, and what remains undecided

All four rank-face points exactly satisfy P, all 6 saved unit rows, all 23
plain slack rows, all 46 floor-capped slack rows, both constant global
floors, the common-resource slack-rank row and its two floor-capped
versions. A new CGLP cut separates each. These are exact witnesses that
the corresponding new cut is not implied by that combined saved profile.
That profile excludes the separately measured, default-off unit-rank
family. The four points violate one old unit-rank row by exactly 1/2.
They do not establish strictness after adding both old unit-rank rows.

The strongest cross-family example is the **single three-term cut from
slack control 0**. It separates the existing rank-low, profit-26000 and
profit-26400 witnesses by normalized amounts 0.062695, 0.052424 and
0.046418. Those witnesses obey all saved slack/floor-cap/common-rank
rows listed above. The same cut also separates its own slack-control
point, which obeys both old unit-rank rows, all units, both floors and
all common-slack-rank rows and their caps. Thus this one cut is not
implied by either of those two saved profiles individually. It covers
false faces addressed separately by the old slack and unit-rank families.

The other three-term control cut also separates a point satisfying both
unit-rank rows. Consequently the two strongest cuts are **not already
implied by P plus the old unit-rank family**, even with the saved units,
constant floors and common-slack-rank rows added. The four seven-term
cuts have no such unit-rank-satisfying separating witness among the six;
their implication by that profile remains undecided.

Every selected witness violates either an old plain-slack row or an old
unit-rank row. There is therefore **no witness satisfying the intersection
of all 82 old rows**. Whether a new cut is implied by that full intersection
remains unresolved. No implication LP was run during this audit, and a
missing separating witness is not a proof of implication. The two slack
controls violate 3/2 plain slack rows respectively, and 6/4 corresponding
floor-capped rows; those violations are retained explicitly.

These conclusions concern saved row families and constructed points.
They do not show separation at the solver's current root after its actual
cut/heuristic processing, or validity beyond the stated packing domain.
The floor-cap conclusions inherit the prior certified global-floor
premises. They do not address every possible pointwise follower-policy
inequality or every exchange direction.

## Narrow next native experiment

The three-term singleton-donor slack clauses give the clearest next target:
one of their cuts separates witnesses beyond the complete saved ordinary
slack profile, while avoiding a seven-term disjunction. A default-off,
root-only prototype should select at most one independently certified
singleton-donor clause with three strictly positive current blockers,
solve at most one bounded original-primal CGLP, independently certify its
common row, and append at most one actually violated cut. Retain the
original ordinary-cut budget; the earlier fixed one-row rank reserve lost
solves. Do not implement node tableau handling to obtain this first test.

All auxiliary work must share a small charged root allowance. Numerical
LP multipliers are only guidance: finite nonnegative choices permit an
outward Farkas certificate even after a time limit. Use original verified
primal row/column and gate maps, upward coefficient enclosures, downward
RHS enclosures and proper unit-box tiny-term compensation. Ordinary
presolve can transform an eagerly appended original-model row.

Require a live separation control and known feasible follower optima
before testing actual root progress after the existing ordinary rows and
radial floor. Only a nonvacuous root-bound/closure result should lead to
an end-to-end timing comparison. The current six-point geometry supports
that bounded experiment; it does not yet support a default or speed claim.

## Artifacts and zero-LP reproduction

The [original screen](../results/slack_clause_hull/screen.json) retains all
six CGLPs and exact certificates. The
[independent audit](../results/slack_clause_hull/audit/analysis.json)
contains every exact new coordinate, comparisons against all old rows,
the full 6-by-6 cross-witness table and explicit nonimplication witnesses
for each saved profile. The
[six-case TSV](../results/slack_clause_hull/audit/six-cases.tsv) retains
unrounded rational normalized violations.

```sh
python3 -S research/lp-lp-cuts/scripts/prototype_slack_clause_hull.py \
  --replay research/lp-lp-cuts/results/slack_clause_hull/screen.json
python3 -S research/lp-lp-cuts/scripts/analyze_slack_clause_hull.py \
  --screen research/lp-lp-cuts/results/slack_clause_hull/screen.json \
  --output research/lp-lp-cuts/results/slack_clause_hull/audit
```

Both commands use exact algebra only and make zero optimization calls.
The first audit replay took about 0.8 seconds and the combined coordinate/
cross-witness audit about 1.4 seconds. These are validation costs, not
comparative native timings. Original run, replay observations and source
hashes are retained in
[audit provenance](../results/slack_clause_hull/audit/provenance.json).
