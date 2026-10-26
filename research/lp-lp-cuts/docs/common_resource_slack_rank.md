# Rank cuts from a common resource-slack blocker

Status: bounded exact screen and synthetic strictness proof; a default-off
native child and tests are now prepared but unbuilt. No native timing or
novelty claim accompanies these results.
The fixed check replays72saved slack directions and31unit directions, groups
slack clauses into33instance/resource pools, and checks103triples. Exactly
one same-resource triangle appears. This differs from the earlier negative
whole-unit-pool rank screen: it retains a shared continuous resource residual
with coefficient equal to the zero-hitting rank.

## Proof and original-column row

Each independently certified direction gives a clause

```
[cap_i=0] OR [y_j=0 for some j in D] OR [r_s=0],
cap_i=a_i-y_i,  r_s=b_s-F_s*y.
```

Choose one common valid residual bound0<M_s and normalize r_s/M_s in[0,1].
Let E_k contain the remaining typed cap/donor blockers; repeated item IDs in
cap and donor roles are distinct coordinates. Let U be their distinct union,
N=|U|, and let t be a proven minimum number of zero coordinates hitting all
E_k. Then

```
sum_(v in U) z_v+t*r_s/M_s<=N.                         (1)
```

If r_s=0, this is just the unit-box sum. If r_s>0, each E_k contains a zero,
so at least t union coordinates are zero and sum z<=N-t. Adding
`t*r_s/M_s<=t` proves (1). A common consistent normalization is essential;
individual source rows need not have been emitted with it, since their
zero-clause proof is independently retained.

Three pairwise-intersecting edges with empty triple intersection have hitting
rank exactly2. They cannot share one zero; choosing a point from one pair
intersection and a point in the remaining edge hits all three. If R and D
are the distinct receiver/donor role sets, the original >= row is

```
M_s*sum_R(x_partner(i)+y_i)-M_s*sum_D y_j+2*F_s*y
    >=2*b_s-M_s*|D|.                                  (2)
```

This is a multi-receiver resource row; the existing single-receiver slack
append routine cannot be reused without changing its mapping. When a
certified floor supplies M_s<b_s, the floor-capped proof applies separately.
No integer leader or follower variable is assumed.

## Exact synthetic strictness beyond the complete old families

Use four items A,B,C,D with profits `(3/2,1,1,3/2)`, unit gates, and resources

```
2*yA+yB+yC+3*yD<=3,
yA+2*yB+yC+2*yD<=9/4,
yA+yB+2*yC+2*yD<=9/4.
```

Three strict directions are A replacing B, A replacing C, and D replacing
`(2/3)B+(2/3)C`. They respect both retained resources, strictly improve
profit, and increase only resource0. Their remaining edges are

```
{capA,yB}, {capA,yC}, {capD,yB,yC}.
```

Take `a=(3/4,3/4,3/4,1)`, `y=(0,3/4,3/4,0)`. Both retained resources are
tight, so maximality holds. Resource0 has residual3/2 and M=3. All three
plain slack rows hold at equality, but the rank row

```
3*xA+3*xD+7*yA-yB-yC+9*yD>=0
```

has LHS−3/4. Its normalized violation is1/4.

This point obeys **every** full-cone unit zero clause, hence all rank rows
derived from that complete unit family. A receiver B/C already has zero cap.
A donor A/D already has zero value. The only possible all-positive unit
blockers would use receiver A/D and donors drawn from B,C. Resource0 alone
requires donor profit at least2or3, exceeding receiver profit3/2, so no strict
full-cone direction can generate such a clause.

The point also obeys every plain one-resource slack linear row. For omitted
resources1/2 their residual is zero and the box sum suffices. For resource0,
a zero receiver/donor blocker makes the inequality automatic. Otherwise
receiver A permits supports{B},{C},{B,C}, all satisfying its linear row;
receiver D cannot use a singleton since retained coverage costs at least2,
and its pair row holds at equality. These exact finite cases are verified by
the script. Thus this is additional content beyond the complete old unit/rank
and plain slack linear families, not just beyond a few selected inequalities.
All leader unit boxes are allowed in this synthetic control; x=1 makes the
global optimum0. It establishes no separation beyond a positive profit
floor and gives no nontrivial global-bound/runtime example. Loose valid U=5
and floor0 hold at the point.

## Complete saved-pool result

The one actual triangle belongs to `OR30x100-0.50_6.dat-50`, resource2:

| Receiver | Positive donors |
|---:|---|
|28|2,26,35,55,56|
|46|2,30,55|
|54|26,30|

Its distinct role union has3receivers and6donors. Each edge is already in
the current native guidance family: it drops one donor from a saved earlier
successful selector support. The original supports are respectively
`{2,26,35,55,56,59}`, `{2,30,55,59}`, and `{22,26,30}`. No new selector LP or
wider donor-subset enumeration is needed to reproduce that family. Native
mining can nevertheless stop before retaining all three because it returns
after ten actually violated slack rows; bounded retention of certified
nonviolated clauses would be needed for a robust rank pool.

The earlier point has plain rank violation1.17991596; the saved root-done
point has−2.65721735. No saved unit edge or prior unit-rank union is contained
in the new typed union. This rules out only simple containment-plus-box
dominance, not arbitrary implication by the other original or generated rows.
Both points violate the supplied positive radial floor, so stronger
floor-capped violations there are not new floor-satisfying witnesses.

All four saved unit-rank objective-face witnesses remain unseparated: plain
violations range−0.944to−1.251, and the strongest weighted-floor normalization
still ranges−0.816to−1.194. The two saved slack-face witnesses likewise remain
negative (plain−1.529/−3.322; weighted-floor−1.421/−3.207). There is therefore
no demonstrated new real-instance feasible-face coverage or objective-bound
improvement yet. The synthetic result and one real pattern justify, at most,
a bounded default-off native mechanism experiment.

## Exact artifact and reproduction

`replay_common_slack_rank.py` uses Python standard-library arithmetic only.
It independently replays all72slack and31unit source certificates, checks
typed intersections, maps the rank row, evaluates all stored/synthetic
controls, and recomputes both exact min-cover floor caps. The compacted input
artifact retains source hashes and about1.3MB of proof inputs.

```
python3 -S research/lp-lp-cuts/scripts/replay_common_slack_rank.py \
 --screen research/lp-lp-cuts/results/slack_assisted_conic/posttiming-screen.json \
 --triangle-screen research/lp-lp-cuts/results/conic_triangle_rank/analysis.json \
 --rank-faces research/lp-lp-cuts/results/conic_rank_objective_face/witnesses.json \
 --floor-caps research/lp-lp-cuts/results/slack_assisted_conic/floor-capped-fixed.json \
 --slack-analysis research/lp-lp-cuts/results/slack_assisted_conic/analysis.json \
 --output research/lp-lp-cuts/results/common_slack_rank/fixed-screen.json
python3 -S research/lp-lp-cuts/scripts/replay_common_slack_rank.py \
 --replay research/lp-lp-cuts/results/common_slack_rank/fixed-screen.json
```

Generation plus replay took about0.57seconds, with zero optimization calls.
This is proof checking, not comparative native timing evidence.

## Proposed bounded native design and clean controls

Retain at most100independently certified slack clauses, including nonviolated
ones, under the existing10000candidate/five-second allowance. Ordinary slack
cut order and its first ten choices stay unchanged. Extra algebraic mining
must not launch selector LPs. Group clauses by resource and inspect at most
10000triples, independently recertifying source directions and their common
normalizer. Emit at most one actually separating rank row after all ordinary
base preparation finishes; do not let its insertion change base probes.

Treatment uses nominal total20but a fixed one-row reserve, so its base is19
(existing reservation yields9unit+10slack slots). Compare it to both:

- total19without the new child, measuring the rank increment over the same
  ordinary base row prefix;
- total20without the new child, measuring the end-to-end choice against the
  original full ordinary budget.

The extra algebraic collection time is genuine charged treatment overhead;
its first base rows/probes and selector counts need explicit matching tests.
If the reserve remains unused, report it; do not hide the lost ordinary row.
The generic global menu keeps its existing20-row cap. Plain child-off behavior
must remain unchanged. Native source, tests and timing are separate pending
work; no default activation follows from this note.

## Native review status

The default-off `HBS_CONIC_EXCHANGE_SLACK_RANK_THREE_CUTS` implementation
retains the proposed bounds and final-only insertion. Independent source
review checked the typed-union proof, outward arithmetic and tiny-term
compensation. Review fixes clamp invalid cut allowances before subtracting
the reserve, support identity leader maps in the insertion activity check,
and disable final insertion after a preparation exception. Central native
validation remains pending. Pure helper tests demonstrate positive rank
separation; the current producer prefix/control tests exercise an unused
reserve, so positive end-to-end producer delivery remains a coverage gap.

## Central validation and positive producer delivery

Source `ec59c9ec1` passed Release configure/build, all 32 focused and 222
registered bilevel cases, 2071 ordinary assertions in 116 cases, and C API.
The immutable executable/private library passed a seven-case mechanism
screen with 15 seconds per case, at most three concurrent single-thread
jobs. Actual rank rows were published for OR_7, OR_9 and sento1; none for
OR_10, OR_5, OR_6 or pb6. All seven reached the diagnostic time limit,
without error. These checks establish live delivery, not runtime value or
optimality. [Validation and mechanism artifacts](../results/common_slack_rank_native_validation/common-slack-rank-validation-summary.json)
are retained. The predefined four-arm 300-second comparison is queued;
its result remains pending and the default stays off.
