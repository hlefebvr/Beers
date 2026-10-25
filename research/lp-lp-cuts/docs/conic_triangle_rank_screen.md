# Three-clause conic rank cuts: three stored candidates

The source-only screen on 2026-10-25 finds three eligible conic-clause
triangles and three distinct union rank rows after pooling certificates per
instance. They occur on the `_5` and `_6` OR15 instances. Three of the six
same-instance stored-point evaluations violate a rank row. One triangle
already exists within a single stored point (`_6`, earlier stage).

Exact donor-decrease witnesses on `_6` establish additional content beyond
the complete common linear primal domain and every saved conic unit row for
that instance. Those witnesses fail both the recorded global radial floor
and the maximality necessary union. Accordingly this does **not** demonstrate
strengthening beyond either of those additional families. No LP, build,
native change, or timing run was performed, and the current native unit-cut
benchmark is unchanged.

## Continuous rank proof

Each exact conic certificate supplies a zero clause on a hyperedge

```
E = {('cap', receiver)} union {('y', donor): donor in D},
where w_('cap',r)=a_r-y_r and w_('y',j)=y_j.
```

All w coordinates belong to `[0,1]`, and at least one coordinate of each
hyperedge is zero. Take three hyperedges with nonempty pairwise intersections
and empty triple intersection. No single coordinate hits all three edges.
Two coordinates suffice: choose a coordinate in the first two edges'
intersection and one in the third edge. Therefore every feasible support
has at least two zero coordinates in the union U. For continuous coordinates,
the global unit boxes immediately imply

```
sum_(v in U) w_v <= |U|-2.
```

This is a rank-two clutter/hitting-set argument, with no integrality
assumption about actual x, y, or w. It is not a novelty claim.

Let R be the distinct receiver labels and D the distinct donor labels in U.
The exact original-coordinate row is

```
sum_(r in R) (x_partner(r)+y_r) - sum_(j in D) y_j >= 2-|D|.
```

Cap and donor roles are distinct hypergraph coordinates, even for the same
item. Such overlaps can cancel follower coefficients in the mapped row.
At least two receiver/donor role overlaps would make the rank row implied
by unit gates alone, since each pair `a_i-y_i+y_i=a_i<=1` already supplies
one unit of deficit. All three found rows have disjoint R and D, so this
gate-only obstruction is absent.

## Abstract box strictness

Choose one coordinate from each pairwise intersection. The empty triple
intersection makes these three coordinates distinct, and each belongs to
exactly two of the three edges. Give each chosen coordinate a zero-deficit
value `z=1-w=1/2`, and every other coordinate z zero. Each unit cover has
total deficit one and holds at equality, while the union has deficit only
`3/2`, violating the rank row by `1/2`. The exact replay checks this
construction and an explicit two-coordinate hitting set for each triangle.
This is strictness in the abstract unit-box relaxation. Full primal-domain
strictness requires the separate feasibility checks below.

## Complete census

The input comprises all 31 exactly replayed certificates on five instances,
two saved root points per instance. Pooling is allowed only after raw follower
matrices, profits and native follower names agree. Common leader/follower
data from the prior CGLP screen also pass exact profit and
`(resource-capacity, resource-row)` multiset checks. Every numerical package
and LP solver is absent from this script, which runs with `python3 -S`.

| Instance suffix | Earlier / root-done certificate counts | Earlier / root-done eligible triples | Pooled triples | Distinct union rows |
|---|---|---|---:|---:|
| `_10.dat-50` | 1 / 2 | 0 / 0 | 0 | 0 |
| `_5.dat-50` | 3 / 3 | 0 / 0 | 1 | 1 |
| `_6.dat-50` | 5 / 1 | 1 / 0 | 2 | 2 |
| `_7.dat-50` | 8 / 5 | 0 / 0 | 0 | 0 |
| `_9.dat-50` | 1 / 2 | 0 / 0 | 0 | 0 |

The earlier source stage retains the literal
`kRoot-kFirst-native-origin-unasserted` provenance. The later stage is
`kRootDone-before-deferred`. No exact earlier callback provenance is inferred.

The three rows use these native follower indices (names are `y<index>`):

| Instance | Receivers R | Donors D | RHS | Earlier violation | Root-done violation |
|---|---|---|---:|---:|---:|
| `_5` | 38,42,54 | 1,13,16,24,30,32,40,48,56,82 | -8 | -2.045106 | 0.226559 |
| `_6` | 28,46,54 | 2,22,26,30,35,55,56,59 | -6 | 2 | -1.784546 |
| `_6` | 21,28,54 | 2,22,26,30,35,55,56,59 | -6 | 1.921866 | -0.784546 |

Violations here use original stored coordinates and exact binary input
values; complete rational values are retained in the result. These are
guidance violations, not a closure-bound or performance claim. Each pooled
row is evaluated on both saved points for its instance. Different instances
are never mixed.

## Follower-feasible witness checks and limitations

For each triangle, enumerate the donor-only choices of one coordinate from
each pairwise intersection, requiring all three donors to be selected at the
source point. Change only those donor y values to at most `1/2`, after a
tiny exact monotone repair of pre-existing source residuals. The repair
clips unit boxes, scales leader x downward only if a leader budget needs it,
and scales follower y downward only if a resource needs it. These operations
use exact sums and ratios, without optimization. Every resulting witness is
checked against all original common linear rows and all pooled conic unit
rows for its instance.

On `_6` earlier, reducing either `{y26,y30,y55}` or `{y26,y30,y59}` gives:

- Exact feasibility for every leader budget, follower resource, unit box,
  and unit gate.
- Satisfaction of all six stored conic unit conflicts, including the one
  discovered at the later source point.
- Rank violation exactly `1/2` for R=`{28,46,54}` and approximately `0.421866`
  for R=`{21,28,54}`.

Thus these are real common-primal-domain witnesses beyond all **stored
conic unit rows**. They do not certify strictness beyond all possible conic
directions or other optimality families. The two witness profits are
16839.838294 and 16866.338294. Both are below the recorded exact certified
uniform-radial floor, approximately 22991.093323. That floor is read from
the existing `radial_policy/screen.json` certificate artifact; this follow-up
compares its exact recorded bound and does not rerun its certificate producer.

All nine donor-decrease witnesses checked across the three triangles fail
the recorded radial floor. They also fail the maximality necessary union
(`all gates tight OR some resource tight`), checked directly with exact
resource activities. Other native cut families were not replayed here.
No witness proves strictness after adding the global floor or maximality
constraints, and no native performance inference is warranted.

## Reproduction

```bash
python3 -S research/lp-lp-cuts/scripts/analyze_conic_triangle_rank.py --screen research/lp-lp-cuts/results/conic_exchange_or15/root-screen.json --common-screen research/lp-lp-cuts/results/conic_exchange_cglp_or15/screen.json --floor-screen research/lp-lp-cuts/results/radial_policy/screen.json --output research/lp-lp-cuts/results/conic_triangle_rank/analysis.json
python3 -S research/lp-lp-cuts/scripts/analyze_conic_triangle_rank.py --replay research/lp-lp-cuts/results/conic_triangle_rank/analysis.json
```

The saved result embeds exact inputs and their file hashes, every triangle,
deduplicated union row, abstract strictness proof, stored-point evaluation,
and all nine positive/negative donor-decrease witnesses. Replay reconstructs
the full enumeration and every witness check without optimization calls.
