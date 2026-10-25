# Conic rank strictness after constant radial floors and maximality

A cheap three-clause union rank row has additional geometric content on
objective faces surviving both recorded radial floors, maximality, all saved
conic unit rows, and the recorded incumbent cutoff. This strengthens the
earlier donor-decrease witness evidence, but establishes no native bound or
runtime gain. No LP or solver was used.

For `OR30x100-0.50_6.dat-50`, use the already exactly certified rank row

```
sum_(r in {28,46,54}) (x_partner(r)+y_r)
    - sum_(j in {2,22,26,30,35,55,56,59}) y_j >= -6.
```

Its three-clause hitting-number proof and original certificates are in
[the rank screen](conic_triangle_rank_screen.md). The next native candidate
would simply enumerate eligible triples in the cached certified unit pool,
deduplicate their union rows, and deliver small integer rows. This requires
no additional selector LP or blocker CGLP. Runtime remains unmeasured, and
implementation/activation is a separate decision.

## Exact objective-face construction

Start with the previous exact feasible witness obtained by reducing donors
`y26,y30,y55` to one-half. Freeze every receiver and donor coordinate in the
rank row. On remaining follower coordinates, a deterministic fill increases
one coordinate at a time by the minimum of its gate headroom, each genuine
resource residual divided by its resource coefficient, and each affected
unit-conflict residual divided by its positive coefficient. Every operation
is exact rational arithmetic. Decreasing a receiver cap slack helps a unit
row and imposes no upper-step restriction.

Two simple fill orders give these endpoints:

| Endpoint | Construction on free coordinates | Profit | Tight raw resource | Rank violation |
|---|---|---:|---:|---:|
| Low | Start free y at zero; increasing `p_i/F_9i` order | 25315.907442 | 9 | 1/2 |
| High | Start at prior witness; decreasing profit order | 30633.421100 | 9 | 1/2 |

Both pass every common leader/follower linear constraint and all six stored
conic unit cuts. Both have the same availability and the same rank-row
coordinates. Resource index 9 is in the saved native raw-resource ordering,
with capacity 25037.

For any target objective T between the endpoint profits, choose exact
`theta=(T-profit_low)/(profit_high-profit_low)` and take the convex combination
of the follower vectors. Every common linear row and every unit conflict
remains satisfied. Resource 9 stays exactly tight, so the original maximality
union itself remains satisfied, not merely its relaxation. Frozen rank
coordinates keep violation exactly one-half.

The artifact supplies exact targets 26000 and 26400. Both satisfy:

- Every original leader budget, follower resource, unit box and gate.
- All six saved conic unit conflicts for the instance.
- The maximality necessary union, through exact resource-9 equality.
- The recorded exact uniform radial floor, approximately 22991.093323.
- The recorded exact optimized weighted radial floor, approximately
  24474.335357.
- The recorded reference incumbent cutoff 26443.0020662.

Thus the rank row is not implied by this combined relaxation even on a
fixed objective face below the recorded incumbent. The proof is entirely
primal and algebraic; no integrality assumption is used.

## Material limit: stronger pointwise policies

At the same availability, the uniform radial feasible follower response has
profit approximately 32442.888444. Both objective-face witnesses fail that
pointwise policy-value condition. Consequently they do not establish
strictness beyond the complete radial-policy cutoff union or every prior
policy/CGLP family. The evidence concerns the two **constant** radial floors,
maximality and all **stored** conic unit rows. Other native rows were not
replayed. This caveat matters when choosing a matched experimental arm.

## Reproduction and exact replay

```bash
python3 -S research/lp-lp-cuts/scripts/replay_conic_rank_objective_face.py --rank-screen research/lp-lp-cuts/results/conic_triangle_rank/analysis.json --radial-screen research/lp-lp-cuts/results/radial_policy/screen.json --weighted-screen research/lp-lp-cuts/results/radial_policy/weighted_screen.json --output research/lp-lp-cuts/results/conic_rank_objective_face/witnesses.json
python3 -S research/lp-lp-cuts/scripts/replay_conic_rank_objective_face.py --replay research/lp-lp-cuts/results/conic_rank_objective_face/witnesses.json
```

Replay verifies every exact direction, the rank proof, both deterministic
fill passes, both interpolations, all primal rows, every stored unit row,
constant floors, cutoff, maximality equality and the pointwise-policy caveat.
Four witnesses replay successfully. The combined generation and replay took
approximately 0.23 seconds as a small source-only algebra check, not a timing
measurement. The result retains source hashes and complete rational witnesses.
