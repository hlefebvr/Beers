# Whole-pool conic rank certificates: no additional saved-pool rows

The source-only check evaluates exactly 15 fixed sets: each of ten saved
OR15 point pools and each of five complete instance pools. Uniform and
local-degree fractional packing certificates give required zero counts only
one or two. Every resulting rank row is already implied by saved unit or
triangle rows and global unit boxes. There is no new row to implement or
new unit/triangle-satisfying witness to seek for these certificates.

Thirty exact packing certificates and all stored-point evaluations replay
with zero LPs. Generation and replay are small standard-library checks;
there is no edge-subset enumeration, hitting-set search, native edit or build.
The combined checkpoint took approximately 0.12 seconds.

## Exact continuous rank certificate

Each valid conic direction supplies a zero clause on the blocker hyperedge
`E={('cap',receiver)} union {('y',donor)}`, where cap means `a_i-y_i`.
Every coordinate w belongs to `[0,1]`; every edge contains a zero coordinate.
For any nonnegative edge weights satisfying

```
sum_(edges incident to v) lambda_edge <= 1 for every blocker coordinate v,
```

let Z be the actual zero-coordinate set. Counting each edge through its
zero coordinates gives

```
sum_edges lambda_edge
    <= sum_(v in Z) sum_(edges incident to v) lambda_edge
    <= |Z|.
```

The **number of actual zero coordinates** is an integer, even though every
original variable is continuous. Therefore `q=ceil(sum lambda)` is a valid
lower bound on that count, and

```
sum_(v in union) w_v <= |union|-q.
```

This ceiling relies on the true zero-clause union. It is not valid merely
by rounding a bound on fractional deficits in the relaxation of unit rows.
No integrality of x, y or w is assumed. This is the standard fractional
packing/hitting-set rank principle; publication novelty is not claimed.

Writing R and D for distinct cap and donor labels gives the original row

```
sum_R (x_partner(r)+y_r) - sum_D y_j >= q-|D|.
```

Cap and donor roles remain distinct even when their item indices agree;
their mapped follower coefficients can cancel. Deduplication of identical
clauses happens before degree counting.

## Two predetermined feasible weight choices

Uniform weights are `lambda=1/dmax`, giving `q=ceil(k/dmax)`. For the second
choice, set

```
lambda_E = 1 / max_(v in E) degree(v).
```

For a fixed vertex v, every incident weight is at most `1/degree(v)`, so
their sum is at most one. This can improve the exact fractional total
without solving a packing LP.

The replay uses common denominator `232792560=lcm(1,...,20)`. Every edge
numerator and every incident-load sum is checked by integer arithmetic.
Accumulated numerators require **64-bit**, not 32-bit, arithmetic in a native
implementation. This prototype explicitly refuses degrees outside 1..20;
the present maximum is 12. No rational approximation is accepted silently.

## Complete fixed-set results

Instance suffixes identify `OR30x100-0.50_<id>.dat-50`. The earlier source
stage retains its `native-origin-unasserted` provenance.

| ID / pool | Distinct edges k | dmax | Uniform total | Local-degree total | Both ceilings |
|---|---:|---:|---:|---:|---:|
| 10 earlier | 1 | 1 | 1 | 1 | 1 |
| 10 root done | 2 | 2 | 1 | 1 | 1 |
| 5 earlier | 3 | 3 | 1 | 1 | 1 |
| 5 root done | 3 | 2 | 3/2 | 3/2 | 2 |
| 6 earlier | 5 | 4 | 5/4 | 5/4 | 2 |
| 6 root done | 1 | 1 | 1 | 1 | 1 |
| 7 earlier | 8 | 8 | 1 | 1 | 1 |
| 7 root done | 5 | 5 | 1 | 1 | 1 |
| 9 earlier | 1 | 1 | 1 | 1 | 1 |
| 9 root done | 2 | 2 | 1 | 1 | 1 |
| 10 pooled | 3 | 3 | 1 | 1 | 1 |
| 5 pooled | 6 | 4 | 3/2 | 11/6 | 2 |
| 6 pooled | 6 | 5 | 6/5 | 5/4 | 2 |
| 7 pooled | 12 | 12 | 1 | 1 | 1 |
| 9 pooled | 3 | 3 | 1 | 1 | 1 |

The `_7` instance has 13 saved certificates but only 12 distinct clauses.
Local-degree weights improve two fractional totals but no ceiling. All
31 source directions are independently replayed before these fixed checks.

Every rank-one whole-union row follows from any one included unit clause
plus the other coordinates' unit bounds. Of the four rank-two rows:

- `_5` root done contains two disjoint unit edges, for receivers y54 and
  y84. Their unit rows imply a deficit of two on their union, and the
  remaining global boxes extend that to the whole pool union.
- `_6` earlier and pooled, and `_5` pooled, each contain the blocker union
  of an already certified three-clause rank-two row. That triangle row
  plus the remaining global boxes implies the whole-pool row.

The replay verifies these implications through explicit contained unions
or the two fixed disjoint clauses, without searching subsets. Rank-two
stored-point violations include two on `_5` root done, two on `_6` earlier,
and approximately 1.921866 for pooled `_6` at its earlier point; they add
no separation beyond the established rows. The complete artifact evaluates
all 15 generated rows at both same-instance points and stores exact fractions.

## Scope and possible later reuse

This is a negative for these two predetermined weight choices on these
15 complete pools. It does not exclude useful ranks from different edge
subsets, a richer certificate pool or different nonnegative packing weights.
No such search was performed.

The proof also accommodates certified resource-slack blocker coordinates
later. A common resource role needs one consistent valid unit normalization
when identified across edges. Treating repeated roles as independent copies
is a safe relaxation but can weaken the rank. Any mixed cap/donor/resource
mapping still needs outward-safe coefficient and RHS handling. No change to
the initial native slack child is proposed from this negative screen.

## Reproduction

```bash
python3 -S research/lp-lp-cuts/scripts/replay_conic_pool_rank.py --conic-screen research/lp-lp-cuts/results/conic_exchange_or15/root-screen.json --triangle-screen research/lp-lp-cuts/results/conic_triangle_rank/analysis.json --output research/lp-lp-cuts/results/conic_pool_rank/fixed-pools.json
python3 -S research/lp-lp-cuts/scripts/replay_conic_pool_rank.py --replay research/lp-lp-cuts/results/conic_pool_rank/fixed-pools.json
```

The result retains exact source inputs and hashes, canonical hyperedges,
30 integer-numerator certificates, explicit dominance proofs, mapped rank
rows and all 30 same-instance guidance evaluations. Replay reports 15 fixed
pools, 30 certificates, and zero new rank rows beyond the saved families.
