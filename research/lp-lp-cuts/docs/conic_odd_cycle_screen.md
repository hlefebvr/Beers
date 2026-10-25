# Conic donor odd-cycle rank: valid construction, empty stored graph

The source-only follow-up on 2026-10-25 finds no applicable odd cycle in
the complete saved 31-certificate OR15 set. Exactly one certificate has two
donors. Consequently there are zero triangles, zero five-cycles, zero
seven-cycles, and zero cycles of any length. No LP, native edit, build, or
timing run was performed. Hold this extension pending actual graph support;
the result does not change the unit-conflict benchmark configuration.

## Continuous rank inequality

Let a simple odd donor cycle have length `l=2t+1`, with vertices `v_i` and
edge i carrying an exactly certified receiver `r_i`. Each two-donor conic
direction proves the clause

```
s_ri=0 OR y_vi=0 OR y_v(i+1)=0, where s_r=a_r-y_r.
```

Every coordinate is continuous in `[0,1]`. Define S as the set of cycle
vertices whose donor coordinate is positive. Every edge with both endpoints
in S forces its receiver slack to zero. With `e_cycle(S)` such edges,

```
sum_edges s_ri + sum_cycle y_vi <= l-e_cycle(S)+|S| <= l+t.
```

For a proper subset S, `|S|-e_cycle(S)` counts its runs around the cycle;
there are at most `floor(l/2)` runs. For S equal to all vertices the
difference is zero. This proves the rank inequality over the complete union
of unit boxes; it assumes no integrality of the actual leader or follower
variables. Repeated receiver labels are safe: treating each edge's receiver
slack as an independent copy enlarges the allowed set, so the same upper
bound remains valid when copies represent the same coordinate.

Substitution `a_r=1-x_partner(r)` gives the original-coordinate cut

```
sum_edges (x_partner(ri)+y_ri) - sum_cycle y_vi >= -floor(l/2).
```

Repeated receiver labels produce the corresponding repeated coefficients.
This is a classic odd-cycle/clutter-rank strengthening of unit conflict rows;
no publication novelty is claimed.

## Exact strictness control

For any odd cycle, the relaxation with every receiver slack equal to one
and every cycle donor coordinate equal to one-half satisfies each unit
conflict at equality: `1+1/2+1/2=2`. Its rank activity is `3l/2`, exceeding
`floor(3l/2)` by one-half.

The artifact includes an actual three-resource, six-item packing construction
that certifies all three triangle clauses. Three donor columns are
`(3,1,1)`, `(1,3,1)`, `(1,1,3)`, each with profit one. Each receiver column
is the average of the adjacent donor columns and has profit `3/2`. Every
edge uses exact donor weights `(1/2,1/2)`, covering its receiver resource
column with donor profit cost one. Capacities `(5,5,5)` make the guidance
point with zero receiver activity and half donor activity feasible. All
availability values are one. Thus all three unit conflicts are at equality,
while the exact rank violation is `1/2`. This establishes additional valid
relaxation content, with no real-instance performance implication.

The no-LP checker exhausts the 8, 32, and 128 possible positive donor supports
for cycle lengths 3, 5, and 7, respectively. All 168 support bounds agree
with the formula above. It also replays every synthetic resource/profit
certificate and the exact strictness violation.

## Complete stored-root graph census

Certificates are grouped by instance and pooled across both saved root
points, since exact directions are global for the same raw follower data.
The checker confirms raw resource matrices, profits and follower names agree
before pooling, and replays all 31 source certificates. Parallel certificates
with the same receiver and donor pair are deduplicated. Different instances
are never pooled.

| Instance suffix | Source points | Two-donor edges | Triangles | Five-cycles | Seven-cycles |
|---|---:|---:|---:|---:|---:|
| `_10.dat-50` | 2 | 0 | 0 | 0 | 0 |
| `_5.dat-50` | 2 | 0 | 0 | 0 | 0 |
| `_6.dat-50` | 2 | 0 | 0 | 0 | 0 |
| `_7.dat-50` | 2 | 1 | 0 | 0 | 0 |
| `_9.dat-50` | 2 | 0 | 0 | 0 | 0 |

The sole edge comes from `OR30x100-0.50_7.dat-50`, stage
`kRootDone-before-deferred`. Its receiver is `y18`, donors are `y58,y83`,
and exact weights are `105882761671/137438953472` and
`453380845727/1099511627776`. The original certificate and complete source
point are preserved in the result. There is no cycle row to evaluate at
the ten original points; the artifact records this explicitly rather than
reporting a zero violation for a nonexistent cut.

Additional selector bases or other small-support certified directions could
enlarge the graph later. None were generated for this follow-up. The absence
of cycles here is a negative for this stored candidate set, not a structural
proof that LUNGO OR15 admits no useful conic odd-cycle rank cuts.

## Reproduction without numerical packages or optimization

```bash
python3 -S research/lp-lp-cuts/scripts/analyze_conic_odd_cycles.py --screen research/lp-lp-cuts/results/conic_exchange_or15/root-screen.json --output research/lp-lp-cuts/results/conic_odd_cycles/analysis.json
python3 -S research/lp-lp-cuts/scripts/analyze_conic_odd_cycles.py --replay research/lp-lp-cuts/results/conic_odd_cycles/analysis.json
```

The result reports five instances, one two-donor edge, zero root cycles,
synthetic rank violation `1/2`, 168 checked donor supports, and zero LP solves.
