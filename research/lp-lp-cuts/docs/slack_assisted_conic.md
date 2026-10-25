# Slack-assisted conic conflicts: analytic control and deferred screen

Status, 2026-10-25: an exact analytic example proves additional content after
a global objective floor and the full maximality union, even at the exact
optimal objective value. The resumed no-LP screen finds 72 exact candidates
covering nine of ten saved OR15 points. Two fixed real-instance witnesses
survive all saved full-cone units, both constant radial floors, maximality,
and the recorded cutoff. See the [complete screen](slack_assisted_posttiming_screen.md)
for its limitations and pointwise-policy caveat. No native code, option,
build, or timing configuration was changed by this research task.

## Direction certificate and blocker union

Use genuine original follower packing rows `Fy<=b`, positive capacities,
unit gates `0<=y<=a`, and positive profits. For receiver i and positive donor
weights alpha, suppose

```
p_i - sum_D p_j alpha_j > 0,
F_ri - sum_D F_rj alpha_j <= 0 for every r outside S.
```

Only rows with an **exactly positive** directional resource change need
belong to S. The direction `e_i-sum_D alpha_j e_j` improves profit. If its
receiver gate, every donor lower bound, and every resource in S all have
positive slack, a sufficiently small positive step is feasible and improves
the follower objective. Thus every follower optimum satisfies

```
a_i-y_i=0 OR y_j=0 for some donor j OR b_s-F_s y=0 for some s in S.
```

Packing feasibility proves each normalized residual `(b_s-F_s y)/b_s` is in
`[0,1]`. All other blocker coordinates also belong to `[0,1]`. At least one
is zero, giving the globally valid continuous conflict

```
(a_i-y_i)+sum_D y_j+sum_(s in S) (b_s-F_s y)/b_s <= |D|+|S|.
```

Neither validity nor the exact direction certificate depends on the size of
a positive overload. All genuine follower rows outside S must be checked;
leader rows cannot certify a follower direction. Additional genuine caps or
nonzero donor lower bounds require their own blockers and structural handling.

For a single slack resource s, multiply by its positive capacity to avoid
division. In original coordinates the row is

```
b_s*x_partner(i)+b_s*y_i-b_s*sum_D y_j+sum_j F_sj*y_j
    >= b_s*(1-|D|).
```

Receiver and donor coefficients combine with the resource coefficient.
If every resource is already covered, the ordinary conic unit conflict is
stronger; the prepared miner excludes such directions from this family.
The added resource row generally makes this cut dense. Its economic value
depends on finding smaller donor supports unavailable to the full-cone
selector and on actual violation after safe delivery.

This is an improving-direction/blocker specialization, overlapping the
existing general response CGLP framework. Mathematical novelty is not claimed.

## Exact strictness at the optimal objective face

Use two items with profits `(3/2,1)`, receiver resource column `(3,1)`, donor
column `(1,3)`, capacities `(4,3)`, unit gates, and leader budget `x0+x1<=1`.
The direction `(1,-1)` gains `1/2`, increases resource 0 by two, and decreases
resource 1 by two. The slack-assisted conflict is therefore

```
4*x0+7*y0-3*y1 >= 0.
```

At `x=(0,0), y=(0,1)`, profit is one and resource 1 is exactly tight.
Consequently the point satisfies maximality. It violates the multiplied row
by three, or its normalized blocker conflict by `3/4`.

The exact global bilevel optimum is one. The follower value is concave in x
over the leader simplex, so its minimum is attained at one of its three
vertices. Exact primal/dual witnesses in the artifact prove follower values
`13/6`, `1`, and `3/2`. Interdicting the receiver attains one. Hence the
guidance point also satisfies both the exact global floor one and the valid
incumbent cutoff one: this is strictness on the tight objective face.

There are no full resource-nonincreasing profitable conic exchanges in this
two-item model. A single donor for the receiver needs weight at least three,
costing three; the reverse exchange costs at least `9/2`. With only two
items, no larger distinct donor set exists. The slack-assisted row thus adds
content beyond the complete full-cone unit family here.

This example does not prove strength beyond complete pointwise follower-policy
value conditions, nor any real OR15 runtime improvement.

## Safe coefficient conversion proposal

For integer original resource coefficients and capacity, the multiplied row
has integer coefficients and RHS. Combining `F_si+b_s`, `F_sj-b_s`, and
`b_s*(1-|D|)` is exact in binary64 if every resulting integer magnitude is
at most `2^53` and the arithmetic uses those exact integer values. Check
the combined magnitudes, not only the input magnitudes.

For general binary64 data, compute an outward upper enclosure of every
coefficient in this `>=` row and an outward lower enclosure of the RHS.
All original leader/follower variables are nonnegative, so replacing c by
an upper enclosure and RHS by a lower enclosure weakens the row. This safely
handles cancellation in `F_sj-b_s` and the negative RHS product. Nonfinite
enclosures cause refusal. Interval/exact coverage and strict profit checks
remain separate; a safe emitted row cannot repair an invalid direction.

The prototype constructs the exact rational multiplied row, compares each
converted binary64 coefficient against its exact value, and moves one ULP
upward only when needed; the RHS is handled downward. Native code could use
the project's outward interval operations rather than assuming a rounding
mode. If the sink drops a tiny positive coefficient, subtract its maximum
over the original unit box from the RHS. Dropping a negative coefficient
already weakens a `>=` row. The RHS adjustment itself must round downward.

## Prepared no-LP mining after timing

The script replays all saved exact full-cone directions. For each one it
tries a single existing donor and each one-donor deletion of the current
support, retaining the other donors' relative weights. For each candidate
omitted resource s, choose the exact smallest common scale

```
t=max_(r!=s) F_ri/(sum_D F_rj alpha_j).
```

Reject an uncovered positive resource, nonpositive scale, non-strict profit
gain, or a resulting direction with anything other than one positive resource
change. No LP is needed. Deduplicate delivered rows by receiver, donor set,
and slack resource; direction weights certify the row but do not enter it.

This is incomplete direction mining: it does not reoptimize donor proportions,
search all receiver/donor pairs, or claim selector optimality. The planned
screen evaluates accepted rows on both same-instance saved points and on the
exact objective-face witnesses from
[the rank follow-up](conic_rank_objective_face.md). Those witnesses retain
their pointwise-policy caveat. The completed results are in the separate
screen report; none of its 23 `_6` rows separates those particular four
rank witnesses.

These small analytic commands were executed first:

```bash
python3 -S research/lp-lp-cuts/scripts/prototype_slack_assisted_conic.py --synthetic --output research/lp-lp-cuts/results/slack_assisted_conic/analytic.json
python3 -S research/lp-lp-cuts/scripts/prototype_slack_assisted_conic.py --replay research/lp-lp-cuts/results/slack_assisted_conic/analytic.json
```

The following broad command was executed after the earlier timing campaigns
completed and source mining resumed:

```bash
python3 -S research/lp-lp-cuts/scripts/prototype_slack_assisted_conic.py --screen research/lp-lp-cuts/results/conic_exchange_or15/root-screen.json --extra-witnesses research/lp-lp-cuts/results/conic_rank_objective_face/witnesses.json --output research/lp-lp-cuts/results/slack_assisted_conic/posttiming-screen.json
```

The analytic artifact records the exact direction, row, binary64 weakening,
resource blocker, objective-floor/cutoff proof, and violation. Replay requires
only the standard library and performs zero LP solves.

The additional `--include-failed-selector-supports` mode is prepared but has
**not** been run. It also retains positive sparse directions whose full-cone
profit test failed, checks their original resource coverage, and independently
recertifies slack-assisted candidates from the full support, singletons and
one-donor deletions. This matters for the analytic two-item example: its full
selector is nonprofitable, although omitting one resource enables an exchange.
The 72-candidate screen used successful full-cone seeds only. No validity
claim is inherited from a failed selector; every slack direction needs its
own non-omitted resource and strict profit certificate.

For fixed relative donor weights and strictly positive covers, only the
unique largest ratio `F_ri/(sum_D F_rj alpha_j)` can be the genuinely overloaded
omitted resource. Its required scale is the second-largest ratio. Omitting
another row covers all resources and yields a stronger ordinary unit conflict.
Thus native mining can compute the two largest ratios once per support,
instead of rescanning every possible omitted row. Outward coverage/profit
recertification remains mandatory; the overload's numerical magnitude need
not be trusted for validity.
