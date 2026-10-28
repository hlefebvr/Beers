# Fresh private-point diagnostic: two small gains beyond diagonal policies

The best diagonal-policy separator accounts for almost all observed affine
recourse separation. At the seven newly captured private first LP points,
only2/21 affine rows improve on the ENTIRE diagonal family: OR_10/y53 by
38.9296 and pb6/y10 by5.25429. The other19 match or weaken its value through
rounding. Exact primal witnesses establish strictness beyond the diagonal
family for those two rows, but not beyond native SD/ordinary cuts or the full
old cut profile. No new native method, runtime gain or activation is justified
by this diagnostic alone.

All authorized work is complete. The machine was released before holdout
timing; no further LP/build work is scheduled by this research path.

## Declared capture and experiment

The research-only helper uses the validated private7dde0945a library and an
explicit BUILD+SD profile: constructor raw snapshot, build_model,
configure(1,false,choose,false,seed0), and applicable SD corner/aggregate setup,
then a copied native solver with the existing immediate first-LP stop. It
skips full driver preparation and private heuristics. The profile explicitly
does NOT assert untouched facade equivalence. Its seven native calls stop
with status17/Interrupt, total2166iterations and0.174610seconds of recorded
native time. Pin, input, helper/source/library hashes, exact native event and
original-name mapping are archived in
[capture metadata](../results/private_native_first_current/capture-metadata.json)
and [its completion marker](../results/private_native_first_current/COMPLETE.json).

All five OR original KKT points exactly equal the old first-slot observations.
The new capture supplies reliable event provenance; it does not transform
them into main-solver post-cut root bounds. All comparisons below use the
ACTUAL follower profit p'y of the saved private point. The imkp points have
profits528.1086 and891.5382. Capture initially encountered a Python validation
error from comparing native versus lexical leader-row ordinals. The reviewer
corrected it to compare row+RHS PAIRS and replayed the retained captures;
there were no additional native calls or hidden retries.

The new [separate driver](../scripts/screen_fresh_recourse_diagonal.py) leaves
both old21/30-LP sources unchanged. On each of ALL seven cases, it solves
one diagonal support LP plus the same three coefficient-selected affine
policies. The allowance is10seconds per case, one thread, at most1.5seconds
for the diagonal LP and2.5seconds per affine LP. The raw census, named gate
map, profits, follower resource+capacity pairs and leader row+RHS multiset
are checked before solving. The old binder's scope label is explicitly
replaced by the declared private profile.

All28 LPs return numerical status0, with no refusals or10-second overruns.
Whole screen time is5.259seconds; cases take0.323–0.958seconds. Recorded
LP-call/setup/proof times span0.0185–0.2399seconds;12335simplex iterations
span4–899per call. A separately authorized fixed4-LP follow-up addresses only
the four old unresolved rows, in0.388seconds, preserving every outcome. These
are bounded research costs, not native solve-time comparisons. All28 primary
proofs and all4 extra diagonal certificates replay exactly with zero LPs.

## Entire diagonal-family comparator

At the saved leader a, solve

```
max sum_j p_j*a_j*q_j subject to Fq<=b, 0<=q<=1.
```

An exactly repaired feasible q provides a lower value. For ANY nonnegative
resource multiplier lambda, the exact upper certificate is

```
U=b'lambda+sum_j max(0,p_j*a_j-(F'lambda)_j).
```

No LP status or dual residual is trusted. Thus an affine demand above U
beats every globally feasible diagonal-policy vector at that leader. The
achieved exact upper/lower gaps are2.0e-13–5.3e-12, so the negative cases
cannot be attributed to an inconclusive comparator.

For an actual diagonal row, each coefficient c_j=p_j*q_j is selected DOWN
to binary64 before publication. Then c_j/p_j remains resource feasible.
The original row p'y+sum(c_j*x_partner(j))>=sum(c_j) uses those SAME actual
coefficients; RHS is rounded down and any positive tiny omission is compensated
over its genuine unit box. The affine comparison likewise uses its actual
published payload, including omission/RHS weakening.

## All seven results

| Case | Private-point follower profit | Best diagonal demand | Best affine demand | Affine minus certified diagonal upper | Best receiver | Case seconds |
|---|---:|---:|---:|---:|---|---:|
| OR_10 |17855.595|33139.437|33178.366|+38.930|y53|0.958|
| OR_5 |18429.944|33615.675|33615.675|negative rounding only|y84|0.824|
| OR_6 |17625.838|32980.831|32980.831|negative rounding only|y15|0.822|
| OR_7 |18018.545|33680.478|33680.478|negative rounding only|y77|0.823|
| OR_9 |18281.966|34066.448|34066.448|negative rounding only|y75|0.821|
| pb6.dat-50 |528.109|773.136|778.390|+5.254|y10|0.323|
| sento1.dat-50 |891.538|1435.701|1435.701|negative rounding only|y13|0.481|

OR labels abbreviate `OR30x100-0.50_<suffix>.dat-50`. Both positive increments
are small relative to already available diagonal demands:0.1175% and0.6796%.
The large15k OR point violations are mostly old diagonal geometry, whose
earlier measured native strategy/pair experiment was negative. This screen
does not reverse that result or explain the separate slack-clause CGLP timing.

The optional four old rows all exceed the entire diagonal upper, resolving
the earlier sufficient-comparator ambiguity:

| Old point / receiver | Exact demand gap displayed |
|---|---:|
| OR_10 first /y53|38.929567|
| OR_10 old rootdone /y53|4.947611|
| OR_10 old rootdone /y48|41.697784|
| OR_7 old rootdone /y0|9.932725|

These are fixed post-screen mathematical follow-ups, not an unselected
performance cohort or current-node runtime observation.

## Exact feasible witnesses and scope

The arithmetic-only [strictness replay](../scripts/replay_fresh_recourse_strictness.py)
constructs two fresh and four old witnesses with ZERO additional LP calls.
Clamp the saved availability to its genuine box, then mix it toward1 by a
dyadic fraction large enough to satisfy every leader budget exactly. Recompute
the diagonal upper U at this repaired leader using the retained nonnegative
prices. Its affine row still demands more than U.

The affine proof's own globally feasible q supplies a feasible base q*a.
Its exact greedy receiver step gives an explicit feasible follower policy Y
with profit at least the affine demand. Scaling Y down to profit halfway
between U and that demand preserves all follower resources, gates and boxes.
The result satisfies raw primal P and EVERY diagonal-policy row, yet violates
the published affine row. Fresh exact violations are19.464784 for OR_10 and
2.627146 for pb6. All six witness profits also exceed the inherited uniform
logging intervals by wide margins. An independent reviewer separately
constructed the four old witnesses at the diagonal upper itself.

This establishes real primal content beyond P plus the entire diagonal
family and the inherited uniform floor. It does NOT assert that these false
points extend to the full native KKT/SD relaxation or satisfy its ordinary
intersection cuts, old conic/slack/rank rows, or every weighted/local policy.
No implication claim against that full intersection has been tested.

## Decision and artifacts

Do not broaden native recourse integration from these two small pointwise
gains. The planned complete-cohort slack-clause CGLP holdout takes priority.
If affine recourse is pursued afterward, first evaluate the retained rows
against the actual strengthened native face and compare with the diagonal-only
control. The small whole-diagonal-envelope implication LP suggested by root
is a separate future experiment, not part of these32 authorized calls.

- [Plan](../results/fresh-recourse-diagonal-plan.json), [primary28-LP output](../results/fresh-recourse-diagonal-screen.json), [four old comparators](../results/old-four-affine-diagonal-upper.json).
- [Complete summary](../results/fresh-recourse-diagonal-summary.json), [exact primal witnesses](../results/fresh-recourse-strictness.json), [box-free completion marker](../results/fresh-recourse-diagonal-COMPLETE.json).
- [Earlier complete report](EXCHANGE_RECOURSE_SCREEN_REPORT.md) preserves the negative OR constant-floor results and26exact diagonal implications.

Zero-LP replay commands, safe during timing:

```sh
python3 -S research/lp-lp-cuts/scripts/screen_fresh_recourse_diagonal.py \
  --replay research/lp-lp-cuts/results/fresh-recourse-diagonal-screen.json
python3 -S research/lp-lp-cuts/scripts/replay_fresh_recourse_strictness.py \
  --replay research/lp-lp-cuts/results/fresh-recourse-strictness.json
```

These are standard primal policy, LP duality and finite-box certificates.
No novelty or native runtime claim is made. No production source or prior
screen was changed.
