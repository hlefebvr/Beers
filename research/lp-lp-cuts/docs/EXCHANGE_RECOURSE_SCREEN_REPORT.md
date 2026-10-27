# One-step recourse screens: OR floors negative, affine overlap substantial

The fixed single-receiver policy does not improve the uniform objective floor
on any of the five OR15 cases. Its affine minorants separate all ten old saved
points, but26/30 published rows are exactly implied by feasible diagonal-policy
rows. The remaining four have not established additional content against the
full diagonal family. These results do not justify native recourse integration
or automatic release activation.

There are two genuine constant-floor improvements over the inherited uniform
producer on the full seven-case cohort: pb6 and sento1. The sento1 gain mostly
disappears against its historical native root bound. pb6 merits a fresh native
mechanism check if this route continues; neither case has a recourse runtime
result. No new solves or builds accompanied this analysis.

## Scope, cost and independent proof

The [constant-floor plan](exchange_recourse_policy_plan.md) selected three
receivers from coefficients on ALL seven members of the strict generic class.
The [separate affine plan](exchange_recourse_affine_plan.md) reused those rules
on all10 OLD saved OR observations, two per case. No receiver replacement or
outcome exclusion followed the results. The latter cohort predates current
native CGLP code. Its first-observation exact native origin is explicitly
unasserted; the old `kRootDone-before-deferred` label is retained as historical
metadata. Neither observation is a current native root measurement.

| Screen | Cases/points | LPs | Status0 | Exact terms | Recorded elapsed | Per-case/point maximum | LP-call range |
|---|---:|---:|---:|---:|---:|---:|---:|
| Constant floor |7|21|21|336/336|5.343s summed case clocks|1.002s|0.100–0.417s|
| Affine minorant |10|30|30|480/480|8.084s whole screen;7.627s summed point clocks|0.898s|0.223–0.361s|

All selected LPs ran, all returned numerical status0, and no parse, binding,
certification, interruption or allowance refusal occurred. There are zero
10-second case/point overruns and no3-second LP-call overrun. Both use one
solver thread. Affine records report22012simplex iterations,497–947per call,
well below the200000per-call request. The constant-floor records omit achieved
iteration counts, so that cap cannot be independently checked from their
results; the frozen source requests it. These subsecond research costs are
not native end-to-end costs or a matched performance comparison.

The [independent audit](exchange_recourse_affine_independent_review.md) does
not import either producer, certificate builder or mapper. It independently
replays all51 policy/row certificates, canonical input/name/gate/resource+RHS
bindings and affine original-space mapping using exact rational arithmetic
and zero LPs. All pass. Solver status and reported objective are not validity
premises. Original prototype sources and both predeclared screens are unchanged.

## All seven constant-floor outcomes

Uniform values below come from the preserved producer logs, with one last
printed decimal unit of uncertainty on each side. Every positive/negative
comparison is separated from that interval by far more than logging error.
The historical native column is the first printed root-separation bound in
that SAME old static conic/slack/radial bundle log. It is not a matched
current-source comparison and does not isolate SD from its other rows.

| Case | Best receiver | Exact-certified new floor, displayed | Logged uniform | New/uniform | Historical native bound | Research seconds |
|---|---|---:|---:|---:|---:|---:|
| OR_10 |y53|18042.618|23670.9|0.7622|23670.9|1.002|
| OR_5 |y54|18645.436|24048.2|0.7753|24048.2|0.881|
| OR_6 |y15|17849.484|22991.1|0.7764|22991.1|0.880|
| OR_7 |y77|18150.957|23376.2|0.7765|23376.2|0.894|
| OR_9 |y13|18480.137|23555.5|0.7845|23555.5|0.869|
| pb6.dat-50 |y10|551.385|278.155|1.9823|528.109|0.328|
| sento1.dat-50 |y13|892.605|528.148|1.6901|891.538|0.489|

OR abbreviations mean `OR30x100-0.50_<suffix>.dat-50`. The five OR guarantees
remain21.5–23.8% below uniform. On pb6, the certified floor exceeds the old
native bound by23.276, about4.4%; on sento1 the excess is1.067, about0.12%.
The apparently large uniform-only ratios therefore overstate plausible
native value, especially on sento1. Existing measured imkp early-floor/bundle
regressions remain relevant; a stronger certificate does not establish faster
solves. No family/name exclusion or release threshold follows from these data.

## All ten affine outcomes and diagonal overlap

The table uses the selected row with the highest PUBLISHED required profit
at each old leader, after binary64 RHS rounding and tiny-term compensation.
Every one of the three rows at every point separates by more than1e-6 and
demands more than the upper inherited uniform logging interval. The effect
is geometrically large at those old points, but most comes from an already
known policy family whose earlier native experiment was negative.

| Case / old observation | Stored follower profit | Best published demand | L1-normalized violation | Rows implied by one diagonal /3 | Seconds |
|---|---:|---:|---:|---:|---:|
| OR_10 first, origin unasserted |17855.595|33178.366|0.141762|2/3|0.898|
| OR_10 old rootdone |17855.595|31297.938|0.126461|1/3|0.718|
| OR_5 first, origin unasserted |18429.944|33615.675|0.139270|3/3|0.778|
| OR_5 old rootdone |18429.944|33690.940|0.139684|3/3|0.727|
| OR_6 first, origin unasserted |17625.838|32980.831|0.142963|3/3|0.780|
| OR_6 old rootdone |17625.838|32349.054|0.137168|3/3|0.724|
| OR_7 first, origin unasserted |18018.545|33680.478|0.144199|3/3|0.778|
| OR_7 old rootdone |18018.545|33177.661|0.139379|2/3|0.743|
| OR_9 first, origin unasserted |18281.966|34066.448|0.143130|3/3|0.764|
| OR_9 old rootdone |18281.966|32832.302|0.133796|3/3|0.717|

Here is an exact global implication certificate, rather than a coefficient
similarity test. Let v be the ACTUAL retained original x coefficients and
beta_eff=published_RHS-sum(v). Set

```
R=max(1,max_s sum_j F_sj*(v_j/p_j)/b_s),
qdiag_j=v_j/(p_j*R).
```

Then0<=qdiag<=1,Fqdiag<=b, so the old diagonal-policy row is
p'y>=sum_j(v_j/R)*a_j. It implies the published affine row whenever
`(1-1/R)*sum(v)<=-beta_eff`, since0<=a<=1. This sufficient condition holds
EXACTLY for26/30 published rows. Using unrounded prepublication beta would
miss four of those implications, so the actual mapped row matters.

The other four fail this ONE comparator's sufficient test:

| Old point / receiver | Resource repair R | New demand minus this feasible diagonal at that point |
|---|---:|---:|
| OR_10 first /y53|1.006099|201.118|
| OR_10 old rootdone /y53|1.003910|121.770|
| OR_10 old rootdone /y48|1.007083|220.127|
| OR_7 old rootdone /y0|1.005983|197.332|

Those small increments are NOT proofs of improvement over the best diagonal
policy, its closure, or the complete old row profile. Another feasible
diagonal vector might already imply them. All30 certified intercepts are
nonpositive. Their total old-point violations are roughly13k–16k, so quoting
those violations as recourse-specific gains would be misleading.

## Actionable next step

First use a research-only private native capture on the current validated
source/configuration; do not add a production point-dump option. Preserve an
explicit baseline and any uniform-floor control, because the old observations
do not represent today's SD/ordinary cut face. At each captured leader, solve
ONE diagonal-only support LP `max{sum_j p_j*a_j*q_j:Fq<=b,0<=q<=1}` and
certify its upper value by a nonnegative resource-price vector plus exact
unit-box residual repair. This is the right comparator for deciding whether
an affine recourse demand adds content. It also avoids treating26 known
diagonal rows as a new successful cut family.

If an affine demand exceeds that certified diagonal upper bound and the
uniform floor, its own effective q and finite-step policy provide an exact
follower-feasible point at that leader. Scaling this policy downward to a
profit strictly between the old-family upper bound and the affine demand can
produce a separating witness for P plus ALL diagonal-policy rows and the
uniform floor. Check exact leader feasibility and all other installed rows
separately; this does not automatically establish nonimplication by native
SD/ordinary cuts. If the comparison fails, retain the negative and avoid
native one-step-affine integration.

The single-receiver constant-floor weakness has a structural explanation:
the leader can make its receiver unavailable, forcing the improving step
to zero. Exact raw-budget checks confirm that x=e_i is feasible for ALL21
selected receivers (including the two improving imkp models); this limitation
alone therefore does not predict the magnitude of harm. More receiver trials
cannot remove the single-receiver-off face. A distinct
future source route is a TWO-variable recourse packing LP over two receivers
on the same global feasible base q*a. Its optimal value is the minimum over
all dual extreme-point affine functions. Enumerating their complete bounded
two-dimensional support set allows the same robust q optimization and exact
branch repair while addressing the one-receiver-off face. It requires all
dual vertices, not a convenient selected subset; its larger cost and any
benefit are unmeasured. Do not expand the current native experiment on this
proposal alone. The already measured slack-clause CGLP holdout and the fresh
diagonal comparison take priority.

## Artifacts and reproduction

- [Seven-case raw screen](../results/exchange-recourse-screen.json), [ten-point raw screen](../results/exchange-recourse-affine-screen.json).
- [Independent exact audit](../results/exchange-recourse-independent-audit.json) and [independent review](exchange_recourse_affine_independent_review.md).
- [Combined complete summary](../results/exchange-recourse-screen-summary.json), including input hashes, all statuses/budgets, exact best floors and four unresolved rows.

Regenerate this report's numerical summary without optimization:

```sh
python3 -S research/lp-lp-cuts/scripts/analyze_exchange_recourse_screens.py
```

The summary is an analysis artifact; original screens, proofs, prototypes and
predeclared plans are preserved. No runtime or mathematical novelty claim is
made by these experiments.
