# Resource-core policy floors lifted by resource prices

Research diagnostic and default-off native source pending central validation; no runtime claim. This uses standard
primal/dual weak duality and feasible-policy certificates. No novelty is claimed.
It differs from the previous price-simplex item mixing and leader-price RLT:
those relax each item's competitive product using a feasible upper U. The rows
here use an unconditional reduced-resource policy guarantee, genuine leader
budgets in that guarantee, and no incumbent cutoff.

Let `a=1-x`, `D={0<=a<=1:Wa>=c}`, and let the follower maximize `p'y` subject
to `0<=y<=a`, `Fy<=b`. Let `lambda>=0` be its actual optimal resource duals.
For a subset R of resources, construct any policy `q_R(a)` satisfying

```
0<=q_R(a)<=a,  F_R q_R(a)<=b_R,  p'q_R(a)>=L_R,  for all a in D.
```

The existing radial policy, using normalization over only R, provides such a
policy; the old per-resource exact certificates can be restricted to R. Shared
weighted-policy synthesis on R can raise the guarantee further. This policy
need not satisfy resources outside R. Certify any constants `C_s` bounding
`F_s q_R(a)` above, for s outside R. Then the following row holds at every
bilevel optimum with its optimal KKT duals:

```
p'y + sum_{s outside R} (C_s-b_s)*lambda_s >= L_R.
```

For full bound-aware KKT duals, write stationarity
`p=F'lambda+mu-nu+eta` and strong duality
`p'y=b'lambda+a'mu+u'eta`, with all four dual vectors nonnegative, genuine
lower bound zero, gate dual mu and genuine-upper-bound dual eta. Since
`0<=q_R<=a<=1<=u`, subtraction gives

```
p'y-p'q_R = lambda'(b-Fq_R) + mu'(a-q_R)
            + nu'q_R + eta'(u-q_R)
           >= lambda'(b-Fq_R).
```

Retained-resource terms are nonnegative; the others are at least
`(b_s-C_s)*lambda_s`. This proves the row for **every actual optimal KKT
dual selection**, without choosing canonical multipliers. Infinite genuine
upper bounds have no eta. A tighter built upper bound is allowed only when its
corresponding eta is fixed to zero; otherwise refuse, as in the direct mixing
binder. Mere primal feasibility and stationarity are insufficient: actual
optimality provenance is required. With no active additional bound duals the
usual price expression is `b'lambda+sum_i a_i max(0,p_i-F_i'lambda)`.

A cheap safe fallback is `C_s=sum_i F_si`. A stronger bound needs one small LP
only to select nonnegative multipliers `mu,tau`. For **any** such multipliers,
finite-box residual evaluation certifies

```
C_s = b_R'mu - tau*Llo
      + sum_i max(0,F_si-F_Ri'mu+tau*p_i),
```

where `Llo<=L_R`. This bounds consumption over the larger policy-containing
set `0<=q<=1,F_Rq<=b_R,p'q>=Llo`. Thus neither an LP status nor a numerical
objective is a certificate. The penalty C-b may have either sign. A true
leader upper bound may only enter D when globally valid; node bounds require
node-scoped guarantees or a correctly lifted conditional certificate.

Represent the row with each dual coefficient rounded **up** and RHS rounded
**down**, since all resource duals are nonnegative. Keep represented profit
coefficients exact as stored. A positive tiny dual coefficient cannot be
omitted without a finite valid dual upper bound and RHS compensation. A
negative tiny coefficient may be dropped safely. The target resource-dual
mapping must verify normalized raw row coefficients, stationarity, strong-duality/complementarity provenance and original KKT indices. Existing
`packing_price_mixing_cuts` binding guards are the closest reusable contract.

## Bounded five-case diagnostic

The approved isolated screen used one serial solver thread and 1.298s total
for all five root-end support cores, weighted-policy synthesis and consumption
bounds. All retained lower/upper certificates replay with exact rational
arithmetic and zero LP calls. Source-point resource supports are guidance
only; no model family or filename enters validity. The saved points are old
unstrengthened baseline points, not a benchmark of current radial-root closure.

| Case | Core size | Full-resource weighted floor | Core floor | Increase |
|---|---:|---:|---:|---:|
| OR15 _10 | 4 | 24676.227 | 25025.969 | 349.742 |
| OR15 _5 | 4 | 25302.692 | 25848.891 | 546.199 |
| OR15 _6 | 4 | 24474.335 | 24574.762 | 100.426 |
| OR15 _7 | 5 | 24636.302 | 25377.004 | 740.702 |
| OR15 _9 | 4 | 25227.749 | 25585.295 | 357.546 |

The lifted rows violate these old root-end points by about 6950–7420, but
this is mostly their missing objective floor. It proves firing at those points,
not stronger current root bounds or runtime value. Certified penalty/b ratios
are approximately .46–.59, so a small amount of omitted price can substantially
weaken the floor. All selected profit-aware consumption LPs returned tau=0;
the extra floor constraint did not tighten these consumption bounds. The
candidate's clearest prospective use is deeper nodes whose resource-price
support is reduced by ordinary complementarity branching. A global row can
remain in the existing menu and need not use unsafe local delivery.

**Erratum:** initial informal zero-LP support gains used resource indices from
two different orderings and were discarded before optimization. The observer
uses native/numerical resource order while the standalone parser sorts MPS row
names lexically. This screen matches complete resource coefficient rows and
capacities uniquely, refuses duplicate ambiguity, and records the permutation.
Names alone are insufficient. None of the earlier informal gain numbers should
be cited.

Source: `scripts/prototype_resource_core_price_floor.py`. Evidence:
`results/resource_core_price_floor/screen.json`. Replay:

```
python3 research/lp-lp-cuts/scripts/prototype_resource_core_price_floor.py \
 --instance-dir /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/instances-or15-5 \
 --replay research/lp-lp-cuts/results/resource_core_price_floor/screen.json
```

The next meaningful test is a bounded matched original-KKT root LP closure
with the current floor installed, separating one support core per round. A
zero objective gain should stop native timing. A later node experiment should
first measure how often price supports shrink to one/two resources and compare
node objective improvement against the existing LP's local bounds, including
preparation time. No such test is included here.

## Prospective native producer

Detect raw packing data internally and bind it once against the current KKT
model, returning the canonical data together with verified resource dual
columns. Specifically resource s maps to
`first_dual_var_idx+Data.follower_row[s]`, never `first_dual_var_idx+s` or a
leader-row index. A caller-reordered Data object must be independently checked
or refused. Verify all raw/current follower resource and gate coefficients,
profits, lower/upper bounds, names, stationarity and complementarity coverage
as the existing price mixing binder does. Original objective offsets do not
enter raw-profit L_R or the row. The target objective may carry an offset, but
probe selection and validity use stored follower profits in the original y
columns.

For a minimal prototype, reuse a single root probe and its support for guidance,
then at most three reduced weighted-policy syntheses and bounded tiny consumption
LPs inside a fixed charged deadline. Cache identical supports. Append the row
only after its coefficient/RHS enclosure and actual represented violation have
passed. Preserve default off and branch policy. Do not reserve existing cut
slots or replace a plain floor; use an explicit incremental allowance and a
matching budget control. A static row can be published to the existing global
menu once verified original KKT dual columns survive its identity mapping.
The menu's existing conic producer assumes original **primal** prefix only, so
it cannot extract these dual rows without a separate certified producer path.
Native implementation is now source-prepared in `resource_core_price_floor.{h,cpp}`; central validation and actual current-root mechanism checks are pending. No native build or LP test was run during the active private-rank timing campaign.


## Related primary literature

Kleinert, Labbé, Plein and Schmidt, *Closing the Gap in Linear Bilevel
Optimization: A New Valid Primal-Dual Inequality*, Section3, equations4–7,
already derive primal-dual inequalities by applying strong duality and bounding
bilinear coefficients, including local variants. See the
[author preprint](https://optimization-online.org/wp-content/uploads/2020/06/7826.pdf).
The present candidate shares that general principle and combines a
reduced-resource policy guarantee with certified resource-consumption bounds.
The limited literature check has not located this exact resource-core row;
that is not evidence of publication novelty.

## Native default-off source status

`HBS_RESOURCE_CORE_PRICE_FLOOR_CUTS=1` runs this eager LP-LP producer.
`HBS_RESOURCE_CORE_PRICE_FLOOR_CORES=0` is the explicit matched full-floor-only
control; the default3 permits three reduced-core rounds. The first full-core
call uses the same fixed maximum3s/8trials in both arms and runs before reading
any support point. It does not change the existing radial owner's caches.
Every reduced-core floor appears only with all omitted-price penalties.
The shared global maximum is10s/200000simplex iterations/10total rows. Usage
LPs use at most.2s each, probe at most.5s; all are serial under the normal
auxiliary thread policy. Lower policy certificates come from the established
`optimized_radial_bound::compute_bound`, with all core terms verified. All
upper consumption certificates are re-evaluated outwardly independent of LP
status; a zero-multiplier fallback covers every omitted resource. Positive
tiny coefficients are rounded up past the actual backend threshold, never
silently dropped. Negative tiny coefficients can be dropped because every
bound resource dual is nonnegative.

The `[resource-core-price-floor]` line separates `full_rows`, `core_rows`
(alias`reduced_added`), `cores`(alias`core_attempts`), full-policy trials/LPs/
iterations, all policy/usage/probe counts, `first_probe_objective` after the
full row, and `last_probe_objective` after the latest captured prefix. These are
plain original-KKT LP clones with annotations cleared only in the clone, **not**
native first-root-LP or main rootdone bounds. Only an optimal plain probe
counts as a capture; interrupted or infeasible LP states never become reported
closure objectives. The direct simplex iteration cap
is honored on every such probe; annotated MIP probes are not used because the
MIP first-LP path resets that limit. All policy, usage and probe solves count
toward the common max200 LP-call allowance. A final
probe after the last reduced row is attempted if the shared allowance remains;
`final_capture=1` identifies that closure measurement. An unavailable final
point must not be interpreted as no bound gain. The matching benchmark must
compare every member of the complete detected cohort and retain failures.


The native test includes a deterministic live compensated-row instrument with
positive dense resources F=(2,1/4;1/4,2), b=(1,1), and a positive-budget
leader row xsum<=1/4. Both availabilities are at least3/4.
The true unrestricted KKT optimum has y=(4/9,4/9), lambda=(4/9,4/9).
A private test target face fixes resource prices to(4/9,0): its LP remains
feasible under the identical full-policy floor (the uniform value is4/5),
while a singleton-core weighted policy theta=(13/32,1) certifies37/32 and
removes it. The three leader vertices directly verify that policy guarantee. This tests actual publication and strict LP
content, and the original genuine KKT optimum is checked against every emitted
row separately. It does not establish runtime or root-bound progress on OR.
The earlier zero-budget test was refused by the strict packing detector; the
positive budget preserves that detector and fixes only the test fixture.
Zero-price ordinary probes choose the deterministic tightest normalized
resource as a fallback core; `fallback_cores` records that guidance. A support
already equal to the full resource set or previously processed stops the
bounded search rather than silently relabeling the full floor as a core gain.

Central native validation now passes: Release configure/build, both focused binding/core tests, all223registered bilevel tests, ordinary2071assertions/116cases, and C API. Failed original fixtures, ordered-fixture rerun failures, gdb traces, the final test-only patch and passing logs are retained in ../results/resource_core_native_validation. The production binder already refused capacity changes; stale pair metadata merely caused an earlier refusal than the test expected. Real-instance mechanism and timing remain pending.


## Source-only guidance follow-up (defaults preserved)

The immutable original63-run study remains unchanged. New source adds
`FULL_TRIALS`(default8, zero selects only a complete uniform first floor),
and `PROBE_MODE`(default0). Reduced policies retain their independent8trial
search. Mode1 appends the valid SD consequence `b_resource'lambda<=p'y` only
to the private direct LP. Its <=-form tiny handling safely drops positive
resource terms and makes tiny negative profit terms more negative. The main
model and its annotations do not receive that private row.

Mode2 is an experimental native first-root-LP source with original-space hook
publication, separate native iteration/time/status counters and explicit
stopping. It must not be advertised as sharing the direct200k iteration cap.
A default-false `stopAfterFirstRootLp()` hook request now returns Interrupt
immediately after first-root publication, before the intervening finite-limit
LP re-solve. The private observer requests this even for an empty seed, while
capture admission still requires a nonempty native solved first point. The
next comparison uses full_trials0 in every on arm and validates native
stop/deadline scope separately. See `resource_core_probe_followup.md` for the
structural plain-clone evasion proof and native recovery caveat. Every selected
core now logs its canonical resource IDs, raw follower row IDs, actual dual
columns, prices, fallback/reuse status, lower guarantee, consumption bounds,
price penalties and actual append decision at round-trip precision.
