# Source review: binding resource-core policy penalties to original KKT columns

Source-only review at `e9cd58687`. No solver build, LP call, native change
or performance claim accompanies this note. The existing strict binder in
`highs/bilevel/core/packing_price_mixing_cuts.cpp:102–229` can supply the
KKT semantics needed by a resource-core penalty producer. Its callers and
data ownership must be made explicit before exposing it for reuse.

Subsequent source implementation adds the concrete
`packing_price_mixing_cuts::KktBinding` and `bind_original_kkt` API in that
module's header. It internally detects canonical data, invokes the same
unchanged private strict binder, and returns owned `data` and
`resource_dual_columns` only on success. A failed result has `valid=false`,
empty data/map and a refusal reason. The wrapper performs no environment
reads, LP calls, upper search or target mutation. Its explicit optional
`vector_price_bound::Settings` controls detection limits only. Existing
price-mixing behavior and its emitter are unchanged.

Source tests add live default-off binding, reversed gate partners,
interleaved/reordered resource rows with unequal capacities and exact
coefficient/index checks, changed capacity/coefficient/stationarity
refusals, missing complementarity and a shifted dual block. Central
compilation and execution are pending; no build or solve was launched
during the concurrent private-delivery timing campaign.

## Candidate proof and sign convention

Let `a_i=1-x_partner(i)`. The detected continuous follower is
`max p'y`, with `Fy<=b`, `0<=y<=a`. Retain a resource subset R and suppose
that, for every allowed leader, a policy `q_R(a)` satisfies those retained
resources and the availability box, and has profit at least a certified
constant `L_R`. For every omitted resource s, certify an upper bound

```
C_s >= max { F_s q : 0<=q<=1, F_R q<=b_R, p'q>=L_R }.
```

The policy belongs to this relaxed domain. At a full optimal primal/dual
follower point, nonnegative multipliers and stationarity give

```
g = p'y >= p'q_R + sum_s (b_s-F_s q_R)*lambda_s
  >= L_R + sum_(s outside R) (b_s-C_s)*lambda_s.
```

The retained terms are nonnegative. The resulting global KKT inequality is

```
sum_i p_i*y_i + sum_(s outside R) (C_s-b_s)*lambda_s >= L_R.
```

No incumbent, competitive upper cutoff or alternative-follower optimality
claim is needed. Signed penalties are legitimate: `C_s<b_s` gives a
negative coefficient on its nonnegative resource multiplier.

**L_R is not necessarily a lower bound on the full-resource follower
value.** Its omitted-resource compensation is essential. Do not register
it as a global/deferred objective floor, use it as a main-MIP bound, or
pass it to existing helpers that require a full-resource profit floor.

The native builder uses the equivalent stationarity convention
`-D'lambda + mu_lb - mu_ub = -p`
(`model_builder.cpp:425` onward). Row multipliers for normalized follower
`<=` constraints are nonnegative. The strict binder checks this equation
coefficient by coefficient, rather than inferring dual signs from an LP
solver's returned dual convention.

## Original indices and the row-order hazard

Let `first` be `KktReformulation::first_dual_var_idx_`, exactly the raw
primal column count. `vector_price_bound::detect` produces canonical
packing data in original follower-row scan order. Its `follower_row[s]`
is a **local index among all follower rows**, including interleaved gate
rows. Resource s's absolute KKT column is therefore

```
first + data.follower_row[s].
```

It is not `first+s` and does not include the number of leader rows.
The corresponding original primal row is
`raw.ul_num_primal_constraints + data.follower_row[s]`; its expected name
is `lambda_<that global primal row>`. Gate-dual and explicit variable-bound
dual columns are distinct. Bound-dual positions come exclusively from
`InstanceData::lb_dual_pos` / `ub_dual_pos`.

The existing binder is safe in its producer because it is called directly
after `vector_price_bound::detect(raw, data, ...)`. It does **not**
independently verify that an arbitrary supplied `Data.follower_rows`, `b`
and `follower_row` describe the same ordered raw rows. The return loop
only range-checks each `follower_row` entry; `cap_row` and `leader_column`
receive dimension checks there. A caller can therefore break the intended
contract by reordering resource rows/capacities without their original-row
map before calling an exposed version of this function. This is an API
hazard, not a finding that the existing private producer is unsound.

Prefer a shared binding helper that internally detects canonical data and
returns that owned data with its verified resource-column map. The new
producer should select core row IDs from this immutable ordered object;
heuristic sorting must carry original IDs without modifying the canonical
coefficient/RHS arrays. If an API accepts external Data instead, it must
exactly recheck every mapped raw D row, b value, absent C coefficients,
gate bijection and cap-row identity, not merely dimensions/names. A
release-build conditional refusal must enforce these checks; an assertion
alone disappears in the benchmark build.

## What the current binder establishes

The existing implementation checks all of the following before returning
actual resource columns:

- Original dimensions, raw/built counts and row senses, all raw/built
  linear coefficient/objective blocks, and absence of quadratic terms.
  Bilevel presolve keeps original indices but may change bounds/senses;
  unsupported changes are conservatively refused.
- Linear, zero-offset, unscaled minimization; target objective exactly p
  on the original follower columns and zero elsewhere. Every actual
  target column must be continuous. LP–LP mode is additionally enforced
  in the KKT facade, before the producer is called.
- Original primal name/index correspondence, unchanged original leader
  bounds, zero actual/built follower lower bounds, and agreement of
  actual/built follower upper bounds.
- Nonnegative actual follower-row dual bounds and their original names;
  exact original primal follower rows and RHS; actual complementarity
  for every nontrivial row dual.
- Unique bound-dual positions/signs and actual bound complementarity.
  A missing pair is accepted only when its dual is exactly fixed to zero
  or its primal residual is identically zero. A finite follower upper
  bound requires an actual upper-bound multiplier.
- A tightened follower upper bound below one is accepted only if its
  actual upper-bound multiplier is exactly zero. Otherwise the policy
  q_R can exceed that bound and the omitted bound-dual contribution
  would have the wrong sign for this proof.
- Exact original leader row prefix and full follower stationarity rows,
  including every lower- and upper-bound multiplier. Appended constraints
  are allowed; they remain the caller's proof responsibility.

`TestPackingPriceMixingCuts.cpp` already exercises changed stationarity,
negative lower-bound dual sign, missing complementarity, shifted dual
block, changed objective, stale name, scaling, integer target, raw/built
objective mismatch, and tightened follower upper bounds with live/fixed-zero
upper duals. Reusing the binder should retain these controls.

## Upper-seed restrictions versus necessary KKT restrictions

The binder itself makes no LP call and computes no upper bound. The
competitive U seed is obtained later in the price-mixing producer, after
successful binding. Exposing the binder does not require enabling the
old price-mixing parent, running its seed/probes, or calling its `separate`
helper. Those routines have a different U-dependent mathematical proof
and are not the new producer.

Unchanged leader boxes and the exact original leader prefix are motivated
partly by keeping that old feasible U seed in the target domain. For the
new lower-policy proof, actual leader-box tightening is safe when the
policy certificate covers the entire original domain. Relaxing the leader
domain beyond that certificate is unsafe. Initially retain the strict
guards; broadening them is unnecessary to test the new cut and should
have separate inclusion/domain tests. Likewise the current exact
zero-sum objective and all-continuous restrictions are a conservative
supported class, although the mathematical inequality can admit broader
leader objectives/integer leaders. Keep the explicit LP–LP facade guard.

Leader budgets can enter the certificate for a policy floor valid over
the allowed leader domain. They do not become follower rows in either
stationarity or the strong-duality argument. The C_s maximization above
uses only its stated relaxed q-domain; an approximate primal solution is
not an upper certificate for that maximization.

## Delivery and arithmetic design

Capture the raw instance before bilevel presolve only when the new
feature has authorized work, as the existing constructor snapshot gates
do. After the KKT model, dual facts and complementarity are constructed,
and before the main `Highs::run`, validate the actual original KKT and
append the complete certified row on original follower/resource-dual
columns. Each call shares the remaining root preparation deadline and
logs actual certification/append counts. A disabled/missed/zero-budget
case must avoid auxiliary work and model mutation.

Eager `addRow` makes this an ordinary original-model linear row. Native
MIP presolve and restarts transform it algebraically along with the model;
there is no new raw-index annotation or node callback to remap. Do not
cache original dual indices and reuse them after presolve. A future menu
producer would instead need the existing owner's immutable registry and
whole-row mapping/refusal contract, including all dual support columns.

For the `>=` row on nonnegative y and lambda, round coefficient upper
bounds outward **up** and L_R **down**. In particular C_s must be a
certified maximization upper bound, and the subtraction `C_s-b_s` must
round upward even when negative. Exact p coefficients can be copied.
Dropping a negative tiny coefficient weakens the row; dropping a positive
one requires lowering the RHS by its maximum contribution, using the
actual finite dual upper bound, or refusing the row. Never assume a unit
box on a resource multiplier. The old append routine demonstrates this
compensation rule, but its availability/constant translation is specific
to its own cut and should not be reused as the new row's formula.

New tests should use interleaved/permuted resource/gate rows and reversed
leader partners, force a wrong coefficient/RHS mapping to refuse, retain
an independently known full optimal KKT point with nonzero omitted-resource
dual, demonstrate a separating control, and test both signed penalty
directions and infinite-dual-bound tiny-term refusal. Actual original-model
presolve on/off and an LP–LP/MIP–LP refusal control are needed before a
timing claim. The new row must not rely on the old price-mixing feature
being enabled.
