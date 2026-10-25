# Structural root price policy

`packing_cut_policy::resolve_price(raw, lp_lp)` selects activation and bounded
preparation effort for the price method. It uses the existing strict
`vector_price_bound::detect` on original data and reads no instance name.
It creates no LP, solves nothing, makes no copy of `InstanceData`, and does not
modify its coefficients, dimensions, types, names or bounds. This helper does
not certify a bound or a feasible point: the existing producer and heuristic
sink retain those responsibilities.

This source is the proposed structural policy. Integration, gate-fired tests
and a complete frozen OR on/off timing census are required before claiming
that the resulting defaults have been validated.

## Automatic selection

With the parent `HBS_VECTOR_PRICE_BOUND` unset:

| Strictly detected follower resources | Mode | Objective row | Cached primal | LP formulation | Seconds | Work scale |
|---:|---|---|---|---|---:|---:|
| 2 | LP-LP or MIP-LP | yes | no | original | 10 | 1 |
| 4 | LP-LP | yes | yes | original | 30 | 1 |
| 5 | LP-LP | yes | yes | compact | 60 | 10 |
| 4 or 5 | MIP-LP | no | no | — | — | — |
| other supported resource count | either | no | no | — | — | — |
| detector nonmatch | either | no | no | — | — | — |

The two-resource row behavior is preserved. The four- and five-resource
choices reproduce the repeated positive higher-resource configurations;
their performance evidence includes cached primal delivery and therefore
cannot be described as a cut-only gain. The 15-resource research methods
remain outside this policy because their results are mixed. Resource count
is used only after the full positive packing/gating/objective detector
succeeds; raw row count alone is insufficient.

The strict detector checks the original model's equal leader/follower item
counts, positive shared profit objective, exact unit item gates with a
bijection between leader and follower columns, true leader `[0,1]` boxes,
nonnegative follower bounds, linear zero-sum objective blocks, and normalized
packing rows. Leader budgets use the loader's negative coefficients/RHS and
`>=` convention; follower resources use positive coefficients/RHS and `<=`.
The existing detector size/IEEE guards still apply. No file names, benchmark
identifiers, presolved row counts or inferred labels enter the policy.

Original integer leader types do not disable an LP-LP policy because that
mode relaxes them. The explicit `lp_lp` argument prevents the new higher
resource automatic primal preparation in MIP-LP. The established two-resource
continuous lower bound remains valid and automatic in MIP-LP.

## Explicit gates and children

The parent and primal booleans use the shared boolean parser. Their presence
is distinct from their value:

- Parent `0` disables automatic objective rows and automatic cached primal.
  With primal unset or `0`, the helper returns before structural detection.
- Parent `0`, primal `1` retains the existing primal-only ablation.
- Parent `1`, primal unset retains the existing row-only experiment. It does
  not acquire automatic cached primal or higher-resource effort presets.
- Explicit primal `0` with parent unset disables cached primal while retaining
  any automatically selected objective row and its effort preset.
- Explicit primal `1` with parent unset enables primal delivery. If an
  automatic row class matches, its preset still applies; otherwise this is
  the existing primal-only experiment with legacy effort defaults.
- Manual row/primal requests remain true even when the detector does not
  match. `matched=false` records that fact, and the producer retains its
  existing detailed refusal. The helper does not turn this into an LP solve.
- Manual MIP-LP requests retain their previous semantics: global continuous
  lower bounds remain available, and the producer's existing target-type
  guards own primal refusal.

Whenever the parent is explicitly set, effort begins with the legacy defaults
(original LP, 10 seconds, work scale 1). Explicit child settings override either
legacy or automatic presets through the existing `compact_enabled`,
`root_time_limit` and `root_work_scale` helpers. Existing caps, recognized words
and invalid-value behavior are preserved. In particular a present invalid
seconds/scale value falls back to the existing helper's 10/1 defaults rather
than a new automatic 30/60/10 preset. Setting the child seconds to zero retains
the producer's no-work guard. Child settings alone cannot activate a disabled
parent/primal combination.

An explicit cached-primal disable or child effort override can change the
performance of the measured joint configuration. Those are intentional user
overrides, not a reason to silently ignore the requested setting.

## Integration contract

The KKT layer should resolve the policy before deciding whether original
response data are needed, and resolve/apply it consistently at preparation.
Its `row`, `primal` and bounded effort fields must all reach the vector producer.
The current producer's environment-only gate checks cannot consume automatic
four/five-resource activation without an explicit settings override. That
override should default to legacy behavior for direct API callers, so adding
the policy does not change unrelated uses of `add_root_bound`.

Cached primal still passes through normal bilevel completion/certification.
The policy itself never submits an incumbent. It does not change branching,
node selection, follower optimality certificates, primal-column order or
complementarity metadata. The scalar one-resource method remains independent.

The new policy unit test builds concrete strict raw examples with 2, 4, 5 and
15 follower resources, multiple normalized leader budgets and permuted unit
gates. It checks automatic/manual/MIP semantics, child overrides, malformed
and nearby unsupported structures, parent-off fast return, and input
preservation without calling a solver. Main-solver gate-fired tests and
measurements remain integration work.

## Possible exact radial closure

A future automatic radial shortcut should use a mathematical closure check:
compute the uniform-policy certified lower bound, independently construct and
certify an LP-LP feasible upper bound, and activate only when the outward
certificates close the requested gap. It should not use a particular resource
count, file name or remembered optimum. Such a check needs the full shared
remaining wall deadline and normal candidate certification, and belongs in a
separate producer. This policy helper performs no radial computation and does
not enable the experimental higher-dimensional radial/CGLP/maximality methods.

Root integration also implements the conservative exact-radial proposal.
With its parent unset, LP-LP single-budget packing having more than five
follower resources may compute a certified radial floor and a separately
guarded continuous-leader upper value. A row is delivered only when the
relative gap closes at1e-4; explicit parent0 disables and manual1 preserves
broad legacy behavior. Seed work is capped1s inside the shared5s/user
allowance, charged to preparation. No U is injected as a main incumbent.
A six-resource redundant-row analytic fixture checks automatic delivery,
explicit disable and MIP exclusion. FullOR35 timing validation is pending.

Validation update: Release build/all217bilevel cases and15focused controls pass. Full matched runtime validation remains pending.
