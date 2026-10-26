# Resource-core probe follow-up after the first mechanism screen

Source-only follow-up implementation, unbuilt during the running campaign.
The validated2937 producer and its complete seven-case, three-arm, three-seed
study remain unchanged in their immutable pin. No new LP or build was run
while preparing this variant. Keep the entire current study, including
regressions and failed strength, before attributing effects to a later variant.

## What the mechanism establishes

All seven actual models publish three compensated rows. Every reported final
plain-clone objective equals its full-resource first floor. The first source
core uses the all-zero-price fallback; subsequent cores can be selected by
price changes without any primal objective movement. Publication and large
row violation therefore do not establish useful objective closure.

The mechanism full-policy trial counts vary3–8 under the fixed3s maximum;
full floors range from uniform fallback through several weighted bisections.
For example OR15_5 retains24048.2 with3trials while OR15_9 retains25121.1
with8. These values are across different models, not evidence of a paired
arm mismatch. Nevertheless identical settings do not guarantee identical
paired first floors when the wall allowance binds. The finished full-floor
versus compensated-arm study must audit each model/seed's full floor, trial
count, LP count and iteration count before incremental attribution.

## Structural reason the plain clone can evade every row

The mechanism reports no signed negative penalties. With nonnegative price
coefficients and no explicit strong-duality coupling, the plain KKT LP can
increase resource prices without changing the primal point. Specifically
increase every unbounded resource lambda by t and increase each unbounded
lower-bound dual nu_i by t*sum_sF_si. Stationarity remains unchanged; all
primal rows, leader objective and gate duals remain unchanged. Every new row
whose penalty sum is positive is eventually satisfied. This argument requires
that those actual target dual upper bounds permit the ray; check finite/pinned
bounds before applying it to a particular target. It explains why a long
plain-clone support-cut loop is not a promising response to this screen.

Native SD aggregation couples objective-bearing primal coordinates to prices,
so its first-root-LP point is a more meaningful next source for resource cores.
This is a different probe formulation, not evidence that the existing cuts
improve the native bound.

## Clean first floor

Introduce a separate `full_policy_trials` setting default8 to preserve current
behavior, and explicitly select0 in the new matched comparison. Keep
reduced-policy trial count8. A zero full count still runs the
complete uniform radial certificate batch, all16terms for k15, and refuses if
that batch cannot complete. Use the same deterministic full policy choice in
the CORES0 and CORES3 arms. Its dedicated3s ceiling and shared10s remain;
no weighted feasibility bisection is attempted before support selection.
Log the full certificate value at round-trip precision, branch coverage,
LP count and iterations. A separate positive-full-trial research mode may be
retained, but must not contaminate the uniform comparison.

## Annotated first-LP guidance without changing main branching

Add an explicit default-off annotated-probe option to the new variant. It
clones the unchanged current KKT model including annotations, disables primal
heuristics, uses the ordinary serial MIP first-root-LP hook, and captures only
that hook's nonempty original-space solution. Native code publishes this seed
only when `firstlp_solved_` holds; an overall interrupted clone does not make
the captured first optimum an interrupted basis iterate.

Do not run the rest of root processing just to wait out the probe allowance.
The private observer requests `stopAfterFirstRootLp()` through a new
**default-false** hook method. The engine checks it immediately after invoking
the first-root hook and returns Interrupt before `evaluateRootLp`. It also
stops if the hook seed is empty: stop scope and successful capture are separate.
The original callback-only proposal was insufficient, because a finite-limit
LP re-solve occurs before the next `rootSeparationLoopStep` limit check.
An existing `kCallbackMipInterrupt` callback remains a secondary stop request.
No candidate is injected. Record the overall status as an expected interrupt,
distinct from first-point validity.
A missing hook point is a failed capture; never substitute an arbitrary final
infeasible/time-limited basis. Keep the ordinary main solve's branching,
heuristics, root-cut cadence and original annotations unchanged.

Native MIP probes reset their own first-LP iteration limit. Do not claim that
the direct200000simplex-iteration cap limits them. Keep separate counters:

- direct policy/usage/plain-probe simplex iterations, capped200000;
- native probe calls, reported native MIP LP iterations and elapsed seconds;
- hook captures, status, source kind and original-space probe objective;
- shared wall elapsed, including cloning, presolve, certificates and delivery.

Every native clone receives its remaining slice of the same10s allowance.
The native source before capture uses the ordinary MIP wall request. The new
immediate hook stop prevents the later finite-limit LP re-solve that could
enter legacy M7 recovery without a recovery deadline. Native iteration totals
remain reported measurements rather than a hard cap. Direct modes retain
their own hard simplex-work request. Central validation must exercise the new
stop with a first LP that differs from the genuine optimum and check that the
default-false hook still reaches that optimum.

## Smaller direct-LP control

A middle option is to append only the valid SD consequence

```
b_resource'lambda <= p'y
```

to the **private plain probe**, with its coefficients mapped by the canonical
binder. Strong duality gives z=b'lambda+a'mu+u'eta with all omitted terms
nonnegative, so the row is valid for every optimal KKT selection. It removes
the dual-inflation ray and keeps direct simplex work/time caps. It does not
force nonzero resource prices at the initial plain point and is weaker than
the native SD corner rows. It should be a clearly labeled intermediate
control, not a substitute claim about native first-LP strength.

## Attribution and smallest next experiment

Log every actual selected core as canonical resource IDs, corresponding raw
follower-row IDs and verified dual columns; include positive source prices,
selection threshold, zero-price fallback and reused/full-support refusal.
Use round-trip precision for certificate floors and probe objectives. Record
per-core policy guarantee, consumption bounds/penalties, represented violation
and whether the row was actually appended.

After the current study is fully finalized, use a bounded all-seven mechanism
screen with uniform full floor and the new source. Compare same-model before
and after bounds from the same probe formulation; retain zero gains and
failures. Actual main first-root/rootdone bounds are separate observations.
Only useful objective progress or a defensible targeted-node mechanism should
justify another complete timing comparison. None is established by this note.
