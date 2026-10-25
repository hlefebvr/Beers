# Native joint packing maximality experiment

Status: Release build and all202 bilevel tests pass, including four focused
unit/gate/type controls. On OR15_6 the native20-second mechanism diagnostic adds3 joint rows,
certifies48/48 terms in8.94seconds and captures3 actual annotated points.
This is mechanism evidence; matched timing is pending. The independent Python screen
separates all ten captured first/end-root points on the five OR15 cases; that
is mechanism evidence, not a native timing claim. Every one of its160 terms
passes exact replay. The native implementation passes its mapped analytic unit and complete
bilevel suite. Actual-configuration known-objective preflights and complete
matched timing are still required before any runtime conclusion.

The mathematical disjunction and prerequisites are in
[the derivation](primal_maximality_cuts.md). Native detection reuses the strict
raw coefficient-based packing detector; no instance names enter activation.
The producer is default-off (`HBS_PACKING_MAXIMALITY_CUTS=1`). Proposed child
allowances are `HBS_PACKING_MAXIMALITY_SECONDS` (default10, finite0..10) and
`HBS_PACKING_MAXIMALITY_ROUNDS` (default3, integer0..3). Invalid children retain
the default. Direct API calls use explicit Settings, independently of child
knobs. Mathematical validity extends to integer leaders, but this first root
probe binding explicitly refuses them before any probe.

The CGLP uses actual availability and follower coordinates,2n variables in
original follower/gate-partner order. Each term shares the complete leader
availability domain, follower packing rows, unit gates and box. The extra
term is either weighted equality of every gate or one tight resource.
Represented halfspaces are relaxed outward under power-of-two normalization;
positive-box coefficients round downward and right-hand sides round upward.
The entire chosen gamma and every nonnegative multiplier candidate are then
repaired independently with finite-box residual lower certificates. Neither
a CGLP objective nor reported dual feasibility is accepted as a certificate.
Missing terms, nonfinite arithmetic or an exhausted allowance prevents delivery.

Probe clones retain the original target model. An LP clone is a fallback;
a bounded annotated clone normally supplies its first original KKT point.
Only the guidance point may be clipped for tiny box violations. Certificates
remain global over the original unit boxes, independent of that clipping.
Native root heuristics are disabled in the clone; nested auxiliary work is
bounded by the clone wall cap rather than fully counted by simplex iterations.
The parent driver charges the complete producer wall time to preparation.

Before probing, target original primal names/indices and leader/nonnegative
follower boxes must agree with the raw snapshot. Delivery uses the detector's
possibly permuted leader partners. Substituting a=1-x changes the row to
`-gamma_a'x+gamma_y'y>=delta-sum(gamma_a)`; the constant is rounded downward.
Dropping a tiny retained coefficient subtracts its maximum over the genuine
raw unit box from the RHS. Original unit gates prove y<=1 even when stored
follower upper bounds are infinite. Target annotations and variable types
are retained; no main-search heuristic or branching policy changes.

Source limits are128 items,32 resources,64 leader budgets and20,000 CGLP
columns, with three rounds and ten seconds at most per root preparation.
These are engineering allowances, not structural validity claims. There is
no incumbent upper cutoff, radial lower floor, price-space partition or
private primal submission in this family.

Parent integration (completed and built):

- Add `core/packing_maximality_cuts.cpp` to the bilevel source list.
- Include its header in `kkt_reformulation.cpp` and add `enabled()` to the
  pre-presolve raw-snapshot condition.
- Bind a root preparation call with remaining overall deadline, explicit
  child time/round settings, and existing preparation accounting.
- Register `TestPackingMaximalityCuts.cpp` using the existing hbs unit pattern.
- Document all three knobs in the canonical solver options in the same
  commit as integration. Keep automatic activation unchanged pending timing.

The unit source includes a distinct analytic violation beyond complete
fixed diagonal policies plus an objective floor, an independent fractional
optimum grid, a live LP-before/row-after control with reversed gate partners,
original-column endpoint preservation, gate-off/zero-work/name refusal and
integrality/annotation retention. All assertions execute and pass. The raw root fixture uses the loader
normalization and a redundant second resource because the shared vector
detector deliberately requires at least two resources; the mathematical
direct separator also supports a single resource.
