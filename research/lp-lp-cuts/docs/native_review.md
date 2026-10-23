# Native review, 23 October 2026

This review covers the opt-in packing-policy and exchange-cut module,
its analytic native unit checks, and the original-model snapshot used by
the new root hooks. It is a source review, not evidence of a LUNGO speedup.
No benchmark campaign, solver build, database edit, or dashboard update was
performed by this reviewer.

## Validity findings

No material algebraic validity defect was found for models accepted by the
packing detector. This does not cover integration routing: enabled
end-to-end controls subsequently exposed the auxiliary-model annotation
defect recorded below. The algebraic conditions are explicit and conservative:

- Every genuine follower row must be a verified single-item interdiction
  gate, a nonnegative packing resource row, or a row redundant under the
  genuine nonnegative follower bounds. Follower equalities and other
  unverified rows are refused.
- For a packing-feasible baseline `q`, scaling each gated coordinate by
  `1-x_partner` preserves every packing resource and gate. An ungated
  coordinate can remain constant. Repeated leader gate partners do not
  change this argument. The resulting policy cut has the correct native
  maximize-follower sign.
- A strict improving two-item exchange must satisfy every resource row.
  It proves that the receiving item is at its genuine cap or the donating
  item is zero. The normalized cap-or-zero inequality is valid on both
  disjuncts. Equal profit/resource ratios are excluded, preserving tied
  optimistic follower choices.
- A constant original upper bound tighter than the interdiction cap
  disables the unsafe substitution of that gate for the receiving item's
  active cap.
- The constructor saves raw instance data before bilevel presolve when a
  new cut gate is enabled. Alternative follower responses and certificates
  therefore do not inherit optimality-based bounds on the selected
  follower solution. Leader rows do not enter the certificate.

Policy repair clips coordinates and scales them downward before checking
all original packing rows. Coefficient casts weaken the final inequality.
Dropping a tiny coefficient from a `>=` row subtracts its maximum possible
contribution from the right-hand side, using genuine global bounds; this
has the correct weakening sign. These are floating-point safeguards, not
an exact-arithmetic proof for arbitrary ill-conditioned inputs.

## Review changes and remaining scope

The review identified two practical improvements, both incorporated by the
parent before its frozen-source rebuild:

1. The normal `[packing-cuts]` summary now prints whenever a detected-model
   separation run executes, without enabling broad verbose instrumentation
   during timing experiments.
2. Previously added exchange pairs are filtered before the top-32 ranking.
   They cannot crowd out new pairs through small residual violations.

The native source also now contains a precedence-only gate control. Its
two-item analytic example has relaxed objective `-1` before exchange cuts
and `-0.5` afterward, with the policy gate disabled. This distinguishes
exchange delivery from merely counting policy rows. Execution results are
owned by the parent's validation record; this review did not run that new
control.

The pair scan has a fixed candidate limit and the root closure has a fixed
round limit. Structural scan and sorting work are not LP simplex ticks, so
wall time must be measured separately, especially on larger packing models.
The six predeclared small packing targets are a sensible first evaluation;
the source review alone establishes no runtime advantage.

## Investigation of the cut-validity test crashes

The first full-suite run reported segmentation faults in
`hbs_unit_cut_validity` and `hbs_unit_cut_validity_rowpair`. A single-process
GDB run of the task build reproduced a fault in
`KktReformulation::~KktReformulation()`, after the checker subprocesses.
The unchanged existing main-build control passed with four verified points
and 370 checked cuts.

File timestamps identify an initial build/source-edit race:

```text
kkt_reformulation.h                 03:54:01.282537542
TestCutValidity.cpp.o               03:54:01.518542166
kkt_reformulation.cpp.o             04:01:34.875220450
```

The test translation unit could preprocess the old class layout before the
new snapshot member was written, then finish after the header modification.
Ordinary timestamp dependency checking would consequently retain the stale
object. The later library constructor uses the new layout, while the stale
test's inline destructor uses the old layout. The destructor fault and
timestamps support this integration-race diagnosis; they do not implicate
the packing-cut algebra.

The parent froze source edits, touched the changed headers, and started a
forced rebuild of all consumers. Its rerun must confirm both previously
failing tests and the complete nonempty bilevel suite before the build is
called validated. The review stopped debug/unit execution during that
rebuild to avoid reading a library while the linker replaces it.

The parent subsequently reported that the stale-layout crashes were fixed
by that rebuild. This is separate from the enabled-path defect below.

## Enabled-path defect: copied complementarity annotations

The parent's enabled end-to-end controls then found a real integration
defect shared by the two new modules. The candidate closure copied the
target `HighsLp` and cleared `integrality_`, but retained `bilevel_`.
`HighsLp::isMip()` deliberately treats native complementarity annotations
as a MIP model even when no integer columns remain. Consequently the
supposed auxiliary LP entered the MIP/presolve path; the observed crash
was in `HPresolve`, rather than the stale-layout destructor fault above.

Both modules now clear **both** fields on their private candidate copy:

```cpp
copy.integrality_.clear();
copy.bilevel_.clear();
```

This is the correct relaxation operation. The closure needs all target
linear rows and auxiliary columns to select a useful point, while integer
and complementarity requirements must be relaxed. `HighsLp` owns its
annotation containers by value, so clearing the copy leaves the target's
registered pairs, integer types, and associated bookkeeping unchanged.

The reviewer checked both call sites and the new unit-test source. The
response test supplies an integer leader and a complementarity pair with
a fixed-zero auxiliary member. The packing test likewise supplies an
integer, fixed-zero leader and a registered pair. Each checks that target
integrality and annotations survive separation. These controls exercise
the annotated-copy path that the earlier plain-HPR unit models omitted.

The parent is rebuilding and executing validation of this fix. No build,
solver, or debugger was run by this reviewer during that rebuild. The
earlier source-review verdict is limited to the cut algebra and numerical
repair logic; it must not be read as a claim that the original native
integration was defect-free.
