# Tableau intersection cuts from certified conic blocker clauses

Source assessment only. No native changes, LP diagnostics or timing evidence
are included. This applies the established intersection-cut principle to the
already certified multi-term zero disjunction; it does not claim new general
disjunctive theory.

## What is present and what differs

`highs/mip/HighsComplementarityCuts.cpp` builds tableau intersection cuts from
registered two-term column/dual or row-residual/dual pairs. It does not consume
conic unit/slack clauses. `conic_exchange_cuts.cpp` currently uses finite-box
normalization for those clauses. The new candidate would consume the same
independently certified clause

```
(1-x_receiver-y_receiver)=0 OR some donor y_j=0
OR (b_s-F_s y)=0.
```

The last term is omitted for a full-cone unit clause. No extra complementarity
pair, branching disjunction, propagation rule, auxiliary column or separation
LP is needed. A clause may yield a useful tableau cut when its box-sum row is
unviolated, because the current LP cone uses leader budgets and all existing
root constraints. No claim of general dominance over all box cuts is needed.

## Exact cone formula

Write its m nonnegative affine blockers as `z_k`. At a cone apex with strictly
positive margins `v_k`, let `t_j>=0` be all nonbasic displacements from valid
anchors, so `z_k=v_k+sum_j d_kj*t_j`. Then

```
alpha_j = max(0, max_k(-d_kj/v_k)),
sum_j alpha_j*t_j >= 1.
```

If any blocker is zero, `sum_j(-d_kj/v_k)*t_j=1`, and the alpha coefficients
dominate term by term. Hence the row holds on every clause branch. Logical
nonbasic displacements must be expanded back through the LP matrix, as in the
stock pair separator. Unbounded dual columns do not invalidate the mathematical
construction, but prohibit unsupported coefficient dropping or residual repair.

## Reusable source locations

- `HighsLpRelaxation.h` exposes `basicHeader`, `basisInverseRowDense` and
  `tableauRowDense`, including reuse of an existing BTRAN result.
- `HighsComplementarityCuts.cpp:buildCutCandidates` extracts basic logical/
  structural tableau rows. Nonbasic structural blockers use the synthetic
  tableau `-e_col`, not `+e_col` under this separator's convention.
- `buildCutForPair` handles structural and logical rays, logical expansion,
  reachable-range checks, tiny compensation and cut scoring.
- `buildGlobalizationTables` and `buildGlobalApexVariant` provide global
  anchors and adjusted apex margins. These helpers are private and pair-shaped;
  a multi-term builder needs a factored helper or a separate bounded loop.

Cache tableau data by distinct blocker within a separation call. Otherwise ten
clauses with shared donors would repeat BTRANs. Start with at most ten clauses
and a small blocker-count cap (for example eight), all independently certified
at preparation. Select eligible clauses before expensive extraction using
positive current blocker margins. Retain the existing ordinary pair path and
its order; a new separator or final explicit child pass avoids silent changes
to its cut allowance.

## Mapping prerequisites

The canonical detector records raw follower row IDs in `Data.cap_row` and
`Data.follower_row`. In the original KKT model the corresponding row is
`ul_num_primal_constraints+raw_follower_row`; its dual column is
`first_dual_var_idx+raw_follower_row`. Never use resource ordinal as row ID.
Donor follower columns are `ul_num_primal_vars+j`; cap leader partners use the
canonical gate map.

After MIP presolve, raw row/column IDs cannot be reused. A conservative first
implementation can require strict identity survivors for donor columns and
for each original blocker row's associated dual column, then find a unique
mapped row-pair with that dual. The existing row-pair mapping must certify the
same zero face, including side and reference bound. The blocker need only be
an equivalent positive scaling of the old residual; its current normalized
residual may be used directly in the ratio. A missing/ambiguous row pair,
nonidentity associated dual transformation or unsupported bound transform
refuses that clause. Do not infer provenance from names. Snapshot both the
original model and full feasibility annotations, as the global menu does.

An alternative is to map original affine blocker forms explicitly through the
postsolve map. That is more general but demands sums of basic tableau rows:
no arbitrary-RHS BTRAN API is presently exposed by `LpSolverInterface`.
Mapping actual surviving row residuals avoids that extra API and can reuse
one canonical BTRAN per blocker. A positive blocker row can be nonbasic at a
positive opposite-side bound deeper in the tree; a first implementation may
safely refuse this case, matching the stock row-pair lane, rather than invent
an unverified synthetic logical row.

## Global scope and numerical refusal

A root cone using globally valid bounds gives a global row. A node cone
anchored at local bounds gives only a node-local row. The current separator
has no sink for raw local cuts: it pools a shifted-apex global companion.
The new child should use that same global-cone construction, recompute **all**
m margins at the shifted apex, and refuse if any is nonpositive. Any local
cut row lacking a valid global anchor that affects any blocker causes refusal.
The current LP vertex need not be the shifted apex; evaluate final violation
at the actual current LP solution before publishing. Using global anchors at
all depths is a conservative first prototype.

Retain the existing reachable-range invariant for **every blocker of every
ray**. A tiny positive decrease rate may still contribute order one over a
large/unbounded range. Three historical wrong-optimum incidents are documented
in `highs/bilevel/docs/intersection_cuts.md`. A relative margin epsilon alone
cannot authorize omission. Honor every uncertified positive rate or refuse the
whole clause if its step/coefficient cannot be represented. Free nonbasics
must affect no blocker in either direction, or the one-sided ray model fails.
Use shared >= tiny-term compensation over the global box. In particular, a
positive tiny coefficient on an unbounded nonnegative dual cannot be dropped
without compensation; retain it or refuse. Negative tiny coefficients can be
dropped in the weakening direction when the lower bound is zero.

The current stock separator uses floating tableau values and tolerance-based
numerical guards. Reusing those checks is not an exact rational certificate.
If exact certification is required, a separate exact/outward identity residual
certificate is needed, and unbounded-variable residuals cannot be repaired by
a finite-box shortcut. Do not describe a new child as exact merely because the
source conic direction was independently certified.

## Smallest meaningful experiment

First collect (without modifying production cuts) the eligible source clause
count, all blocker margins, computed tableau cuts, and final repaired efficacy
on the complete seven-model cohort. Require at least one actual publication
and preserved known feasible KKT points before timing. Then compare matched
root LP closure with the current radial floor installed; large violation at an
old unstrengthened point alone is insufficient. Root-only separation isolates
scope and numerical risks. Only after actual objective progress should the
shifted-apex node version or a timing campaign be enabled.
