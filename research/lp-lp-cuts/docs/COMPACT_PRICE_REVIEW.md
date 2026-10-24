# Independent compact price-box review

Read-only review of the compact changes in vector_price_bound.cpp against
multiresource_price_candidates.md. No production edits, build or timing
measurement were performed by this review.

For availability r in [0,1], canonical cap price q=max(0,p-F'lambda), and
valid interval qL<=q<=qU, the true product z=r*q satisfies both new planes:

- z>=qL*r.
- z+F'lambda-qU*r>=p-qU. If p-F'lambda>=0, this is equivalent to
  (1-r)(qU-q)>=0; otherwise the product side remains nonnegative and the
  required right side is nonpositive.

The implementation rounds the second RHS downward after computing p-qU
in long double, hence weakens the row safely. Existing guarded qL and qU
rounding directions are preserved. Finite z bounds [0,p] contain every
true product. The unchanged finite-column Lagrangian residual certificate
therefore remains valid for the resulting LP; it does not rely on claimed
LP dual feasibility.

The ideal algebraic projection has the same optimal box-relaxation objective
as the full explicit-q formulation. Downward-rounded floating RHS values can
make the compact LP microscopically weaker, so bit-identical objectives are
not required and should not be claimed.

Availability remains in columns [0,n) and prices in [n,n+k). The compact z
block [n+k,2n+k) is used consistently in construction, bounds and split
scoring. leader_point/prices extraction and original leader-column mapping
are unchanged. Compact branching reconstructs canonical q from lambda only
for its heuristic score; any rounding there affects search order, not a
certificate. The original full q/w offsets remain confined to the old arm.

Pending-parent coverage, pruned-region certificates, deadline/work bounds,
and cached primal certification are unchanged. No validity or indexing
defect was found in this independent inspection. Runtime benefit still
requires the parent's tests and matched timings; LP projection equivalence
alone says nothing about search paths or speed.
