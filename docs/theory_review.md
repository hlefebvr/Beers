# Independent theory and implementation review

Reviewed 2026-10-22. This review distinguishes exact mathematical validity
from numerical implementation behavior. It covers the Farkas signs, affine and
hinge response maps, shared partition caps, direction minorants, and the
joint-vertex reference closure. It is not a production numerical-safety audit.

## Mathematical conclusions

The core proofs are correct under their stated assumptions.

- With \(P=\{z:Gz\le h\}\), follower feasibility of \(T=Kz+k\) uses
  \(\Lambda G=-(BK+AE_x)\), \(\Lambda h\le Bk-b\),
  \(\Lambda\ge0\). These signs match `cuts.py`, `hinges.py`, and
  `partition.py`.
- The partition objective cap uses
  \(\mu G=d^TK-a^T\), \(\mu h\le\beta-d^Tk\),
  \(\mu\ge0\), which implies \(d^TT\le a^Tz+\beta\). The signs
  implemented in `partition.py` and its output cut
  \((d^TE_y-a^T)z\le\beta\) are correct.
- For a continuous hinge, \(d^Tr\le0\) makes its objective the minimum
  of its two affine extensions. Both extensions therefore yield globally valid
  cuts, even when one split cell is empty. This conclusion would be false if
  the cost-sign condition were removed without adding a different global cap.
- The fixed-direction minorant construction is equivalent in separating power
  to its blocker disjunctive hull on a bounded original-space polytope. The
  finite-vertex scaling proof is valid. With auxiliary coordinates and a
  predictor restricted to original variables, the statement concerns the
  projected disjunctive hull, not separation of every extended-space vertex.
- The joint-vertex envelope closure is exactly the convex hull of the
  bilevel-feasible part of a bounded follower-primal-feasible polytope with
  finite follower values. Nonnegative vertex gaps and affine barycentric
  decompositions prove this. The statement requires all original joint
  vertices and all necessary envelope cuts. A single separated inequality is
  not generally the entire hull.
- A simplicial joint domain admits an optimal interpolating affine response
  policy whose single cut gives its exact bilevel hull. A general polytope
  need not admit an affine response attaining the best scalar value majorant.

The x-only vertex-value envelope and joint affine-response families are
incomparable. Joint maps contain x-only affine **response policies**, but they
do not contain all x-only affine **value majorants**. Keeping these two notions
distinct is essential to the strict-strength claims.

## Analytic examples and scope

The `coupled_tent` objective \(\min x/4-v\) is consistent with its reported
bounds. Its high-point and root box-value-envelope optimum is \(-3/8\), its
bilevel optimum is \(-1/4\), and the joint-map cut
\(v\le(1+x)/4\) closes this gap. The exact row certificates in
`theory_candidates.md` verify the response on the full root polytope.

The XOR point \((x_1,x_2,w,t)=(0,0,0,1)\) is a nonvertex on the boundary
\(t=1\), rather than an interior point of the whole relaxation. The affine-map
incompleteness proof is correct; it needs only that the point average four
feasible corner inputs. The null-cost hinge response attains \(t=0\) everywhere
and correctly restores separation.

The name “lifted vertex” means lifting the value-function cut into joint
\((x,y)\) coordinates. The current vertex-reference implementation expects
those original coordinates. It should not be passed an auxiliary-column KKT
domain without a corresponding projection-aware implementation.

## Numerical defect found and regression coverage

An adversarial case exposed a genuine validity failure before scaling repairs:

\[
\min y\quad\text{s.t.}\quad
10^{-10}y\ge0,\quad y\ge-1,\quad y\le1.
\]

The unique exact optimum is \(y=0\), with a dummy leader fixed at zero. The
unscaled solver and several response-map separators produced \(y\le-1\),
violated by 1 at the optimum. Two distinct mechanisms were identified:

1. An actual blocker with \(B_ir=-10^{-10}\) was omitted by the cover
   generator's \(-10^{-8}\) support threshold. The resulting incomplete
   disjunction produced an invalid order-one cut. External caller-supplied
   supports also need recomputation or validation.
2. The direction minorant retained the blocker but accepted a right-side
   residual of \(10^{-10}\) in the unnormalized inequality
   \(k_iq\le s_i\), with \(k_i=10^{-10}\). In normalized units that was an
   order-one error. An absolute residual threshold independent of \(k_i\)
   cannot certify the desired step bound.

Central equivalent-row normalization repairs the literal row-scaling case.
Near-tangent directions remain a separate concern. For example, use follower
variables \((y_1,y_2)\), \(\epsilon=10^{-10}\), objective \(y_1\), and rows

\[
y_2\le0,\quad y_1\ge-1,\quad
\epsilon y_1+y_2\ge0,\quad y_1\le1,\quad y_2\ge-1.
\]

All rows have order-one norms, and the unique optimum is \((0,0)\). The
direction \((-1,\epsilon)\) is almost tangent to the first row. Scaling-aware
normalizer validation or safe rejection is needed; central row normalization
alone cannot establish the cut's validity.

`tests/test_adversarial_scaling.py` checks these cases against analytically
known feasible optima, independently of the floating-point bilevel oracle. It
also checks follower and oracle scaling, policy/hinge/partition scaling, and
empty split cells. Separator rejection is accepted when its numerical
certificate cannot be established. The tests are intentionally sensitive to
the difference between a tiny raw residual and an order-one invalid cut.

After repairs, all six adversarial test methods pass. The cover generator
recomputes all negative blockers rather than trusting the supplied support;
model construction normalizes equivalent follower and leader rows; follower
objectives are internally rescaled; and the minorant separator validates
normalized residuals, checks its robust bounds directly, and rejects
ill-conditioned near-tangent directions. These repairs resolve the reproduced
failures. They do not turn floating-point validation into an exact proof system.

## Remaining limitations

Partition cells must cover the intended domain. The generic API delegates this
obligation to the caller; the two-halfspace helper supplies a complete cover.
Dropping a nonempty cell without a bilevel-infeasibility proof is unsafe.
Empty-cell detection itself uses numerical LP feasibility rather than exact
arithmetic.

Numerical primal, dual, slack, and RHS bounds use floating-point LP solves and
outward padding. This is reasonable for the reported small experiments but is
not an exact certificate of globally safe multiplier bounds on arbitrary
ill-conditioned input. Near-singular dual bases, matrix-rank decisions,
near-zero multipliers, and LP feasibility tolerances remain potential failure
modes. A rational-verification layer or rigorously bounded residual correction
would be needed for exact validity guarantees.

Coefficient limits restrict the searched family and can remove completeness
or dominance properties of the unrestricted mathematical family. A heuristic
split menu does not inherit the existential one-hinge vertex-separation theorem
for arbitrary fixed splits. No finite-convergence claim follows from that
theorem alone.

The oracle is combinatorially exhaustive on small instances with full column
rank follower matrices, but its calculations remain numerical. Checking cuts
over all enumerated optimal faces is substantially stronger than random
sampling, while still requiring the numerical limitations above to be stated.
The research candidates also need a full novelty review against classical
reverse-convex, intersection-cut, bilevel-free-set, and robust-policy literature.
