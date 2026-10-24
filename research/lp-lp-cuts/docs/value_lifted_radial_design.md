# Design note: objective-lifted radial disjunctive cuts

Status: mathematical design reviewed independently; not implemented or measured.
This is a standard McCormick outer relaxation followed by a standard CGLP,
using the certified radial follower policy. No novelty claim is made.

Let a=1-x, D={a in [0,1]^n:Wa>=c}, positive packing data p,F,b,
and theta in [0,1]^n. Write Q(a)=sum p_i theta_i a_i and
D_s(a)=sum F_si theta_i a_i. The feasible radial follower policy has
value R_theta(a)=Q/max(1,max_s D_s/b_s), so true follower value dominates it.
For a competitive solution with objective z in [L,U],

    Q(a)<=z OR (exists s: b_s Q(a)<=z D_s(a)).

L must be a global certified objective lower bound; U must be a valid feasible
objective upper bound. These cuts preserve all competitive solutions and
therefore the optimum, but may remove feasible solutions worse than U.
A continuous-leader upper bound is insufficient for an integer-leader model.

Choose a positive power-of-two S enclosing the maximum possible objective
(sum p), and t=z/S. Use outward Tlo<=L/S and Thi>=U/S. Add the common bounds
Tlo<=t<=Thi and 0<=t<=1. Any enclosing [Dlo_s,Dhi_s] for D_s on D suffices:
Dlo_s=0 and Dhi_s=sum F_si theta_i is safe. A tighter positive Dlo can use
certified min_D Q times min_i F_si/p_i, rounded down; this availability
certificate must belong to the same theta, not an unrelated objective floor.

The union has one availability term

    Q(a)-S*t <= 0,

and one two-row polyhedron per resource s:

    (b_s p theta-S Thi F_s theta)'a - S Dlo_s t <= -S Thi Dlo_s,
    (b_s p theta-S Tlo F_s theta)'a - S Dhi_s t <= -S Tlo Dhi_s.

These two rows use the two McCormick upper planes on S*t*D_s(a). They enlarge
each true resource term, hence their union contains all competitive bilevel
solutions. At the enclosed lower objective endpoint the second plane is exact;
at the upper endpoint the first is exact. This can remove points that a
leader-only U-cut cannot distinguish. It does not prove a stronger root bound
or faster solve, even with multiple policies.

Generate gamma'a+beta*t>=delta by CGLP. Certify every entire disjunct,
including both resource rows, by arbitrary nonnegative multipliers and an
outward residual repair over the finite box for (a,t). Never trust the CGLP
objective, equality residual, or reported feasibility as a certificate.
Translate to original columns:

    -gamma'x + (beta/S) p'y >= delta - sum gamma.

Power-of-two scaling avoids an affine objective offset and an inexact
subtraction U-L. Floating products, coefficient omission, signs and mapping
still need outward error compensation over original x,y in [0,1]. Coefficients
can be rounded upward and RHS downward for these nonnegative variables.
A finite total deadline must cover seed, policy, root probes, CGLPs,
certification and final delivery. Model annotations, original indices and
integrality must be preserved.

# Adaptive policy selection

At a sampled leader a, solve the ordinary continuous follower packing LP for
y*. Set theta_i=y_i*/a_i when a_i>0 and theta_i=0 otherwise. At an exact
optimum this yields theta*a=y*, radial normalization 1, and R_theta(a)=phi(a).
Thus sup over box policies equals true follower value pointwise. Every
rounded/clamped theta in [0,1] is still safe; an approximate or even infeasible
LP candidate only affects selection quality, never validity after the usual
all-term certificate. The follower LP objective is not an upper seed.

Pointwise completeness does not guarantee CGLP separation: a sampled point
outside one policy's cutoff union may lie in its convex hull. Neither does
maximizing policy value maximize repaired cut violation. A bounded experiment
could compare uniform, global-optimized and locally selected policy candidates,
then append at most one certified row per probe. Any extra LPs and failed
candidates must be included in the reported solve time and counters.

# Relation to literature

Disjunctive cuts for continuous linear bilevel programs predate this project:
[Audet, Haddad and Savard, GERAD G-2006-12](https://www.gerad.ca/en/papers/G-2006-12)
uses a duality-based disjunctive reformulation. The product relaxation belongs
to the established factorable global-optimization framework of
[McCormick (1976)](https://link.springer.com/article/10.1007/BF01580665).
The radial policy and particular certified delivery above are this project's
design, not an assertion of a new general disjunctive or product-relaxation
principle. A focused novelty assessment would need comparison of complete
formulations, not merely absence of matching terminology in search results.
