# Radial-policy portfolios: unconditional lower certificates

This is a research prototype using standard feasible-policy bounds,
disjunctive enumeration and finite-box Lagrangian certificates. No novelty
or native performance claim is made. Source preparation alone is not a
computational result.

For availability a=1-x, let D={a in [0,1]^n:Wa>=W1-A}. Each boxed policy
theta defines the follower-feasible point

    y_i=theta_i*a_i/max(1,max_s F_s(theta*a)/b_s).

Write its profit R_theta(a). The follower optimum dominates every policy,
so the whole-problem optimum is bounded below by

    min_{a in D} max_k R_theta_k(a).

This can exceed max_k min_D R_theta_k. For example, with a0+a1>=1,
unit profits, nonbinding follower resources and policies (1,0),(0,1), the
individual guarantees are zero while the portfolio guarantees 1/2.

For a fixed trial L>=0, one policy satisfies R_theta(a)<=L exactly when
at least one of the following rows holds:

    (p*theta)'a <= L;
    ((b_s*p-L*F_s)*theta)'a <= 0, for some resource s.

Thus max_k R_theta_k(a)<=L is an intersection of policy unions. The
prototype enumerates every tuple of policy terms, including the availability
term for every policy. Two policies and fifteen follower resources give
16^2=256 branches; a third policy gives 4096. Each branch contains all
leader-domain rows -Wa<=-(W1-A), and one row per policy. Row normalization
uses exact positive rational scales and does not change these sets.

For a branch Ga<=h and arbitrary lambda>=0, every branch point satisfies
(lambda'G)a<=lambda'h. If the exact finite-box margin

    sum_i min(0,(lambda'G)_i) - lambda'h > 0,

the branch is empty. A complete set of positive-margin certificates for
every branch proves the policy portfolio always has value greater than L,
and therefore L is an unconditional global objective lower bound. It also
holds for integral leaders, whose domain is a subset of D. No follower
feasibility certificate uses a leader row: the leader domain appears only
in this whole-problem lower proof.

Phase I minimizes rho subject to Ga-rho<=h, a in [0,1], and rho in [0,n+2].
The normalized rows have |G_ij|<=1 and |h_i|<=1, so this finite phase-I
allowance suffices. The LP chooses multipliers only. Row duals are clamped
and quantized to denominator 2^40; all margins are then recomputed with
Fraction arithmetic. Status, phase-I objective and reported feasibility
are never emptiness proofs. An unproved branch stops the trial, retains
any clipped availability as guidance only, and cannot raise the lower bound.

The recorded guarded feasible U is only a search ceiling. It never enters
a branch row or an accepted lower certificate. Numerical bisection failure
is not an upper-bound proof. Initial floors replay the existing exact
uniform and weighted policy evidence before use. The optional local policy
uses one original follower LP at the clipped hint, then quantizes boxed
y_i/a_i weights to denominator 10^6. Approximate follower feasibility and
objective are guidance only; every boxed weight vector remains safe after
radial scaling. Adding a policy retains earlier portfolio lower guarantees.

The screen includes all five instances in the existing weighted-screen
cohort, with explicit records even when a member receives no remaining work.
Its common limit is at most 180 seconds and a finite LP-call cap. Each member
gets a fair remaining wall share. There are at most eight trials per member;
with local selection, the first half uses two policies and remaining trials
can use a third. All complete and incomplete branch certificates are saved.
There is no prefix pruning or cross-policy certificate reuse in this version.

The zero-LP replay reconstructs raw coefficient hashes, exact initial floors,
all policy boxes and every row. It verifies each retained branch certificate,
and checks that every accepted trial covers the full Cartesian product
without missing or repeated leaves before accepting the reported lower bound.

The research CLI defaults to60s and permits at most180s total for the full
five-case screen; native cut-generation budgets, if implemented, are separate.
