# Native packing response cuts

The candidates extend the solver's existing gated-network strategy mechanism
to genuine nonnegative packing followers. They are established policy and
improving-exchange principles; publication novelty is not claimed.

Consider the stored follower maximization problem

\[
\max p^T y:\quad Wy\le b,\quad 0\le y_i\le u_i,
\quad a_i y_i+b_i x_{g(i)}\le b_i,\quad 0\le x_{g(i)}\le1,
\]

where every resource coefficient and profit is nonnegative. Ungated follower
coordinates are allowed with a finite genuine upper bound. The detector
refuses additional nonpacking follower rows, equalities, positive follower
lower bounds, duplicate gates, and inexact gate patterns. Redundant
nonpositive rows with nonnegative RHS are harmless.

A baseline packing solution q obeying all resources and genuine upper bounds,
with q_i<=b_i/a_i for gated items, supplies a feasible response
T_i=q_i(1-x_g(i)); ungated items use T_i=q_i. Downward closure proves every
resource remains feasible. Thus p^T y>=p^T T is globally valid. Separation at
xbar is one packing LP with costs p_i(1-xbar_g(i)). The native code clamps and
downward repairs q against every original resource before forming a cut.

For two coordinates i,j, choose rho>0 with rho*W_ri<=W_rj for every resource
row and rho*p_i>p_j strictly. The exchange rho*e_i-e_j improves follower
profit without increasing any resource. If the genuine constant upper bound
on i does not block reaching its gate cap, optimality implies

\[
y_j=0\quad\text{or}\quad a_i y_i=b_i(1-x_{g(i)}).
\]

For a valid global upper bound U_j on y_j, the sparse inequality

\[
\frac{y_j}{U_j}\le x_{g(i)}+\frac{a_i y_i}{b_i}
\]

follows. An ungated item i substitutes saturation at its genuine upper
bound. Strict objective improvement excludes density ties, preserving all
optimistic follower alternatives. A tighter constant upper bound on i
invalidates the gate-saturation inference, so those pairs are refused.

Both families use a raw pre-presolve InstanceData snapshot. Leader rows,
selected-point optimality bounds, node restrictions, and dual caps never
enter a response certificate. The current KKT continuous relaxation only
selects candidate points. Appended rows keep all original indices and are
global, so they may strengthen the root and all descendants. Truly local
box strengthening would need a separate scoped delivery mechanism.

Native numerical safeguards include directed capacity quotients, downward
policy repair, strict conservative exchange margins, long-double coefficient
accumulation, RHS weakening for coefficient rounding and explicit tiny-term
removal before HiGHS ingestion. The generic response family additionally
checks complete blocker support and repairs Farkas identity residuals over
finite raw global boxes; uncertain cancellation signs cause refusal.

These primal cuts cannot universally close the bilevel hull. For example,
max y1+y2 with y1+y2<=1 and yi<=1-xi has equal densities. Under a leader
budget x1+x2<=1, the true follower value is one, but a follower-plus-box
certificate domain also contains x=(1,1),y=0. Convex combinations with
x=(0,0),sum y=1 prevent any valid primal cut over that larger domain from
removing x=(.5,.5),sum y=.5. More policy iterations do not fix this limitation.

Evidence must therefore come from native matched LUNGO measurements. The
six initial targets and recorded reference details are frozen in
[lungo_target_analysis.md](lungo_target_analysis.md). Root-bound or node-count
improvement alone is not a solve-time claim.
