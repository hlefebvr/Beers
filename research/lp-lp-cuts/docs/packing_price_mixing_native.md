# Direct competitive-price KKT mixing cuts

Release build, all217bilevel tests and15focused controls pass. This remains
an experimental default-off root producer. Broader validity and numerical
requirements are derived in[the mixing design](price_simplex_mixing.md).

For actual optimal KKT points with p'y<=guardedU, the row is
`p'y >= sum_i(p_i-U*tau_i)*(1-x_partner(i))
 +sum_s(b_s-sum_i max(0,F_si-b_s*tau_i))*lambda_s`.
Any nonnegative finite tau is valid. A fixed snapshot of actual resource,
gate, stationarity, bound-dual, complementarity, profit and original index
semantics is checked; follower lower bounds mustbe0, upper bounds>=1 or
its upper dual identically0. All relevant duals mustbe nonnegative. The
continuous-leader upper seed is refused for MIP-LP; no incumbent is injected.

Both RHS coefficient groups round downward. The same represented A enters
the x coefficients and translated constant. Positive tiny LHS price
coefficients require actual finite-upper compensation or refusal; negative
ones canbe dropped safely. Eager rows are appended before ordinary native
presolve, which owns their remapping. No custom branching change.

HBS_PACKING_PRICE_MIXING_CUTS enables; child
HBS_PACKING_PRICE_MIXING_ROUNDS accepts0..100, default10, within the shared
10s/user allowance. Duplicate represented planes stop without redelivery.
Guidance comes from bounded LP/annotated clones, and a shallow certified
price search supplies U. Every stage is charged to preparation.

OR15_6 mechanisms:10rows/20probes/10captures in0.377s;64rows/128probes
in3.688s. Both retain the original17625.8 root objective, so strong point
separation does not establish objective-bound closure. Their20s gaps are
10.79%/16.15%; these are unpaired diagnostics with different preparation
and are not runtime evidence. The first predefined native cohort will use
the inexpensive default10rounds, with allfive cases retained.

The independent mapped unit checks strict mixing content, fractional-grid
follower optima, actual KKT delivery and preserved known optimum, malformed
stationarity/strong-duality refusal, negative bound duals, raw/built objective
mismatch, tightened upper-bound refusal and LIVE fixed-eta admission.
All[validation artifacts](../results/price_mixing_native_validation/) are saved.
