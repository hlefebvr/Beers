# A no-LP profit cover from the radial cutoff disjunction

This projects the radial-policy incumbent disjunction in the remaining-profit
direction. It is an incumbent-dependent optimality cut, not valid for every
worse bilevel-feasible point. No novelty or runtime claim is made.

For `a=1-x`, let `U` be a genuine feasible objective upper bound. Every
competitive solution satisfies `p'a<=U` or one of the resource halfspaces

```
g_s'a<=0,       g_si=b_s*p_i-U*F_si.
```

For any chosen nonnegative scalar `tau_s`, the identity

```
p'a = tau_s*g_s'a + sum_i (p_i-tau_s*g_si)*a_i
```

and `0<=a<=1` imply, on that halfspace,

```
p'a <= K_s(tau_s) = sum_i max(0,p_i-tau_s*g_si).
```

This holds for arbitrary `tau_s>=0`, with no dual-feasibility assumption.
The first disjunct directly gives `K_0=U`. Hence the common leader cut

```
p'x >= sum_i p_i - max(U,max_s K_s(tau_s))
```

retains every solution whose objective is at most `U`. It remains valid as
the incumbent decreases. Omitting leader constraints from the branch upper
bound enlarges the branch, so it safely weakens the cut.

## Choosing tau without an LP

For one resource branch, all items with `g_i<=0` are set to one in a
maximization of remaining profit: they gain positive profit and do not
consume positive capacity. They provide capacity `C=-sum_{g_i<0}g_i` for
the positive-`g` items. Fill these by decreasing `p_i/g_i`. If capacity
covers them all, choose `tau=0` and `K_s=sum(p)`. Otherwise a critical
item's `p_i/g_i` is an optimal multiplier. Sorting only selects a multiplier;
validity comes from evaluating `K_s`, even if rounding picks a different
critical item. Complexity is `O(k*n*log n)`, with no optimization calls.

## Native guards

Use a guarded feasible upper `U`, not a recorded rounded objective. Round
`g_i=b*p_i-U*F_i` downward so `g'a<=0` enlarges the true disjunct on
nonnegative availability. Evaluate each `p_i-tau*g_i` and the sum of positive
parts upward. Take the maximum over every resource plus `U`; an unsupported
term must fall back to the safe upper `sum(p)`, never disappear. Compute
`sum(p)-K` downward. A nonfinite multiplier or upper bound should refuse
or fall back to zero strength. Target coefficient omission needs the usual
box compensation. No price/candidate gate or follower-integrality shortcut
is required for the inequality, but the packing/gate detector and cutoff
contract must hold.

## Exact diagnostic screen

Using the previously recorded native guarded upper values, the exact
Fraction screen forces interdicted leader profit of about 32–34% of total
profit on the five fifteen-resource cases, 33–36% on the five-resource
cases, and 66.6% on the twenty-nine-resource case. This excludes `x=0`, but
it need not cut later or budget-saturated LP points. A strong scalar cap is
not itself a native runtime gain. No performance comparison was run here.

[Prototype](../scripts/prototype_radial_profit_cover.py) and
[exact per-resource multipliers and bounds](../results/radial_policy/profit_cover_screen.json).
The CGLP in `radial_cutoff_disjunction.md` can choose more general directions;
this fixed direction has a much simpler native certificate.
