# Globally optimized weighted radial policies: untested formulation

This strengthens the fixed all-ones radial policy by choosing shared
weights `theta in [0,1]^n`. It is a standard feasible-policy/robust-LP
design, not a novelty claim. A bounded prototype screen is recorded below; no native runtime value is claimed.

Let availability be `a=1-x` in `D={0<=a<=1:Wa>=c}`, `c=W1-A`. Define

```
y_i(a) = theta_i*a_i / max(1,max_s F_s*(theta*a)/b_s).
```

The point is follower-feasible for every leader. For a fixed positive trial
value `L`, its worst leader value is at least `L` exactly when

```
min_{a in D} sum_i p_i*theta_i*a_i >= L,
min_{a in D} sum_i (p_i-(L/b_s)*F_si)*theta_i*a_i >= 0   for every s.
```

The first inequality ensures positive weighted availability everywhere in
`D`; with positive full-support resource coefficients this also ensures all
fractional denominators are positive. Thus zero theta entries cause no
validity issue. The linear forms above are equivalent to the policy value
being at least `L`, using the minimum-of-fractions representation.

For any coefficient vector `d`, the availability minimization has dual

```
max c'*mu-sum_i nu_i,
subject to W'*mu-nu<=d,
           mu,nu>=0.
```

Consequently feasibility of the trial `L` is one LP in shared theta and one
copy of `(mu,nu)` for the availability term and every resource term:

```
0<=theta<=1,
W'*mu_0-nu_0 <= p*theta,
c'*mu_0-sum(nu_0) >= L,
W'*mu_s-nu_s <= (p-(L/b_s)*F_s)*theta,
c'*mu_s-sum(nu_s) >= 0             for every resource s,
all mu,nu>=0.
```

All coefficients involving `L` are fixed during that LP. Feasibility is
monotone in `L`, so bisection obtains the globally strongest policy in this
weighted-radial class. This does not solve every bilevel problem: a fixed
weight profile plus uniform scaling may remain too weak. At dimension 15
with 100 items and 15 leader budgets the LP has about 1940 variables and
1616 principal rows, independent of any price-domain partition count.

## Certificate without trusting the feasibility LP

Select any exact or outward-repaired `theta in [0,1]` and arbitrary
nonnegative `mu_s`. For each term recompute

```
B_s(d) = c'*mu_s + sum_i min(0,d_i-(W'*mu_s)_i).
```

The box residual minimization proves `min_D d'a>=B_s(d)`, regardless of LP
feasibility or dual residuals. Verify `B_0(p*theta)>=L` and all resource
`B_s((p-(L/b_s)F_s)*theta)>=0`. Only then does `L` become a global objective
lower bound. Rationalizing theta/mu may spoil active equalities; reduce L
until these exact or outward checks pass. Resource certificates improve
monotonically when L decreases, while the availability certificate stays
fixed. Chosen nu values are not needed for this residual certificate.

Native code must use genuine leader availability rows, positive capacities,
strict unit gates and outward arithmetic for `c`, products and residuals.
The leader rows enter only the global policy objective guarantee. No
alternative-follower certificate is allowed to borrow leader constraints.
The numerical feasibility LP's objective or status alone is not a bound.

## Residual correction used in the exact screen

The availability term gives an exact positive `L0`. For resource `s`, use
the unscaled coefficient `(b_s*p-trialL*F_s)*theta` and arbitrary
nonnegative multiplier `mu_s` to certify a residual lower `B_s`. Since
`F_s*(theta*a)>=m_s*p*(theta*a)>=m_s*L0`, where
`m_s=min_i(F_si/p_i)>0`, a valid ratio lower bound is

```
trialL + min(0,B_s)/(m_s*L0).
```

Taking the minimum of `L0` and all corrected ratios gives a safe policy
guarantee despite small negative rounding residuals. The screen rounds
theta and multipliers to denominator `2^40` and computes these expressions
with exact Fractions. The feasibility LP uses the normalized resource
coefficients `p-(trialL/b_s)F_s`; its selected multiplier is multiplied by
`b_s` before evaluating the unscaled certificate.

## Live strictness control

Use profits `(1,1)`, leader budget `x0+x1<=1/10`, follower resources
`20y0+40y1<=20`, `40y0+20y1<=39`, and unit gates. The uniform radial
bound is `19/29`. Weights `theta=(1,1/20)` give value `19/20`: verify
the three leader vertices `(0,0),(1/10,0),(0,1/10)` in each fractional
term, using linear-fractional extrema at vertices. The true bilevel optimum
is also `19/20`, attained at `x=(1/10,0)`, `y=(9/10,1/20)`. Thus optimized
weights can be strictly stronger than the uniform policy even with two
positive nonredundant follower resources. The numerical synthesis control
produced exact guarantee `0.9499932650857505`, rather than trusting a
feasibility status or its apparent objective.

## Five-case bounded screen

The final eight-trial-per-case screen completed in 9.460 seconds on all five
fifteen-resource cases, one solver thread. An initial 6.501-second diagnostic
had numerical unknown/time-limit trials and stopped early. The final screen
records failed trials only as numerical search guidance; neither its upper
brackets nor an infeasible status are an independently certified policy-class
impossibility proof. Every displayed lower guarantee has an exact retained
theta/multiplier certificate. No certificate near the true optimum was found.

| Instance | Uniform radial lower | Weighted guarantee | Known feasible upper | Remaining gap (%) |
|---|---:|---:|---:|---:|
| OR30x100-0.50_7.dat-50 | 23376.249168 | 24636.301575 | 27127.102853 | 9.181966 |
| OR30x100-0.50_10.dat-50 | 23670.896233 | 24676.227028 | 26734.761527 | 7.699842 |
| OR30x100-0.50_5.dat-50 | 24048.245756 | 25302.692456 | 27393.436958 | 7.632283 |
| OR30x100-0.50_6.dat-50 | 22991.093323 | 24474.335357 | 26443.002066 | 7.444944 |
| OR30x100-0.50_9.dat-50 | 23555.517826 | 25227.749086 | 27632.576909 | 8.702872 |

The gains are real lower-bound improvements but still leave roughly 7–9%
gaps. Runtime value is unmeasured, and the bisection LPs are more expensive
than the single fixed radial batch. All five retained guarantees plus the
analytic control replay exactly with zero LP solves.

[Prototype](../scripts/prototype_weighted_radial.py),
[exact certificate replay](../scripts/replay_weighted_radial.py),
and [screen with theta/multiplier certificates](../results/radial_policy/weighted_screen.json).
