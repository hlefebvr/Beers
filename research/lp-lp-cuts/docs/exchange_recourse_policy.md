# Objective floors from a fixed exchange recourse policy

Source proposal and a zero-LP exact analytic control. No real-instance policy
LP, native build or runtime measurement has run. The prepared bounded screen
is specified in [the plan](exchange_recourse_policy_plan.md). Release automatic
activation remains disabled.

The next experiment should optimize an objective guarantee directly, rather
than choose another clause by box violation. Every donor-bearing zero clause
accepts y=0. Consequently even its exact hull over the bare primal packing
polytope has minimum follower objective zero. Such cuts can help alongside
native SD and other optimality cuts, but point separation does not establish
objective progress. Existing negative maximality, local/value-lifted radial,
unit-CGLP, passive-menu and common-slack-rank experiments remain applicable;
this proposal does not reinterpret them as positive results.

## Feasible policy and finite-step proof

Let A={a:0<=a<=1, Wa>=c}, c=W1-B, and let the continuous follower maximize
p'y subject to0<=y<=a,Fy<=b. All p>0,F>=0,b>0. For a globally FIXED vector
q with0<=q<=1,Fq<=b, the diagonal base u(a)=q elementwise-multiplied by a
is feasible at every a. q is optimized once, not selected separately at each
leader in the robust minimum.

Fix d=e_i-sum_j alpha_j e_j, alpha_j>0, i outside the donor support, and
g=p'd>0. Define delta_s=F_s d and include EVERY resource with delta_s>0.
Then the feasible finite step and its objective guarantee are

```
t(a;q)=min{(1-q_i)a_i,
           q_j a_j/alpha_j for every donor j,
           (b_s-F_s(q*a))/delta_s for every delta_s>0},
phi(a)>=V_q(a)=p'(q*a)+g*t(a;q)=min_t f_t(a;q).
```

Every step bound is nonnegative. The first caps the receiver, donor bounds
preserve nonnegativity, positive-resource bounds preserve capacity, and other
resources do not increase. Donors decrease, so their upper bounds stay valid.
No leader row enters this follower-feasibility proof. It preserves every true
optimal follower response, including optimistic ties.

Each branch f_t=C_t+h_t(q)'a is affine in a for fixed q and affine in q for
fixed a. The coefficient dependence in q is diagonal:

| Branch | C_t | Coefficients h_t(q) |
|---|---:|---|
| receiver |0|p_j q_j, with receiver replaced by g+(p_i-g)q_i|
| donor j |0|p_l q_l, with donor j increased by g q_j/alpha_j|
| positive resource s |g b_s/delta_s|(p_j-g F_sj/delta_s)q_j|

For an already certified full-cone direction there are|D|+1 branches; a
one-slack-resource direction has|D|+2. Allowing all positive resource changes
is safe. In particular d=e_i needs no selector LP, has g=p_i, and at most k+1
branches. For this donor-free case q_i cancels from every branch, so q_i=0
is without loss and relaxes the baseline capacity restriction. This
simplification does not apply to a direction with donors.

## One robust LP, rather than a large point CGLP

The best guaranteed floor for this fixed direction is

```
max_{0<=q<=1,Fq<=b} L(q),  L(q)=min_{a in A,t} f_t(a;q).
```

L(q) is concave as a pointwise minimum of affine functions. Dualize each
leader minimum independently. Variables lambda_t>=0 and mu_t>=0 give the LP

```
maximize L
0<=q<=1, Fq<=b,
W'lambda_t-mu_t <= h_t(q)                         for every t,
L <= C_t+c'lambda_t-1'mu_t                       for every t.
```

There are n+1+T(m+n) variables and k+T(n+1) rows, m=leader-budget count.
At n100,k15,m15, a donor-free policy has at most1941 columns and1631 rows.
This is a size calculation, not measured solve cost. Separate branch duals
are necessary; sharing one multiplier would arbitrarily weaken the policy.
No follower/dual KKT block, incumbent U or local node bound is needed.

Numerical q and multipliers are guidance only. Clip q into[0,1], then scale
down until Fq<=b is independently certified. Recompute every C_t,h_t from
that EFFECTIVE q. For arbitrary independently nonnegative lambda_t,

```
ell_t = C_t+c'lambda_t
        +sum_j min(0,h_tj-(W'lambda_t)_j),
ell=max(0,min_t ell_t).
```

This finite-box Lagrangian bound holds for every a in A without trusting an
LP status, objective, link residual or mu. It analytically reoptimizes the
upper-box multipliers and is at least as strong as keeping imperfect mu
guidance with residual repair. The standalone prototype uses exact rational
arithmetic on the actual binary64 guidance and rounds only the final floor
down. Publication is the original-space objective row p'y>=ell, with the
canonical raw profit vector and verified objective binding.

A native interval implementation must certify q feasibility, g_lower>0,
and use delta_UP for positive-resource step denominators. An uncertain sign
cannot silently omit a resource: either prove nonincrease or include a
strictly positive safe upper bound. Represented branch coefficients must
underestimate f_t on a>=0 (coefficients/constants DOWN), then branch lower
certificates round DOWN. Source-row enlargement in the older CGLP is a
different operation with a different rounding direction.

## Exact strictness control, and its limit

Use p=(3,1),F=(1,1),b=1 and leader x0+x1<=1/2, hence a0+a1>=3/2. True
follower value is1+2a0, so the bilevel optimum is2. Uniform radial's exact
global floor is5/3: its value is(3a0+a1)/(a0+a1), minimized at(.5,1).
Every diagonal policy has value at most3/2 at that leader, since
1.5*q0+q1<=1.5 for q0+q1<=1.

For d=(1,-1),g=2,q=(1/4,3/4), the two branches are
(9/4)a0+(3/4)a1 and(3/4)a0+(9/4)a1, both at least15/8. Their exact leader
dual certificates are lambda=9/4, mu=(0,3/2)/(3/2,0).

The donor-free d=e0,q=(0,1/2) is stronger still. Its branches are
3a0+(1/2)a1 and3-a1, both at least2. Exact leader duals are
lambda=3,mu=(0,5/2) and lambda=0,mu=(0,1). Thus the single robust policy
certifies the true optimum without another clause or objective CGLP.

The false point a=(.5,1),y=(1/3,2/3) has profit5/3, fills the resource,
obeys the old conic unit box row and every diagonal-policy row, and obeys
the uniform floor. The exchange floor cuts it by5/24; the donor-free floor
cuts it by1/3. This proves content after those specific families. It is NOT
a separating witness after every old CGLP/profile: weighted/local radial
theta=(1,.5) also attains2 here. No dominance over optimized radial policies
or full prior cut intersections is claimed.

Independent source review supplied a stronger distinctness control. Use
p=(3,1), F1=(1,1),b1=1, F2=(1,2),b2=9/5 and leader domain
5aH+aL>=2, aH+aL>=4/5, unit boxes (budgets4 and6/5).
Greedy-add the LOW-profit item, d=eL,q=(1,0). The three branches are
3aH+aL, 1+2aH, and9/10+(5/2)aH. Every branch is at least7/5, with exact
leader duals respectively lambda=(1/2,1/2),mu=(0,0);
lambda=(2/5,0),mu=(0,2/5); lambda=(1/2,0),mu=(0,1/2).
This matches true follower value at a=(1/5,1) and(3/10,1/2), proving global
optimum7/5. Both resource rows matter.

Every single weighted-radial policy has global guarantee at most15/11<7/5
on this model. Increasing thetaH monotonically improves every radial branch
because H has strictly better profit/resource ratio in both rows, so set
thetaH=1 without loss and let r=thetaL. Removing resource2 can only increase
the policy. For r<=9/10, leader(3/10,1/2) bounds its value above by
9/10+r/2<=27/20. For r>=9/10, leader(1/5,1) bounds it above by
(3/5+r)/(1/5+r)<=15/11. Thus even the best single weighted-radial guarantee
cannot reach this recourse floor. This does not dominate a JOINT combination
of several policy disjunctions or the solver's existing two-resource method.

There is also strict reverse dominance. For three equal-profit items,
resource2*sum(y)<=1 and leader domain sum(a)>=1, uniform radial gives the
exact floor1/2. Any fixed single-positive-receiver direction with any donors
and any feasible q has floor<=1/4. At a=e_j for either nonreceiver item j,
the receiver cap forces t=0, so the policy value is q_j. The smaller of
those two q_j is at most1/4 because sum(q)<=1/2. Optimizing q or choosing
the receiver does not remove this limit. Consequently these policy classes
are incomparable. Taking the best separately certified constant floor is
different from allowing an adaptive pointwise portfolio before minimizing
over a. The latter is a different, harder robust problem.

## Conditional affine-cut follow-up

If the constant-floor screen is weak, retain its complete negative result.
A separate experiment could optimize an affine availability minorant at an
actual captured leader a_bar:

```
maximize beta+v'a_bar over q,beta,v,lambda_t,mu_t,
0<=q<=1, Fq<=b,
W'lambda_t-mu_t <= h_t(q)-v,
beta <= C_t+c'lambda_t-1'mu_t                  for EVERY term t.
```

This is still an LP. A finite guidance bound such as||v||_1<=S, with S a
power of two enclosing sum(p), avoids unbounded numerical searches when
a_bar has small primal residuals; it is a search restriction, not a
validity premise. After q repair and binary64 v selection, certify

```
beta_safe=min_t {C_t+c'lambda_t
                +sum_j min(0,h_tj-v_j-(W'lambda_t)_j)}.
```

Then p'y>=beta_safe+v'a is globally valid. In original coordinates it is
p'y+sum_i v_i x_partner(i)>=beta_safe+sum_i v_i. Round the RHS down and
compensate any backend coefficient omission over the verified original
unit box. A weak global constant floor does not imply absence of such a
point-separating affine cut. Conversely, separated point geometry still
does not prove objective closure or runtime value. This is NOT included
in the fixed21-LP screen and needs actual matched current leader guidance,
its own budget and an explicit control.

## Automatic subset and provenance

Use the existing raw strict packing and LP-LP detector with unit gate
bijection, matching original objective and verified binding. The initial
bounded study retains n<=128,6<=k<=32,2<=m<=64, all seven census cases.
For donor-free directions every item is mathematically eligible; choose
three using predeclared coefficient scores, not filenames, outcomes or
old witness IDs. Only a positive independently certified floor improvement
would justify delivery. That is a mathematical efficacy condition, not
evidence of a runtime-beneficial automatic release policy.

The feasibility/monotonicity viewpoint is related to established interdiction
cuts, although the classic paper's binary interdiction setting does not
directly justify this continuous-leader policy: [Fischetti et al., 2019](https://msinnl.github.io/pdfs/independentSystems-techreport.pdf). Continuous
bilevel disjunctive cutting predates this project: [Audet, Haddad and Savard](https://link.springer.com/article/10.1007/s11590-006-0024-3). Restricting recourse
to a prescribed decision-rule family is also established robust optimization
methodology: [Ben-Tal et al., 2004](https://www2.isye.gatech.edu/~nemirovs/MP_Elana_2004.pdf). The explicit
one-step specialization and this derivation are a research proposal; no
general novelty or performance claim is made.
