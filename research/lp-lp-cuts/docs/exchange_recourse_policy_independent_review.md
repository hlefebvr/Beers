# Independent review of a one-step recourse policy floor

Source-only mathematical review. No LP, build, solver experiment, native
change or runtime claim accompanies this note. The candidate is a feasible
follower policy and a robust LP certificate; there is no publication-novelty
claim. Comparison with the repository's older policy classes is explicit
below and does not constitute an exhaustive literature review.

## Policy validity and the robust LP

Use genuine original packing data and unit gates:

```
phi(a) = max {p'y : 0<=y<=a, Fy<=b},
A = {0<=a<=1, Wa>=c},  c=W1-B.
```

Here W is already in follower-item availability order. Assume nonnegative F,W,
positive b,p, continuous followers, and that A contains every allowed leader.
Choose one globally fixed q with0<=q<=1,Fq<=b. Then u(a)=q*a is feasible for
every a in the full unit box. Fix the represented direction

```
d=e_i-sum_(j in D) alpha_j e_j,  alpha_j>0, j!=i,
g=p'd>0,  Delta_r=F_r d.
```

The nonnegative step

```
t(a)=min{(1-q_i)a_i,
         q_j*a_j/alpha_j for every donor j,
         (b_r-F_r(q*a))/Delta_r for EVERY r with Delta_r>0}
```

keeps all original follower constraints feasible. Receiver availability gives
the first cap, donor lower bounds give the second, and every increasing
resource gives the third. Decreasing resources need no cap. All numerators
are nonnegative because the baseline is feasible. Thus

```
phi(a)>=p'(q*a)+g*t(a)=min_k [C_k(q)+H_k(q)'a].
```

For FIXED direction constants, each term is affine in q:

- Receiver cap: C=0; H_j=p_j*q_j except
  H_i=p_i*q_i+g*(1-q_i).
- Donor j: C=0; H_l=p_l*q_l except
  H_j=p_j*q_j+g*q_j/alpha_j.
- Resource r: C=g*b_r/Delta_r and
  H_j=(p_j-g*F_rj/Delta_r)*q_j.

The global guarantee is min_a min_k of these terms; the two minima commute.
For each term separately, availability minimization has dual

```
max c'lambda-1'mu,
W'lambda-mu<=H, lambda,mu>=0.
```

Consequently maximizing L subject to q's packing constraints and, for EVERY
term k, independent dual variables satisfying

```
W'lambda_k-mu_k<=H_k(q),
L<=C_k(q)+c'lambda_k-1'mu_k
```

is a linear optimization model. With nonempty compact A, its mathematical
optimum equals the strongest guarantee in this fixed-direction policy class.
Sharing a multiplier vector across terms would restrict that class. Optimizing
alpha or d jointly would generally destroy linearity: g,Delta and reciprocal
alpha occur in the coefficients. A list of fixed candidate directions is a
separate bounded selection experiment, not one joint LP of this form.

For a nonnegative leader budget B, a=1 belongs to A. Thus Fq<=b is necessary
as well as sufficient for the baseline q*a to be feasible throughout A; it
is not an accidental all-box strengthening of the baseline requirement.

## Donor-free simplification

For d=e_i, g=p_i>0 and Delta_r=F_ri. The final receiver coordinate simplifies
exactly to

```
y_i(a)=min{a_i,
           (b_r-sum_(j!=i) F_rj*q_j*a_j)/F_ri : F_ri>0},
y_j(a)=q_j*a_j for j!=i.
```

q_i cancels from every final-policy term. Set q_i=0 without loss: this only
relaxes baseline resource feasibility. This cancellation does NOT hold in
general for donor exchanges, where donor caps can stop the recourse step.
With15 positive receiver coefficients the donor-free master has16 terms;
there is no improving-direction selector LP. For n100 and15 leader budgets
it has about1941 variables (q,one L,and16 copies of lambda/mu), comparable
in size to one existing weighted-radial trial but with a directly optimized
L instead of a feasibility bisection. This dimensional observation is not a
computational speed prediction.

The policy is a priority completion of the diagonal baseline. It pointwise
dominates that SAME baseline because g*t>=0. Optimizing q therefore dominates
the strongest global diagonal-policy guarantee. It does not follow that it
dominates the older radial policy classes.

## Exact strictness beyond all weighted radial policies

The following two-item example has two genuinely nonredundant resources:

```
p=(3,1),
F_1=(1,1), b_1=1,
F_2=(1,2), b_2=9/5,
A={0<=a<=1: 5a_H+a_L>=2, a_H+a_L>=4/5}.
```

The equivalent genuine leader budgets are5x_H+x_L<=4 and
x_H+x_L<=6/5. Choose q=(1,0) and donor-free d=e_L. The three profit terms are

```
f_cap=3a_H+a_L,
f_1=1+2a_H,
f_2=9/10+(5/2)a_H.
```

Each has minimum7/5 on A. Explicit robust-dual certificates, with lambda
ordered by the two leader rows and mu by(H,L), are:

| Term | lambda | mu | Constant + dual lower |
|---|---|---|---:|
| Cap |(1/2,1/2)|(0,0)|7/5|
| Resource1 |(2/5,0)|(0,2/5)|1+2/5=7/5|
| Resource2 |(1/2,0)|(0,1/2)|9/10+1/2=7/5|

All dual coefficient inequalities are exact equalities. The true follower
optimum is7/5 at both availability points
A0=(1/5,1), with response(1/5,4/5), and
A1=(3/10,1/2), with response(3/10,1/2).
The constructed global guarantee and those feasible responses prove the
whole bilevel optimum is exactly7/5, without a numerical LP.

No weighted radial policy from the earlier class can achieve this guarantee.
Dropping resource2 can only INCREASE any such radial policy's value, so it
suffices to upper-bound that one-resource family. For each fixed low-item
weight r, raising the high-profit weight to1 cannot decrease its one-resource
policy profit: before scaling the derivative is positive, and during scaling
its sign is the positive profit-density difference. At the two admissible
availability points above, the theta=(1,r) values are

```
R(A0)=(3/5+r)/max(1,1/5+r),
R(A1)=9/10+r/2.
```

If r<=9/10, the second is at most27/20. If r>=9/10, the first is at most
15/11 because its overloaded branch decreases with r. Therefore EVERY
weighted radial policy has global guarantee at most15/11<7/5. The sharper
one-resource upper maximum is(9+sqrt(21))/10, but the rational15/11 bound
already proves a strict gap of at least2/55. Adding resource2 does not weaken
this argument. Both resources are nonredundant: y=(9/10,2/5) satisfies the
second but violates the first, whereas y=(1/10,9/10) satisfies the first but
violates the second.

For comparison, the strongest diagonal baseline guarantee here is3/4.
The allowed midpoint availability(1/4,3/4) gives profit at most
(3/4)(q_H+q_L)<=3/4 for every feasible baseline q. Conversely
q=(5/8,3/8) achieves3/4 at both lower-boundary vertices A0,A1 and at least
that at the remaining vertices. The recourse policy therefore adds content
beyond that earlier diagonal family too. No implication statement about the
COMBINED full old cut collection is made.

This is a certificate-class strictness example, not a new promising benchmark
family: the solver already has useful special machinery for one/two resources.
It justifies testing additional policy content on the harder resource class;
it establishes no runtime gain there.

## Reverse example: the classes are incomparable

Let n3, p=(1,1,1), the one resource2*sum(y)<=1, and
A={a in[0,1]^3:sum(a)>=1}. Uniform radial returns profit1/2 for every a in A,
which is also the true optimum.

For ANY fixed single-receiver direction, including donor exchanges, let i be
its increasing coordinate. Baseline feasibility implies sum(q)<=1/2. Both
availability vertices a=e_j for the two j!=i are allowed. There a_i=0, so
the receiver cap forces the recourse step to zero and the policy profit is
q_j. The smaller of these two coefficients is at most1/4. Choosing the best
receiver and optimizing q cannot raise the single-step guarantee above1/4.
A donor-free policy with q_i=0 and q_j=1/4 for both other items attains1/4:
if receiver availability binds, profit is at least(1/4)sum(a)>=1/4; otherwise
the resource is filled and profit is1/2. Hence1/4 is the exact class optimum.

The new policy class and the complete weighted-radial class are therefore
INCOMPARABLE. Retain the older independently certified floor as a fallback.
Multiple individual global recourse floors combine only by their maximum;
that is not min_a max_i of a pointwise policy portfolio. Reintroducing a
portfolio or multiple sequential steps needs a separate formulation and can
lose the direct-LP advantage; the earlier negative portfolio experiments must
not be relabeled as a new result.

## Publication certificate and numerical obligations

The synthesis LP is guidance. A publishable proof can retain fixed represented
q,d and one arbitrary nonnegative lambda_k per term, then independently
recompute the boxed Lagrangian lower bound

```
B_k=C_k+c'lambda_k
       +sum_j min(0,H_kj-(W'lambda_k)_j),
L_cert=min_k B_k.
```

This avoids trusting a numerical objective, feasibility status, mu values or
link-equation residual. Required safeguards are:

- Repair q into[0,1] and certify EVERY original Fq<=b. Recompute all terms
  after repair; the selected LP's old L is no longer a certificate.
- Define d by its represented positive alpha values. Certify g_lower>0.
  Include every resource with positive exact Delta. A safe floating variant
  uses a certified Delta_upper>0 for every positive or sign-uncertain resource;
  omit a row only when its Delta_upper<=0. Replacing an increasing denominator
  by a safe larger value weakens the allowed step. Never omit a small positive
  Delta because a rounded dot product appears nonpositive.
- Recompute C,H with conservative LOWER enclosures using g_lower and the
  selected positive resource cap denominators. Signed coefficients matter.
  Since a>=0, coefficient lower bounds give valid lower affine forms. For A,
  use exact original W and an outward LOWER c; this enlarges the leader domain.
- Clamp only finite multiplier candidates to nonnegative and compute every
  residual lower outward or exactly. Cover ALL receiver, donor and increasing
  resource terms. Missing terms or nonfinite arithmetic cannot raise a floor.
- Zero receiver/donor availability, q_i=1 or q_j=0 can force zero recourse;
  they are normal domains, not removable proof branches. No division by zero
  or locally omitted blocker is allowed. All-zero fallback is independently
  valid for the positive-profit nonnegative follower.

The baseline needs genuine zero follower lower bounds and raw unit gates;
genuine upper bounds below the gates require additional caps or refusal.
Continuous follower movement is essential. Leader rows enter only the global
availability minimization; they never make an infeasible follower response
feasible. A reduced-resource version without compensating omitted resources
is NOT an unconditional full-follower floor.

The final p'y>=L_cert row can be global, and applies at all descendants. It is
an objective floor only when the upper objective corresponds to that profit;
any offset belongs to the owning objective conversion, not to raw p'y. Local
leader restrictions can tighten a node guarantee only with local cut scope or
a correct lifting proof. Selecting q/d from a node point while certifying over
the ORIGINAL global A still gives a global row. No new per-node auxiliary work
is implied by this source-only review.

## Review of the predeclared seven-case prototype

The frozen prototype's affine-term matrix and robust-dual signs match the
formulation above. It repairs q against all exact resources and recomputes
every term's boxed residual certificate, so incomplete/approximate LP
guidance cannot by itself raise the floor. The donor-free receiver coefficient
is fixed to zero only in that family. A pure standard-library analytic replay
performed during review returns15/8 for the original exchange control and
7/5 for the two-resource strictness control, with zero optimization calls.

The screen rebuilds F and its capacity from the SAME named MPS row, and
constructs each leader coefficient as W_raw[gate_partner(follower_item)].
Thus W is in the same follower-item order as q,a,p,F; no second native-column
permutation is applied. Alphabetical resource order is harmless for this
donor-free screen because every resource and cap is rebuilt together and
no old resource IDs are imported. Exact structure and MPS/AUX hash checks
precede this construction.

The three predeclared coefficient-ranked receivers form a nonexhaustive
subset of the policy class. In the strictness example the useful completed
receiver is the LOWER-profit item, so a negative screen of high-profit/high-
efficiency receivers cannot refute the broader family. Retain every attempted
and unattempted receiver, the old certified radial fallback and the exact
incomparability qualification. No source/sign/soundness blocker was found
for the frozen donor-free diagnostic. The numerical LP path remains unrun
by this reviewer; its timing, failures and actual gains require the queued
idle-machine screen.
