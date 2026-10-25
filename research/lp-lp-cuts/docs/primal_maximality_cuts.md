# Primal maximality disjunction for positive packing followers

Status: theory and standalone prototype source; no LP screen or native timing
has been run. This uses standard disjunctive programming and is not a novelty
claim. It differs from the prior radial-policy CGLPs: its variables are the
actual leader availability **and selected follower point**, and it requires no
incumbent objective cutoff or radial approximation.

Let the detected follower be

```
max p'y  subject to Fy<=b, 0<=y<=a=1-x,
D={a in [0,1]^n:Wa>=W1-A}.
```

Assume every p_i>0 and F>=0. At every follower optimum,

```
[ y=a ] OR [ F_s y=b_s for some resource s ].
```

If all resources have positive slack and y_i<a_i for some i, a sufficiently
small increase in y_i respects every follower constraint and improves profit.
This proves the union. Full support is not needed for this proof: an item
using no resources can always be increased unless its gate is tight.
Additional genuine follower upper bounds need their own blockers; the present
strict raw detector already requires the relevant unit gates to define caps.

The all-gates term needs only **one** row: p'(a-y)<=0. Its summands are
nonnegative under the common primal domain and all p_i are positive, so it
forces every gate to equality. Every resource term adds -F_s y<=-b_s to the
common primal domain. OR15 thus needs 16 terms, each adding one row, rather
than 115 terms from a single fixed positive improving direction's individual
blockers. That aggregation enforces absence of *any* positive coordinate
improvement; a fixed-direction certificate stops as soon as one gate blocks
that direction. This is a weaker necessary condition than full follower
optimality; a maximal follower can still have poor profit composition.

The existing `response_cuts::separate_direction` builds blocker terms for a
single fixed improving direction. Its generic framework can overlap this
family but does not make this all-gates aggregation. Existing radial CGLPs
use leader-only policy halfspaces, or an objective-lifted policy relaxation.
Packing precedence/aggregate cuts currently require individual strict donor
exchanges. None implements this specific 16-term actual-primal union.

## Small separation check without optimization

Take two items, p=(2,1), one resource y1+y2<=1, and leader budget x1+x2<=1.
The common domain has a1+a2>=1. The maximality union implies y1+y2>=1:
its resource term states equality, and its availability term has y=a with
sum a>=1. Hence y1+y2>=1 is a valid maximality cut.

At a=(1/2,1/2), y=(1/4,1/2), the objective equals1. This point satisfies
all diagonal packing-policy inequalities: their maximum RHS is
max(2*a1,a2)=1, and also the global objective floor1. It violates the
maximality inequality because sum y=3/4. This demonstrates distinct content
beyond the complete diagonal-policy family plus that constant floor.
It does not establish separation beyond every previously tried radial CGLP;
with the tight incumbent U=1, the radial cutoff union already excludes this
leader point. With the valid loose incumbent U=2, its leader-only cutoff is
inactive whereas maximality still separates. No runtime conclusion follows.

## CGLP and exact certificate

Write v=(a,y) in [0,1]^(2n), and let H v<=h collect common leader,
follower-resource, and gate rows plus the box. Add one term row g_s v<=r_s.
Find gamma,delta and nonnegative multipliers lambda_s such that

```
gamma + [H;g_s]'lambda_s = 0,
delta + [h;r_s]'lambda_s <= 0       for every s,
||gamma||_1 <= 1.
```

Minimize gamma'vbar-delta. The resulting gamma'v>=delta is valid for the
whole union. For arbitrary rounded nonnegative multipliers, repair each term
using

```
R_s=gamma+[H;g_s]'lambda_s,
L_s=-[h;r_s]'lambda_s+sum_j min(0,R_sj),
delta=min_s L_s.
```

The repair is exact with Fraction arithmetic on raw integer data and binary
row scaling. No CGLP objective or reported dual feasibility is trusted.
Native implementation would need outward arithmetic, identity-survivor or
checked affine postsolve maps, global-box coefficient cleanup, and a fully
charged shared deadline, following the established radial delivery guards.

`prototype_packing_maximality.py` constructs this CGLP. On OR15 it has200
primal coordinates,16terms, and roughly9k columns/3200 equalities. It can
screen a basic primal closure, optionally carrying the already certified
radial floor. That closure is much weaker than native KKT and is explicitly
only a mechanism diagnostic. Better evidence uses `--points` with captured
actual joint `(availability,follower)` points, including the late root stage.
The existing root observer captures only leaders; a joint observer should
use `ctx.lp_follower()` and preserve exact named index ordering.

Proposed first screen after current timing ends:

```
python3 research/lp-lp-cuts/scripts/prototype_packing_maximality.py \
 --instance-dir /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/instances-or15-5 \
 --instances-file /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/instances-or15-5.txt \
 --radial-screen research/lp-lp-cuts/results/radial_policy/screen.json \
 --output /tmp/or15-maximality.json --seconds 60 --rounds 3
python3 research/lp-lp-cuts/scripts/prototype_packing_maximality.py \
 --instance-dir /home/tkleinert/bench-campaigns/lp-response-lungo-20261023/instances-or15-5 \
 --replay /tmp/or15-maximality.json
```

Verify the actual membership-file path before launch. A null separation
screen is a useful early rejection. Positive separations still need actual
root closure and complete matched end-to-end timings; do not infer a useful
OR15 cut from this theory or primal-only screen.

## Node-box clipping alternative

For a separately certified feasible follower packing q (0<=q<=1,Fq<=b),
the truncated response min(a,q) is feasible for every a. Thus
phi(a)>=sum_i p_i min(a_i,q_i). Over a node's availability box [l,u], the
chord of min(a_i,q_i) is an affine minorant:

```
s_i=(min(u_i,q_i)-min(l_i,q_i))/(u_i-l_i),
t_i=min(l_i,q_i)-s_i*l_i,
phi(a)>=sum_i p_i(s_i*a_i+t_i).
```

Use the exact constant at l_i=u_i. At the root unit box this reduces to the
existing diagonal policy sum p_i q_i a_i, so this alone is not a new root
strengthening. It becomes exact for coordinates whose whole local interval
is on one side of q_i; it can benefit tighter leader boxes at deep nodes.
No LP is needed to form a row once q is certified. A warm leader LP could
additionally certify a node-local constant floor from that affine expression.

The existing global cut pool has no subtree validity scope. **Do not put
these local rows in it.** Possible safe research route: compute only a
node-local lower bound for fathoming/ordering with explicit local domain
ownership, or separately implement and validate a real local-cut lifecycle.
Complementarity branching often fixes dual/slack sides rather than individual
leader boxes, so measure actual box narrowing before investing in that path.
A globally certified joint maximality row is the lower-integration-cost first
experiment: target a node point but certify over the original global domain.

## Full-driver joint observer source

`../scripts/capture_root_joint.cpp` retains the full `HiGHSBilevelSolver`
preparation and default built-in heuristic pipeline. It registers a user
heuristic that submits nothing and performs no follower-response LP service.
At its first root slot, it buffers the original full KKT point and installs
a forwarding native hook using `Highs::setMipHeuristicHook`. Later native
calls are observed and then forwarded to the public
`KktHeuristics(problem).run_heuristics` implementation, with the same exception
containment as the ordinary adapter. This requires a diagnostic-only
`const_cast` of `kkt_model()` (the underlying model is nonconst); the setter
changes only the callback pointer, with no geometry or branching-policy
mutation. No production source or environment flag is added.

Why not simply register a user `kRootDone` observer? That user call fires only
when the root seed moved and no incumbent exists. The native `kRootDone`
call publishes the endpoint regardless of that user-heuristic scheduling
condition, which is the endpoint needed here. Native publication in
`HighsMipSolverData::queryExternalSolution` applies
`postSolveStack.undoPrimal` before filling `out.mip_solution`; the coordinates
are therefore the original KKT model, not the current reduced LP. Bilevel
presolve keeps original primal indices. The observer checks all primal names
against a raw snapshot and requires exactly the current original KKT width.
It uses the raw strict detector's `leader_column[j]` to pair follower item j
with its unit gate partner, rather than assuming equal leader/follower
ordering. No point is clipped: any tiny bound violations remain recorded.

First-point provenance is deliberately qualified. Public `kRoot/kFirst`
normally occurs inside native `kFirstRootLp`, but can be a defensive late
first pass if no initial usable LP seed exists. The public context does not
expose that distinction. Its first record is thus labelled
`kRoot-kFirst-native-origin-unasserted`, with `exact_native_stage=false`.
Subsequent native hook records have exact labels; `kRootDone-before-deferred`
is before the deferred objective-floor insertion. It is not a post-late-cut
capture. First-root restart publications, if any, are labelled
`kFirstRootLp` exactly. An end-of-root record can be absent when the solve
terminates before that hook; absence is retained, never invented.

Build only after the current timing campaign ends, from the solver worktree,
against the existing already validated library (this does not rebuild it):

```
g++ -std=c++17 -O2 -DNDEBUG -I. -Ihighs -Ibuild -Iextern \
 research/lp-lp-cuts/scripts/capture_root_joint.cpp \
 -Lbuild/lib -Wl,-rpath,"$PWD/build/lib" -lhighs -pthread \
 -o /tmp/capture_root_joint
ldd /tmp/capture_root_joint
/tmp/capture_root_joint INSTANCE_STEM 30 0 > /tmp/joint-root.log
```

These are diagnostic solves, not timing evidence. Existing experimental
feature gates are read normally by the full driver: explicitly set the
campaign's common OFF gates for baseline; set
`HBS_RADIAL_POLICY_BOUND=1,HBS_RADIAL_POLICY_BOUND_LATE=0` for early and both
1 for late. Preserve seed/thread/time and library/input/source hashes when
comparing geometry. The extra observer registration and callback work must
not be substituted for the frozen timing binary.

Each `ROOT_JOINT_JSON` line is directly a `--points` record for the prototype
except **item order must be checked against Python's AUX order**. The observer
outputs `follower_names` and paired `gate_partner_names`. The Python collector
uses the AUX profit dictionary order, which need not equal native follower
order: reorder `availability` and `follower` together by the AUX keys before
passing records. Keep raw names and unclipped original point for provenance.
If tiny box residuals exist, the prototype's strict point-input assertion
will refuse; either diagnose them or add an explicitly labelled tolerated
point-only clipping step. That step never changes certificates or originals.
`CAPTURE_JOINT_END` distinguishes observer success from solver optimality;
exit0 means at least one valid captured record, not proof of an optimum.

Disjunctive cuts for continuous bilevel linear programs are established:
[Audet, Haddad and Savard, GERAD G-2006-12](https://www.gerad.ca/en/papers/G-2006-12)
derive cuts from a duality-based disjunctive reformulation. The16-term
primal maximality union here is a particular necessary packing condition;
this implementation and its measured behavior do not imply a new general
disjunctive principle or establish that the special union is unpublished.
