# Node relaxations

How to write your own **relaxation of a tree node**, register it and select it, and what
the tree search guarantees when your relaxation offers less than the default.

The interface lives in [`beers/node/node_relaxation.h`](../node/node_relaxation.h); its
comments are the reference, and this page is the walkthrough. The default implementation is
[`beers/node/default_node_relaxation.{h,cpp}`](../node/default_node_relaxation.h), the
registry [`beers/node/node_relaxation_registry.{h,cpp}`](../node/node_relaxation_registry.h).

---

## 1. What a node relaxation is

Every tree search (`HighsSearch`) owns one `beers::NodeRelaxation`. It is the object the
search asks for the relaxation of the node it is at: solve it, give me the bound and the
point, give me the lambda to rank the pair branching candidates with, take these cut rows.
The search solves no node LP of its own; the one exception is the fresh LP it builds for a
node whose relaxation could not decide it (the recovery and the all-fixed path, section 3),
and that LP is wrapped in a temporary `DefaultNodeRelaxation` too.

`DefaultNodeRelaxation` is the joint LP: one `HighsLpRelaxation` over (x, y, lambda,
slacks) plus the cut rows, the worker's LP (`mipdata->lps[k]`), which it wraps without
owning, and the lambda clean-up worker (`bilevel_dual_cleanup`), which it owns. It is the
reference: a relaxation that forwards every call to it gives the default's tree exactly
(section 7).

**Scope.** Tree nodes only. The root node (root LP, root cuts, root probing, root
heuristics) and the restart's rebuild work on the root LP `lps[0]` directly. The
first tree node, solved by the first dive, is a tree node.

**Selecting one.** The option `bilevel_node_relaxation` names the implementation:
`default` (the default) or a name registered with `beers::registerNodeRelaxation`. Sub-MIPs
and models without complementarity pairs always use `default`; a name nobody registered
warns once and uses `default`, and the banner's `Features` row says `not registered, uses
default` next to it.

```
beers -i <instance> -o bilevel_node_relaxation=hello
```

## 2. The contract of a solve

`evaluate(NodeSolveRequest)` solves the node. The request carries the node's domain
(column **and** row bounds: row-active pair branching pins model rows), the cutoff, a
primal tolerance for a re-solve (0: your own) and a tree-trace flag (instrumentation). The
outcome (`NodeSolveOutcome`) says:

| field | meaning |
|---|---|
| `status` | `kOptimal`, `kPrimalFeasible`, `kDualFeasible`, `kNeither` (all four: "solved", the search may branch on the point), `kInfeasible` (or the bound passed the cutoff: `cutoff_reached`), `kUnbounded`, `kNotSolved` |
| `bound`, `bound_valid` | a lower bound on every point of the node's subproblem with an objective below the cutoff. It may come from **any** relaxation and may be weaker than the joint LP's. Validity is entirely your responsibility: the search prunes with it and reports it in the dual bound |
| `objective`, `point` | the point and its objective; the objective feeds the pseudocosts and the node estimate |
| `point_attains_bound` | no point of your relaxation is better than `point` |
| `duals` | what the point's lambda entries mean: `kAbsent`, `kPartial` (your own lambda system), `kJointFeasible` (the whole point satisfies every model row and every cut row you hold) |
| `fractional` | the integral columns fractional at the point, as `HighsLpRelaxation::getFractionalIntegers` reports them |
| `iterations`, `work` | simplex iterations and LP work units of this solve |

Whenever the status is "solved", `point` and `fractional` are non-null. The outcome and
the vectors behind its pointers stay valid and unchanged until the next `evaluate` or
`resetToGlobalDomain`: the search reads them across every other call, so `syncDomain`,
`setCutoff`, `commitSolve`, the start calls, `acceptCuts`, `setIterationLimit`,
`reduceDomainWithDuals`, the two conflict calls, `branchingDuals`, `overlayBranchingDuals`,
`noteBranchingSelection` and the const calls must leave them untouched. The one exception is
an open trial session (below). With a joint LP, the driver's node separation re-solves
`jointLp()` between two evaluations, and the search evaluates the node again before it reads
the outcome.

The domain's changed-column and changed-row lists name the bounds changed since the last
`syncDomain` or `evaluate`. Read them (as the default does through `flushDomain`) or read the
full bounds; the search clears both lists once `syncDomain` or `evaluate` returns, so that a
non-empty list after a solve means "the domain changed since, evaluate again".

`commitSolve()` is called when the search accepts the solve as the node's evaluation; it
returns the start (`NodeStartHandle`) the node keeps for its children. `setStart` and
`restoreStart` bring it back on a backtrack. A handle is opaque: a shared pointer to your
state plus the address of a tag of yours (`kind`); ignore handles of another kind.

**Trial solves.** `openTrials()` returns a `TrialSession` for strong branching (or `nullptr`:
pseudocost branching alone). Each `solve(localdom)` evaluates the node under one trial bound
change. The search reads only these fields of a trial's outcome:

| field | what the search does with it |
|---|---|
| `status` | "solved": reads the point; `kInfeasible`: prunes the child as infeasible (with `infeasibilityConflict`); anything else: no information |
| `point` | prices it with the model costs; that objective scores the candidate (pseudocosts, strong-branching scores) and nothing else. A primal feasible integral point is offered as an incumbent, which the search certifies |
| `bound_valid`, `bound` | a valid lower bound on the child: it bounds the child and prunes it once it passes the optimality limit (with `boundConflict`). Without `bound_valid`, a point priced above the cutoff only asks for `boundConflict`, and the child is pruned only if that conflict makes its domain infeasible |
| `point_attains_bound` | with `bound_valid`: the point's priced objective is the child's bound (`bound` is not read) |
| `iterations` | strong-branching iterations |

`objective`, `cutoff_reached`, `interrupted`, `duals`, `fractional` (may be `nullptr`) and
`work` are not read. A point that does not attain its trial's bound never bounds or prunes a
child. While a session is open the node outcome's `point` may show a trial's values (the
session's destructor restores it), and `boundConflict` / `infeasibilityConflict` refer to the
session's last trial solve.

## 3. What the search guarantees with a weaker relaxation

The default reports a bound exactly when its LP is dual feasible, a point that attains it
and a joint-feasible lambda, so none of the rules below ever runs for it. For any other
implementation the search stays correct through these rules:

- **Lambda completion before a leaf claim.** A leaf point (primal feasible, integral, every
  pair satisfied) whose lambda is not `kJointFeasible` is not claimed as it is: the search
  re-derives its lambda at the point's fixed primal part
  (`HighsLambdaCleanup::repairAtFixedPrimal`, model bounds, minimal violation) and offers
  the completed point as incumbent. Without a completion the node stays open.
- **No closure without attainment.** After an accepted leaf, the node is closed only if
  `bound_valid` and `point_attains_bound`. Otherwise the subtree may still hold a better
  point. With `bound_valid`, the node goes straight to the recovery below (it is not branched
  on its unfixed integer columns); without it, the node is branched as the default branches a
  primal feasible node whose LP is not dual feasible.
- **Recovery with a temporary default relaxation.** At an accepted leaf that does not attain
  its valid bound, and where the search would close a node because nothing is left to
  branch on (every integer fixed, no violated pair) with an outcome that is not joint
  feasible or does not attain its bound, the node goes to a fresh joint LP of the node
  (model rows, local column and row bounds), which evaluates it and, if it stays open,
  branches it. The cost of a recovery lands on the implementation that needs one. The
  temporary relaxation consumes the changed lists, so after a recovery the search marks
  every column and row of the domain as changed and calls your `syncDomain` once: you are
  handed the whole domain, not only its recent changes.
- **No closure without a verdict.** A node of the tree search whose outcome is not
  `kOptimal` and whose point violates no pair (for example `kNotSolved`, which the default
  reports when its LP stops at a limit or fails) is not closed while a pair is open. With
  every integer column fixed it first goes to the fresh joint LP of the node, re-solved with
  LP presolve, with the primal simplex and with the interior point method; if none of them
  decides it, the node is branched on its first open pair (dual column not fixed at 0,
  primal side not at its reference bound), and both children keep its bound. Only a node
  with every pair and integer column fixed is closed then, and its bound stays in the
  global lower bound, so an exhausted tree ends `Unknown` unless the incumbent is within
  the optimality limit of that bound. A heuristic search closes such a node without keeping
  its bound.
- **Cutoff-conditional verdicts.** `BranchingDuals::kPruneBoundExceeding` closes the node as
  bound-exceeding, never as infeasible and never with a conflict. Return it only when your
  lambda system is the exact dual-completion system of the subtree under the local bounds
  (the local bounds include cutoff-conditional tightenings).
- **Dual reductions.** `reduceDomainWithDuals` may add only bound changes valid for every
  point of the node better than the upper limit. It may also mark the domain infeasible
  (`HighsDomain::markInfeasible`) when it proves that no such point exists: the search then
  closes the node as domain-infeasible (tree weight credited, a cutoff observation on the
  parent's branching, no conflict from a reasonless infeasibility). The default does so
  when its dual feasible LP objective already passes the upper limit, which a reported bound
  weaker than the LP objective lets through the prune.
- **One upper limit per evaluation.** The search reads the upper limit once per node
  evaluation: `NodeSolveRequest::cutoff`, the prune on your bound, the limit in
  `DualReductionContext` and the one in `ConflictContext` are the same value. The one
  exception lowers it: when the evaluation itself installs an incumbent (an accepted leaf),
  every later read of that evaluation sees the new limit. In the asynchronous parallel tree,
  an incumbent another worker publishes during the evaluation reaches the next one (issue
  #155); a limit looser than the newest only prunes less. So a relaxation whose bound is its
  own objective never gets dual reductions past the limit.
- **Proof scope.** `boundConflict` and `infeasibilityConflict` may add only globally valid
  cuts and conflicts. A proof over rows that depend on node-local bounds must not enter a
  pool; leave the two methods empty or derive the proof over global rows only.
- **Tolerance retry.** A request with `primal_tolerance > 0` asks for a tighter re-solve of a
  leaf whose point the original-space check rejected. You may ignore it; the rules above
  keep the search correct either way.

And without the optional parts:

| you do not provide | the search |
|---|---|
| `jointLp()` (or it returns a pointer other than `setup.joint_lp`) | separates node cuts at your point from the pools alone (section 5); skips the stock tree heuristics (they read the worker's LP point); without `jointLp()` the branching-point strategy has no LP service (it proposes the node point); its LP service runs on whatever non-null pointer `jointLp()` returns, so a pointer other than `setup.joint_lp` breaks the contract of section 5 |
| `reduceDomainWithDuals` | no reduced-cost fixing or tightening at the node |
| `boundConflict` / `infeasibilityConflict` | no conflicts from proofs |
| `reducedCosts` | branches the all-fixed fallback in the direction of the model costs |
| `openTrials` | branches on pseudocosts alone (no strong branching) |
| starts | handles are empty; backtracks restore nothing |
| `branchingDuals` | ranks the pair branching candidates on the point alone |
| lambda in the point (`kAbsent`) | does not run the lambda probe (the point's lambda is its witness) |

A weaker bound biases the pseudocosts (they learn from your objectives) and the reported
dual bound describes your relaxation: honest, possibly weaker. A recovery's evaluation records
no second observation of the parent's branching (inferences, objective gain, cutoff): the
pseudocosts keep the one your evaluation made. Children of a recovered node learn their
objective gain against the joint LP's objective of that node.

The solving report prints a `Node relaxation` row with the counts of lambda completions,
recoveries, pool separations and refused rows when any happened; the default never prints
it.

## 4. Clocks

`outcome.work` is the work of every LP the solve ran for the node's bound and point, in LP
work units (`BeersObjectLp::effort()`; the solver object's synthetic tick,
[determinism.md](determinism.md)). The lambda probe's gates read it. Work spent in
`branchingDuals` is not part of it. `cumulativeWork()` is monotone over the instance's life;
the barrier loop's deterministic ramp-up gate reads the master's. Iterations go to the
search's LP iteration counts. The "Synthetic ticks" report row and the `synthetic_ticks`
value of the user callback (`HighsCallbackOutput`) read the work of the master's joint LP
`lps[0]`: without a joint LP they do not include your node work (`cumulativeWork()`).

## 5. Cut rows

Cuts on the lambda side cannot be ruled out, so rows reach you through one call:
`acceptCuts(HighsCutSet&)`. With a joint LP the driver separates that LP and never calls
it. A joint LP is `setup.joint_lp`, the worker's LP: `jointLp()` returns either that pointer
or `nullptr`, and the driver treats any other pointer as `nullptr`. Without one, the driver separates the worker's and
the global cut pool at your last point (`beers/node/cut_handover.cpp`) and hands over
the rows `cutRowSupport()` allows: `kNone` (no separation for you at all), `kWithoutDualColumns`
(rows with an entry on a lower-level dual column are refused) or `kAll`. The solver does
not yet have a complete dual-column classification after presolve, so it conservatively
refuses every nonempty row for `kWithoutDualColumns`; the cleanup float set is not a
complete classification. Refused rows remain in the pool and can still propagate.

Every pool row is globally valid. Each row arrives with one in-LP reference of its pool:
release it with `mipdata.cutpools[cuts.cutpools[i]].lpCutRemoved(cuts.cutindices[i],
mipdata.parallelLockActive())` when you drop a kept row, as `HighsLpRelaxation::performAging` does. Refused rows are released by the
seam at once. A refused row stays in its pool: it keeps propagating on the domains, ages by
the pool's own rule and is offered again at the next separation, so refusing rows can only
weaken your bound.

## 6. Lifetime and threads

- **One instance per search.** Your factory is called only from a new root: the tree
  driver's constructor, at the first tree after the root and after every restart, builds the
  master's instance with it (`createNodeRelaxation`), after the root LP and the root's data
  exist. Before that the master worker has a `DefaultNodeRelaxation`. Every new worker of the
  parallel tree **clones** the master's instance, and when the tree goes parallel the
  master's search is recreated and its instance cloned from the old one. Heuristic dives
  (CLNS, RENS, RINS) and the recovery install a `DefaultNodeRelaxation` of their own.
- **Restarts.** `NodeRelaxationSetup::root_generation` is the restart count at creation.
  Once a restart begins, an instance of the old generation is never called again; only its
  destructor runs, and the destructor must not read the model (its dimensions change).
- **Setup.** `NodeRelaxationSetup` gives you the worker (the MIP solver, the pools, the
  worker's global domain and pseudocosts) and the worker's joint LP. A clone is made while
  its worker is being constructed: a clone reads nothing from the worker before its first
  call.
- **Threads.** An instance is used only by the thread that runs its search. Creation and
  cloning run on the main thread while no worker runs. You may share immutable root data
  between clones; never mutable state. The pools are shared, through their thread-safe
  calls.

## 7. Writing your own: a forwarding start

Work on a branch that contains `beers/node/node_relaxation_registry.h`. Your files go to
`beers/node/` and into `cmake/sources.cmake` (sources and headers).

**Stage A, forwarding.** Hold a `DefaultNodeRelaxation` built from `setup.joint_lp` and
forward every method; `clone` wraps the inner clone. With `-o bilevel_node_relaxation=hello`
the run must give the default's tree: status, objective, nodes, LP iterations and ticks.
That is a free check of your plumbing.

Forward the methods with a default body as well as the pure virtual ones: the compiler does
not ask for them, and each one you leave out silently changes the tree. `jointLp()` (without
it: pool-only separation and no stock heuristics), `cutRowSupport()` and `acceptCuts()`,
`openTrials()` (no strong branching), `reducedCosts()`, `degeneracyFactor()`,
`reduceDomainWithDuals()`, `boundConflict()`, `infeasibilityConflict()`, `setIterationLimit()`,
`averageSolveIterations()`, the three start calls (`setStart`, `restoreStart`,
`refreshStartAfterSeparation`) and the three branching-lambda calls (`branchingDuals`,
`overlayBranchingDuals`, `noteBranchingSelection`) all have one. The complete wrapper:

```cpp
// beers/node/hello_node_relaxation.cpp
class HelloNodeRelaxation : public beers::NodeRelaxation {
 public:
  explicit HelloNodeRelaxation(std::unique_ptr<beers::NodeRelaxation> inner)
      : inner_(std::move(inner)) {}
  const char* name() const override { return "hello"; }
  void syncDomain(HighsDomain& d) override { inner_->syncDomain(d); }
  void resetToGlobalDomain(const HighsDomain& d) override {
    inner_->resetToGlobalDomain(d);
  }
  void setCutoff(double c) override { inner_->setCutoff(c); }
  const beers::NodeSolveOutcome& evaluate(
      const beers::NodeSolveRequest& r) override {
    return inner_->evaluate(r);
  }
  const beers::NodeSolveOutcome& lastOutcome() const override {
    return inner_->lastOutcome();
  }
  beers::NodeStartHandle commitSolve() override { return inner_->commitSolve(); }
  void setStart(const beers::NodeStartHandle& s, bool c) override {
    inner_->setStart(s, c);
  }
  void restoreStart() override { inner_->restoreStart(); }
  void refreshStartAfterSeparation() override {
    inner_->refreshStartAfterSeparation();
  }
  beers::CutRowSupport cutRowSupport() const override {
    return inner_->cutRowSupport();
  }
  void acceptCuts(HighsCutSet& c) override { inner_->acceptCuts(c); }
  void setIterationLimit(HighsInt l) override { inner_->setIterationLimit(l); }
  const std::vector<double>* reducedCosts() const override {
    return inner_->reducedCosts();
  }
  double degeneracyFactor(const HighsDomain& d) const override {
    return inner_->degeneracyFactor(d);
  }
  void reduceDomainWithDuals(const beers::DualReductionContext& c) override {
    inner_->reduceDomainWithDuals(c);
  }
  void boundConflict(const beers::ConflictContext& c) override {
    inner_->boundConflict(c);
  }
  void infeasibilityConflict(const beers::ConflictContext& c) override {
    inner_->infeasibilityConflict(c);
  }
  std::unique_ptr<beers::TrialSession> openTrials() override {
    return inner_->openTrials();
  }
  beers::BranchingDuals branchingDuals(
      const beers::BranchingDualRequest& r) override {
    return inner_->branchingDuals(r);
  }
  bool overlayBranchingDuals(std::vector<double>& p) override {
    return inner_->overlayBranchingDuals(p);
  }
  void noteBranchingSelection(bool b) override {
    inner_->noteBranchingSelection(b);
  }
  double cumulativeWork() const override { return inner_->cumulativeWork(); }
  double averageSolveIterations() const override {
    return inner_->averageSolveIterations();
  }
  HighsLpRelaxation* jointLp() override { return inner_->jointLp(); }
  std::unique_ptr<beers::NodeRelaxation> clone(
      const beers::NodeRelaxationSetup& setup) const override {
    return std::unique_ptr<beers::NodeRelaxation>(
        new HelloNodeRelaxation(inner_->clone(setup)));
  }
 private:
  std::unique_ptr<beers::NodeRelaxation> inner_;
};

std::unique_ptr<beers::NodeRelaxation> createHello(
    const beers::NodeRelaxationSetup& setup) {
  return std::unique_ptr<beers::NodeRelaxation>(new HelloNodeRelaxation(
      std::unique_ptr<beers::NodeRelaxation>(
          new beers::DefaultNodeRelaxation(*setup.joint_lp))));
}
```

Register it before the solve. A program that links the library calls
`beers::registerNodeRelaxation("hello", "forwarding test", &createHello)` itself; for the
`beers` binary add that call at the top of `main` in `beers/app/RunBeers.cpp`. The test
`beers/check/TestNodeRelaxationSeam.cpp` is a complete forwarding implementation with
handicaps, registered the same way.

**Stage B, your own branching lambda.** Replace `branchingDuals` with your own lambda solve
(an LP on its own solver object, `BeersObjectLp` in `beers/lp_iface/`) and return `kRanked`.
This changes only the choice of pairs: the tree changes but stays correct.

**Stage C, your own point lambda.** After the inner `evaluate`, copy the point, overwrite
its lambda entries with yours, and declare `kPartial` (or `kJointFeasible` once you check
the joint rows). The lambda completion before a leaf claim then completes lambda at leaves.

**Stage D, a split relaxation.** Replace the inner `evaluate` with your own solves, report
your bound as `bound_valid`, return `nullptr` from `jointLp()`, leave the joint-only methods
empty and choose a `cutRowSupport()`. Leave `setup.joint_lp` untouched: the recovery builds
its own fresh LP. Only then does the search run the rules of section 3 for you.

## 8. Tests

> **Internal relaxation.** `mip-lp` (`-r mip-lp`) here is internal and experimental: since
> 2026-11-26 (issue #105) it runs only with `BEERS_ALLOW_MIP_LP=1`
> ([solver_options.md](solver_options.md#diagnostics-and-internal-transport)). The
> seam's mip-lp children set it themselves.

ctest `beers_node_relaxation_seam_{transparency,correctness,parallel,restart,restart_parallel}` runs the
test-only `test-handicapped` relaxation (the default with handicaps taken away by a bit
mask: a weaker bound, a much weaker bound, no joint LP, scrambled lambda, primal cut rows
only, no branching lambda, no starts, trials whose point does not attain their bound,
changed lists left set after a solve):

- **transparency**: without handicaps, the default's status, objective, nodes and LP
  iterations on small pair models and on a KKT instance;
- **correctness**: every handicap alone and all together reach the enumerated optimum of
  the pair models and the reference optimum of a KKT instance, and each handicap's rule ran
  (recoveries, lambda completions, pool separations, refused rows); under `-r mip-lp`,
  trials with unattained bounds and a much weaker bound reach the default's optimum; and an
  accepted leaf whose point does not attain its valid bound is recovered at once, never
  branched on an unfixed integer column (a knapsack model and a mip-lp instance);
- **parallel**: all handicaps, with and without trial solves, under the parallel tree at
  four threads give the default's optimum, and the workers' instances are clones;
- **restart**: the same two handicap sets through tree restarts give the default's optimum,
  the factory runs only from a solved root, instances come from at least two root
  generations, and none is called after its generation ended;
- **restart_parallel** (issue #82): all handicaps at two threads on K5050W12.KNP under
  `-r mip-lp`, where the asynchronous tree restarts: a fanned-out asynchronous tree ends in
  a restart (`[async-tree] ... restart`), clones made after a restart (any restart, a root
  restart included: a tree after it fanned out through the seam again), the restart case's
  factory, generation and stale-call checks, and the default's `-j 1` optimum -- or, when
  the run reaches its node cap of 30000 (a run whose rebuilds stop changing the model and
  whose final tree then grows to about 0.9M nodes), dual bound <= optimum <= incumbent.
  The seam checks hold in both outcomes and fail if the cap fires before the restart.
  Control: with `mip_allow_restart=false` the same run fans out, never restarts and builds
  one root generation.  The serial case's bmilplib_110_10 restarts in the asynchronous tree
  on some seeds only, and the trial handicap set takes 92-212 s on K5050W12 at `-j 2`, so
  this case runs all handicaps only.

ctest `beers_unresolved_node_{branch,leaf}` runs the test-only `test-unresolved` relaxation
(the default, with chosen nodes reported `kNotSolved` without a bound and with every
pair's lambda set to 0 in the point, so that no pair is violated) on a small pair model:

- **branch**: every node with an open pair is reported unsolved, with
  `bilevel_simplex_solver=highs` and `beers-lp`; each is branched on a pair (the next
  evaluation is its child), no node is closed by the re-solve fallback, and the tree reaches
  the enumerated optimum;
- **leaf**: every node is reported unsolved, and at a node with every pair fixed the
  simplex factory is unregistered until the relaxation's next call, so the re-solves of
  that node (solver objects built then) answer nothing (`beers-lp` only: the built-in
  simplex cannot be withheld); those nodes are closed with their bounds kept, and the
  exhausted tree ends `Unknown`.

## 9. What does not go through the interface

- The root node (section 1) and the restart's export of the root LP with its cut rows.
- The per-worker LP copies (`mipdata->lps`): the driver's node separation with a joint LP,
  the stock heuristics, the recovery and the restart use them.
- The display line's complementarity column, the "Synthetic ticks" report row and the user
  callback's `synthetic_ticks` read the root LP `lps[0]`, which for an implementation without
  a joint LP is not the tree's point and does not count its work.
- Root-side users of the lambda clean-up (the root overlay, the user-solution repair) use it
  as a library, outside any relaxation.
