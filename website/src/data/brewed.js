// "How it's brewed": what runs, in order, from the command line to the exit code.
// Verified against the code on main (2026-11-26). Strings may contain inline HTML.
// When the solver's flow changes, update this file in the same pull request.

export const intro = [
  "The leader minimizes c'x + d'y subject to Ax + By ≥ a, where y must be optimal for the follower's LP min { f'y : Cx + Dy ≤ b, l ≤ y ≤ u }. Beers replaces follower optimality by its KKT conditions: follower feasibility, stationarity in the duals λ and µ, and complementarity. Everything is linear except complementarity, and that is not linearized: no binaries, no big-M, no slack variables. Each condition is registered on the model as a pair, in one of two shapes, and branch-and-bound enforces the disjunction.",
  "Equality rows carry no pair, because their duals are free. With k pairs the tree has up to 2<sup>k</sup> nodes, so every reduction below is judged by the pairs it eliminates, not the rows and columns it removes.",
];

export const phases = [
  {
    id: "milling",
    stage: "Milling",
    real: "Front end, before the MIP solver",
    steps: [
      {
        name: "Options and preset",
        gist: "Flags, <code>-o</code> settings, options files and the preset become one ordered list; the last setting of a name wins. Every name and value is checked before anything is loaded.",
        body: [
          "The preset's settings go first, so anything set explicitly overrides them. A retired environment variable stops the run with a message naming its replacement, so an old script cannot silently measure the defaults. The configuration banner is printed before the instance is read.",
        ],
      },
      {
        name: "Instance load",
        gist: "Reads the <code>.mps.gz</code> model and the <code>.aux</code> file (BOBILib format). Leader rows are normalised to ≥, follower rows to ≤.",
        body: [
          "A ranged follower row is refused. A ranged leader row keeps only its ≥ side, with a warning. Every sign test borrowed from the literature has to be read with the ≤ convention in mind.",
        ],
      },
      {
        name: "Leader presolve",
        when: "bilevel_presolve_upper_level",
        gist: "Bound propagation on the leader rows, at most four rounds, tightens the leader's variable boxes.",
        body: [
          "Narrower leader boxes narrow the follower's right-hand side b − Cx, which is what the follower certificates in the next steps reason about.",
        ],
      },
      {
        name: "Follower-unboundedness check",
        when: "bilevel_follower_unboundedness_check, on by default",
        gist: "A recession LP on the original follower data decides whether some leader choice leaves the follower unbounded. If so, the run ends as infeasible.",
        body: [
          "It runs before any follower reduction and does not depend on the follower presolve. Its budget is <code>--follower-unboundedness-time-limit</code> (1 s by default); reaching it ends the run at the time limit.",
        ],
      },
      {
        name: "Follower presolve",
        when: "bilevel_presolve_lower_level",
        gist: "One pass of rules that exploit follower optimality, which no generic presolve can see. They record facts (pinned bounds, zero duals, pairs to skip) and never delete a row or column.",
        body: [
          "There is no outer loop: the rules run once, in this order, because each fixing shrinks the boxes the next one propagates over. Some rows change sense to equality; nothing shrinks, so every index stays valid downstream and there is no bilevel postsolve.",
        ],
        items: [
          ["Empty follower rows.", "A follower row without follower variables constrains only the leader, so its dual is provably removable and is fixed to zero. The row stays enforced."],
          ["Duality fixing.", "A bound that is preferred at every follower optimum is pinned, and both of its pairs are skipped."],
          ["Follower-row propagation.", "Interval propagation to a fixpoint (at most 10 rounds and a work limit). Dead rows get λ := 0, forced rows become equalities with a free dual, and released bounds get µ := 0."],
          ["Elastic chain.", "Propagation on the stationarity system: a λ that must be positive makes its row bind, so the row becomes an equality."],
          ["Dominated bounds.", "Runs last because it reads the dead-row marks of the two propagation passes. A bound implied by a single row needs no pair; a dual shift certifies it."],
        ],
      },
      {
        name: "KKT model",
        gist: "The high-point relaxation, then the dual block created directly at its derived bounds, then the pairs.",
        body: [
          "The follower results are facts about the follower LP, so they are collected per dual column first and the dual block is created with them, instead of being built and then overwritten.",
        ],
        items: [
          ["High-point relaxation.", "Leader and follower primal rows. Under the default <code>-r lp-lp</code> all integrality is relaxed; <code>-r mip-lp</code> keeps the leader's."],
          ["Dual facts.", "Sign constraints, then the zero pins from the follower presolve, then closed-form λ bounds (<code>bilevel_derived_dual_bounds</code>), then dominated bounds, which must come after the sources that can pin its witness to zero."],
          ["Dual block.", "Dual columns at those bounds, plus the stationarity rows."],
          ["Free duals published.", "The duals of follower equality rows belong to no pair; they are handed to the MIP presolve, which can bound them."],
          ["Exact strong-duality gate.", "When the structure certifies that the linking leader variables are implied binary (<code>bilevel_sd_exact_row</code>), the exact strong-duality row is added, those variables become binary, and no pairs are registered at all."],
          ["Pairs registered.", "A pair whose dual upper bound or primal residual range is at most 1e-8 is already satisfied and is never created."],
        ],
      },
      {
        name: "Strong-duality template",
        when: "skipped in exact strong-duality mode",
        gist: "Installs the recipe for the strong-duality root rows: each product's factors get a box read off the committed bounds, and links whose factor is constant are folded into the linear part.",
        body: [
          "The template is model content but is evaluated only after the MIP presolve, on presolved boxes that are never looser (stage 2).",
        ],
      },
      {
        name: "Strategy-value root cuts",
        when: "bilevel_strategy_value_cuts, gated-network instances",
        gist: "Value-function minorants separated by exact tree dynamic programming, in a Kelley loop on a separate high-point relaxation.",
        body: ["The loop is capped at min(30, max(5, 0.1 × time limit)) seconds."],
      },
      {
        name: "Heuristic setup",
        when: "not under -r mip-lp",
        gist: "Configures the root engines (PADM, greedy, rounding) and installs the heuristic hook, through which the MIP solver calls them at its own timings.",
        body: ["With every heuristic switched off, or under <code>-r mip-lp</code>, no hook is installed."],
      },
      {
        name: "Handover",
        gist: "The KKT model goes to the MIP solver with the time limit minus the preparation time.",
      },
    ],
  },
  {
    id: "mashing",
    stage: "Mashing",
    real: "MIP presolve and the root model",
    intro: "The complementarity work is interleaved into the stock presolve rather than bolted on as a separate pass, and the stock rules are gated by pair membership.",
    steps: [
      {
        name: "Free-dual bounds",
        gist: "A scratch propagation over the rows that hold the follower's free duals commits finite upper bounds on them.",
        body: [
          "These duals belong to no pair, so the pair rules never bound them. Bounding them first lets the next step prove a follower with an infeasible stationarity system infeasible early, and gives the strong-duality rows finite corners.",
        ],
      },
      {
        name: "Infeasibility prescan",
        when: "bilevel_presolve_compl_prescan",
        gist: "Read-only, one-hop certificates that the complementarity system is infeasible, before the expensive first sweep.",
      },
      {
        name: "Initial sweep",
        gist: "One pass of row and column presolve over the whole model.",
      },
      {
        name: "Main presolve loop",
        gist: "Stock passes with complementarity tightening interleaved, repeated while they make progress.",
        body: [
          "Pair commits delete no rows or columns, so the loop also continues on complementarity progress; size reduction alone would stop it too early. Dependent equations and dependent free columns never run on a MIP.",
        ],
        items: [
          ["Fast loop.", "Row singletons, changed rows, doubleton equations, column singletons, changed columns, then complementarity bound tightening."],
          ["Substitutions and aggregator.", "Conflict-graph substitutions, then the aggregator; a reduction above 5 % restarts the round."],
          ["Sparsify,", "once."],
          ["Parallel rows and columns,", "at most five calls."],
          ["Strengthening.", "Fast loop, inequality strengthening, fast loop."],
          ["Complementarity probing,", "once, late, propagation only (<code>bilevel_presolve_compl_probing</code>). Each pair side is fixed to zero and propagated; bounds valid in both branches are kept, and an infeasible branch fixes the other side."],
        ],
      },
      {
        name: "Complementarity bound tightening",
        when: "bilevel_presolve_compl_tightening",
        gist: "Inside every fast loop: a scratch propagation over all live columns, pair members included, commits what it proves about the pairs.",
        body: [
          "Implied bounds are deliberately not recorded for pair members, so ordinary one-hop reasoning misses anything that runs through a member. The scratch pass sees it.",
        ],
        items: [
          ["Pairs that can never be tight.", "A bound tightened strictly inside a pair's frozen bound value proves the primal side is never zero, so λ := 0."],
          ["Dual upper bounds.", "Finite upper bounds on the pairs' dual members, tighten-only with an outward margin."],
          ["Pair-rule fixpoint.", "A side fixed to zero, the partner forced to zero, rows pinned."],
          ["Vacuous duals.", "λ := 0 where every feasible point maps to one of equal objective with λ = 0, certified row by row."],
          ["Pair release.", "Pairs whose disjunction is decided are released and dropped."],
        ],
      },
      {
        name: "Stock rules under pairs",
        gist: "Reductions that argue from the leader objective, or from slackness of the relaxation, are switched off or made pair-aware.",
        items: [
          ["Off.", "Dominated and forcing columns, dual substitution, dual bound strengthening, stuffing. They reason from reduced costs, which do not govern the follower's dual columns."],
          ["Exception.", "Plain lock-based dual fixing is allowed on a column that is in no pair and no pair row (<code>bilevel_presolve_compl_dual_fixing</code>)."],
          ["Off case by case.", "Implied-equation conversion and the opposite-side substitution in doubletons, which conclude a row is tight from slackness of a relaxation that is not the problem being solved."],
          ["Member-aware.", "A pair member is never called redundant on a recorded implied bound, nor substituted out as implied-free."],
          ["Zero-point aware.", "A transform that shifts a column moves the zero that λ · s = 0 refers to; the pair annotation is dropped instead of being silently reinterpreted."],
        ],
      },
      {
        name: "Remap to the presolved model",
        gist: "Slacks removed and the model scaled; pairs, their bound values, the strong-duality template and the capacity links are remapped to presolved indices.",
      },
      {
        name: "Strong-duality root rows",
        when: "bilevel_sd_root_block",
        gist: "One LP's duals pick the strongest valid linearization of the strong-duality condition, which is appended as permanent rows.",
        body: [
          "At any follower optimum the primal and dual objectives agree. That condition is linear except for the products λ<sub>p</sub> · C<sub>p</sub>x of a follower multiplier and a leader expression, which are exactly what branch-and-bound enumerates. Each product has four McCormick overestimators, so the condition yields a family of valid rows, one per choice of facet. The extended formulation optimizes over the whole family at once, and its duals pick the member with the best bound.",
          "The rows are permanent, not pool cuts, so every later root snapshot (first LP solution, root basis, heuristic seeds) is conditioned on them.",
        ],
        items: [
          ["Fold and cover.", "Links whose factor has collapsed to a point join the linear part. One link without a usable facet would make the sum vacuous, so the block is dropped."],
          ["One-facet shortcut.", "On large models where the corner is already the exact projection, it is used without solving any LP."],
          ["Vacuity gate.", "The plain presolved LP is solved and the family is evaluated in closed form at its optimum. If that already clears the bound, the block is vacuous: no further LP is solved, and the LP's basis warm-starts the root LP. Its optimum is kept as a second starting point for the heuristics."],
          ["Extended formulation.", "Otherwise one LP: the presolved model plus a free zero-cost column per link, every facet row, and the linearized strong-duality row."],
          ["Dual aggregation.", "The block rows combined with the LP's duals. The link columns must cancel exactly; a row where they do not is not a valid projection and is discarded."],
          ["Append.", "The aggregated row and the pure-facet corner rows go into the model before any row-indexed structure is built."],
        ],
      },
      {
        name: "Setup",
        gist: "Domain and clique structures, plus the λ-cleanup and λ-probe structures. Symmetry detection and conflict analysis stay off on any model with pairs.",
      },
    ],
  },
  {
    id: "boiling",
    stage: "Boiling",
    real: "Root node",
    intro: "The stock MIP heuristics cannot produce complementarity-feasible points, so on models with pairs they return at once: trivial heuristics, feasibility jump, rounding, shifting, ZI rounding, RENS, RINS and the feasibility pump. Primal work at the root comes from the bilevel engines below.",
    steps: [
      {
        name: "Root LP",
        gist: "Dual simplex on the model with its strong-duality rows; primal simplex when every presolved cost is zero, since dual simplex then has nothing to steer by.",
        body: [
          "When the strong-duality block was found vacuous, the LP is warm-started from that basis instead.",
          "At <code>-j 2</code> and above, the first cold root solve of a model up to 50 million nonzeros is a race, because no algorithm wins even half of the heaviest roots and the winner is not predictable from size or structure. Dual simplex runs alone for a 1 s grace period, which most roots finish inside. If it is still running, IPX starts on a private copy, and HiPO from <code>-j 3</code> when built in. The first lane to finish wins; the others are interrupted.",
        ],
      },
      {
        name: "Root LP evaluation",
        gist: "Propagate and solve in a loop, recording reduced costs; tightens pair members by reduced cost against the cutoff, and runs the root probe once a cutoff exists.",
        body: ["Reduced-cost tightening is <code>bilevel_reduced_cost_tightening</code> (bit 1 at the root, bit 2 in the tree)."],
      },
      {
        name: "Root probe",
        when: "once a cutoff exists, while the tree is empty",
        gist: "Tests pair sides against the cutoff and fixes refuted sides globally. It fires again after every incumbent improvement until branching starts.",
        body: [
          "Each firing is admitted against a 5 s budget. Along the way it harvests a lower bound from improving solutions, turns dual proofs into a one-shot global propagation, and records leverage and pseudocost seeds for pair branching.",
          "At <code>-j 2</code> and above the pass fans out over all threads (<code>bilevel_parallel_root_probe</code>).",
        ],
        items: [
          ["Propagation sweep.", "Both sides of every pair, no LP. It collects the free refutations and their cascades first."],
          ["Reduced-cost fixing", "from the duals of each side optimum, which refutes a side without another LP."],
          ["LP-backed probes.", "Force a side and warm re-solve under the cutoff with an iteration cap; a crossing proves the other side globally."],
        ],
      },
      {
        name: "λ overlay",
        when: "bilevel_root_dual_overlay, after a long root LP",
        gist: "A small cleanup LP re-derives canonical duals at the root point. A complementarity-feasible result is offered as an incumbent.",
        body: ["It runs only when the root LP took at least 4 effort-seconds, and again when the root is done if no incumbent exists by then."],
      },
      {
        name: "Root heuristic pass",
        gist: "The bilevel engines run as one pass under a soft budget, ordered by how strongly leader and follower are coupled. Every candidate is re-certified by the MIP solver.",
        body: [
          "The presolved boxes are first mapped back onto the original columns, so the engines build their LPs from bounds presolve has tightened. Only bounds that constraints forced count as pins. If an incumbent already sits at the root bound, the pass stops.",
          "<b>DVS</b> (dual-vertex search) picks a vertex of the follower's dual polyhedron, which does not depend on the leader. Its support says which pairs are dual-active, so pinning the complementarity pattern turns the KKT model into a plain LP whose every feasible point is bilevel feasible. DVS walks the simplex-pivot neighbours of that vertex, each a warm pinned LP. A pivot changes two pairs in a coordinated way, which is exactly the move single pair flips cannot express.",
          "<b>PADM</b> splits the KKT model into a primal and a dual block, solves them alternately, and penalizes their coupling until the complementarity gap closes.",
        ],
        items: [
          ["PADM lanes start", "at <code>-j 2</code> and above: one lane at <code>-j 2</code>, two from <code>-j 3</code>, cold PADM runs beside the chain (<code>bilevel_padm_lanes</code>)."],
          ["User heuristics,", "first slot."],
          ["Greedy follower response.", "Fix x, solve the true follower LP: bilevel feasible by construction, and its duals complete the KKT point. Skipped above the coupling threshold where PADM dominates. Each candidate is polished, and the polished point seeds PADM."],
          ["DVS from the root LP point,", "where greedy does not open the chain. After an expensive root LP it is skipped and DVS in feasibility mode runs early instead."],
          ["PADM", "from the root LP point."],
          ["Alternate seed.", "Greedy, then PADM, from the plain LP optimum kept by the strong-duality gate (<code>bilevel_plain_optimum_seed</code>), so a second starting basin gets its own pass."],
          ["User heuristics,", "last slot."],
          ["Lanes joined."],
          ["Seeded DVS", "from the best point so far, plus a chained DVS from the best lane point. Skipped on large presolved models."],
          ["Best candidate injected."],
        ],
      },
      {
        name: "Root restart check",
        when: "-r mip-lp only",
        gist: "The stock restart fires when at least 10 % of the integer columns have become inactive. Pure-pair models never restart from the root.",
      },
      {
        name: "Separation rounds",
        gist: "Complementarity intersection cuts, round by round, until the bound stops moving.",
        body: [
          "A round propagates, re-solves the LP, propagates reduced costs, runs the separators, and re-evaluates the root (which may probe). While no incumbent exists, the heuristic hook then fires on the re-solved point.",
          "The loop ends when a round finds no cut, finds only template rows, after five rounds without bound movement, or at the round limit: 2√(log₂ of the maximum tree size), which is 2√k for a pure-pair model with k pairs. The stock separators are not registered on models with pairs.",
        ],
        items: [
          ["Intersection cuts", "on violated pairs, at most 30 per call (<code>-C root</code>, the default)."],
          ["Capacity-bound cuts", "on the exact strong-duality path, inert until an incumbent exists."],
        ],
      },
      {
        name: "Complementarity RINS",
        when: "bilevel_clns, once an incumbent exists",
        gist: "Pins every pair that the incumbent and the root LP point decide the same way, and searches the remaining pair tree with the full branch-and-bound machinery.",
        body: ["A ladder retries an exhaustively searched neighbourhood with the least confident pins dropped."],
      },
      {
        name: "Root done",
        gist: "If there is still no incumbent: the λ overlay again, a second heuristic pass from the cut-strengthened point, then DVS in feasibility mode once (at most 30 s).",
        body: ["Under <code>-r mip-lp</code> a last restart check follows. Then the root is queued and branching starts."],
      },
    ],
  },
  {
    id: "fermenting",
    stage: "Fermenting",
    real: "Tree search",
    intro: "The serial tree picks nodes by best estimate, with a best-bound pick every tenth node, and plunges up to 100 nodes deep. Row bounds are first-class, backtrackable domain changes, so pinning a row active is undone on backtrack like any variable bound. Each node runs these steps:",
    steps: [
      {
        name: "Propagation",
        gist: "Stock bound propagation plus the pair rules, to a fixpoint.",
        body: ["The rules are bits of <code>bilevel_compl_propagation</code>. The default, 5, enables two: a positive primal side forces the dual to zero, and a positive dual pins its row active. The rule that a positive row slack forces λ to zero is off by default."],
      },
      {
        name: "Node LP",
        gist: "The node relaxation solves the node; by default that is the joint LP, warm re-solved from the parent's basis.",
        body: ["The relaxation is pluggable (<code>bilevel_node_relaxation</code>). With a weaker relaxation, the search completes λ before claiming a leaf and recovers a stuck node with a temporary joint LP."],
      },
      {
        name: "λ probing with pins",
        when: "bilevel_lambda_probing, main search only",
        gist: "For each pair the node LP violates, set λ<sub>i</sub> ≤ 0, propagate, undo. A refuted child pins the primal side for this node, and the whole node is evaluated again.",
        body: [
          "If propagation proves λ<sub>i</sub> ≤ 0 infeasible, every point of the node has λ<sub>i</sub> &gt; 0, so complementarity forces the primal side. The cascade lives in the dual block (stationarity rows, dual boxes, strong-duality rows), which is the part a degenerate LP vertex says least about, so propagation refutes children the LP cannot see.",
          "Pins are optional, which makes every cost control safe: a pair with λ<sub>i</sub> = 0 at the LP point is never probed, a cheap check runs first, and a shallow round goes deep only while refutations pay against LP work. All gates count deterministic work. A domain the pins leave infeasible is pruned as bound-exceeding.",
        ],
      },
      {
        name: "Leaf test",
        when: "no fractional integers",
        gist: "Completes λ if needed and tests complementarity; an accepted point becomes the incumbent after a re-check in the original space.",
        body: ["A rejected point gets one re-solve at a 1000× tighter tolerance, then the node branches on the pairs it violated. A node closes only if its point attains the node bound."],
      },
      {
        name: "Reduced-cost reduction and pruning",
        gist: "Reduced costs against the cutoff tighten the domain; any change re-evaluates the node. A node whose LP is infeasible or above the cutoff is pruned.",
      },
      {
        name: "Node heuristics",
        when: "every 50th open node, single worker",
        gist: "The heuristic hook fires node PADM, plus any user node heuristics, on the node LP point.",
        body: ["It starts after a 5 s warm-up, draws on a pool of 5 % of the time limit, and backs off by doubling the interval (up to 64×) while it finds nothing. Greedy and rounding run at the root only."],
      },
      {
        name: "Branching",
        gist: "Fractional integer columns first, with the stock rules. Otherwise one complementarity pair is split into a primal child and a dual child.",
        body: [
          "The dual columns carry zero cost and are held only by stationarity rows, so the λ values at an LP vertex are pivot-order luck; scoring pairs off them would score off noise. That is why a cleanup LP picks a canonical λ before scoring.",
          "Conflict analysis and symmetry handling are off for models with pairs, row-pin branches record no pseudocosts, and dual proofs under row pins are never stored globally.",
        ],
        items: [
          ["Branching point.", "Decided once per solve by default: the node LP point or the face-canonical point (<code>mip_complementarity_branching_point</code>)."],
          ["λ-cleanup.", "A small LP finds the λ of minimum complementarity gap at the node solution (<code>bilevel_dual_cleanup</code>). If that system is empty, the node is pruned as bound-exceeding. If the cleaned λ resolves every pair, the node point with it is offered as an incumbent."],
          ["Candidates.", "Pairs violated on both parts, min(|s|, |λ|) above the feasibility tolerance; pairs a rejected leaf violated; and pairs the LP satisfies but whose split unlocks a large propagation cascade (<code>bilevel_leverage_branching</code>), offered only when some violated pair exists."],
          ["Pick.", "Max-product |s| · |λ| by default (<code>-b</code>: pseudocost, probe and max-min violation are the alternatives), with a safety net back to max-product."],
          ["Children.", "The primal side first: pin the row active, or the variable at its bound. The dual side, λ := 0, opens on backtrack."],
        ],
      },
      {
        name: "Node separation",
        gist: "At the first node of each plunge, a separation round over the cut pools. Complementarity cuts at nodes are off by default (<code>-C node</code> or <code>-C both</code> turns them on).",
        body: ["A cut-usefulness detector watches these rounds and stops them once they no longer lift the bound often enough (<code>bilevel_cut_use_detector</code>)."],
      },
      {
        name: "Pair restart",
        when: "pure-pair models, serial tree",
        gist: "Once the tree has closed a quarter of the gap it started with, the solve restarts: presolve and the whole root run again with the new incumbent.",
        body: ["At most twice per solve, and not once half of the tree has been pruned (<code>bilevel_pair_restarts</code>). The stock restart triggers stay off on pure-pair models."],
      },
      {
        name: "Parallel tree",
        when: "-j 2 and above",
        gist: "The search runs exactly as at <code>-j 1</code> until the queue holds 8 open nodes per thread, then hands over to one asynchronous worker per thread.",
        body: [
          "Each worker has its own queue; every tenth refill takes the best-bound node across all queues, and an idle worker steals from the fullest. The incumbent value is shared without locks. Workers pause on a new solution or every 5 s to synchronise solutions, cut pools and domains.",
          "The parallel tree does not restart and is not deterministic. A model with pairs and integer columns keeps the serial tree unless the parallel tree is requested by name, because the serial tree solves such models through restarts.",
        ],
      },
    ],
  },
  {
    id: "bottling",
    stage: "Bottling",
    real: "Finish",
    steps: [
      {
        name: "Original-space check",
        gist: "The incumbent is mapped back through presolve and complementarity is checked again in the original space. A point that fails is never reported as a solution.",
        body: ["The check fails closed: a violating incumbent turns the result into a solve error, even under a limit status, and a candidate that was never accepted is withheld."],
      },
      {
        name: "Report and exit code",
        gist: "Prints the solving report and exits with a code that says what happened: 0 optimal, 2 infeasible, 3 time limit, 4 numerical trouble or solve error, 7 memory limit, 1 no result.",
        body: ["The time limit is wall clock for the whole run; the MIP solver gets it minus the preparation time. The memory stop triggers on <code>--memory-limit</code> or when free memory runs low."],
      },
    ],
  },
];
