// Short, reader-facing notes for the tap list. The option list itself (names, types,
// defaults, literature-preset values) is parsed from beers/docs/solver_options.md at
// build time; an option without a note here still appears, under "More taps", with the
// first sentence of its documentation. A note for an option the docs no longer list
// fails the build (scripts/prepare.mjs).
//
// group: Presolve | Bounds | Cuts | Propagation | Heuristics | Tree | Beers LP
export const taps = {
  bilevel_presolve_lower_level: {
    group: "Presolve",
    what: "Master switch for the follower presolve: duality fixing, dead rows, elastic chains and dominated bounds.",
  },
  bilevel_presolve_upper_level: { group: "Presolve", what: "Master switch for the leader presolve." },
  bilevel_ll_duality_fixing: {
    group: "Presolve",
    what: "Fixes follower variables whose dual sign is forced by follower optimality.",
  },
  bilevel_follower_unboundedness_check: {
    group: "Presolve",
    what: "A recession test that catches an unbounded follower before the KKT model is built.",
  },
  bilevel_presolve_compl_probing: {
    group: "Presolve",
    what: "Tentatively fixes each pair side to zero inside presolve and keeps the bounds valid in both branches.",
  },
  bilevel_presolve_compl_tightening: {
    group: "Presolve",
    what: "Pair-aware bound tightening in HiGHS presolve: finite member bounds and the pair-rule fixpoint.",
  },
  bilevel_derived_dual_bounds: { group: "Bounds", what: "Closed-form upper bounds on the follower duals λ." },
  bilevel_sd_root_block: { group: "Bounds", what: "Strong-duality aggregate rows added at the root." },
  bilevel_sd_root_ef: {
    group: "Bounds",
    what: "Solves an extended formulation for the aggregated strong-duality row; off keeps the corner rows only.",
  },
  bilevel_strategy_value_cuts: {
    group: "Cuts",
    what: "Value-function minorants as root cuts, separated by exact tree dynamic programming.",
  },
  bilevel_compl_root_cuts: {
    group: "Cuts",
    what: "Complementarity intersection cuts at the root. The -C flag sets this and the next one together.",
  },
  bilevel_compl_node_cuts: { group: "Cuts", what: "Locally valid intersection cuts at tree nodes." },
  bilevel_compl_propagation: {
    group: "Propagation",
    what: "Pair propagation rules as bits: 1 primal > 0 ⇒ dual 0, 2 slack > 0 ⇒ dual 0, 4 dual > 0 ⇒ row active.",
  },
  bilevel_lambda_probing: {
    group: "Propagation",
    what: "At each node, probes the dual-side child of every violated pair by propagation alone and pins what it refutes.",
  },
  bilevel_root_probing: {
    group: "Propagation",
    what: "Probes pair sides against the cutoff at the root, with reduced-cost fixing from the side optima.",
  },
  bilevel_reduced_cost_tightening: {
    group: "Propagation",
    what: "Cutoff-driven reduced-cost tightening of pair members: 1 at the root, 2 in the tree.",
  },
  bilevel_greedy: { group: "Heuristics", what: "Greedy follower completion: bilevel-feasible points by construction." },
  bilevel_padm_root: {
    group: "Heuristics",
    what: "Penalty alternating direction method at the root; -P picks its stopping mode.",
  },
  bilevel_padm_node: { group: "Heuristics", what: "PADM re-run from tree-node LP points every 50th node. In the parallel tree the workers defer their points and the main thread runs it at the next sync." },
  bilevel_dvs_seeded: { group: "Heuristics", what: "Dual-vertex search seeded from the best integral root candidate." },
  bilevel_clns: {
    group: "Heuristics",
    what: "Complementarity RINS: pin the pairs the incumbent and the root LP agree on, search the rest.",
  },
  bilevel_dual_cleanup: {
    group: "Tree",
    what: "λ-cleanup: picks a canonical dual on degenerate faces before pair branching.",
  },
  bilevel_leverage_branching: {
    group: "Tree",
    what: "Also offers pairs the LP satisfies but whose split has high leverage.",
  },
  bilevel_pair_restarts: {
    group: "Tree",
    what: "Restarts a pure-pair model once the incumbent has improved by a quarter of the gap at tree start; at most twice, serial tree only.",
  },
  bilevel_parallel_tree: { group: "Tree", what: "Asynchronous parallel tree search at -j ≥ 2." },
  bilevel_root_lp_race: {
    group: "Tree",
    what: "Races dual simplex against interior-point solvers on the first root LP.",
  },
  bilevel_node_relaxation: {
    group: "Tree",
    what: "Which relaxation solves a tree node; the joint LP by default, or one you register yourself.",
  },
  bilevel_ll_dead_rows: { group: "Presolve", what: "Follower presolve: bound propagation over follower rows and bounds." },
  bilevel_ll_elastic_chain: { group: "Presolve", what: "Follower presolve: the elastic-chain rule." },
  bilevel_ll_dominated_bounds: {
    group: "Presolve",
    what: "Follower presolve: drops follower bounds that a single row already dominates.",
  },
  bilevel_ll_empty_d_rows: {
    group: "Presolve",
    what: "Follower presolve: a follower row without follower variables gets its dual fixed to zero.",
  },
  bilevel_presolve_compl_redundancy: { group: "Presolve", what: "Releases pairs whose dual is provably vacuous." },
  bilevel_presolve_compl_prescan: { group: "Presolve", what: "An up-front scan for complementarity infeasibility." },
  bilevel_presolve_compl_dual_fixing: {
    group: "Presolve",
    what: "Allows plain dual fixing on columns that touch no pair.",
  },
  bilevel_sd_exact_row: { group: "Bounds", what: "Adds the exact strong-duality row to the KKT model." },
  bilevel_sd_capacity_bounds: {
    group: "Bounds",
    what: "Lazy tightening of the exact strong-duality McCormick rows.",
  },
  bilevel_sd_root_corners: { group: "Bounds", what: "Regime corner rows in the strong-duality root block." },
  bilevel_node_cut_globalization: {
    group: "Cuts",
    what: "Derives a globally valid variant of each accepted node cut for the global cut pool.",
  },
  bilevel_bound_product_cuts: {
    group: "Cuts",
    what: "Bound-product cuts. They are skipped at the root, so on the default path this switch changes nothing.",
  },
  bilevel_cut_use_detector: {
    group: "Cuts",
    what: "Watches node separation rounds and stops them once cuts no longer lift the bound often enough.",
  },
  bilevel_parallel_root_probe: { group: "Propagation", what: "Spreads the root probe over all threads." },
  bilevel_root_heuristics: { group: "Heuristics", what: "Master switch for every built-in root heuristic." },
  bilevel_rounding: {
    group: "Heuristics",
    what: "Side-fixes and polishes each greedy root candidate; no effect with greedy off.",
  },
  bilevel_padm_lanes: {
    group: "Heuristics",
    what: "Extra cold PADM runs at the root, beside the main chain, from different seeds.",
  },
  bilevel_dvs_root_lp: {
    group: "Heuristics",
    what: "Dual-vertex search from the root LP point, ahead of the other root heuristics.",
  },
  bilevel_dvs_no_point: {
    group: "Heuristics",
    what: "Dual-vertex search in feasibility mode, once per solve.",
  },
  bilevel_root_dual_overlay: {
    group: "Heuristics",
    what: "Cleans the duals of the root LP point before the root heuristics and offers the result as an incumbent.",
  },
  bilevel_plain_optimum_seed: {
    group: "Heuristics",
    what: "Reuses the plain root LP optimum as a second starting point for greedy and PADM.",
  },
  bilevel_user_solution_dual_repair: {
    group: "Heuristics",
    what: "Re-derives the duals of a rejected user solution at its primal part and certifies it again.",
  },
  bilevel_simplex_solver: {
    group: "Beers LP",
    what: "Which simplex solver answers the LPs: beers-lp, the project's own dual simplex, or highs, the built-in HiGHS simplex.",
  },
  bilevel_node_lp_cleanup_lane: {
    group: "Beers LP",
    what: "Beers LP solves the λ-cleanup LPs before branching.",
  },
  bilevel_node_lp_face_lane: {
    group: "Beers LP",
    what: "Beers LP solves the face LP of the face-canonical branching point.",
  },
  bilevel_node_lp_root_resolves: {
    group: "Beers LP",
    what: "Beers LP solves the root LP's warm re-solves, for example after cuts and propagation.",
  },
  bilevel_node_lp_mip_trees: {
    group: "Beers LP",
    what: "Beers LP solves the node LPs of trees with integer columns or without pairs, and of sub-MIP trees.",
  },
  bilevel_node_lp_dives: {
    group: "Beers LP",
    what: "Beers LP solves the node LPs of heuristic searches such as complementarity RINS.",
  },
  bilevel_node_lp_cold_solves: {
    group: "Beers LP",
    what: "Beers LP solves the LPs that start without a basis: the root LP and the strong-duality block LPs.",
  },
  bilevel_node_lp_heuristic_lps: {
    group: "Beers LP",
    what: "Beers LP solves the auxiliary LPs of dual-vertex search, completion and polish.",
  },
  bilevel_node_lp_padm_blocks: {
    group: "Beers LP",
    what: "Beers LP solves PADM's continuous block LPs.",
  },
  bilevel_node_lp_strategy_cut_lps: {
    group: "Beers LP",
    what: "Beers LP solves the LP behind the strategy-value root cuts.",
  },
  bilevel_node_lp_follower_check: {
    group: "Beers LP",
    what: "Beers LP solves the recession LP of the follower-unboundedness check.",
  },
  bilevel_node_lp_user_duals: {
    group: "Beers LP",
    what: "Beers LP solves the LPs that complete or repair the duals of a user heuristic's point.",
  },
  bilevel_node_lp_repair_lps: {
    group: "Beers LP",
    what: "Beers LP solves the repair LP of a new integer-feasible point.",
  },
  bilevel_mixed_pair_restarts: {
    group: "Tree",
    what: "The same incumbent restart on pair models with integer columns, while under a tenth of the tree is pruned.",
  },
};

export const groups = ["Presolve", "Bounds", "Cuts", "Propagation", "Heuristics", "Tree", "Beers LP", "More taps"];
