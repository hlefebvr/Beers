// -----------------------------------------------------------------------------
/// @file
/// @brief  The feature-control table (see feature_controls.h) and the
///         functions derived from it.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/core/feature_controls.h>

#include <algorithm>
#include <cstdlib>
#include <iterator>
#include <set>
#if defined(_WIN32)
#include <stdlib.h>       // _environ
#elif defined(__APPLE__)
#include <crt_externs.h>  // _NSGetEnviron(); macOS headers never declare environ
#else
#include <unistd.h>       // environ
#endif

#include "beers/node/node_relaxation_registry.h"
#include "lp_data/HighsOptions.h"

namespace beers::core
{
  namespace
  {
    using F = FeatureControlFields;

    FeatureControl
    on_off(const char* name, bool F::*field, const char* description,
           const char* replaces, const char* requires = "",
           bool parallel = false)
    {
      return {name, FeatureControlType::kBool, field, nullptr, nullptr, 0,
              description, replaces, requires, parallel, nullptr, false};
    }

    FeatureControl
    mask(const char* name, HighsInt F::*field, HighsInt max,
         const char* description, const char* replaces,
         const char* requires = "")
    {
      return {name, FeatureControlType::kMask, nullptr, field, nullptr, max,
              description, replaces, requires, false, nullptr, false};
    }

    FeatureControl
    selector(const char* name, std::string F::*field, const char* description,
             std::vector<std::string> (*known_values)())
    {
      return {name, FeatureControlType::kString, nullptr, nullptr, field, 0,
              description, "", "", false, known_values, false};
    }

    // A string control whose values are exactly `values()`: any other
    // value is an options error.
    FeatureControl
    choice(const char* name, std::string F::*field, const char* description,
           std::vector<std::string> (*values)())
    {
      return {name, FeatureControlType::kString, nullptr, nullptr, field, 0,
              description, "", "", false, values, true};
    }

    std::vector<std::string>
    simplex_solvers()
    {
      return {"beers-lp", "highs"};
    }

    // What a node-LP control needs: the Beers LP engine as the simplex
    // solver.
    const char* const kNeedsBeersLp = "bilevel_simplex_solver=beers-lp";

    // Environment variables removed earlier without a replacement option:
    // their value is fixed in the code now.  They stay here so that a
    // script that still sets one stops instead of measuring the defaults.
    const char* const kRemovedEnvironment[] = {
      "HBS_EQ_DEFER", "HBS_COMPL_ROWDIRTY", "HBS_FBBT_INFMARK",
      "HBS_LAMBDA_CLEANUP_RANK", "HBS_FACE_CANON", "HBS_CUT_ANCHOR_MINSHIFT",
      "HBS_CUT_MINSCORE_LOW", "HBS_SD_ONEFACET_SHORTCUT",
      "HBS_SD_ROOT_AGG_ONLY_FAM", "HBS_GREEDY_COUPLING_GATES_COMPLETION",
      "HBS_GREEDY_CUMULATIVE_CLOCK", "HBS_GREEDY_DOMBOUND_SHIFT",
      "HBS_PADM_DUAL_BOUNDS", "HBS_HEUR_POOL_K", "HBS_HEUR_WALL_STOP",
      "HBS_ROOT_PRIMAL", "HBS_TREE_ASYNC", "HBS_PARALLEL_START_SECS",
      "HBS_PARALLEL_START_NODES", "HIGHS_COMPL_FBBT_BUDGET",
      "HBS_COMPL_PROBE_PAIRSAFE", "HBS_COMPL_PROBE_MAXFRUITLESS",
      "HIGHS_COMPL_PROBE_TIME", "HIGHS_COMPL_PROBE_MIN_FOLLOWUP",
      "HIGHS_COMPL_PROBE_STALL_FRAC", "HIGHS_COMPL_PROBE_STALL_MIN",
      "HIGHS_COMPL_PROBE_STALL_MAX", "HBS_PROBE_TAIL_MIN", "HBS_PROBE_CAPOUT",
      "HBS_PROBE_ITERLIMIT", "HBS_PROBE_PROPSWEEP", "HBS_PROBE_PROPSWEEP_WORK",
      "HIGHS_COMPL_PROP_DYN",
      "HBS_USERSOL_REPAIR_ITERS", "HBS_CUT_ROOT_LIMIT",
      "HBS_SEP_BOUND_STALL_K", "HIGHS_COMPL_DYN", "HIGHS_COMPL_TILT",
      "HIGHS_COMPL_TILT_L", "HBS_CUT_TILT_BESTOF", "HBS_CUT_MINSCORE",
      "HBS_CUT_MINSCORE_DEPTH", "HBS_CUT_MINSCORE_F0", "HIGHS_COMPL_CAND_MULT",
      "HIGHS_COMPL_PAR", "HIGHS_COMPL_GLOBALIZE_MINREL",
      "HIGHS_COMPL_GLOBALIZE_MAXDEAD", "HBS_SD_ONEFACET_MIN_NNZ",
      "HBS_R_COMPL_OES", "HBS_SD_VACUOUS_SEED",
      "HBS_GREEDY_COUPLING_MAX", "HBS_GREEDY_FOLL_PRESOLVE", "HBS_FC_HPR_SEED",
      "HBS_ROUND_SECS", "HBS_ROUND_TRIES", "HBS_PADM_SEED",
      "HBS_PADM_LANES_MAX_NNZ", "HBS_PADM_PROBE_MAX", "HBS_PADM_NOPOINT_CAP",
      "HBS_DVS_EARLY_NOPOINT", "HBS_DVS_DRY", "HBS_DVS_SEEDED_DRY",
      "HBS_DVS_ROOTLP_DRY_MIN", "HBS_DVS_NOPOINT_TIME", "HBS_DVS_MAX_NNZ",
      "HBS_CLNS_NODES", "HBS_CLNS_TIME", "HBS_CLNS_LADDER",
      "HBS_REPAIR_PERSIST", "HBS_HEUR_SKIP_GAP", "HBS_HEUR_WALL_CLAMP",
      "HBS_NODE_HEUR_POOL_FRAC", "HBS_PAIR_RESTART_GAPFRAC",
      "HBS_PAIR_RESTART_MAX", "HBS_PAIR_RESTART_TREEWT",
      "HBS_ROOT_RACE_LANES", "HBS_ROOT_RACE_GRACE", "HBS_ROOT_RACE_MAX_NNZ",
      "HBS_TREE_ASYNC_MIN_OPEN", "HBS_TREE_ASYNC_HEARTBEAT", "HBS_PLUNGE",
      "HBS_TREE_WORKERS",
      // The node-LP engine's kernel, lane and probe-route settings.
      "HBS_PIN_CACHE_ENTRIES", "HBS_PIN_CLEANUP_CAP",
      "HBS_PIN_CLEANUP_CAP_MIN", "HBS_PIN_CLEANUP_PERTURB_ROWS",
      "HBS_PIN_CUTOFF_BACKOFF", "HBS_PIN_CUTOFF_MARGIN",
      "HBS_PIN_CUTOFF_SCREEN_EVERY", "HBS_PIN_DENSE_RATIO",
      "HBS_PIN_ELIG_DIFF", "HBS_PIN_ETA_SHARE", "HBS_PIN_FRESH_OBJ_ERROR",
      "HBS_PIN_FT_LARGE", "HBS_PIN_FT_MULT", "HBS_PIN_MAX_UPDATES",
      "HBS_PIN_NOISE_REFINES", "HBS_PIN_PERTURB", "HBS_PIN_PERTURB_FREE_MIN",
      "HBS_PIN_PERTURB_FREE_SHARE", "HBS_PIN_PHASE1_FREE_BOUND",
      "HBS_PIN_PHASE1_FREE_BOX", "HBS_PIN_PHASE1_LARGE_ROWS",
      "HBS_PIN_POLISH", "HBS_PIN_PRIMAL_PERTURB",
      "HBS_PIN_PROBE_CHAIN_CAPPED_ROWS", "HBS_PIN_PROBE_COPIES",
      "HBS_PIN_PROBE_NATIVE_NNZ", "HBS_PIN_PROBE_NATIVE_ROWS",
      "HBS_PIN_PROBE_REBASE_CAP", "HBS_PIN_PROBE_ROUTE", "HBS_PIN_RAY_EXEMPT",
      "HBS_PIN_REFACTOR_EXTEND_MAX", "HBS_PIN_REFACTOR_EXTEND_MIN",
      "HBS_PIN_ROWWISE_DUALS", "HBS_PIN_SCALE_DENSE",
      "HBS_PIN_SCALE_DENSE_MAXSHARE", "HBS_PIN_SCALE_DENSE_MIN",
      "HBS_PIN_SCALE_DENSE_MINNZ", "HBS_PIN_SCALE_DENSE_ROWMAX",
      "HBS_PIN_SEPA_ROUTE", "HBS_PIN_SHIFT_MARGIN_SCALE", "HBS_PIN_TIE_AFTER",
      "HBS_PIN_TIE_BREAK", "HBS_PIN_TIE_BREAK_LARGE",
      "HBS_PIN_TIE_PERTURBED_MININF", "HBS_PIN_TIE_PINNED",
      "HBS_PIN_TIE_PINNED_MAX_FREE", "HBS_PIN_TIE_PINNED_ROWS",
      "HBS_PIN_TIE_SCALE", "HBS_PIN_TIE_SCALE_LARGE", "HBS_PIN_UNBOXED_TOL",
      "HBS_PIN_UNBOXED_TOL_LARGE", "HBS_PROBE_CAPOUT_MISSRUN",
      "HBS_PROBE_VALUE_GATE",
      // The sample parameters of the probe route's removed wall-rate
      // guard: the engine answers every probe LP.
      "BEERS_LP_PROBE_GUARD_RATIO", "BEERS_LP_PROBE_GUARD_ITERS",
      "BEERS_LP_PROBE_GUARD_FLOOR_US",
      // The budgeted arm of the root candidate polish: the polish runs
      // outside the root-heuristic budget.
      "BEERS_HEUR_ROUND_BUDGETED",
    };

    // What the retired-variable error adds for a variable whose value meant
    // more than on/off: where that part of the value is set now.
    const char*
    retired_hint(const std::string& name)
    {
      if (name == "HBS_PADM")
        return "; its stopping mode is the flag -P first | stationary | "
               "improve, and -P off switches root and node PADM off";
      if (name == "HBS_PADM_NODE")
        return "; on runs node PADM at every 50th evaluated open node, and "
               "another frequency is the C++ API's Options::padm_node_freq";
      return "";
    }
  } // namespace

  const std::vector<FeatureControl>&
  feature_controls()
  {
    static const std::vector<FeatureControl> kControls = {
      // Bilevel presolve and model build.
      on_off("bilevel_presolve_upper_level",
             &F::bilevel_presolve_upper_level,
             "Upper-level presolve: FBBT on the leader rows, tightening leader "
             "boxes before the follower certificates read them",
             "HBS_UL_PRESOLVE HBS_UL_FBBT"),
      on_off("bilevel_presolve_lower_level",
             &F::bilevel_presolve_lower_level,
             "Lower-level presolve: the follower-only reductions below "
             "(bilevel_ll_*); off runs none of them",
             "HBS_LL_PRESOLVE"),
      on_off("bilevel_ll_duality_fixing", &F::bilevel_ll_duality_fixing,
             "Lower-level presolve: duality fixing of follower variables",
             "HBS_LL_DUALITY_FIX", "bilevel_presolve_lower_level"),
      on_off("bilevel_ll_dead_rows", &F::bilevel_ll_dead_rows,
             "Lower-level presolve: interval FBBT on the follower rows, dead "
             "and forced rows and bound releases",
             "HBS_LL_DEADROWS", "bilevel_presolve_lower_level"),
      on_off("bilevel_ll_elastic_chain", &F::bilevel_ll_elastic_chain,
             "Lower-level presolve: elastic-chain multiplier pins",
             "HBS_LL_ELASTIC", "bilevel_presolve_lower_level"),
      on_off("bilevel_ll_dominated_bounds", &F::bilevel_ll_dominated_bounds,
             "Lower-level presolve: follower bounds implied by a singleton row "
             "drop their pairs",
             "HBS_LL_DOMBOUND", "bilevel_presolve_lower_level"),
      on_off("bilevel_ll_empty_d_rows", &F::bilevel_ll_empty_d_rows,
             "Lower-level presolve: follower rows without follower variables "
             "are pinned",
             "HBS_LL_EMPTY_D", "bilevel_presolve_lower_level"),
      on_off("bilevel_follower_unboundedness_check",
             &F::bilevel_follower_unboundedness_check,
             "Recession LP on the original follower: a follower that is "
             "unbounded for some leader proves the bilevel problem infeasible",
             "--check-follower-unboundedness --no-check-follower-unboundedness"),
      on_off("bilevel_derived_dual_bounds", &F::bilevel_derived_dual_bounds,
             "Closed-form multiplier upper bounds for singleton "
             "leader-coupled follower rows (always applied where the exact "
             "strong-duality row fires)",
             "HBS_LAMBDA_DERIVED"),
      on_off("bilevel_strategy_value_cuts", &F::bilevel_strategy_value_cuts,
             "Strategy-value root cuts on the consensus interdiction family",
             "HBS_STRATEGY_CUTS"),
      on_off("bilevel_sd_exact_row", &F::bilevel_sd_exact_row,
             "Exact strong-duality row with a binarized leader where the "
             "structural certificate holds",
             "HBS_SD_EXACT"),
      on_off("bilevel_sd_capacity_bounds", &F::bilevel_sd_capacity_bounds,
             "Lazy capacity-bound tightening of the exact strong-duality "
             "row's McCormick rows",
             "HBS_SD_CAPBOUND_LAZY", "bilevel_sd_exact_row"),
      // Primal heuristics.
      on_off("bilevel_root_heuristics", &F::bilevel_root_heuristics,
             "Every built-in bilevel root heuristic (greedy, rounding, root "
             "PADM and its lanes, the dual-vertex searches, complementarity "
             "RINS, the root lambda overlay); node PADM, HiGHS and user "
             "heuristics are not affected",
             "--no-builtin-root-heur"),
      on_off("bilevel_greedy", &F::bilevel_greedy,
             "Greedy follower-response completion of the root point",
             "HBS_GREEDY", "bilevel_root_heuristics"),
      on_off("bilevel_rounding", &F::bilevel_rounding,
             "LP-point rounding: side-fix and polish of the greedy root "
             "candidates",
             "HBS_ROUND", "bilevel_root_heuristics bilevel_greedy"),
      on_off("bilevel_padm_root", &F::bilevel_padm_root,
             "PADM at the root (its stopping mode is -P)",
             "-P HBS_PADM", "bilevel_root_heuristics"),
      on_off("bilevel_padm_node", &F::bilevel_padm_node,
             "PADM from the LP point of every 50th evaluated open node",
             "HBS_PADM_NODE"),
      on_off("bilevel_padm_lanes", &F::bilevel_padm_lanes,
             "Two cold PADM twin lanes beside the root chain, on spare "
             "threads only",
             "HBS_PADM_LANES", "bilevel_root_heuristics bilevel_padm_root", true),
      on_off("bilevel_dvs_seeded", &F::bilevel_dvs_seeded,
             "Dual-vertex search seeded from the root chain's best point",
             "HBS_DVS", "bilevel_root_heuristics"),
      on_off("bilevel_dvs_root_lp", &F::bilevel_dvs_root_lp,
             "Dual-vertex search lane from the root LP point",
             "HBS_DVS_ROOTLP", "bilevel_root_heuristics"),
      on_off("bilevel_dvs_no_point", &F::bilevel_dvs_no_point,
             "Dual-vertex search in feasibility mode when the root has no "
             "point",
             "HBS_DVS_NOPOINT", "bilevel_root_heuristics"),
      on_off("bilevel_clns", &F::bilevel_clns,
             "Complementarity RINS at the root: a ladder of sub-searches "
             "around the incumbent with pinned pair sides",
             "HBS_CLNS", "bilevel_root_heuristics"),
      on_off("bilevel_root_dual_overlay", &F::bilevel_root_dual_overlay,
             "Root lambda overlay: the dual clean-up's canonical duals on "
             "the root LP point, tried as an incumbent",
             "HBS_ROOT_OVERLAY", "bilevel_root_heuristics"),
      on_off("bilevel_plain_optimum_seed", &F::bilevel_plain_optimum_seed,
             "The plain root LP optimum (solved for the strong-duality root "
             "block's vacuity gate) as a second seed of the root heuristics",
             "HBS_SD_DUAL_SEED", "bilevel_sd_root_block bilevel_sd_root_ef"),
      on_off("bilevel_user_solution_dual_repair",
             &F::bilevel_user_solution_dual_repair,
             "Re-derive the duals of a rejected heuristic point at its fixed "
             "primal part and certify it again",
             "HBS_USERSOL_DUAL_REPAIR"),
      // Complementarity rules inside HiGHS presolve.
      on_off("bilevel_presolve_compl_tightening",
             &F::bilevel_presolve_compl_tightening,
             "Presolve: complementarity bound tightening (the scratch FBBT "
             "pass, the finite member upper bounds, the pair-rule fixpoint "
             "and the free-dual upper bounds); the pair release always runs",
             ""),
      on_off("bilevel_presolve_compl_redundancy",
             &F::bilevel_presolve_compl_redundancy,
             "Presolve: release a pair whose dual is vacuous (C5)",
             "HBS_COMPL_REDUNDANCY"),
      on_off("bilevel_presolve_compl_prescan",
             &F::bilevel_presolve_compl_prescan,
             "Presolve: up-front complementarity infeasibility prescan (C6)",
             "HBS_COMPL_PRESCAN"),
      on_off("bilevel_presolve_compl_dual_fixing",
             &F::bilevel_presolve_compl_dual_fixing,
             "Presolve: dual fixing of columns outside every pair and pair "
             "row",
             "HBS_COMPL_DUALFIX"),
      on_off("bilevel_presolve_compl_probing",
             &F::bilevel_presolve_compl_probing,
             "Presolve: complementarity probing (both sides tentatively "
             "zero, common bounds committed)",
             "HBS_PRESOLVE_COMPL_PROBING"),
      // MIP solver.
      on_off("bilevel_root_probing", &F::bilevel_root_probing,
             "Cutoff-driven pair probing at the root (column pairs and row "
             "pins, LP-backed) while the tree is empty",
             "HIGHS_COMPL_PROBE"),
      on_off("bilevel_leverage_branching", &F::bilevel_leverage_branching,
             "Leverage-promoted branching: pairs the root probe found with a "
             "large gap on both sides are offered to branching first",
             "HBS_BRANCH_LEVERAGE_MAX", "bilevel_root_probing"),
      on_off("bilevel_parallel_root_probe", &F::bilevel_parallel_root_probe,
             "The root probe's pass fanned out over the spare threads",
             "", "bilevel_root_probing", true),
      on_off("bilevel_lambda_probing", &F::bilevel_lambda_probing,
             "Lambda-side node probing: at each node, probe the dual member "
             "of the most promising complementarity pairs and pin the side "
             "the probe refutes",
             "HBS_LAMBDA_PROBE"),
      mask("bilevel_compl_propagation", &F::bilevel_compl_propagation, 7,
           "Complementarity propagation in the domain, bit mask: 1 = a "
           "positive primal member zeroes its dual, 2 = a nonbinding row "
           "residual zeroes its dual, 4 = a positive dual pins its row "
           "active; 0 = off",
           "HIGHS_COMPL_PROP"),
      mask("bilevel_reduced_cost_tightening",
           &F::bilevel_reduced_cost_tightening, 3,
           "Cutoff-driven reduced-cost tightening of pair members, bit "
           "mask: 1 = at the root (the root replay and the root probe's "
           "own reduced-cost fixing; without bit 1, as with 0 or 2, the "
           "probe fixes nothing by reduced cost), 2 = at the nodes; 0 = off",
           "HIGHS_COMPL_REDCOST HBS_PROBE_REDCOST"),
      on_off("bilevel_dual_cleanup", &F::bilevel_dual_cleanup,
             "Dual clean-up: canonical (min-gap) duals for pair branching at "
             "every branching node",
             "HBS_LAMBDA_CLEANUP"),
      on_off("bilevel_pair_restarts", &F::bilevel_pair_restarts,
             "Restart on a large tree improvement of the incumbent "
             "(pure-pair models; needs mip_allow_restart and presolve)",
             "HBS_PAIR_RESTART"),
      on_off("bilevel_mixed_pair_restarts", &F::bilevel_mixed_pair_restarts,
             "Restart on a large tree improvement of the incumbent on "
             "pair models with integer columns (-r mip-lp, serial tree), "
             "while under 0.1 of the tree weight is pruned (cap chosen on "
             "the issue #87 panel)",
             ""),
      on_off("bilevel_root_lp_race", &F::bilevel_root_lp_race,
             "Race the first root LP's dual simplex against IPX / HiPO lanes "
             "on spare threads",
             "HBS_ROOT_RACE", "", true),
      on_off("bilevel_parallel_tree", &F::bilevel_parallel_tree,
             "Parallel tree search on spare threads",
             "--serial-tree --parallel-tree", "", true),
      // Simplex solver.
      choice("bilevel_simplex_solver", &F::bilevel_simplex_solver,
             "Simplex solver: \"beers-lp\" (the Beers LP engine, a sparse "
             "dual simplex, answers the pair-tree node LPs, the root probe's "
             "LPs and the LP classes of the bilevel_node_lp_* controls, "
             "beside the HiGHS LP solver) or \"highs\" (every LP goes to "
             "the built-in HiGHS simplex alone)",
             &simplex_solvers),
      on_off("bilevel_node_lp_cleanup_lane",
             &F::bilevel_node_lp_cleanup_lane,
             "Node-LP engine: the cleanup lane answers the dual clean-up's "
             "LPs (and the face LP of the face branching point)",
             "", kNeedsBeersLp),
      on_off("bilevel_node_lp_face_lane", &F::bilevel_node_lp_face_lane,
             "Node-LP engine: the face LP of the face and auto branching "
             "points goes to the cleanup lane",
             "",
             "bilevel_simplex_solver=beers-lp bilevel_node_lp_cleanup_lane"),
      on_off("bilevel_node_lp_root_resolves",
             &F::bilevel_node_lp_root_resolves,
             "Node-LP engine: the root LP's warm re-solves after its first "
             "solve (separation rounds, cut aging, bound tightening) go to "
             "the engine on pure-pair models",
             "", kNeedsBeersLp),
      on_off("bilevel_node_lp_mip_trees", &F::bilevel_node_lp_mip_trees,
             "Node-LP engine: the tree node LPs of models with integer "
             "columns or without complementarity pairs, of sub-MIP trees, "
             "and their strong-branching trials go to the engine",
             "", kNeedsBeersLp),
      on_off("bilevel_node_lp_dives", &F::bilevel_node_lp_dives,
             "Node-LP engine: the node LPs of heuristic searches on LP "
             "copies (complementarity neighbourhood search, heuristic "
             "dives) go to the engine, within their work budget",
             "", kNeedsBeersLp),
      on_off("bilevel_node_lp_cold_solves",
             &F::bilevel_node_lp_cold_solves,
             "Node-LP engine: the first solve of the main MIP's root LP "
             "after a model load goes to the engine, behind the LP presolve "
             "when the solve runs with it",
             "", kNeedsBeersLp),
      on_off("bilevel_node_lp_heuristic_lps",
             &F::bilevel_node_lp_heuristic_lps,
             "Node-LP engine: the auxiliary LPs of the dual vertex search, "
             "the completion and the polish heuristic go to the engine",
             "", kNeedsBeersLp),
      on_off("bilevel_node_lp_padm_blocks",
             &F::bilevel_node_lp_padm_blocks,
             "Node-LP engine: the continuous linear block LPs of the PADM "
             "heuristic go to the engine",
             "", kNeedsBeersLp),
      on_off("bilevel_node_lp_strategy_cut_lps",
             &F::bilevel_node_lp_strategy_cut_lps,
             "Node-LP engine: the Kelley LP of the strategy-value root cuts "
             "goes to the engine",
             "", kNeedsBeersLp),
      on_off("bilevel_node_lp_follower_check",
             &F::bilevel_node_lp_follower_check,
             "Node-LP engine: the direction LP of the follower unboundedness "
             "check goes to the engine",
             "", kNeedsBeersLp),
      on_off("bilevel_node_lp_user_duals",
             &F::bilevel_node_lp_user_duals,
             "Node-LP engine: the dual completion LP of the user-heuristic "
             "services goes to the engine",
             "", kNeedsBeersLp),
      on_off("bilevel_node_lp_repair_lps",
             &F::bilevel_node_lp_repair_lps,
             "Node-LP engine: the re-solves of the repair LP of a rejected "
             "incumbent candidate go to the engine",
             "", kNeedsBeersLp),
      selector("bilevel_node_relaxation", &F::bilevel_node_relaxation,
               "Node relaxation of the tree search: a name registered with "
               "beers::registerNodeRelaxation (beers/node); \"default\" is "
               "the joint LP",
               &beers::registeredNodeRelaxations),
      // Cuts.
      on_off("bilevel_compl_root_cuts", &F::bilevel_compl_root_cuts,
             "Complementarity intersection cuts at the root (global cut "
             "pool, multi-round root separation)",
             "-C"),
      on_off("bilevel_compl_node_cuts", &F::bilevel_compl_node_cuts,
             "Complementarity intersection cuts at the tree nodes (locally "
             "valid)",
             "-C"),
      // No declared dependency: the detector measures every node
      // separation round, which runs with node cuts off too (the global
      // pool's root cuts), and its "yes" acts on the parallel plunge
      // without node cuts; at one thread without node cuts it has no
      // consumer, which the registry cannot express.
      on_off("bilevel_cut_use_detector", &F::bilevel_cut_use_detector,
             "Cut-usefulness detector: decides once from the node separation "
             "rounds whether they lift the bound; yes shortens the parallel "
             "tree's plunges (more than one worker), no stops the node cuts",
             ""),
      on_off("bilevel_node_cut_globalization",
             &F::bilevel_node_cut_globalization,
             "Shifted-apex globally valid variants of the accepted node cuts "
             "enter the global cut pool",
             "HIGHS_COMPL_GLOBALIZE", "bilevel_compl_node_cuts"),
      on_off("bilevel_bound_product_cuts", &F::bilevel_bound_product_cuts,
             "Bound-product cuts on pairs with finite bounds on both sides "
             "(node lane only)",
             "HIGHS_COMPL_BPC", "bilevel_compl_node_cuts"),
      // Strong duality root block.
      on_off("bilevel_sd_root_block", &F::bilevel_sd_root_block,
             "Strong-duality root block: the aggregated rows appended to the "
             "model at the root",
             "HBS_SD_AGGREGATE_ROWS"),
      on_off("bilevel_sd_root_corners", &F::bilevel_sd_root_corners,
             "Strong-duality root block: one regime-corner row per facet "
             "family",
             "HBS_SD_AGGREGATE_CORNERS", "bilevel_sd_root_block"),
      on_off("bilevel_sd_root_ef", &F::bilevel_sd_root_ef,
             "Strong-duality root block: the extended-formulation row (and "
             "the plain probe LP its vacuity gate solves)",
             "HBS_SD_AGGREGATE_EF", "bilevel_sd_root_block"),
    };
    return kControls;
  }

  const FeatureControl*
  find_feature_control(const std::string& name)
  {
    for (const FeatureControl& c : feature_controls())
      if (name == c.name) return &c;
    return nullptr;
  }

  namespace
  {
    // set_simplex_solver_process_default ("": the built-in default)
    std::string& simplex_solver_process_default()
    {
      static std::string value;
      return value;
    }
  }  // namespace

  void set_simplex_solver_process_default(const std::string& value)
  {
    simplex_solver_process_default() = value;
  }

  void
  register_feature_control_records(std::vector<OptionRecord*>& records,
                                   FeatureControlFields& fields)
  {
    static const FeatureControlFields kDefaults;
    const bool advanced = false;
    for (const FeatureControl& c : feature_controls())
      {
        if (c.type == FeatureControlType::kBool)
          records.push_back(new OptionRecordBool(
              c.name, c.description, advanced, &(fields.*c.bool_field),
              kDefaults.*c.bool_field));
        else if (c.type == FeatureControlType::kString)
          {
            const std::string& pinned = simplex_solver_process_default();
            const bool solver =
                c.string_field == &FeatureControlFields::bilevel_simplex_solver;
            records.push_back(new OptionRecordString(
                c.name, c.description, advanced, &(fields.*c.string_field),
                solver && !pinned.empty() ? pinned
                                          : kDefaults.*c.string_field));
          }
        else
          records.push_back(new OptionRecordInt(
              c.name, c.description, advanced, &(fields.*c.mask_field),
              HighsInt{0}, kDefaults.*c.mask_field, c.mask_max));
      }
  }

  std::string
  feature_control_value(const FeatureControlFields& fields,
                        const FeatureControl& control)
  {
    if (control.type == FeatureControlType::kBool)
      return fields.*control.bool_field ? "on" : "off";
    if (control.type == FeatureControlType::kString)
      return fields.*control.string_field;
    return std::to_string((long long)(fields.*control.mask_field));
  }

  std::string
  feature_control_default(const FeatureControl& control)
  {
    static const FeatureControlFields kDefaults;
    return feature_control_value(kDefaults, control);
  }

  std::vector<std::pair<std::string, std::string>>
  simplex_solver_controls(const FeatureControlFields& fields)
  {
    static const std::string kSolver = "bilevel_simplex_solver";
    std::vector<std::pair<std::string, std::string>> out;
    for (const FeatureControl& c : feature_controls())
      {
        bool solver_control = kSolver == c.name;
        const std::string needs(c.requires);
        for (std::size_t start = 0; !solver_control && start < needs.size();)
          {
            std::size_t end = needs.find(' ', start);
            if (end == std::string::npos) end = needs.size();
            const std::string need = needs.substr(start, end - start);
            solver_control = need.substr(0, need.find('=')) == kSolver;
            start = end + 1;
          }
        if (solver_control)
          out.emplace_back(c.name, feature_control_value(fields, c));
      }
    return out;
  }

  bool
  feature_control_value_allowed(const FeatureControl& control,
                                const std::string& value)
  {
    if (control.type != FeatureControlType::kString || !control.closed ||
        !control.known_values)
      return true;
    const std::vector<std::string> values = control.known_values();
    return std::find(values.begin(), values.end(), value) != values.end();
  }

  std::string
  feature_control_values_text(const FeatureControl& control)
  {
    if (!control.known_values) return "";
    const std::vector<std::string> values = control.known_values();
    std::string out;
    for (std::size_t i = 0; i < values.size(); ++i)
      out += std::string(i == 0 ? "" : i + 1 == values.size() ? " or " : ", ") +
             "\"" + values[i] + "\"";
    return out;
  }

  bool
  feature_controls_equal(const FeatureControlFields& a,
                         const FeatureControlFields& b)
  {
    for (const FeatureControl& c : feature_controls())
      if (feature_control_value(a, c) != feature_control_value(b, c))
        return false;
    return true;
  }

  namespace
  {
    std::vector<std::string>
    split_names(const char* list)
    {
      std::vector<std::string> out;
      const std::string l(list);
      std::size_t start = 0;
      while (start < l.size())
        {
          std::size_t end = l.find(' ', start);
          if (end == std::string::npos) end = l.size();
          if (end > start) out.push_back(l.substr(start, end - start));
          start = end + 1;
        }
      return out;
    }

    bool
    control_on(const FeatureControlFields& fields, const FeatureControl& c)
    {
      if (c.type == FeatureControlType::kString)
        return fields.*c.string_field != feature_control_default(c);
      return c.type == FeatureControlType::kBool ? fields.*c.bool_field
                                                 : fields.*c.mask_field != 0;
    }
  } // namespace

  std::string
  feature_control_inactive_reason(const FeatureControlFields& fields,
                                  const FeatureControl& c, int threads)
  {
    if (c.parallel && threads == 1) return "one thread";
    if (!control_on(fields, c)) return "";
    for (const std::string& r : split_names(c.requires))
      {
        // `name=value`: a string control that must have that value.
        const std::size_t eq = r.find('=');
        const FeatureControl* dep = find_feature_control(r.substr(0, eq));
        if (!dep) continue;
        if (eq != std::string::npos
                ? feature_control_value(fields, *dep) != r.substr(eq + 1)
                : !control_on(fields, *dep))
          return "needs " + r;
      }
    return "";
  }

  std::vector<std::string>
  feature_control_banner_rows(
      const FeatureControlFields& fields, int threads,
      bool (*from_preset)(const std::string& name, const void* ctx),
      const void* ctx)
  {
    std::vector<std::string> rows;
    for (const FeatureControl& c : feature_controls())
      {
        const std::string value = feature_control_value(fields, c);
        if (value == feature_control_default(c)) continue;
        std::string origin = from_preset(c.name, ctx) ? "preset" : "explicit";
        if (c.type == FeatureControlType::kString && c.known_values)
          {
            const std::vector<std::string> known = c.known_values();
            if (std::find(known.begin(), known.end(), value) == known.end())
              origin += "; not registered, uses " + feature_control_default(c);
          }
        rows.push_back(std::string(c.name) + "=" + value + " (" + origin + ")");
      }
    if (rows.empty()) rows.push_back("all defaults");
    // No-effect rows, one per reason, in table order.  A (non-parallel)
    // control that is off itself is not listed: its setting is what the
    // run does.
    std::vector<std::pair<std::string, std::string>> groups;  // reason, names
    auto add = [&groups](const std::string& reason, const char* name) {
      for (auto& g : groups)
        if (g.first == reason)
          {
            g.second += std::string(", ") + name;
            return;
          }
      groups.emplace_back(reason, name);
    };
    for (const FeatureControl& c : feature_controls())
      {
        const std::string reason = feature_control_inactive_reason(fields, c, threads);
        if (!reason.empty()) add(reason, c.name);
      }
    for (const auto& g : groups)
      rows.push_back("no effect (" + g.first + "): " + g.second);
    return rows;
  }

  std::string
  feature_control_usage_error(
      const FeatureControlFields& fields, int threads,
      bool (*explicitly_on)(const std::string& name, const void* ctx),
      const void* ctx)
  {
    if (threads != 1) return "";
    std::string msg;
    for (const FeatureControl& c : feature_controls())
      if (c.parallel && control_on(fields, c) && explicitly_on(c.name, ctx))
        msg += std::string("Error: ") + c.name +
               "=on has no effect in a run with one thread; use -j >= 2 "
               "(or leave the control at its default).\n";
    return msg;
  }

  // rename-to-beers: off
  std::string
  renamed_environment_name(const std::string& name)
  {
    // The solver's environment variables were HBS_*, the MIP layer's own
    // ones HIGHS_COMPL_* and HIGHS_USERSOL_NODE_FREQ, and PADM's two
    // PADM_DUAL_RESOLVE and PADM_SOLVER_LOG, until Beers; they are BEERS_*
    // now (PADM's keep their PADM_ after the new prefix).  The node-LP
    // engine's HBS_PIN_* ones are BEERS_LP_*.
    if (name.rfind("HBS_PIN_", 0) == 0) return "BEERS_LP_" + name.substr(8);
    if (name.rfind("HBS_", 0) == 0) return "BEERS_" + name.substr(4);
    if (name.rfind("HIGHS_COMPL_", 0) == 0 ||
        name == "HIGHS_USERSOL_NODE_FREQ")
      return "BEERS_" + name.substr(6);
    if (name == "PADM_DUAL_RESOLVE" || name == "PADM_SOLVER_LOG")
      return "BEERS_" + name;
    return "";
  }
  // rename-to-beers: on

  std::string
  retired_environment_error()
  {
    std::string msg;
    std::set<std::string> reported;
    for (const FeatureControl& c : feature_controls())
      {
        // `replaces` lists environment names and flags; only the former
        // can be set in the environment.
        const std::string list(c.replaces);
        std::size_t start = 0;
        while (start < list.size())
          {
            std::size_t end = list.find(' ', start);
            if (end == std::string::npos) end = list.size();
            const std::string name = list.substr(start, end - start);
            start = end + 1;
            if (name.empty() || name[0] == '-') continue;
            if (std::getenv(name.c_str()) && reported.insert(name).second)
              msg += "Error: the environment variable " + name +
                     " is no longer read; use the solver option " + c.name +
                     " instead (-o " + c.name + "=<value>)" +
                     retired_hint(name) + ".\n";
          }
      }
    for (const std::string& name : removed_environment_names())
      if (std::getenv(name.c_str()) && reported.insert(name).second)
        msg += "Error: the environment variable " + name +
               " was removed and its value is fixed in the code; unset it.\n";
    // BEERS_HEUR_POOL_FRAC is read, but a number <= 0 selected the
    // root-work heuristic pool, which was removed.
    if (const char* v = std::getenv("BEERS_HEUR_POOL_FRAC"))
      {
        char* end = nullptr;
        const double x = std::strtod(v, &end);
        if (end != v && *end == '\0' && x <= 0)
          msg += std::string("Error: BEERS_HEUR_POOL_FRAC=") + v +
                 " selected the root-work heuristic pool, which was "
                 "removed; set a fraction > 0 of the time limit (default "
                 "0.05) or unset it.\n";
      }
    // Any other name under an old prefix: the solver reads it only under
    // its new spelling.
#if defined(_WIN32)
    char** env = _environ;
#elif defined(__APPLE__)
    char** env = *_NSGetEnviron();
#else
    char** env = environ;
#endif
    std::set<std::string> renamed;
    for (; env && *env; ++env)
      {
        const std::string kv(*env);
        const std::string name = kv.substr(0, kv.find('='));
        const std::string now = renamed_environment_name(name);
        if (!now.empty() && !reported.count(name)) renamed.insert(name);
      }
    for (const std::string& name : renamed)
      msg += "Error: the environment variable " + name +
             " is no longer read: environment variables now use the prefix "
             "BEERS_; " + name + " would be " +
             renamed_environment_name(name) + ".\n";
    return msg;
  }

  const std::vector<std::string>&
  removed_environment_names()
  {
    static const std::vector<std::string> kNames(
        std::begin(kRemovedEnvironment), std::end(kRemovedEnvironment));
    return kNames;
  }
} // namespace beers::core
