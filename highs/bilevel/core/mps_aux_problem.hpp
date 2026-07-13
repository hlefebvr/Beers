// -----------------------------------------------------------------------------
/// @file
/// @brief  KKT LP relaxation for LP-LP bilevel problems (no big-M).
///         Complementarity is enforced by branch-and-bound, not by
///         binary indicator variables.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_MPS_AUX_PROBLEM_CCT
#define HIGHS_BILEVEL_MPS_AUX_PROBLEM_CCT 1

#include <map>
#include <vector>
#include <utility>
#include <numeric>
#include <cmath>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <string>
#include <atomic>
#include <chrono>
#include <future>
#include <memory>
#include <cstdlib>

// HiGHS types for the user-solution callback (PADM root heuristic)
#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-parameter"
#include "Highs.h"
#pragma clang diagnostic pop

#include <bilevel/data/mip_solver_exit_codes.hpp>
#include <bilevel/data/pbc.hpp>
#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/mps_aux_data_factory.hpp>
#include <bilevel/data/model_builder.hpp>
#include <bilevel/data/model_sanity_checker.hpp>
#include <bilevel/data/solution_handler.hpp>
#include <bilevel/data/solution_checker.hpp>
#include <bilevel/data/solver_parameters.hpp>
#include <bilevel/data/default_exception.hpp>
#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/data/hgs_options.hpp>
#include <bilevel/data/sparse_matrix.hpp>
#include <bilevel/data/sparse_vector.hpp>
#include <bilevel/data/variable_vector.hpp>
#include <bilevel/core/strategy_cuts.hpp>
#include <bilevel/core/bilevel_greedy.hpp>
#include <bilevel/padm/mps_aux_problem.hpp>
#include <bilevel/padm/padm_heuristic.hpp>
#include <bilevel/padm/padm_portfolio.hpp>
#include <bilevel/padm/default_policy.hpp>
#include <bilevel/padm/silent_visitor.hpp>

namespace highs::bilevel
{
  namespace highs_bilevel
  {
    using RelaxationMode = highs::bilevel::padm_heuristic::RelaxationMode;

    class MPS_AUX_Problem
    {
    public:
      using Self = MPS_AUX_Problem;

      using Real            = double;
      using IntValue        = int;
      using Dimension       = int;
      using Count           = int;
      using Index           = int;
      using Solver_Options  = highs::bilevel::util::HGS_Options;

      using Real_Vector     = std::vector<double>;
      using Index_Vector    = std::vector<int>;
      using Count_Vector    = std::vector<int>;
      using Char_Vector     = std::vector<char>;
      using String_Vector   = std::vector<std::string>;

      using Sparse_Matrix   = highs::bilevel::util::Sparse_Matrix<Real, Dimension, Count>;
      using Sparse_Vector   = highs::bilevel::util::Sparse_Vector<Real, Dimension, Count>;
      using Variable_Vector = highs::bilevel::util::Variable_Vector<Real, Dimension, Count>;

      using Data_Factory         = highs::bilevel::util::MPS_AUX_Data_Factory;
      using Instance_Data        = highs::bilevel::util::Instance_Data<Real, Dimension, Count>;
      using Model_Builder        = highs::bilevel::util::Model_Builder;
      using Model_Sanity_Checker = highs::bilevel::util::Model_Sanity_Checker;
      using Solution_Handler     = highs::bilevel::util::Solution_Handler;
      using Solution_Checker     = highs::bilevel::util::Solution_Checker;

      // A complementarity pair: (primal_col, dual_var_idx).  For constraint and
      // (lb!=0 / ub) complementarities primal_col is an explicit slack column;
      // for the Tier-1 lb==0 case it is the lower-level variable itself.
      using Compl_Pair = std::pair<Index, Index>;

      // Kind of a complementarity pair, in lockstep with M_compl_pairs.
      enum class Compl_Kind { CONSTRAINT, VAR_LB, VAR_UB };

      MPS_AUX_Problem(std::string mps_filename, std::string aux_filename,
                      RelaxationMode relaxation_mode = RelaxationMode::LP_LP)
        : M_data()
        , M_mps_filename(mps_filename)
        , M_aux_filename(aux_filename)
        , M_first_dual_var_idx(0)
        , M_first_slack_var_idx(0)
        , M_first_lb_slack_var_idx(0)
        , M_first_ub_slack_var_idx(0)
        , M_first_aux_var_idx(0)
        , M_has_lin_sd(false)
        , M_padm_done(false)
        , M_relaxation_mode(relaxation_mode)
      {
        ::highs::bilevel::util::hgs_init(M_model);
        ::highs::bilevel::util::hgs_init(M_separation_model);
        ::highs::bilevel::util::hgs_init(M_sep_dual_model);
        Data_Factory factory(mps_filename, aux_filename);
        M_data = factory.get_instance_data();
      }

      // ---------------------------------------------------------------------
      // Model construction
      // ---------------------------------------------------------------------

      void
      build_model()
      {
        // Build HPR (upper + lower level constraints + UL objective)
        Model_Builder::hpr(M_model, M_data);
        // Relax all integer/binary variables (LP-LP mode)
        M_relax_all_vars();
        // Check model sanity
        require(M_hpr_model_is_sane());
        // Add dual lower-level variables and stationarity constraints
        M_first_dual_var_idx = ::highs::bilevel::util::hgs_num_vars(M_model);
        Model_Builder::dual_lower_level(M_model, M_data, M_first_dual_var_idx);
      }

      // Register complementarity conditions with HiGHS for native branching.
      //  * LL inequality constraints stay inequalities and are registered as
      //    row-based pairs (row_i, lambda_i) -- no slack column is created;
      //    branching forces the row active or fixes lambda_i to zero.
      //  * Variable lower bounds with lb == 0 are registered directly as
      //    (y_j, lambda_lb_j); nonzero lb and upper bounds use an explicit
      //    slack column plus its defining row.
      // All complementarity bound tightening now happens inside HiGHS presolve
      // (HPresolve::complementarityBoundTighten); there is no outer presolve.
      // Must be called after build_model().
      void
      add_complementarity_slacks()
      {
        // ---- LL primal constraints: row-based complementarity, no slack -----
        for (Index pos = 0; pos < M_data.ll_num_primal_constraints; ++pos)
          {
            Index cstr_idx = M_data.ul_num_primal_constraints + pos;
            if (::highs::bilevel::util::hgs_constr_sense(M_model, cstr_idx) != ::highs::bilevel::util::hgs_equal())
              {
                Index dual_var_idx = M_first_dual_var_idx + pos;
                M_compl_row_pairs.push_back({cstr_idx, dual_var_idx});
              }
          }

        // Explicit slack columns are now only needed for nonzero-lb and
        // upper-bound variable complementarities.
        M_first_slack_var_idx = ::highs::bilevel::util::hgs_num_vars(M_model);
        Index slack_var_idx   = M_first_slack_var_idx;

        // ---- variable lower bounds -------------------------------------------
        // Tier-1 (Strategy A): when lb_j == 0 the complementarity slack equals
        // y_j itself, so we skip the slack column and branch on y_j's own bound.
        M_first_lb_slack_var_idx = slack_var_idx;
        Count pos = 0;
        for (Index var_idx : M_data.ll_var_with_lb_idxs)
          {
            Index dual_var_idx = M_first_dual_var_idx
              + M_data.ll_num_primal_constraints
              + pos;
            Real lb = ::highs::bilevel::util::hgs_lb(M_model, var_idx);

            if (std::abs(lb) <= 1e-12)
              {
                // Drop-in: complementarity is y_j >= 0  perp  lambda_lb_j >= 0.
                M_compl_pairs.push_back({var_idx, dual_var_idx});
                M_compl_kind.push_back(Compl_Kind::VAR_LB);
              }
            else
              {
                std::string slack_name = "s_lb_" + ::highs::bilevel::util::hgs_var_name(M_model, var_idx);
                ::highs::bilevel::util::hgs_add_var(M_model, 0.0, ::highs::bilevel::util::hgs_infinity(), 0.0, ::highs::bilevel::util::hgs_continuous(), slack_name);

                // Constraint: y_j - s_lb_j = lb_j  =>  y_j = lb_j + s_lb_j
                Sparse_Vector constr;
                constr.add_entry(var_idx,       Real(1.0));
                constr.add_entry(slack_var_idx, Real(-1.0));
                ::highs::bilevel::util::hgs_add_constr(M_model, constr.num_nonzeros(), constr.indices(), constr.values(),
                                  ::highs::bilevel::util::hgs_equal(), lb, "lb_compl_constr_" + std::to_string(var_idx));

                M_compl_pairs.push_back({slack_var_idx, dual_var_idx});
                M_compl_kind.push_back(Compl_Kind::VAR_LB);
                ++slack_var_idx;
              }
            ++pos;
          }

        // ---- slacks for variable upper bounds --------------------------------
        M_first_ub_slack_var_idx = slack_var_idx;
        pos = 0;
        for (Index var_idx : M_data.ll_var_with_ub_idxs)
          {
            std::string slack_name = "s_ub_" + ::highs::bilevel::util::hgs_var_name(M_model, var_idx);
            ::highs::bilevel::util::hgs_add_var(M_model, 0.0, ::highs::bilevel::util::hgs_infinity(), 0.0, ::highs::bilevel::util::hgs_continuous(), slack_name);

            // Constraint: y_j + s_ub_j = ub_j  =>  s_ub_j = ub_j - y_j
            Sparse_Vector constr;
            constr.add_entry(var_idx,      Real(1.0));
            constr.add_entry(slack_var_idx, Real(1.0));
            Real ub = ::highs::bilevel::util::hgs_ub(M_model, var_idx);
            ::highs::bilevel::util::hgs_add_constr(M_model, constr.num_nonzeros(), constr.indices(), constr.values(),
                              ::highs::bilevel::util::hgs_equal(), ub, "ub_compl_constr_" + std::to_string(var_idx));

            // Complementarity pair (s_ub_j, lambda_ub_j)
            Index dual_var_idx = M_first_dual_var_idx
              + M_data.ll_num_primal_constraints
              + M_data.ll_num_var_with_lb
              + pos;
            M_compl_pairs.push_back({slack_var_idx, dual_var_idx});
            M_compl_kind.push_back(Compl_Kind::VAR_UB);

            ++slack_var_idx;
            ++pos;
          }

        ::highs::bilevel::util::hgs_update(M_model);

        // Register column- and row-based complementarity pairs with HiGHS.
        // Skip pairs where a side is already fixed to 0 (trivially satisfied).
        const Real eps_fixed = 1e-8;
        for (const auto& p : M_compl_pairs)
          if (::highs::bilevel::util::hgs_ub(M_model, p.first) > eps_fixed && ::highs::bilevel::util::hgs_ub(M_model, p.second) > eps_fixed)
            ::highs::bilevel::util::hgs_add_compl_pair(M_model, p.first, p.second);
        for (const auto& p : M_compl_row_pairs)
          if (::highs::bilevel::util::hgs_ub(M_model, p.second) > eps_fixed)
            ::highs::bilevel::util::hgs_add_compl_row_pair(M_model, p.first, p.second);

        // Diagnostic breakdown, gated behind an env var.
        if (std::getenv("HBS_COMPL_BREAKDOWN"))
          {
            Count n_lb = 0, n_ub = 0, lb_dropin = 0;
            for (Count k = 0; k < (Count)M_compl_pairs.size(); ++k)
              {
                if (M_compl_kind[k] == Compl_Kind::VAR_UB) { ++n_ub; continue; }
                ++n_lb;
                if (M_compl_pairs[k].first < M_first_slack_var_idx) ++lb_dropin;
              }
            std::cout << "\n[compl-breakdown] total pairs: "
                      << (M_compl_pairs.size() + M_compl_row_pairs.size()) << "\n"
                      << "  constraint (row-based): " << M_compl_row_pairs.size() << "\n"
                      << "  var lower-bnd: " << n_lb
                      << " (no-slack lb==0: " << lb_dropin << ")\n"
                      << "  var upper-bnd: " << n_ub << "\n\n";
          }
      }

      // Run HiGHS native MIP B&B (complementarity branching inside HiGHS).
      // branching_rule: 0 = max-product (default), 1 = pseudocost,
      // 2 = probe strong-branching scores (needs LP-backed probing).
      MIP_Solver_Exit_Code
      run_mip(Real time_limit, int branching_rule = 0,
              bool complementarity_root_cuts = false,
              bool complementarity_node_cuts = true,
              bool complementarity_cuts = true)
      {
        ::highs::bilevel::util::hgs_param(M_model, util::Solver_Real_Param::TIME_LIMIT, time_limit, false);
        // Parallelism (-j sets the thread count; N>1 needed for both):
        //  - background side-probe: on by default for -j N (opt out with
        //    HIGHS_COMPL_PROBE_BACKGROUND=0) -- runs the complementarity probe
        //    concurrently with the tree instead of the serial root probe
        //    blocking the root ~5s,
        //  - parallel MIP tree search: -j N + HBS_HIGHS_OPTS="parallel=on"
        //    (measured negative on <=4 cores: node inflation, net slower).
        // The tree search is NOT auto-enabled by -j because it currently hurts.
        ::highs::bilevel::util::hgs_set_int_option(M_model, "mip_complementarity_branching_rule",
                             branching_rule);
        ::highs::bilevel::util::hgs_set_bool_option(M_model, "mip_complementarity_root_cuts",
                              complementarity_root_cuts);
        ::highs::bilevel::util::hgs_set_bool_option(M_model, "mip_complementarity_node_cuts",
                              complementarity_node_cuts);
        ::highs::bilevel::util::hgs_set_bool_option(M_model, "mip_complementarity_cuts",
                              complementarity_cuts);
        if (const char* p = std::getenv("HBS_PRESOLVE"))
          ::highs::bilevel::util::hgs_set_string_option(M_model, "presolve", std::string(p));
        if (M_product_triples_registered || M_sd_template_installed)
          {
            // product-link / SD-template indices are not remapped through
            // presolve or restarts; the fork refuses presolved models
            // (Stage A -- remapping is the Stage B follow-up).
            ::highs::bilevel::util::hgs_set_string_option(M_model, "presolve", "off");
            ::highs::bilevel::util::hgs_set_bool_option(M_model, "mip_allow_restart", false);
            std::cout << "["
                      << (M_sd_template_installed ? "lazy-sd" : "product-prop")
                      << "] presolve + restarts disabled\n";
          }
        // Diagnostic: enable HiGHS analysis clocks (bitmask, see
        // HighsAnalysisLevel; 128 = MIP time, 8 = solver time, 32 = NLA time).
        if (const char* a = std::getenv("HBS_MIP_TIMING"))
          ::highs::bilevel::util::hgs_set_int_option(M_model, "highs_analysis_level",
                               std::max(128, std::atoi(a)));
        // Experiment hook: HBS_HIGHS_OPTS="opt=value,opt=value" sets
        // arbitrary HiGHS options (values parsed per option type).
        if (const char* o = std::getenv("HBS_HIGHS_OPTS"))
          {
            std::string s(o);
            for (std::size_t pos = 0; pos < s.size();)
              {
                std::size_t comma = s.find(',', pos);
                if (comma == std::string::npos) comma = s.size();
                std::string kv = s.substr(pos, comma - pos);
                std::size_t eq = kv.find('=');
                if (eq != std::string::npos)
                  ::highs::bilevel::util::hgs_set_string_option(M_model, kv.substr(0, eq),
                                          kv.substr(eq + 1));
                pos = comma + 1;
              }
          }
        // Diagnostic oracle: load a reference solution (first NumVars values of
        // a correct solve) as a MIP start.  If HiGHS accepts it, the optimum is
        // feasible and only unreachable by branching; if rejected, a check
        // discards it.
        if (const char* fp = std::getenv("HBS_LOAD_SOL"))
          {
            std::ifstream in(fp);
            Real_Vector vals;
            Real v;
            while (in >> v) vals.push_back(v);
            Dimension n = ::highs::bilevel::util::hgs_num_vars(M_model);
            if ((Dimension)vals.size() >= n)
              {
                vals.resize(n);
                M_mip_start = vals;
                std::cout << "[load-sol] MIP start with " << n << " values\n";
              }
          }
        if (const char* wp = std::getenv("HBS_WRITE_MODEL"))
          {
            ::highs::bilevel::util::hgs_write(M_model, wp);
            std::cout << "[write-model] KKT model written to " << wp << "\n";
          }
        // Companion dump for offline cut prototyping: the registered
        // complementarity pairs in the written model's index space, using
        // the same fixed-side filter as the registration above.
        // Lines: "C <col_s> <col_lambda>" and "R <row> <col_lambda>".
        if (const char* pp = std::getenv("HBS_WRITE_PAIRS"))
          {
            std::ofstream out(pp);
            const Real eps_fixed = 1e-8;
            for (const auto& p : M_compl_pairs)
              if (::highs::bilevel::util::hgs_ub(M_model, p.first) > eps_fixed &&
                  ::highs::bilevel::util::hgs_ub(M_model, p.second) > eps_fixed)
                out << "C " << p.first << " " << p.second << "\n";
            for (const auto& p : M_compl_row_pairs)
              if (::highs::bilevel::util::hgs_ub(M_model, p.second) > eps_fixed)
                out << "R " << p.first << " " << p.second << "\n";
            std::cout << "[write-pairs] pairs written to " << pp << "\n";
          }
        ::highs::bilevel::util::hgs_optimize(M_model, M_mip_start);
        // Diagnostic: dump the full KKT-space solution (all columns) so it
        // can serve as a reference point for cut-validity checks
        // (HIGHS_COMPL_CUT_CHECK_SOL in HighsComplementarityCuts).
        if (const char* sp = std::getenv("HBS_WRITE_SOL"))
          {
            std::ofstream out(sp);
            // Full precision: default 6 digits leaves ~1e-5 residuals
            // that get the solution rejected when re-loaded as a MIP
            // start.
            out.precision(17);
            for (Index i = 0; i < ::highs::bilevel::util::hgs_num_vars(M_model); ++i)
              out << ::highs::bilevel::util::hgs_x(M_model, i) << "\n";
            std::cout << "[write-sol] solution written to " << sp << "\n";
          }
        return ::highs::bilevel::util::hgs_status(M_model);
      }

      Real         mip_obj_val()    const { return ::highs::bilevel::util::hgs_obj_val(M_model); }
      Real         mip_dual_bound() const { return ::highs::bilevel::util::hgs_mip_dual_bound(M_model); }
      int64_t      mip_node_count() const { return ::highs::bilevel::util::hgs_mip_node_count(M_model); }

      // Accessors for debugging
      const std::vector<Compl_Pair>& compl_pairs() const { return M_compl_pairs; }
      Dimension num_vars() const { return ::highs::bilevel::util::hgs_num_vars(M_model); }

      Real_Vector
      mip_solution() const
      {
        Real_Vector sol(::highs::bilevel::util::hgs_num_vars(M_model));
        for (Index i = 0; i < ::highs::bilevel::util::hgs_num_vars(M_model); ++i)
          sol[i] = ::highs::bilevel::util::hgs_x(M_model, i);
        return sol;
      }

      // ---------------------------------------------------------------------
      // Strategy-value root cuts (family-structural; see strategy_cuts.hpp).
      //
      // Strict structural detection of the consensus-interdiction (KNP
      // tree-*) family, then a Kelley closure loop on a fresh HPR LP whose
      // separated cuts -- linear minorants of the follower value function,
      // valid at every bilevel-feasible point -- are added to the B&B
      // model.  No-op (one O(nnz) scan) on non-matching instances.
      // Must be called after add_complementarity_slacks() (row indices of
      // the registered pairs must not shift) -- cuts are appended, existing
      // indices are unchanged -- and after configure() (thread scheduler).
      // ---------------------------------------------------------------------
      Count
      add_strategy_value_root_cuts(Real bnb_time_limit, Count threads)
      {
        Highs kel; ::highs::bilevel::util::hgs_init(kel);
        ::highs::bilevel::util::hgs_param(kel, util::Solver_Int_Param::NUM_THREADS, IntValue(threads),
                  false);
        ::highs::bilevel::util::hgs_param(kel, util::Solver_Int_Param::OUTPUT_FLAG, IntValue(0), false);
        // rows are appended between solves: keep the basis warm
        ::highs::bilevel::util::hgs_param(kel, util::Solver_Int_Param::PRESOLVE, IntValue(0), false);
        Model_Builder::hpr(kel, M_data);
        for (Index v = 0; v < M_data.num_primal_vars; ++v)
          {
            const char vtype = ::highs::bilevel::util::hgs_vtype(kel, v);
            if (vtype == ::highs::bilevel::util::hgs_integer() || vtype == ::highs::bilevel::util::hgs_binary())
              ::highs::bilevel::util::hgs_vtype(kel, v, ::highs::bilevel::util::hgs_continuous());
          }
        ::highs::bilevel::util::hgs_update(kel);
        const Real time_cap =
          std::min(Real(30), std::max(Real(5), Real(0.1) * bnb_time_limit));
        return strategy_cuts::add_root_cuts(M_model, kel, M_data, time_cap);
      }

      // ---------------------------------------------------------------------
      // PADM root heuristic
      //
      // Registered as a HiGHS user-solution callback: at the end of root-node
      // evaluation the fork publishes the root LP point (postsolved to the
      // original KKT space), PADM is warm-started from its dual block, and a
      // bilevel feasible PADM point is handed back as the first incumbent.
      // The PADM 1st model is exactly the KKT primal block (x, y) and its
      // 2nd model is exactly the dual block (row duals, lb duals, ub duals),
      // so both directions of the mapping are direct copies.
      // ---------------------------------------------------------------------

      struct Padm_Root_Options
      {
        int   mode            = 1;        //< 0=off, 1=first feasible, 2=partial minimum, 3=objective-cut rounds
        Real  initial_penalty = Real(0);  //< 0 => scale-aware default
        Real  time_limit      = Real(0);  //< seconds; 0 => 10% of the B&B time limit
        Count max_iteration   = Count(200);
        Real  bnb_time_limit  = Real(3600);
        Count threads         = Count(1);
        bool  verbose         = false;
        bool  ipm_init        = false;    //< barrier for each model's first solve
        bool  seed_primal     = false;    //< seed root (x,y), open with the 2nd problem
        int   local_improve   = 0;        //< improvement locality: 0=plain cut, 1=box, 2=pattern
        int   node_freq       = 0;        //< re-run PADM every K-th open node (0 = root only)
        int   node_min_depth  = 0;        //< nodes shallower than this neither fire nor count
        bool  node_pattern    = false;    //< node runs fix the node point's pattern
      };

      void
      setup_padm_root_heuristic(const Padm_Root_Options& opts)
      {
        // Greedy follower-response heuristic, peer of PADM.  Thread policy:
        //   j == 1 : PADM only (greedy off) -- no spare thread to run it on.
        //   j >= 2 : greedy uses 1 thread, the remaining j-1 go to the PADM
        //            portfolio (see n_workers in M_padm_run_root).
        // HBS_GREEDY=0 opts out entirely.
        M_greedy_enabled = opts.threads >= 2;
        if (const char* g = std::getenv("HBS_GREEDY"))
          if (std::atoi(g) == 0)
            M_greedy_enabled = false;

        if (opts.mode == 0 && !M_greedy_enabled)
          return;
        if (M_relaxation_mode != RelaxationMode::LP_LP)
          {
            if (opts.mode != 0)
              std::cout << "[padm-root] disabled (requires lp-lp relaxation)\n";
            if (M_greedy_enabled)
              std::cout << "[greedy-root] disabled (requires lp-lp "
                           "relaxation)\n";
            return;
          }
        M_padm_opts = opts;

        if (M_greedy_enabled)
          {
            M_greedy.reset(new Greedy_Heuristic(M_model, M_data));
            if (!M_greedy->ok())
              {
                std::cout << "[greedy-root] no lower level detected; "
                             "disabled\n";
                M_greedy.reset();
                M_greedy_enabled = false;
              }
          }

        // the fork publishes the node LP point at every K-th evaluated open
        // node when this is set (read in the fork's runSetup), optionally
        // gated to nodes at or below a minimum depth
        if (opts.mode != 0 && opts.node_freq > 0)
          setenv("HIGHS_USERSOL_NODE_FREQ",
                 std::to_string(opts.node_freq).c_str(), 1);
        if (opts.mode != 0 && opts.node_min_depth > 0)
          setenv("HIGHS_USERSOL_MIN_DEPTH",
                 std::to_string(opts.node_min_depth).c_str(), 1);
        Highs& highs = M_model;
        highs.setCallback(
          [this](int callback_type, const std::string&,
                 const HighsCallbackOutput* data_out,
                 HighsCallbackInput* data_in, void*)
          {
            if (callback_type == kCallbackMipUserSolution)
              M_padm_callback(data_out, data_in);
          },
          nullptr);
        highs.startCallback(kCallbackMipUserSolution);
      }

      // ---------------------------------------------------------------------
      // Optional: linearized SD (valid inequality) + McCormick overestimators
      // ---------------------------------------------------------------------

      // Build the linearized SD row (z auxiliaries + lin_sd) into an
      // arbitrary target model with the same primal/dual column layout as
      // M_model; returns the index of the first z column.  Shared by the
      // -R path (target = M_model) and the auto-SD probe (target = a plain
      // LP side copy).
      Index
      add_linearized_sd_to(Highs& m)
      {
        Sparse_Vector vi_coeffs;

        // d_l^T y
        for (Count p = 0; p < M_data.dl.num_nonzeros(); ++p)
          vi_coeffs.add_entry(M_data.dl.index(p), M_data.dl.value(p));

        // -b^T lambda
        for (Count p = 0; p < M_data.b.num_nonzeros(); ++p)
          {
            Index cstr_pos   = M_data.b.index(p) - M_data.ul_num_primal_constraints;
            Index dual_idx   = M_data.num_primal_vars + cstr_pos;
            vi_coeffs.add_entry(dual_idx, -M_data.b.value(p));
          }

        // lb^T lambda_lb
        for (Index p = 0; p < M_data.ll_num_var_with_lb; ++p)
          {
            Index dual_idx = M_data.num_primal_vars + M_data.ll_num_primal_constraints + p;
            Real  coeff    = ::highs::bilevel::util::hgs_lb(m, M_data.ll_var_with_lb_idxs[p]);
            vi_coeffs.add_entry(dual_idx, coeff);
          }

        // -ub^T lambda_ub
        for (Index p = 0; p < M_data.ll_num_var_with_ub; ++p)
          {
            Index dual_idx = M_data.num_primal_vars
              + M_data.ll_num_primal_constraints
              + M_data.ll_num_var_with_lb
              + p;
            Real coeff = -::highs::bilevel::util::hgs_ub(m, M_data.ll_var_with_ub_idxs[p]);
            vi_coeffs.add_entry(dual_idx, coeff);
          }

        // non-zero Ci rows
        std::vector<bool> non_zero_rows(M_data.ll_num_primal_constraints, false);
        for (Count p = 0; p < M_data.C.num_nonzeros(); ++p)
          non_zero_rows[M_data.C.row(p) - M_data.ul_num_primal_constraints] = true;

        // z_i auxiliary variables
        const Index first_aux = ::highs::bilevel::util::hgs_num_vars(m);
        for (Index p = 0; p < M_data.ll_num_primal_constraints; ++p)
          {
            ::highs::bilevel::util::hgs_add_var(m, -::highs::bilevel::util::hgs_infinity(), ::highs::bilevel::util::hgs_infinity(), 0.0,
                     ::highs::bilevel::util::hgs_continuous(), "z_" + std::to_string(p));
            if (non_zero_rows[p])
              vi_coeffs.add_entry(first_aux + p, Real(1.0));
          }

        ::highs::bilevel::util::hgs_add_constr(m, vi_coeffs.num_nonzeros(),
                    vi_coeffs.indices(), vi_coeffs.values(),
                    ::highs::bilevel::util::hgs_greater_equal(), Real(0.0), "lin_sd");
        ::highs::bilevel::util::hgs_update(m);
        return first_aux;
      }

      void
      add_linearized_sd()
      {
        M_first_aux_var_idx = add_linearized_sd_to(M_model);
        M_has_lin_sd = true;

        // HBS_PRODUCT_PROP=1: register the product links z_p = lambda_p *
        // (C_p x) with HiGHS, so the B&B tightens the z bounds node-locally
        // (interval products over the local domain) instead of relying only
        // on the root-time McCormick coefficients.  run_mip disables
        // presolve and restarts when links are registered (no index remap).
        if (const char* pp = std::getenv("HBS_PRODUCT_PROP"))
          if (std::atoi(pp) != 0)
            register_product_triples();
      }

      // Register the product links z_p = lambda_p * (C_p x) with HiGHS,
      // driving both node-local z-bound propagation (propagateProductTriples)
      // and the lazy McCormick separator (HighsProductMcCormickCuts).
      // z columns must already exist (add_linearized_sd_to set them at
      // M_first_aux_var_idx).  run_mip disables presolve and restarts when
      // links are registered (indices are not remapped).
      // tight_cix: also compute and attach root-LP bounds on each C_p x
      // (max/min over the HPR relaxation) -- far tighter than the interval
      // bounds the separator would otherwise use, and the dominant term in
      // the McCormick cut quality.  Requires the separation model.
      void
      register_product_triples(bool tight_cix = false)
      {
        std::vector<Sparse_Vector> C_rows(M_data.ll_num_primal_constraints);
        for (Count p = 0; p < M_data.C.num_nonzeros(); ++p)
          C_rows[M_data.C.row(p) - M_data.ul_num_primal_constraints]
            .add_entry(M_data.C.col(p), M_data.C.value(p));
        if (tight_cix) setup_separation_model();
        const Real inf = std::numeric_limits<Real>::infinity();
        Count registered = 0;
        for (Index p = 0; p < M_data.ll_num_primal_constraints; ++p)
          {
            if (C_rows[p].num_nonzeros() == 0) continue;
            Real cix_lb = -inf, cix_ub = inf;
            if (tight_cix)
              {
                cix_ub = M_optimize_over(M_separation_model, C_rows[p],
                                         ::highs::bilevel::util::hgs_maximize());
                cix_lb = M_optimize_over(M_separation_model, C_rows[p],
                                         ::highs::bilevel::util::hgs_minimize());
              }
            ::highs::bilevel::util::hgs_add_product_triple(M_model, M_first_aux_var_idx + p,
                                     M_data.num_primal_vars + p,
                                     C_rows[p].num_nonzeros(),
                                     C_rows[p].indices(),
                                     C_rows[p].values(),
                                     cix_lb, cix_ub);
            ++registered;
          }
        M_product_triples_registered = registered > 0;
        std::cout << "[product-links] registered " << registered
                  << " z = lambda*(Cx) links"
                  << (tight_cix ? " (tight root Cix bounds)" : "") << "\n";
      }

      // Lazy-SD scaffold (auto-SD mode 3): the lin_sd row + z columns +
      // product links, but NO static McCormick overestimator rows -- the
      // HighsProductMcCormickCuts separator adds only the violated facets,
      // with the box taken live from the domain (so they sharpen as redcost
      // fixing tightens lambda and node domains tighten x).  This is the
      // "one generic scaffold, cuts added along the way only when they cut"
      // design; contrast add_linearized_sd + add_initial_*_overestimators,
      // which freezes 2*m_C dense rows into every node LP.
      void
      setup_lazy_sd()
      {
        M_first_aux_var_idx = add_linearized_sd_to(M_model);
        M_has_lin_sd = true;
        register_product_triples(/*tight_cix=*/true);
      }

      // z-FREE lazy SD (no probe): install a projected-cut template -- the
      // base linear form of the SD inequality plus the per-link data -- and
      // let HighsSdProjectedCuts separate McCormick cuts on demand.  No z
      // columns, no lin_sd row, no product links enter the model, so it
      // stays a plain KKT model (the SD-structure x presolve-off blowup
      // that sank the z-persistent mode cannot occur).  The separator
      // self-gates by violation, so no root probe is needed.
      void
      setup_lazy_sd_projected()
      {
        setup_separation_model();

        // Base linear form:  d_l^T y - b^T lambda + lb^T lambda_lb
        //                    - ub^T lambda_ub.
        Index_Vector base_idx;
        Real_Vector  base_val;
        auto push = [&](Index j, Real v) {
          if (v != Real(0.0)) { base_idx.push_back(j); base_val.push_back(v); }
        };
        for (Count p = 0; p < M_data.dl.num_nonzeros(); ++p)
          push(M_data.dl.index(p), M_data.dl.value(p));
        for (Count p = 0; p < M_data.b.num_nonzeros(); ++p)
          push(M_data.num_primal_vars
                 + (M_data.b.index(p) - M_data.ul_num_primal_constraints),
               -M_data.b.value(p));
        for (Index p = 0; p < M_data.ll_num_var_with_lb; ++p)
          push(M_data.num_primal_vars + M_data.ll_num_primal_constraints + p,
               ::highs::bilevel::util::hgs_lb(M_model, M_data.ll_var_with_lb_idxs[p]));
        for (Index p = 0; p < M_data.ll_num_var_with_ub; ++p)
          push(M_data.num_primal_vars + M_data.ll_num_primal_constraints
                 + M_data.ll_num_var_with_lb + p,
               -::highs::bilevel::util::hgs_ub(M_model, M_data.ll_var_with_ub_idxs[p]));

        // Per-link data: u = lambda_p, expr = C_p x, with tight root-LP
        // bounds on C_p x.
        std::vector<Sparse_Vector> C_rows(M_data.ll_num_primal_constraints);
        for (Count p = 0; p < M_data.C.num_nonzeros(); ++p)
          C_rows[M_data.C.row(p) - M_data.ul_num_primal_constraints]
            .add_entry(M_data.C.col(p), M_data.C.value(p));

        std::vector<Index> link_u;
        std::vector<Index_Vector> link_expr_idx;
        std::vector<Real_Vector> link_expr_val;
        Real_Vector link_expr_lb, link_expr_ub, link_u_lb, link_u_ub;
        for (Index p = 0; p < M_data.ll_num_primal_constraints; ++p)
          {
            if (C_rows[p].num_nonzeros() == 0) continue;
            link_u.push_back(M_data.num_primal_vars + p);
            link_expr_idx.push_back(C_rows[p].indices());
            link_expr_val.push_back(C_rows[p].values());
            link_expr_ub.push_back(M_optimize_over(
                M_separation_model, C_rows[p], ::highs::bilevel::util::hgs_maximize()));
            link_expr_lb.push_back(M_optimize_over(
                M_separation_model, C_rows[p], ::highs::bilevel::util::hgs_minimize()));
            // LP-optimized bounds on lambda_p over the dual-feasibility
            // relaxation (dual-block model; its columns start at 0, so the
            // dual index p maps directly).  These, not the domain [0,inf],
            // are what make the McCormick cut bite (see HighsSdLink).
            Sparse_Vector lv;
            lv.add_entry(Index(p), Real(1.0));
            link_u_ub.push_back(
                M_optimize_over(M_sep_dual_model, lv, ::highs::bilevel::util::hgs_maximize()));
            link_u_lb.push_back(
                M_optimize_over(M_sep_dual_model, lv, ::highs::bilevel::util::hgs_minimize()));
          }

        ::highs::bilevel::util::hgs_set_sd_template(M_model, base_idx, base_val, Real(0.0), link_u,
                              link_expr_idx, link_expr_val, link_expr_lb,
                              link_expr_ub, link_u_lb, link_u_ub);
        M_sd_template_installed = true;

        // Primitive validation: at a KNOWN bilevel-feasible reference point
        // (HIGHS_COMPL_CUT_CHECK_SOL, presolve off) the full SD expression
        // base + sum lambda_i*(C_i x) must be ~0 (strong duality holds).  A
        // large value here would mean the base form / index mapping is
        // wrong; ~0 confirms it and shows the +big at the relaxation point
        // is just the duality gap.
        if (const char* rp = std::getenv("HIGHS_COMPL_CUT_CHECK_SOL"))
          {
            std::ifstream in(rp);
            std::vector<double> ref;
            double v;
            while (in >> v) ref.push_back(v);
            if ((Index)ref.size() >= ::highs::bilevel::util::hgs_num_vars(M_model))
              {
                double sd = 0.0, lin = 0.0;
                for (Count k = 0; k < (Count)base_idx.size(); ++k)
                  lin += base_val[k] * ref[base_idx[k]];
                sd = lin;
                for (Count i = 0; i < (Count)link_u.size(); ++i)
                  {
                    double w = 0.0;
                    for (Count k = 0; k < (Count)link_expr_idx[i].size(); ++k)
                      w += link_expr_val[i][k] * ref[link_expr_idx[i][k]];
                    sd += ref[link_u[i]] * w;
                  }
                // Also the Cx-bound-replaced expressions at the reference,
                // to decide the valid direction empirically: base + sum
                // lam_i*(Cix)^+ (upper) and base + sum lam_i*(Cix)^- (lower).
                // The user's cut is  lam'b - lam'(Cx)^+ - f'y >= 0, i.e.
                // (my sign) base + sum lam*(Cix)^+ <= 0 -- valid iff <= 0
                // here.
                double sd_up = lin, sd_lo = lin;
                for (Count i = 0; i < (Count)link_u.size(); ++i) {
                  const double lam = ref[link_u[i]];
                  if (link_expr_ub[i] < std::numeric_limits<Real>::infinity())
                    sd_up += lam * link_expr_ub[i];
                  if (link_expr_lb[i] > -std::numeric_limits<Real>::infinity())
                    sd_lo += lam * link_expr_lb[i];
                }
                std::cout << "[lazy-sd-check] at reference: base = " << lin
                          << ", base+sum lam*Cx = " << sd
                          << ", base+sum lam*(Cix)^+ = " << sd_up
                          << ", base+sum lam*(Cix)^- = " << sd_lo
                          << " (user's cut valid iff base+sum lam*(Cix)^+ <= 0)\n";
              }
          }
        std::cout << "[lazy-sd] installed projected-cut template: "
                  << link_u.size() << " links\n";
      }

      void
      setup_separation_model()
      {
        if (M_sep_ready) return;
        M_sep_ready = true;
        // The overestimator bound LPs (M_optimize_over) differ only in the
        // objective, and every objective lives entirely in ONE block: Cix
        // bounds in the primal (HPR) block, lambda bounds in the dual
        // block.  The blocks are independent polyhedra, so a combined model
        // makes the simplex wander the objective-free block's degenerate
        // subspace (observed: 2-5s per 400-column bound LP, ~130s of -R
        // construction on bmilplib_110_10).  Keep them as two models.
        // Recipe as for the hpr model: presolve off (a re-presolve per
        // objective swap discards the warm basis) and primal simplex,
        // whose hot start survives objective flips.
        ::highs::bilevel::util::hgs_param(M_separation_model, util::Solver_Int_Param::PRESOLVE,
                                 IntValue(0), false);
        ::highs::bilevel::util::hgs_set_int_option(M_separation_model, "simplex_strategy", 4);
        Model_Builder::hpr(M_separation_model, M_data);
        // Relax integrality (as the Slater aux LPs do): the builder carries
        // the original variable types, so on (mixed-)integer instances every
        // bound "LP" was silently a full MIP solve (1-4s each on
        // bmilplib_110_10).  LP-relaxation bounds remain valid: the
        // relaxation contains every bilevel-feasible point.
        for (Index v = 0; v < M_data.num_primal_vars; ++v)
          {
            const char vtype = ::highs::bilevel::util::hgs_vtype(M_separation_model, v);
            if (vtype == ::highs::bilevel::util::hgs_integer()
                || vtype == ::highs::bilevel::util::hgs_binary())
              ::highs::bilevel::util::hgs_vtype(M_separation_model, v, ::highs::bilevel::util::hgs_continuous());
          }
        ::highs::bilevel::util::hgs_update(M_separation_model);
        ::highs::bilevel::util::hgs_param(M_sep_dual_model, util::Solver_Int_Param::PRESOLVE,
                               IntValue(0), false);
        ::highs::bilevel::util::hgs_set_int_option(M_sep_dual_model, "simplex_strategy", 4);
        Model_Builder::dual_lower_level(M_sep_dual_model, M_data, Index(0));

        M_C_rows_for_primal_var_idxs.resize(M_data.ll_num_primal_constraints);
        for (Count p = 0; p < M_data.C.num_nonzeros(); ++p)
          {
            Index row = M_data.C.row(p);
            Index col = M_data.C.col(p);
            Real  val = M_data.C.value(p);
            Index ll_pos = row - M_data.ul_num_primal_constraints;
            M_C_rows_for_primal_var_idxs[ll_pos].add_entry(col, val);
          }
      }

      Count
      add_initial_first_overestimators(bool initial_lambda_bounds)
      {
        return add_first_oes_to(M_model, M_first_aux_var_idx,
                                initial_lambda_bounds);
      }

      Count
      add_initial_second_overestimators()
      {
        return add_second_oes_to(M_model, M_first_aux_var_idx);
      }

      // Parametrized OE builders (shared by -R and the auto-SD probe).
      // Besides adding the overestimator rows to the target model, the
      // per-row bound data (Cix+/-, lambda-/+) is retained in members so
      // the projected z-free SD cut can be assembled afterwards.
      Count
      add_first_oes_to(Highs& m, Index first_aux,
                       bool initial_lambda_bounds)
      {
        Count first_oes = 0;
        const Index n_ll = M_data.ll_num_primal_constraints;
        M_vi_cix_plus.assign(n_ll, Real(0.0));
        M_vi_lam_lo.assign(n_ll, Real(0.0));

        for (Index p = 0; p < n_ll; ++p)
          {
            const Sparse_Vector& C_i = M_C_rows_for_primal_var_idxs[p];
            if (C_i.num_nonzeros() != 0)
              M_vi_cix_plus[p] = M_optimize_over(M_separation_model, C_i,
                                                 ::highs::bilevel::util::hgs_maximize());
          }

        for (Index p = 0; p < n_ll; ++p)
          {
            const Sparse_Vector& C_i = M_C_rows_for_primal_var_idxs[p];
            if (C_i.num_nonzeros() == 0) continue;

            Sparse_Vector oe;
            Real rhs = Real(0.0);

            oe.add_entry(first_aux + p, Real(1.0));

            Real Cix_plus    = M_vi_cix_plus[p];
            Index dual_idx   = M_data.num_primal_vars + p;

            if (Cix_plus != 0)
              oe.add_entry_with_tolerance(dual_idx, -Cix_plus);

            if (!initial_lambda_bounds)
              {
                // Dual-block model: its variables start at 0, so the dual
                // index drops the primal offset.
                Sparse_Vector lv;
                lv.add_entry(dual_idx - M_data.num_primal_vars, Real(1.0));
                Real lami_minus = M_optimize_over(M_sep_dual_model, lv,
                                                  ::highs::bilevel::util::hgs_minimize());
                M_vi_lam_lo[p] = lami_minus;
                if (lami_minus != 0)
                  for (Count e = 0; e < C_i.num_nonzeros(); ++e)
                    oe.add_entry_with_tolerance(C_i.index(e),
                                               -lami_minus * C_i.value(e));
                rhs = -lami_minus * Cix_plus;
              }

            ::highs::bilevel::util::hgs_add_constr(m, oe.num_nonzeros(), oe.indices(), oe.values(),
                        ::highs::bilevel::util::hgs_less_equal(), rhs);
            ++first_oes;
          }
        return first_oes;
      }

      Count
      add_second_oes_to(Highs& m, Index first_aux)
      {
        Count second_oes = 0;
        const Index n_ll = M_data.ll_num_primal_constraints;
        M_vi_lam_hi.assign(n_ll, ::highs::bilevel::util::hgs_infinity());
        M_vi_cix_minus.assign(n_ll, Real(0.0));
        for (Index p = 0; p < n_ll; ++p)
          {
            Index dual_idx = M_data.num_primal_vars + p;
            // Dual-block model: variables start at 0 (no primal offset).
            Sparse_Vector lv;
            lv.add_entry(Index(p), Real(1.0));
            Real lami_plus = M_optimize_over(M_sep_dual_model, lv,
                                             ::highs::bilevel::util::hgs_maximize());
            M_vi_lam_hi[p] = lami_plus;

            const Sparse_Vector& C_i = M_C_rows_for_primal_var_idxs[p];
            if (lami_plus == ::highs::bilevel::util::hgs_infinity() || C_i.num_nonzeros() == 0)
              continue;

            Sparse_Vector oe;
            oe.add_entry(first_aux + p, Real(1.0));

            if (lami_plus != 0)
              for (Count e = 0; e < C_i.num_nonzeros(); ++e)
                oe.add_entry_with_tolerance(C_i.index(e), -lami_plus * C_i.value(e));

            Real Cix_minus = M_optimize_over(M_separation_model, C_i,
                                             ::highs::bilevel::util::hgs_minimize());
            M_vi_cix_minus[p] = Cix_minus;
            if (Cix_minus != 0)
              oe.add_entry_with_tolerance(dual_idx, -Cix_minus);

            Real rhs = -lami_plus * Cix_minus;
            ::highs::bilevel::util::hgs_add_constr(m, oe.num_nonzeros(), oe.indices(), oe.values(),
                        ::highs::bilevel::util::hgs_less_equal(), rhs);
            ++second_oes;
          }
        return second_oes;
      }

      // ---------------------------------------------------------------------
      // Auto-SD probe (HBS_AUTO_R): measure the SD block's root-LP lift on a
      // plain-LP side copy; when it crosses the threshold, seed the projected
      // z-free SD cut into the MIP cut pool (mode 1) or add the full static
      // -R block (mode 2).  Returns whether the probe fired (the caller then
      // also enables root intersection-cut separation, which the composition
      // matrix showed to synergize with the SD rows).
      // ---------------------------------------------------------------------
      bool
      auto_sd_probe_and_seed(Count threads, Real lift_frac, int mode,
                             Real probe_time_limit = Real(10.0))
      {
        const bool log = std::getenv("HBS_AUTO_R_LOG") != nullptr;

        // Side copy solving as a plain LP: strip every complementarity
        // metadata item (pairs would route it to the MIP solver; product
        // triples forbid presolve).
        Highs side; ::highs::bilevel::util::hgs_init(side); side.passModel(M_model.getModel());
        ::highs::bilevel::util::hgs_clear_compl_data(side);
        ::highs::bilevel::util::hgs_param(side, util::Solver_Int_Param::NUM_THREADS, IntValue(threads), false);
        ::highs::bilevel::util::hgs_param(side, util::Solver_Int_Param::OUTPUT_FLAG, IntValue(0), false);
        // Cap the probe: a side LP hitting this limit returns non-optimal
        // and the probe declines to fire -- zero risk, bounded overhead.
        ::highs::bilevel::util::hgs_param(side, util::Solver_Real_Param::TIME_LIMIT, probe_time_limit,
                   false);

        ::highs::bilevel::util::hgs_optimize(side);
        if (::highs::bilevel::util::hgs_status(side) != MIP_Solver_Exit_Code::OPTIMAL)
          {
            if (log) std::cerr << "[auto-R] side LP not optimal -- no fire\n";
            return false;
          }
        const Real bound_0 = ::highs::bilevel::util::hgs_obj_val(side);

        setup_separation_model();
        const Index first_aux = add_linearized_sd_to(side);
        add_first_oes_to(side, first_aux, /*initial_lambda_bounds=*/false);
        add_second_oes_to(side, first_aux);

        ::highs::bilevel::util::hgs_optimize(side);
        if (::highs::bilevel::util::hgs_status(side) != MIP_Solver_Exit_Code::OPTIMAL)
          {
            if (log) std::cerr << "[auto-R] side SD-LP not optimal -- no fire\n";
            return false;
          }
        const Real bound_R = ::highs::bilevel::util::hgs_obj_val(side);

        const Real lift = bound_R - bound_0;   // minimization: bound rises
        const Real rel  = lift / std::max(Real(1.0), std::abs(bound_0));
        const bool fired = rel >= lift_frac;
        std::cout << "[auto-R] SD root lift " << lift << " (bound "
                  << bound_0 << " -> " << bound_R << ", rel "
                  << rel * 100.0 << "%): "
                  << (fired ? (mode == 3 ? "lazy SD scaffold + root cuts"
                               : mode == 2 ? "adding static -R block + root cuts"
                                           : "seeding projected SD cut + root cuts")
                            : "below threshold, default path")
                  << "\n";
        if (!fired) return false;

        if (mode == 3)
          {
            // Lazy mode: install the scaffold (lin_sd + z + product links)
            // and let the McCormick separator add only violated facets with
            // live domain bounds.  No static overestimator rows.
            setup_lazy_sd();
            return true;
          }

        if (mode == 2)
          {
            // Full static -R block on the main model (recomputes the bound
            // LPs -- warm and sub-millisecond).
            add_linearized_sd();
            add_initial_first_overestimators(false);
            add_initial_second_overestimators();
            return true;
          }

        // Mode 1: projected z-free SD cut from the side-LP point.  For each
        // coupled row substitute the overestimator that is TIGHTER at the
        // point; validity holds for ANY selection since each overestimator
        // dominates the bilinear term over its (feasibility-valid) box.
        const Index n_vars = M_data.num_primal_vars
          + M_data.ll_num_primal_constraints
          + M_data.ll_num_var_with_lb + M_data.ll_num_var_with_ub;
        Real_Vector coeff(n_vars, Real(0.0));
        Real constant = Real(0.0);

        // Base terms of lin_sd (everything except the z block).
        for (Count p = 0; p < M_data.dl.num_nonzeros(); ++p)
          coeff[M_data.dl.index(p)] += M_data.dl.value(p);
        for (Count p = 0; p < M_data.b.num_nonzeros(); ++p)
          {
            Index cstr_pos = M_data.b.index(p) - M_data.ul_num_primal_constraints;
            coeff[M_data.num_primal_vars + cstr_pos] -= M_data.b.value(p);
          }
        for (Index p = 0; p < M_data.ll_num_var_with_lb; ++p)
          coeff[M_data.num_primal_vars + M_data.ll_num_primal_constraints + p]
            += ::highs::bilevel::util::hgs_lb(M_model, M_data.ll_var_with_lb_idxs[p]);
        for (Index p = 0; p < M_data.ll_num_var_with_ub; ++p)
          coeff[M_data.num_primal_vars + M_data.ll_num_primal_constraints
                + M_data.ll_num_var_with_lb + p]
            -= ::highs::bilevel::util::hgs_ub(M_model, M_data.ll_var_with_ub_idxs[p]);

        // Per coupled row: pick the pointwise-tighter overestimator.
        Real proj_at_point = Real(0.0);
        Real linsd_at_point = Real(0.0);
        for (Index j = 0; j < n_vars; ++j)
          if (coeff[j] != 0.0) linsd_at_point += coeff[j] * ::highs::bilevel::util::hgs_x(side, j);
        proj_at_point = linsd_at_point;

        const Real inf = ::highs::bilevel::util::hgs_infinity();
        for (Index p = 0; p < M_data.ll_num_primal_constraints; ++p)
          {
            const Sparse_Vector& C_i = M_C_rows_for_primal_var_idxs[p];
            if (C_i.num_nonzeros() == 0) continue;
            const Index dual_idx = M_data.num_primal_vars + p;
            const Real lam_val = ::highs::bilevel::util::hgs_x(side, dual_idx);
            Real cix_val = Real(0.0);
            for (Count e = 0; e < C_i.num_nonzeros(); ++e)
              cix_val += C_i.value(e) * ::highs::bilevel::util::hgs_x(side, C_i.index(e));

            const Real oe1 = M_vi_cix_plus[p] * lam_val
              + M_vi_lam_lo[p] * cix_val - M_vi_lam_lo[p] * M_vi_cix_plus[p];
            const bool have2 = M_vi_lam_hi[p] < inf;
            const Real oe2 = have2
              ? M_vi_lam_hi[p] * cix_val + M_vi_cix_minus[p] * lam_val
                - M_vi_lam_hi[p] * M_vi_cix_minus[p]
              : inf;

            if (!have2 || oe1 <= oe2)
              {
                coeff[dual_idx] += M_vi_cix_plus[p];
                for (Count e = 0; e < C_i.num_nonzeros(); ++e)
                  coeff[C_i.index(e)] += M_vi_lam_lo[p] * C_i.value(e);
                constant -= M_vi_lam_lo[p] * M_vi_cix_plus[p];
                proj_at_point += oe1;
              }
            else
              {
                coeff[dual_idx] += M_vi_cix_minus[p];
                for (Count e = 0; e < C_i.num_nonzeros(); ++e)
                  coeff[C_i.index(e)] += M_vi_lam_hi[p] * C_i.value(e);
                constant -= M_vi_lam_hi[p] * M_vi_cix_minus[p];
                proj_at_point += oe2;
              }
          }

        // Assembly self-check: evaluating the assembled cut at the side
        // point must reproduce base-at-point + chosen-OE values.
        Real assembled_at_point = constant;
        Index_Vector inds;
        Real_Vector  vals;
        for (Index j = 0; j < n_vars; ++j)
          if (coeff[j] != 0.0)
            {
              assembled_at_point += coeff[j] * ::highs::bilevel::util::hgs_x(side, j);
              // Seeded (pool) form: cut is  coeff'v + constant >= 0, i.e.
              //   (-coeff)'v <= constant.
              inds.push_back(j);
              vals.push_back(-coeff[j]);
            }
        if (std::abs(assembled_at_point - proj_at_point) >
            1e-6 * std::max(Real(1.0), std::abs(proj_at_point)))
          {
            std::cerr << "[auto-R] assembly self-check failed ("
                      << assembled_at_point << " vs " << proj_at_point
                      << ") -- NOT seeding\n";
            return false;
          }

        // Optional reference check (presolve-off runs): the projected cut
        // must hold at a known complementarity-feasible solution.
        if (const char* rp = std::getenv("HIGHS_COMPL_CUT_CHECK_SOL"))
          {
            std::ifstream in(rp);
            Real v;
            Real_Vector ref;
            while (in >> v) ref.push_back(v);
            if ((Index)ref.size() >= n_vars)
              {
                Real lhs = constant;
                for (Count k = 0; k < (Count)inds.size(); ++k)
                  lhs -= vals[k] * ref[inds[k]];   // vals are negated coeffs
                if (lhs < -1e-6)
                  std::cerr << "[auto-R] WARNING: projected SD cut violates "
                            << "the reference solution by " << -lhs << "\n";
              }
          }

        ::highs::bilevel::util::hgs_add_seeded_cut(M_model, (Count)inds.size(), inds, vals, constant);
        if (log)
          std::cerr << "[auto-R] seeded projected SD cut with "
                    << inds.size() << " nonzeros, rhs " << constant << "\n";
        return true;
      }

      // configure() is pure virtual in Problem base — must be overridden
      void
      configure(const Solver_Options& solver_options,
                bool solver_output = true,
                bool parameter_output = true)
      {
        ::highs::bilevel::util::hgs_configure(M_model, solver_options, parameter_output);
        ::highs::bilevel::util::hgs_param(M_model, util::Solver_Int_Param::OUTPUT_FLAG,
                      solver_output ? IntValue(1) : IntValue(0), false);
      }

      void
      configure(Count threads, bool output)
      {
        ::highs::bilevel::util::hgs_param(M_model, util::Solver_Int_Param::NUM_THREADS, IntValue(threads), false);
        ::highs::bilevel::util::hgs_param(M_model, util::Solver_Int_Param::OUTPUT_FLAG, IntValue(output ? 1 : 0), false);
        // Also configure the separation model so the global HiGHS thread scheduler
        // is initialized with the correct thread count before any separation solves.
        ::highs::bilevel::util::hgs_param(M_separation_model, util::Solver_Int_Param::NUM_THREADS, IntValue(threads), false);
        ::highs::bilevel::util::hgs_param(M_sep_dual_model, util::Solver_Int_Param::NUM_THREADS, IntValue(threads), false);
      }

      // Check strong duality (for post-solve verification)
      bool
      check_numerics(Real_Vector& sol, Real sd_tolerance)
      {
        bool sd_ok = Solution_Checker::check_relative_sd_error(
          M_data, sol, M_first_dual_var_idx, sd_tolerance);
        if (!sd_ok)
          {
            std::cout << "Numerical Trouble: SD error exceeds tolerance.\n";
            return false;
          }
        bool compl_ok = Solution_Checker::check_complementarity(
          M_model, M_data, sol, M_first_dual_var_idx, 1e-6);
        if (!compl_ok)
          {
            std::cout << "Numerical Trouble: Max complementarity error too large!\n";
            return false;
          }
        std::cout << "\nNumerics checked.\n";
        return true;
      }

      // Extract a full solution for reporting
      Real_Vector
      full_solution(bool polish = false, Real int_feas_tol = 1e-5,
                    Real feas_tol = 1e-6)
      {
        Real_Vector sol(::highs::bilevel::util::hgs_num_vars(M_model));
        Solution_Handler::solution(sol, M_model, M_data, 0, polish, int_feas_tol, feas_tol);
        return sol;
      }

      // Accessors
      const Instance_Data& instance_data()  const { return M_data; }
      RelaxationMode        relaxation_mode() const { return M_relaxation_mode; }
      const std::string&    mps_filename()   const { return M_mps_filename; }
      const std::string&    aux_filename()   const { return M_aux_filename; }

      Count num_qnzs()       const { return ::highs::bilevel::util::hgs_num_qnzs(M_model); }
      Real  best_bound()     const { return Real(0.0); } // unused
      Real  obj_val()        const { return ::highs::bilevel::util::hgs_obj_val(M_model); }
      std::string mip_solver() const { return ::highs::bilevel::util::hgs_version(M_model); }

      Count num_compl_pairs() const {
        return Count(M_compl_pairs.size() + M_compl_row_pairs.size());
      }
      std::string version()   const { return ::highs::bilevel::util::hgs_version(M_model); }

    public:

      // ---------------------------------------------------------------------
      // Slater-type aggregate dual bound.
      //
      // The stored dl is normalized to the MAX convention (data factory:
      // dl = -sense * coeffs), so the lower level is  max dl'y  s.t.
      // C x + D y <=/= b, lb <= y <= ub, and stationarity reads
      // D'lambda - mu_lb + mu_ub = dl with lambda, mu >= 0.
      //
      // For any KKT point, lambda is a dual-optimal solution of the lower
      // level at its x, so for any y_hat that is primal-feasible for LL(x)
      // the complementary-slackness identity gives
      //   phi(x) - dl' y_hat = sum_i lambda_i slack_i(y_hat)
      //                        + sum_j mu_j (bound slacks of y_hat),
      // with every term nonnegative.  A single y_hat that keeps margin
      // sigma > 0 in every LL inequality and every dual-carrying variable
      // bound, robustly over all x in the HPR, therefore certifies
      //   sum(lambda) + sum(mu)  <=  (phi_max - dl' y_hat) / sigma =: Lambda,
      // where phi_max upper-bounds the LL objective over the HPR.  Lambda is
      // then a valid upper bound for EVERY inequality-row dual and bound
      // dual individually.  Equality rows have free duals, are not in
      // complementarity pairs, and must carry no x term (their residual at a
      // fixed y_hat would not vanish for all x); otherwise no bound exists.
      //
      // Robustification: alpha_i = max C_i x over the HPR (aux LPs), so
      //   D_i y_hat <= b_i - alpha_i - sigma  implies  slack_i >= sigma
      // for every feasible x.  Returns the bound (infinity() if none) and,
      // when apply is true, tightens the dual column upper bounds.
      // ---------------------------------------------------------------------
      Real
      compute_slater_dual_bounds(bool apply, bool add_row, Count threads)
      {
        const auto slater_t0 = std::chrono::steady_clock::now();
        Count slater_lps = 0;
        const Real inf = ::highs::bilevel::util::hgs_infinity();

        // Equality LL rows with x entries defeat a single robust y_hat.
        std::vector<char> row_has_x(M_data.ll_num_primal_constraints, 0);
        for (Count p = 0; p < M_data.C.num_nonzeros(); ++p)
          row_has_x[M_data.C.row(p) - M_data.ul_num_primal_constraints] = 1;
        for (Index pos = 0; pos < M_data.ll_num_primal_constraints; ++pos)
          {
            Index cstr = M_data.ul_num_primal_constraints + pos;
            if (::highs::bilevel::util::hgs_constr_sense(M_model, cstr) == ::highs::bilevel::util::hgs_equal() && row_has_x[pos])
              {
                std::cout << "[slater] no bound: LL equality row with x term\n";
                return inf;
              }
          }

        // Fresh HPR relaxation for the aux LPs (alpha_i and phi_max).  The
        // stationarity/dual constraints involve only dual variables, so the
        // (x, y)-projection of HPR + duals equals the plain HPR -- adding
        // the dual block would not change alpha_i or phi_max, only slow the
        // ~#rows objective flips (observed: 17s of 19s on bmilplib_410_8
        // with the dual block, each alpha LP re-solving the large model).
        // Presolve off so the objective flips warm-start from the previous
        // basis.
        Highs hpr; ::highs::bilevel::util::hgs_init(hpr);
        // match the configured thread count: HiGHS has one global scheduler
        // and a mismatching aux solve breaks later solves (see configure())
        ::highs::bilevel::util::hgs_param(hpr, util::Solver_Int_Param::NUM_THREADS, IntValue(threads), false);
        ::highs::bilevel::util::hgs_param(hpr, util::Solver_Int_Param::OUTPUT_FLAG, IntValue(0), false);
        ::highs::bilevel::util::hgs_param(hpr, util::Solver_Int_Param::PRESOLVE, IntValue(0), false);
        // objective flips keep the previous basis primal-feasible: primal
        // simplex hot-starts, dual simplex would restart cold every flip
        ::highs::bilevel::util::hgs_set_int_option(hpr, "simplex_strategy", 4);
        Model_Builder::hpr(hpr, M_data);
        for (Index v = 0; v < M_data.num_primal_vars; ++v)
          {
            const char vtype = ::highs::bilevel::util::hgs_vtype(hpr, v);
            if (vtype == ::highs::bilevel::util::hgs_integer() || vtype == ::highs::bilevel::util::hgs_binary())
              ::highs::bilevel::util::hgs_vtype(hpr, v, ::highs::bilevel::util::hgs_continuous());
          }
        ::highs::bilevel::util::hgs_update(hpr);

        // Per-row worst case of the x part over the HPR.
        std::vector<Sparse_Vector> C_rows(M_data.ll_num_primal_constraints);
        for (Count p = 0; p < M_data.C.num_nonzeros(); ++p)
          C_rows[M_data.C.row(p) - M_data.ul_num_primal_constraints]
            .add_entry(M_data.C.col(p), M_data.C.value(p));

        const auto t_alpha0 = std::chrono::steady_clock::now();
        // Sparse objective flips: zero the previous objective's few entries
        // and set the new ones instead of paying num_col changeColCost calls
        // per solve (the dense ObjCoeffs path made the alpha phase dominate:
        // 12.6s of 14.9s on bmilplib_410_8).
        ::highs::bilevel::util::hgs_model_sense(hpr, ::highs::bilevel::util::hgs_maximize());
        // Model_Builder::hpr loads the UL objective; clear it once so the
        // sparse flips below start from an all-zero objective.
        ::highs::bilevel::util::hgs_obj_coeffs(hpr, Real_Vector(::highs::bilevel::util::hgs_num_vars(hpr), Real(0.0)));
        Sparse_Vector hpr_prev_obj;
        auto hprMaxSparse = [&](const Sparse_Vector& obj) -> Real {
          for (Count q = 0; q < hpr_prev_obj.num_nonzeros(); ++q)
            ::highs::bilevel::util::hgs_obj_coeff(hpr, hpr_prev_obj.index(q), Real(0.0));
          for (Count q = 0; q < obj.num_nonzeros(); ++q)
            ::highs::bilevel::util::hgs_obj_coeff(hpr, obj.index(q), obj.value(q));
          hpr_prev_obj = obj;
          ++slater_lps;
          ::highs::bilevel::util::hgs_optimize(hpr);
          MIP_Solver_Exit_Code st = ::highs::bilevel::util::hgs_status(hpr);
          if (st == MIP_Solver_Exit_Code::OPTIMAL) return ::highs::bilevel::util::hgs_obj_val(hpr);
          return inf;  // unbounded or numerical trouble: no certificate
        };

        // alpha_i = max C_i x: exact LP over the HPR per row (default).
        // HBS_SLATER_ALPHA=box switches to interval arithmetic over the x
        // box -- O(nnz) but far looser (it lost ALL coverage on
        // miblp/bmilplib, whose x boxes are wide); the box value is always
        // used as a fallback attempt before the LP.
        const bool alpha_lp_exact = [] {
          const char* p = std::getenv("HBS_SLATER_ALPHA");
          return !(p && std::string(p) == "box");
        }();
        Real_Vector alpha(M_data.ll_num_primal_constraints, Real(0.0));
        for (Index pos = 0; pos < M_data.ll_num_primal_constraints; ++pos)
          {
            if (C_rows[pos].num_nonzeros() == 0) continue;
            Real a = inf;
            if (!alpha_lp_exact)
              {
                Real box = Real(0.0);
                for (Count q = 0; q < C_rows[pos].num_nonzeros(); ++q)
                  {
                    const Index j = C_rows[pos].index(q);
                    const Real cij = C_rows[pos].value(q);
                    const Real bnd =
                      cij > 0 ? ::highs::bilevel::util::hgs_ub(M_model, j) : ::highs::bilevel::util::hgs_lb(M_model, j);
                    if (bnd >= inf || bnd <= -inf) { box = inf; break; }
                    box += cij * bnd;
                  }
                a = box;
              }
            if (a >= inf) a = hprMaxSparse(C_rows[pos]);
            if (a >= inf)
              {
                std::cout << "[slater] no bound: C_i x unbounded over HPR "
                          << "(LL row " << pos << ")\n";
                return inf;
              }
            alpha[pos] = a;
          }

        const Real t_alpha = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t_alpha0).count();
        // phi_max = max dl' y over the HPR.
        Real phi_max = hprMaxSparse(M_data.dl);
        if (phi_max >= inf)
          {
            std::cout << "[slater] no bound: dl'y unbounded above over HPR\n";
            return inf;
          }

        // Per-dual optimal Slater bound via Charnes-Cooper.  Cost: one
        // small LP per dual (plus one per x-carrying LL row for alpha_i).
        // Coverable duals solve in ~1ms; UNCOVERABLE duals cost a full
        // phase-1 infeasibility proof each and dominate on instances with
        // many of them (bmilplib_410_8: 574 duals, 455 uncoverable, ~22s
        // total; interdiction/miblp instances: < 0.05s).  If this matters,
        // add a one-LP screen (max sum of margins with small caps) to skip
        // provably-uncoverable duals.  For a target
        // dual i, the best certificate is
        //   bound_i = min (phi_max - dl' y_hat) / sigma_i
        // over y_hat robust-feasible with margin sigma_i > 0 in row/bound i
        // (all other rows only need plain robust feasibility).  With
        // t = 1/sigma_i and z = y_hat/sigma_i this is the LP
        //   min  phi_max t - dl' z
        //   s.t. D_k z - (b_k - alpha_k) t <= -[k == i]   (ineq rows)
        //        D_k z -  b_k          t  = 0             (eq rows)
        //        z_j  -  lb_j t >= +[lb dual j == i]
        //        z_j  -  ub_j t <= -[ub dual j == i]
        // where the margin target appears only in one row's rhs, so a single
        // model is reused across all duals with one rhs flip per solve.
        // A UNIFORM robust margin does not exist for interdiction structure
        // (y_j <= u_j (1 - x_j) has zero width at x_j = 1): the per-dual LP
        // is simply infeasible for those duals and they remain unbounded.
        Highs cc; ::highs::bilevel::util::hgs_init(cc);
        ::highs::bilevel::util::hgs_param(cc, util::Solver_Int_Param::NUM_THREADS, IntValue(threads), false);
        ::highs::bilevel::util::hgs_param(cc, util::Solver_Int_Param::OUTPUT_FLAG, IntValue(0), false);
        // one rhs flip per solve: let simplex warm-start from the previous
        // basis instead of re-running presolve every time
        ::highs::bilevel::util::hgs_param(cc, util::Solver_Int_Param::PRESOLVE, IntValue(0), false);
        for (Index v = 0; v < M_data.num_primal_vars; ++v)
          ::highs::bilevel::util::hgs_add_var(cc, 0.0, 0.0, 0.0, ::highs::bilevel::util::hgs_continuous(),
                    "z_" + std::to_string(v));
        for (Index v = M_data.ul_num_primal_vars;
             v < M_data.ul_num_primal_vars + M_data.ll_num_primal_vars; ++v)
          {
            ::highs::bilevel::util::hgs_lb(cc, v, -inf);
            ::highs::bilevel::util::hgs_ub(cc, v, inf);
          }
        const Index t_idx = M_data.num_primal_vars;
        ::highs::bilevel::util::hgs_add_var(cc, 0.0, Real(1e10), 0.0, ::highs::bilevel::util::hgs_continuous(), "t");

        std::vector<Sparse_Vector> D_rows(M_data.ll_num_primal_constraints);
        for (Count p = 0; p < M_data.D.num_nonzeros(); ++p)
          D_rows[M_data.D.row(p) - M_data.ul_num_primal_constraints]
            .add_entry(M_data.D.col(p), M_data.D.value(p));
        Real_Vector b_dense(M_data.ll_num_primal_constraints, Real(0.0));
        for (Count p = 0; p < M_data.b.num_nonzeros(); ++p)
          {
            Index pos = M_data.b.index(p) - M_data.ul_num_primal_constraints;
            if (pos < M_data.ll_num_primal_constraints)
              b_dense[pos] = M_data.b.value(p);
          }

        // Row layout of the scaled model mirrors the dual column layout
        // after M_first_dual_var_idx: ineq/eq LL rows, then lb, then ub.
        const Index n_duals = M_data.ll_num_primal_constraints +
          M_data.ll_num_var_with_lb + M_data.ll_num_var_with_ub;
        std::vector<Real> target_rhs(n_duals, Real(0.0));
        Index cc_row = 0;
        for (Index pos = 0; pos < M_data.ll_num_primal_constraints; ++pos)
          {
            Index cstr = M_data.ul_num_primal_constraints + pos;
            Sparse_Vector row = D_rows[pos];
            if (::highs::bilevel::util::hgs_constr_sense(M_model, cstr) == ::highs::bilevel::util::hgs_equal())
              {
                row.add_entry(t_idx, -b_dense[pos]);
                ::highs::bilevel::util::hgs_add_constr(cc, row.num_nonzeros(), row.indices(), row.values(),
                             ::highs::bilevel::util::hgs_equal(), Real(0.0),
                             "cc_eq_" + std::to_string(pos));
              }
            else
              {
                row.add_entry(t_idx, -(b_dense[pos] - alpha[pos]));
                ::highs::bilevel::util::hgs_add_constr(cc, row.num_nonzeros(), row.indices(), row.values(),
                             ::highs::bilevel::util::hgs_less_equal(), Real(0.0),
                             "cc_le_" + std::to_string(pos));
                target_rhs[pos] = Real(-1.0);
              }
            ++cc_row;
          }
        for (Index var_idx : M_data.ll_var_with_lb_idxs)
          {
            Sparse_Vector row;
            row.add_entry(var_idx, Real(1.0));
            row.add_entry(t_idx, -::highs::bilevel::util::hgs_lb(M_model, var_idx));
            ::highs::bilevel::util::hgs_add_constr(cc, row.num_nonzeros(), row.indices(), row.values(),
                         ::highs::bilevel::util::hgs_greater_equal(), Real(0.0),
                         "cc_lb_" + std::to_string(var_idx));
            target_rhs[cc_row] = Real(1.0);
            ++cc_row;
          }
        for (Index var_idx : M_data.ll_var_with_ub_idxs)
          {
            Sparse_Vector row;
            row.add_entry(var_idx, Real(1.0));
            row.add_entry(t_idx, -::highs::bilevel::util::hgs_ub(M_model, var_idx));
            ::highs::bilevel::util::hgs_add_constr(cc, row.num_nonzeros(), row.indices(), row.values(),
                         ::highs::bilevel::util::hgs_less_equal(), Real(0.0),
                         "cc_ub_" + std::to_string(var_idx));
            target_rhs[cc_row] = Real(-1.0);
            ++cc_row;
          }
        ::highs::bilevel::util::hgs_update(cc);
        Real_Vector c(::highs::bilevel::util::hgs_num_vars(cc), Real(0.0));
        for (Count p = 0; p < M_data.dl.num_nonzeros(); ++p)
          c[M_data.dl.index(p)] = -M_data.dl.value(p);
        c[t_idx] = phi_max;
        ::highs::bilevel::util::hgs_obj_coeffs(cc, c);
        ::highs::bilevel::util::hgs_model_sense(cc, ::highs::bilevel::util::hgs_minimize());

        // Coverability screen: an UNCOVERABLE dual costs a full phase-1
        // infeasibility proof in the CC loop, and those dominate on
        // instances with many of them (bmilplib_410_8: 455 of 574, ~22s).
        // Screen with the unscaled margin model, all margins as capped
        // variables: iteratively maximize the margin sum over the not yet
        // proven duals; positives are coverable, and once the maximum drops
        // to ~0 every remaining margin is zero across the whole feasible
        // set -- proven uncoverable by one certificate (no false negatives).
        std::vector<char> coverable(n_duals, 0);
        Count screen_lps = 0;
        const auto t_screen0 = std::chrono::steady_clock::now();
        {
          Highs screen; ::highs::bilevel::util::hgs_init(screen);
          ::highs::bilevel::util::hgs_param(screen, util::Solver_Int_Param::NUM_THREADS, IntValue(threads),
                       false);
          ::highs::bilevel::util::hgs_param(screen, util::Solver_Int_Param::OUTPUT_FLAG, IntValue(0),
                       false);
          for (Index v = 0; v < M_data.num_primal_vars; ++v)
            ::highs::bilevel::util::hgs_add_var(screen, 0.0, 0.0, 0.0, ::highs::bilevel::util::hgs_continuous(),
                          "yh_" + std::to_string(v));
          for (Index v = M_data.ul_num_primal_vars;
               v < M_data.ul_num_primal_vars + M_data.ll_num_primal_vars; ++v)
            {
              ::highs::bilevel::util::hgs_lb(screen, v, -inf);
              ::highs::bilevel::util::hgs_ub(screen, v, inf);
            }
          // one capped margin variable per (non-equality) dual, at the slot
          // num_primal_vars + i
          const Index sig_base = M_data.num_primal_vars;
          for (Index i = 0; i < n_duals; ++i)
            ::highs::bilevel::util::hgs_add_var(screen, 0.0, target_rhs[i] == Real(0.0) ? 0.0 : 1.0, 0.0,
                          ::highs::bilevel::util::hgs_continuous(), "sig_" + std::to_string(i));
          Index srow = 0;
          for (Index pos = 0; pos < M_data.ll_num_primal_constraints; ++pos)
            {
              Index cstr = M_data.ul_num_primal_constraints + pos;
              Sparse_Vector row = D_rows[pos];
              if (::highs::bilevel::util::hgs_constr_sense(M_model, cstr) == ::highs::bilevel::util::hgs_equal())
                ::highs::bilevel::util::hgs_add_constr(screen, row.num_nonzeros(), row.indices(),
                                 row.values(), ::highs::bilevel::util::hgs_equal(), b_dense[pos],
                                 "sc_eq_" + std::to_string(pos));
              else
                {
                  row.add_entry(sig_base + pos, Real(1.0));
                  ::highs::bilevel::util::hgs_add_constr(screen, row.num_nonzeros(), row.indices(),
                                   row.values(), ::highs::bilevel::util::hgs_less_equal(),
                                   b_dense[pos] - alpha[pos],
                                   "sc_le_" + std::to_string(pos));
                }
              ++srow;
            }
          Index sig_off = M_data.ll_num_primal_constraints;
          for (Index var_idx : M_data.ll_var_with_lb_idxs)
            {
              Sparse_Vector row;
              row.add_entry(var_idx, Real(1.0));
              row.add_entry(sig_base + sig_off, Real(-1.0));
              ::highs::bilevel::util::hgs_add_constr(screen, row.num_nonzeros(), row.indices(),
                               row.values(), ::highs::bilevel::util::hgs_greater_equal(),
                               ::highs::bilevel::util::hgs_lb(M_model, var_idx),
                               "sc_lb_" + std::to_string(var_idx));
              ++sig_off;
            }
          for (Index var_idx : M_data.ll_var_with_ub_idxs)
            {
              Sparse_Vector row;
              row.add_entry(var_idx, Real(1.0));
              row.add_entry(sig_base + sig_off, Real(1.0));
              ::highs::bilevel::util::hgs_add_constr(screen, row.num_nonzeros(), row.indices(),
                               row.values(), ::highs::bilevel::util::hgs_less_equal(),
                               ::highs::bilevel::util::hgs_ub(M_model, var_idx),
                               "sc_ub_" + std::to_string(var_idx));
              ++sig_off;
            }
          ::highs::bilevel::util::hgs_update(screen);
          ::highs::bilevel::util::hgs_model_sense(screen, ::highs::bilevel::util::hgs_maximize());

          std::vector<char> open_(n_duals, 0);
          Count n_open = 0;
          for (Index i = 0; i < n_duals; ++i)
            if (target_rhs[i] != Real(0.0)) { open_[i] = 1; ++n_open; }
          Real_Vector sc(::highs::bilevel::util::hgs_num_vars(screen), Real(0.0));
          while (n_open > 0)
            {
              for (Index i = 0; i < n_duals; ++i)
                sc[sig_base + i] = open_[i] ? Real(1.0) : Real(0.0);
              ::highs::bilevel::util::hgs_obj_coeffs(screen, sc);
              ++screen_lps;
              ++slater_lps;
              ::highs::bilevel::util::hgs_optimize(screen);
              if (::highs::bilevel::util::hgs_status(screen) != MIP_Solver_Exit_Code::OPTIMAL) break;
              if (::highs::bilevel::util::hgs_obj_val(screen) <= Real(1e-9)) break;  // rest uncoverable
              Count newly = 0;
              for (Index i = 0; i < n_duals; ++i)
                if (open_[i] && ::highs::bilevel::util::hgs_x(screen, sig_base + i) > Real(1e-9))
                  {
                    coverable[i] = 1;
                    open_[i] = 0;
                    ++newly;
                    --n_open;
                  }
              if (newly == 0) break;  // defensive; cannot happen with obj > 0
            }
        }

        const Real t_screen = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t_screen0).count();
        const auto t_cc0 = std::chrono::steady_clock::now();
        Count covered = 0, applied = 0, tightened = 0;
        Real best_bound = inf, worst_bound = Real(0.0);
        Real_Vector cc_bound(n_duals, inf);   // per-dual CC bound
        Real_Vector cc_numer(n_duals, inf);   // its numerator N_i = bound_i / t_i
        for (Index i = 0; i < n_duals; ++i)
          {
            if (target_rhs[i] == Real(0.0)) continue;  // equality-row dual
            if (!coverable[i]) continue;  // screened: CC would be infeasible
            ::highs::bilevel::util::hgs_rhs(cc, i, target_rhs[i]);
            ++slater_lps;
            ::highs::bilevel::util::hgs_optimize(cc);
            const bool ok = ::highs::bilevel::util::hgs_status(cc) == MIP_Solver_Exit_Code::OPTIMAL;
            Real bound_i = ok ? std::max(::highs::bilevel::util::hgs_obj_val(cc), Real(1e-3)) : inf;
            ::highs::bilevel::util::hgs_rhs(cc, i, Real(0.0));
            if (!ok) continue;  // no robust margin for this dual
            cc_bound[i] = bound_i;
            const Real t_i = ::highs::bilevel::util::hgs_x(cc, t_idx);
            if (t_i > Real(1e-12)) cc_numer[i] = bound_i / t_i;
            ++covered;
            best_bound = std::min(best_bound, bound_i);
            worst_bound = std::max(worst_bound, bound_i);
            // Apply with small relative headroom (still valid: a relaxed
            // valid bound is valid).  An EXACTLY tight cap can sit at a
            // value the stationarity rows force (observed on
            // general20-20-20-20-20-5: dl_j = 1e5 forces lambda_r =
            // 1e5 + mu >= cap), so propagation fixes pair duals at positive
            // values and a latent B&B bug then prunes the optimum
            // (spurious global Infeasible; see plan memory / task queue).
            {
              double relax = 1.0 + 1e-4;
              if (const char* rl = std::getenv("HBS_SLATER_RELAX"))
                relax = std::atof(rl);
              bound_i *= relax;
            }
            if (apply)
              {
                const Index dual_idx = M_first_dual_var_idx + i;
                ++applied;
                if (::highs::bilevel::util::hgs_ub(M_model, dual_idx) > bound_i)
                  {
                    ::highs::bilevel::util::hgs_ub(M_model, dual_idx, bound_i);
                    ++tightened;
                  }
              }
          }
        // Certificate row (add_row): one point y_hat with margins for MANY
        // covered duals simultaneously yields the valid model row
        //   sum_i sigma_i lambda_i  <=  phi_max - dl' y_hat.
        // Individually each implied bound N/sigma_i is weaker than the CC
        // bound (already applied), but the row COUPLES the duals: node-local
        // lower bounds on some lambdas (from stationarity propagation after
        // branching) tighten the others' upper bounds through HiGHS's
        // existing row propagation -- node-local Slater tightening with no
        // per-node LPs.  Balancing: margins are capped at
        // target_i = N_max / bound_i (the margin that would reproduce the
        // individual bound at numerator budget N_max = 2 max_i N_i), the
        // objective maximizes normalized margins, and dl' y_hat >= phi_max
        // - N_max keeps the numerator in scale (the unconstrained max-margin
        // point had N ~ 2e10).
        Count row_nnz = 0;
        if (add_row && covered > 0)
          {
            Real n_max = Real(0.0);
            for (Index i = 0; i < n_duals; ++i)
              if (cc_numer[i] < inf) n_max = std::max(n_max, cc_numer[i]);
            n_max *= Real(2.0);

            Highs cert; ::highs::bilevel::util::hgs_init(cert);
            ::highs::bilevel::util::hgs_param(cert, util::Solver_Int_Param::NUM_THREADS, IntValue(threads),
                       false);
            ::highs::bilevel::util::hgs_param(cert, util::Solver_Int_Param::OUTPUT_FLAG, IntValue(0),
                       false);
            for (Index v = 0; v < M_data.num_primal_vars; ++v)
              ::highs::bilevel::util::hgs_add_var(cert, 0.0, 0.0, 0.0, ::highs::bilevel::util::hgs_continuous(),
                          "yc_" + std::to_string(v));
            for (Index v = M_data.ul_num_primal_vars;
                 v < M_data.ul_num_primal_vars + M_data.ll_num_primal_vars;
                 ++v)
              {
                ::highs::bilevel::util::hgs_lb(cert, v, -inf);
                ::highs::bilevel::util::hgs_ub(cert, v, inf);
              }
            const Index csig_base = M_data.num_primal_vars;
            for (Index i = 0; i < n_duals; ++i)
              {
                Real cap = Real(0.0);
                if (cc_bound[i] < inf && cc_bound[i] > Real(0.0))
                  cap = n_max / cc_bound[i];
                ::highs::bilevel::util::hgs_add_var(cert, 0.0, cap,
                            cap > Real(0.0) ? Real(1.0) / cap : Real(0.0),
                            ::highs::bilevel::util::hgs_continuous(), "cs_" + std::to_string(i));
              }
            for (Index pos = 0; pos < M_data.ll_num_primal_constraints; ++pos)
              {
                Index cstr = M_data.ul_num_primal_constraints + pos;
                Sparse_Vector row = D_rows[pos];
                if (::highs::bilevel::util::hgs_constr_sense(M_model, cstr) == ::highs::bilevel::util::hgs_equal())
                  ::highs::bilevel::util::hgs_add_constr(cert, row.num_nonzeros(), row.indices(),
                                 row.values(), ::highs::bilevel::util::hgs_equal(), b_dense[pos],
                                 "ct_eq_" + std::to_string(pos));
                else
                  {
                    row.add_entry(csig_base + pos, Real(1.0));
                    ::highs::bilevel::util::hgs_add_constr(cert, row.num_nonzeros(), row.indices(),
                                   row.values(), ::highs::bilevel::util::hgs_less_equal(),
                                   b_dense[pos] - alpha[pos],
                                   "ct_le_" + std::to_string(pos));
                  }
              }
            Index csig_off = M_data.ll_num_primal_constraints;
            for (Index var_idx : M_data.ll_var_with_lb_idxs)
              {
                Sparse_Vector row;
                row.add_entry(var_idx, Real(1.0));
                row.add_entry(csig_base + csig_off, Real(-1.0));
                ::highs::bilevel::util::hgs_add_constr(cert, row.num_nonzeros(), row.indices(),
                               row.values(), ::highs::bilevel::util::hgs_greater_equal(),
                               ::highs::bilevel::util::hgs_lb(M_model, var_idx),
                               "ct_lb_" + std::to_string(var_idx));
                ++csig_off;
              }
            for (Index var_idx : M_data.ll_var_with_ub_idxs)
              {
                Sparse_Vector row;
                row.add_entry(var_idx, Real(1.0));
                row.add_entry(csig_base + csig_off, Real(1.0));
                ::highs::bilevel::util::hgs_add_constr(cert, row.num_nonzeros(), row.indices(),
                               row.values(), ::highs::bilevel::util::hgs_less_equal(),
                               ::highs::bilevel::util::hgs_ub(M_model, var_idx),
                               "ct_ub_" + std::to_string(var_idx));
                ++csig_off;
              }
            // numerator budget: dl' y_hat >= phi_max - n_max
            {
              Sparse_Vector row;
              for (Count q = 0; q < M_data.dl.num_nonzeros(); ++q)
                row.add_entry(M_data.dl.index(q), M_data.dl.value(q));
              ::highs::bilevel::util::hgs_add_constr(cert, row.num_nonzeros(), row.indices(), row.values(),
                             ::highs::bilevel::util::hgs_greater_equal(), phi_max - n_max,
                             "ct_numer");
            }
            ::highs::bilevel::util::hgs_update(cert);
            ::highs::bilevel::util::hgs_model_sense(cert, ::highs::bilevel::util::hgs_maximize());
            ++slater_lps;
            ::highs::bilevel::util::hgs_optimize(cert);
            if (::highs::bilevel::util::hgs_status(cert) == MIP_Solver_Exit_Code::OPTIMAL)
              {
                Real dl_yhat = Real(0.0);
                for (Count q = 0; q < M_data.dl.num_nonzeros(); ++q)
                  dl_yhat += M_data.dl.value(q) * ::highs::bilevel::util::hgs_x(cert, M_data.dl.index(q));
                const Real numer = phi_max - dl_yhat;
                Sparse_Vector cert_row;
                for (Index i = 0; i < n_duals; ++i)
                  {
                    const Real sig = ::highs::bilevel::util::hgs_x(cert, csig_base + i);
                    if (sig > Real(1e-9))
                      cert_row.add_entry(M_first_dual_var_idx + i, sig);
                  }
                row_nnz = cert_row.num_nonzeros();
                if (row_nnz >= 2 && numer > Real(0.0) && numer < inf)
                  {
                    ::highs::bilevel::util::hgs_add_constr(M_model, cert_row.num_nonzeros(),
                                      cert_row.indices(), cert_row.values(),
                                      ::highs::bilevel::util::hgs_less_equal(), numer,
                                      "slater_cert_row");
                    ::highs::bilevel::util::hgs_update(M_model);
                  }
                else
                  row_nnz = 0;
              }
          }

        // Structure-specific "exists" bounds for interdiction-type duals
        // (HBS_SLATER_EXISTS=0 disables).  For a single-y-variable LL row
        //   c'x + d y_j <= b,  d > 0,
        // whose dual lambda_r pairs against y_j's lower-bound dual mu_lb_j:
        // if both are positive at an optimal dual, both constraints are
        // active, which forces both dual-objective coefficients to zero
        // (b - c'x = d y_j = d lb_j and the bound rhs), so the
        // stationarity-preserving shift (delta/d, delta) is
        // optimality-neutral -- an optimal dual with
        // min(lambda_r, mu_lb_j) = 0 exists for EVERY x.  With mu_lb_j = 0,
        // y_j's stationarity (max convention, D'lambda - mu_lb + mu_ub =
        // dl_j) gives
        //   d lambda_r = dl_j - sum_{r' != r} D_{r',j} lambda_{r'} - mu_ub_j
        // whose interval maximum needs finite upper bounds only for the
        // NEGATIVE-coefficient duals (lambda >= 0 and mu_ub >= 0 enter with
        // the harmless sign).  Imposing ub(lambda_r) = max(0, that) and the
        // symmetric mu_lb_j bound keeps the shifted certificate feasible in
        // both exists-states, so this is a sound model restriction (unlike
        // the heuristic -I lever).  Skips y_j touched by equality rows
        // (free duals).  Only Slater/pre-existing bounds feed the interval
        // arithmetic -- exists-bounds never feed each other (no
        // circularity).
        //
        // OPT-IN (HBS_SLATER_EXISTS=1): the bounds are valid (gen-10-4
        // converges to the exact optimum with them) and close the coverage
        // gap to 80/80 interdiction duals (magnitudes ~1e5-1.6e6), but they
        // SLOW the complementarity B&B 3-6x (tighter dual boxes make
        // propagation force duals positive more often -> more violated
        // pairs -> more branching).  Their intended consumer is the
        // VI/McCormick machinery (-R), which needs finite dual bounds, not
        // the plain B&B.
        Count exists_tightened = 0;
        const bool exists_enabled = [] {
          const char* p = std::getenv("HBS_SLATER_EXISTS");
          return p && std::string(p) == "1";
        }();
        if (apply && exists_enabled)
          {
            // var -> (row pos, coeff) incidence of D, and per-var dl
            std::map<Index, std::vector<std::pair<Index, Real> > > var_rows;
            for (Count q = 0; q < M_data.D.num_nonzeros(); ++q)
              var_rows[M_data.D.col(q)].push_back(
                {M_data.D.row(q) - M_data.ul_num_primal_constraints,
                 M_data.D.value(q)});
            std::map<Index, Real> dl_of;
            for (Count q = 0; q < M_data.dl.num_nonzeros(); ++q)
              dl_of[M_data.dl.index(q)] = M_data.dl.value(q);
            // var -> lb-dual offset
            std::map<Index, Index> lb_dual_of;
            {
              Index off = M_data.ll_num_primal_constraints;
              for (Index var_idx : M_data.ll_var_with_lb_idxs)
                lb_dual_of[var_idx] = off++;
            }

            for (const auto& vr : var_rows)
              {
                const Index y_j = vr.first;
                // equality rows touching y_j have free duals: no bound
                bool has_eq = false;
                for (const auto& rc : vr.second)
                  if (::highs::bilevel::util::hgs_constr_sense(M_model, M_data.ul_num_primal_constraints +
                                          rc.first) == ::highs::bilevel::util::hgs_equal())
                    has_eq = true;
                if (has_eq) continue;
                const auto lbit = lb_dual_of.find(y_j);
                if (lbit == lb_dual_of.end()) continue;  // no lb dual partner

                const Real dl_j =
                  dl_of.count(y_j) ? dl_of[y_j] : Real(0.0);
                for (const auto& rc : vr.second)
                  {
                    if (D_rows[rc.first].num_nonzeros() != 1) continue;
                    const Real d = rc.second;
                    if (d <= Real(0.0)) continue;  // v1: lb-partner pattern
                    // interval max of dl_j - sum_{r' != r} D lambda - mu_ub
                    Real ub_rhs = dl_j;
                    bool ok = true;
                    for (const auto& rc2 : vr.second)
                      {
                        if (rc2.first == rc.first) continue;
                        if (rc2.second < Real(0.0))
                          {
                            const Real u =
                              ::highs::bilevel::util::hgs_ub(M_model, M_first_dual_var_idx + rc2.first);
                            if (u >= inf) { ok = false; break; }
                            ub_rhs -= rc2.second * u;
                          }
                        // positive coefficient: lambda >= 0 contributes <= 0
                      }
                    if (!ok) continue;
                    const Real new_ub =
                      std::max(Real(0.0), ub_rhs / d) * (Real(1.0) + 1e-4);
                    const Index dual_idx = M_first_dual_var_idx + rc.first;
                    if (::highs::bilevel::util::hgs_ub(M_model, dual_idx) > new_ub)
                      {
                        ::highs::bilevel::util::hgs_ub(M_model, dual_idx, new_ub);
                        ++exists_tightened;
                      }
                  }
              }
            if (exists_tightened > 0) ::highs::bilevel::util::hgs_update(M_model);
          }

        if (apply) ::highs::bilevel::util::hgs_update(M_model);

        if (covered == 0)
          {
            std::cout << "[slater] no bound: no dual admits a robust "
                      << "positive margin\n";
            return inf;
          }
        const Real slater_secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - slater_t0).count();
        std::cout << "[slater] phi_max=" << phi_max << " covered=" << covered
                  << "/" << n_duals << " bounds in [" << best_bound << ", "
                  << worst_bound << "]"
                  << (apply ? " tightened=" + std::to_string(tightened) +
                                "/" + std::to_string(applied)
                            : std::string(" (report only)"))
                  << (add_row ? " cert-row nnz=" + std::to_string(row_nnz)
                              : std::string(""))
                  << (exists_tightened
                        ? " exists-bounds=" + std::to_string(exists_tightened)
                        : std::string(""))
                  << " (" << screen_lps << " screen + "
                  << (slater_lps - screen_lps) << " aux LPs, " << slater_secs
                  << "s: alpha " << t_alpha << "s, screen " << t_screen
                  << "s, cc "
                  << std::chrono::duration<Real>(
                       std::chrono::steady_clock::now() - t_cc0).count()
                  << "s)\n";
        return worst_bound;
      }

    private:

      Sparse_Vector M_negated(const Sparse_Vector& v)
      {
        Sparse_Vector out;
        for (Count p = 0; p < v.num_nonzeros(); ++p)
          out.add_entry(v.index(p), -v.value(p));
        return out;
      }

      bool M_hpr_model_is_sane()
      {
        require(Model_Sanity_Checker::sizes_are_sane(M_model, M_data));
        require(Model_Sanity_Checker::constraints_all_linear(M_model));
        require(Model_Sanity_Checker::inequalities_have_correct_sense(
          M_model, M_data.ul_num_primal_constraints, M_data.ll_num_primal_constraints));
        require(Model_Sanity_Checker::ll_vars_all_continuous(
          M_model, M_data.ul_num_primal_vars, M_data.ll_num_primal_vars));
        return true;
      }

      void M_relax_all_vars()
      {
        const Index start = (M_relaxation_mode == RelaxationMode::LP_LP)
          ? Index(0)
          : M_data.ul_num_primal_vars;
        const Index end = M_data.num_primal_vars;
        for (Index v = start; v < end; ++v)
          {
            const char vtype = ::highs::bilevel::util::hgs_vtype(M_model, v);
            if (vtype == ::highs::bilevel::util::hgs_integer() || vtype == ::highs::bilevel::util::hgs_binary())
              ::highs::bilevel::util::hgs_vtype(M_model, v, ::highs::bilevel::util::hgs_continuous());
          }
      }

      Real M_optimize_over(Highs& model, const Sparse_Vector& obj,
                           IntValue sense)
      {
        // Timing diagnostic (HBS_VI_TIMING=1): per-LP wall time of the
        // overestimator bound solves, printed at exit via M_vi_lp_* below.
        static const bool vi_timing = std::getenv("HBS_VI_TIMING") != nullptr;
        const auto t0 = vi_timing ? std::chrono::steady_clock::now()
                                  : std::chrono::steady_clock::time_point{};
        Dimension n = ::highs::bilevel::util::hgs_num_vars(model);
        Real_Vector c(n, Real(0.0));
        for (Count p = 0; p < obj.num_nonzeros(); ++p)
          c[obj.index(p)] = obj.value(p);
        ::highs::bilevel::util::hgs_obj_coeffs(model, c);
        ::highs::bilevel::util::hgs_model_sense(model, sense);
        ::highs::bilevel::util::hgs_optimize(model);
        if (vi_timing)
          {
            const double dt = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - t0).count();
            ++M_vi_lp_count;
            M_vi_lp_time += dt;
            std::cerr << "[vi-timing] LP " << M_vi_lp_count << ": " << dt
                      << "s (total " << M_vi_lp_time << "s)\n";
          }
        MIP_Solver_Exit_Code st = ::highs::bilevel::util::hgs_status(model);
        if (st == MIP_Solver_Exit_Code::OPTIMAL)
          return ::highs::bilevel::util::hgs_obj_val(model);
        if (st == MIP_Solver_Exit_Code::UNBOUNDED
            || st == MIP_Solver_Exit_Code::INFEASIBLE_OR_UNBOUNDED)
          return ::highs::bilevel::util::hgs_infinity();
        std::cerr << "Separation LP exited with status "
                  << IntValue(st) << "\n";
        exit(1);
      }

      Count M_vi_lp_count = 0;
      double M_vi_lp_time = 0.0;

      // ---------------------------------------------------------------------
      // PADM root heuristic internals
      // ---------------------------------------------------------------------

      using Padm_Problem =
        highs::bilevel::padm_heuristic::MPS_AUX_Problem;
      struct Padm_Policy
        : highs::bilevel::padm_heuristic::Default_Policy<Padm_Problem>
      {
        using T_Visitor = highs::bilevel::padm_heuristic::Silent_Visitor;
      };
      using Padm_Solver =
        highs::bilevel::padm_heuristic::PADM_Heuristic<Padm_Policy>;

      using Greedy_Heuristic =
        greedy::Bilevel_Greedy<Instance_Data>;

      void
      M_ensure_padm_problem()
      {
        if (M_padm_problem) return;
        M_padm_problem.reset(new Padm_Problem(M_data, RelaxationMode::LP_LP));
        // same thread count as the host solve: HiGHS has one global thread
        // scheduler and a mismatching LP solve breaks later ones
        M_padm_problem->configure_models(IntValue(M_padm_opts.threads),
                                         M_padm_opts.verbose);
        M_padm_problem->build_models();
      }

      // Build N distinct PADM problems for the root portfolio (cached). Each
      // solves its subproblems single-threaded (the portfolio uses the cores;
      // per-solve parallelism would oversubscribe).
      void
      M_ensure_padm_portfolio(int n)
      {
        if (Index(M_padm_portfolio_problems.size()) == Index(n)) return;
        M_padm_portfolio_problems.clear();
        for (int i = 0; i < n; ++i)
          {
            std::unique_ptr<Padm_Problem> p(
              new Padm_Problem(M_data, RelaxationMode::LP_LP));
            p->configure_models(IntValue(1), false);
            p->build_models();
            M_padm_portfolio_problems.push_back(std::move(p));
          }
      }

      // node runs re-fire on the tree cadence; keep them silent
      struct Padm_Quiet_Visitor
      {
        template<class T> void initialization_start(const T&) {}
        template<class T> void initialization_end(const T&) {}
        template<class T> void initial_solution_end(const T&) {}
        template<class T> void iteration_start(const T&) {}
        template<class T> void iteration_data(const T&) {}
        template<class T> void iteration_end(const T&) {}
      };
      struct Padm_Node_Policy
        : highs::bilevel::padm_heuristic::Default_Policy<Padm_Problem>
      {
        using T_Visitor = Padm_Quiet_Visitor;
      };
      using Padm_Node_Solver =
        highs::bilevel::padm_heuristic::PADM_Heuristic<Padm_Node_Policy>;

      void
      M_padm_callback(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in)
      {
        const auto origin = data_out->external_solution_query_origin;
        if (origin == kExternalMipSolutionQueryOriginEvaluateRootNode4)
          {
            // root run: once (a restart re-fires this origin)
            if (M_padm_done)
              return;
            M_padm_done = true;
            M_stratcut_diag("root", data_out);
            M_root_best_obj = Real(1e300);
            M_heur_results.clear();
            // Middle-layer best-picker: greedy COMPUTES concurrently with PADM
            // (own follower LP / own thread, no data_in access), PADM injects
            // and records its objective, then -- under setSolution's last-wins
            // semantics -- greedy overwrites the buffer only if strictly
            // better.  A single setSolution reaches the B&B with the best of
            // the two.  HBS_GREEDY_PARALLEL=0 forces sequential.
            bool parallel = true;
            if (const char* p = std::getenv("HBS_GREEDY_PARALLEL"))
              parallel = std::atoi(p) != 0;
            {
              // silence native PADM solver output; each heuristic records its
              // result, and one aggregated table is printed below.
              Cout_Silencer silence;
              std::future<bool> gfut;
              M_greedy_cancel.store(false);
              if (M_greedy_enabled && parallel)
                gfut = std::async(std::launch::async,
                                  [this, data_out]
                                  { return M_greedy_compute_root(data_out); });

              if (M_padm_opts.mode != 0)
                M_padm_run_root(data_out, data_in);

              if (M_greedy_enabled)
                {
                  bool gfound = false;
                  if (parallel)
                    {
                      // Greedy overlaps PADM for free; cap its TOTAL wall at a
                      // small multiple of PADM's runtime, then cancel -- a
                      // greedy pass much longer than PADM rarely earns its
                      // wall-clock (eil33: 114s greedy for a point worse than
                      // PADM's). Greedy yields valid intermediate points (each
                      // hill-climbing move updates the best-so-far), so a cancel
                      // just returns a less-refined feasible point, never junk.
                      // total = max(HBS_GREEDY_MIN_SECS=2, HBS_GREEDY_PADM_MULT
                      // =1.5 * padm_secs); since greedy already overlapped PADM
                      // (~padm_secs), the remaining grace is total - padm_secs.
                      // The engine's internal cap remains a hard backstop.
                      Real mult = Real(1.5), floor_s = Real(2);
                      if (const char* p = std::getenv("HBS_GREEDY_PADM_MULT"))
                        mult = Real(std::atof(p));
                      if (const char* p = std::getenv("HBS_GREEDY_MIN_SECS"))
                        floor_s = Real(std::atof(p));
                      Real padm_secs = Real(0);
                      for (const auto& r : M_heur_results)
                        if (r.name == "padm-root") padm_secs = r.secs;
                      const Real total = std::max(floor_s, mult * padm_secs);
                      const Real grace = std::max(Real(0), total - padm_secs);
                      if (gfut.wait_for(std::chrono::duration<double>(
                              double(grace))) != std::future_status::ready)
                        M_greedy_cancel.store(true);
                      try { gfound = gfut.get(); }
                      catch (const std::exception&) { gfound = false; }
                    }
                  else
                    gfound = M_greedy_compute_root(data_out);
                  M_greedy_inject_root(data_in, gfound);
                }
            }
            M_print_heuristics_table();
          }
        else if (origin == kExternalMipSolutionQueryOriginDive)
          {
            if (std::getenv("HBS_PADM_DEBUG"))
              std::cout << "[padm-node-debug] node query, published size="
                        << data_out->mip_solution.size() << "\n";
            M_stratcut_diag("node", data_out);
            M_padm_run_node(data_out, data_in);
          }
      }

      // Diagnostic (HBS_STRATCUT_DIAG): report the strategy-value family cut
      // violation at the LP solution the fork publishes (KKT root LP, then a
      // capped number of node LPs).  violation > 0 at a point means a family
      // cut is violated there -- i.e. re-separating the family at that point
      // (dynamically / at nodes) would tighten the bound; ~0 everywhere means
      // the family is at its closure and a richer family is needed.
      void
      M_stratcut_diag(const char* where, const HighsCallbackOutput* data_out)
      {
        if (!std::getenv("HBS_STRATCUT_DIAG"))
          return;
        if (Dimension(data_out->mip_solution.size()) < M_data.num_primal_vars)
          return;
        if (std::string(where) == "node" && M_sc_diag_nodes >= 20)
          return;
        bool structured = false;
        const Real viol = strategy_cuts::family_cut_violation(
          M_model, M_data, data_out->mip_solution, structured);
        if (!structured)
          {
            if (M_sc_diag_nodes == 0)
              std::cout << "[stratcut-diag] family not present on this "
                           "instance\n";
            M_sc_diag_nodes = 21;   // suppress further prints
            return;
          }
        std::cout << "[stratcut-diag] " << where
                  << " LP obj=" << data_out->objective_function_value
                  << " family-cut violation=" << viol
                  << (viol > Real(1e-6) ? "  (UNDER-SEPARATED)"
                                        : "  (at closure)") << "\n";
        if (std::string(where) == "node") ++M_sc_diag_nodes;
      }

      void
      M_padm_run_root(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in)
      {
        if (Dimension(data_out->mip_solution.size()) != ::highs::bilevel::util::hgs_num_vars(M_model))
          return;  // no root point available

        const Index n_duals = M_data.ll_num_primal_constraints
          + M_data.ll_num_var_with_lb + M_data.ll_num_var_with_ub;
        Real_Vector root_duals(n_duals);
        for (Index k = 0; k < n_duals; ++k)
          root_duals[k] = data_out->mip_solution[M_first_dual_var_idx + k];
        Real_Vector root_primals(M_data.num_primal_vars);
        for (Index v = 0; v < M_data.num_primal_vars; ++v)
          root_primals[v] = data_out->mip_solution[v];

        // Scale-aware initial penalty: several doublings above the
        // standalone start (default 1), balanced against the objective
        // scales. The root point is nearly complementarity-feasible after
        // root cutting, so the early low-penalty ramp would only walk the
        // iterate away from it.
        Real penalty0 = M_padm_opts.initial_penalty;
        if (penalty0 <= Real(0))
          {
            Real ul_scale = Real(0);
            for (Count p = 0; p < M_data.cu.num_nonzeros(); ++p)
              ul_scale = std::max(ul_scale, std::fabs(M_data.cu.value(p)));
            for (Count p = 0; p < M_data.du.num_nonzeros(); ++p)
              ul_scale = std::max(ul_scale, std::fabs(M_data.du.value(p)));
            Real ll_scale = Real(0);
            for (Count p = 0; p < M_data.dl.num_nonzeros(); ++p)
              ll_scale = std::max(ll_scale, std::fabs(M_data.dl.value(p)));
            penalty0 = Real(64) * std::max(Real(1), ul_scale)
              / std::max(Real(1), ll_scale);
          }
        M_padm_penalty0 = penalty0;  // node runs reuse it

        Real time_cap = M_padm_opts.time_limit;
        if (time_cap <= Real(0))
          time_cap = Real(0.1) * M_padm_opts.bnb_time_limit;
        time_cap = std::max(Real(1),
          std::min(time_cap,
                   M_padm_opts.bnb_time_limit - data_out->running_time));

        const auto padm_t0 = std::chrono::steady_clock::now();

        // --- Parallel PADM portfolio (threads>1): run n_workers diversified
        // instances concurrently, sharing a global incumbent; each worker's
        // improvement rounds cut against the portfolio-wide best. ---
        // Portfolio default-on (HBS_PADM_PORTFOLIO=0 opts out); engages only
        // with >1 thread.
        bool portfolio_enabled = true;
        if (const char* pf = std::getenv("HBS_PADM_PORTFOLIO"))
          portfolio_enabled = std::atoi(pf) != 0;
        // Reserve one thread for greedy when it runs concurrently, so
        // greedy(1) + portfolio(j-1) = j threads total.
        const int n_workers = std::max(
            1, int(M_padm_opts.threads) - (M_greedy_enabled ? 1 : 0));
        if (n_workers > 1 && portfolio_enabled)
          {
            // node-level PADM (fired later during the search) reuses the
            // persistent single instance, so build it here too.
            M_ensure_padm_problem();
            M_ensure_padm_portfolio(n_workers);
            using Portfolio = padm_heuristic::PADM_Portfolio<Padm_Policy>;
            typename Portfolio::Incumbent shared;
            std::vector<typename Portfolio::Entry> entries(n_workers);
            for (int i = 0; i < n_workers; ++i)
              {
                // diversify by worker: default / flip-seed / ipm-init / box-TR
                bool seed_primal = M_padm_opts.seed_primal;
                bool ipm = M_padm_opts.ipm_init;
                int local = int(M_padm_opts.local_improve);
                switch (i % 4)
                  {
                  case 1: seed_primal = !seed_primal; break;
                  case 2: ipm = true; break;
                  case 3: local = 1; break;
                  default: break;
                  }
                entries[i].problem = M_padm_portfolio_problems[i].get();
                entries[i].options
                  .time_limit(IntValue(time_cap))
                  .max_iteration(IntValue(M_padm_opts.max_iteration))
                  .initial_penalty_param(penalty0)
                  .terminate_first_feasible(M_padm_opts.mode == 1)
                  .objective_cut(M_padm_opts.mode == 3)
                  .ipm_init(ipm)
                  .local_improvement(IntValue(local))
                  .compute_hpr_bound(false)
                  .strong_duality_error_tol(Real(1e-8));
                if (seed_primal)
                  entries[i].seed = [root_primals](typename Portfolio::Heur& h)
                    { h.warmstart_1st(root_primals); };
                else
                  entries[i].seed = [root_duals](typename Portfolio::Heur& h)
                    { h.warmstart_2nd(root_duals); };
              }
            Portfolio::run(entries, shared);

            const Real padm_secs = std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - padm_t0).count();
            const bool have_incumbent = shared.M_has
              && Index(shared.M_solution_1st.size()) >= M_data.num_primal_vars
              && Index(shared.M_solution_2nd.size()) == n_duals;
            M_heur_results.push_back(
              {"padm-root", have_incumbent,
               have_incumbent ? shared.M_best_ub : Real(0), padm_secs});
            if (!have_incumbent) return;
            M_root_best_obj = shared.M_best_ub;
            M_inject_padm_point(shared.M_solution_1st, shared.M_solution_2nd,
                                data_in, "[padm-root]");
            return;
          }

        // persistent: the value-function cut loop may have built the
        // instance already, and node runs re-invoke PADM on it, so all
        // later solves warm-start off the existing bases
        M_ensure_padm_problem();
        Padm_Solver padm(*M_padm_problem);
        typename Padm_Solver::Options padm_options;
        padm_options
          .time_limit(IntValue(time_cap))
          .max_iteration(IntValue(M_padm_opts.max_iteration))
          .initial_penalty_param(penalty0)
          .terminate_first_feasible(M_padm_opts.mode == 1)
          .objective_cut(M_padm_opts.mode == 3)
          .ipm_init(M_padm_opts.ipm_init)
          .local_improvement(IntValue(M_padm_opts.local_improve))
          // bounding is the B&B host's job
          .compute_hpr_bound(false)
          // the fork's addIncumbent tests each pair side against the MIP
          // feasibility tolerance and the lin_sd row absorbs the full
          // strong-duality error, so only near-exact KKT points survive
          .strong_duality_error_tol(Real(1e-8));
        if (M_padm_opts.seed_primal)
          padm.warmstart_1st(root_primals);
        else
          padm.warmstart_2nd(root_duals);
        typename Padm_Solver::Visitor padm_visitor;
        try
          {
            padm.solve(padm_options, padm_visitor);
          }
        catch (const std::exception&)
          {
            const Real padm_secs = std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - padm_t0).count();
            M_heur_results.push_back({"padm-root", false, Real(0), padm_secs});
            return;
          }

        const Real padm_secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - padm_t0).count();
        const Real_Vector xy = padm.primal_solution();
        const Real_Vector& duals = padm.incumbent_solution_2nd();
        const bool have_incumbent = padm.best_upper_bound() < Real(1e40)
          && Index(xy.size()) >= M_data.num_primal_vars
          && Index(duals.size()) == n_duals;
        M_heur_results.push_back(
          {"padm-root", have_incumbent,
           have_incumbent ? padm.best_upper_bound() : Real(0), padm_secs});
        if (!have_incumbent)
          return;

        M_root_best_obj = padm.best_upper_bound();
        M_inject_padm_point(xy, duals, data_in, "[padm-root]");
      }

      // Greedy compute step (thread-safe: reads data_out and M_data, solves
      // its own follower LP, writes only into M_greedy; never touches data_in
      // or M_model).  Safe to run concurrently with PADM's root portfolio.
      // Threshold is the host primal bound only; the final best-of decision
      // against PADM's injected objective happens in the inject step.
      bool
      M_greedy_compute_root(const HighsCallbackOutput* data_out)
      {
        if (!M_greedy)
          return false;
        if (Index(data_out->mip_solution.size()) < M_data.num_primal_vars)
          return false;

        const Real ub = data_out->mip_primal_bound;
        const Real incumbent =
          (std::fabs(ub) < Real(1e30)) ? ub : Real(1e300);

        std::vector<Real> leader(M_data.ul_num_primal_vars, Real(0));
        for (Index v = 0; v < M_data.ul_num_primal_vars; ++v)
          leader[v] = data_out->mip_solution[v];

        const Real cap = std::max(Real(1),
          std::min(Real(0.05) * M_padm_opts.bnb_time_limit,
                   M_padm_opts.bnb_time_limit - data_out->running_time));
        const auto t0 = std::chrono::steady_clock::now();
        const bool found = M_greedy->run(leader, incumbent, cap, &M_greedy_cancel);
        M_greedy_secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        return found;
      }

      // Greedy inject step (main thread, after PADM): record its result, then
      // overwrite the buffer only if greedy strictly beats the best injected
      // so far this callback (M_root_best_obj, i.e. PADM's point).  Resolves
      // the LL dual-sign convention against strong duality; single setSolution.
      void
      M_greedy_inject_root(HighsCallbackInput* data_in, bool found)
      {
        if (!M_greedy)
          return;
        const Real obj = found ? M_greedy->best_obj() : Real(0);
        M_heur_results.push_back({"greedy-root", found, obj, M_greedy_secs});
        if (!found)
          return;
        if (!(obj < M_root_best_obj - Real(1e-6) * std::max(Real(1),
                                                            std::fabs(obj))))
          return;   // PADM's injected point is at least as good; leave it

        Real_Vector xy(M_greedy->best_primal().begin(),
                       M_greedy->best_primal().end());
        Real_Vector duals(M_greedy->best_duals().begin(),
                          M_greedy->best_duals().end());
        Real_Vector duals_neg(duals);
        for (Real& d : duals_neg) d = -d;
        const Real_Vector& d =
          std::fabs(M_strong_duality_residual(xy, duals)) <=
          std::fabs(M_strong_duality_residual(xy, duals_neg))
            ? duals : duals_neg;

        if (M_inject_padm_point(xy, d, data_in, "[greedy-root]"))
          M_root_best_obj = obj;
      }

      // Node-level PADM: re-invoked on the persistent instance from the LP
      // point the fork publishes every node_freq-th open node (Dive origin).
      // Budgeted: one cumulative wall-clock pool (5% of the B&B limit), a
      // tight iteration cap, and exponential backoff after non-improving
      // runs. The objective cut pinned to the incumbent makes every accepted
      // point an improvement. Localization (the optional pattern derived
      // from the node point) is never recovered: the fixings represent the
      // subtree the tree is searching, and a fixed subtree can be bilevel
      // infeasible -- something PADM cannot prove, only burn penalty ramps
      // against -- so a restricted-infeasible run just returns.
      void
      M_padm_run_node(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in)
      {
        if (M_padm_opts.node_freq <= 0 || !M_padm_problem)
          return;
        if (Dimension(data_out->mip_solution.size()) != ::highs::bilevel::util::hgs_num_vars(M_model))
          return;  // no point published for this dive
        const Real pool = Real(0.05) * M_padm_opts.bnb_time_limit;
        if (M_padm_node_secs >= pool)
          return;
        if ((++M_padm_node_seen % M_padm_node_backoff) != 0)
          return;

        const Index n_duals = M_data.ll_num_primal_constraints
          + M_data.ll_num_var_with_lb + M_data.ll_num_var_with_ub;
        Real_Vector node_duals(n_duals);
        for (Index k = 0; k < n_duals; ++k)
          node_duals[k] = data_out->mip_solution[M_first_dual_var_idx + k];
        Real_Vector node_primals(M_data.num_primal_vars);
        for (Index v = 0; v < M_data.num_primal_vars; ++v)
          node_primals[v] = data_out->mip_solution[v];

        // pin the objective cut to the incumbent: any point PADM finds
        // below it is an improvement by construction
        const Real ub = data_out->mip_primal_bound;
        const bool have_ub = std::fabs(ub) < Real(1e30);
        if (have_ub)
          M_padm_problem->add_or_update_objective_cut(
            ub - Real(1e-4) * std::max(Real(1), std::fabs(ub)));

        if (M_padm_opts.node_pattern)
          M_padm_problem->apply_incumbent_pattern(node_primals, node_duals);

        const auto padm_t0 = std::chrono::steady_clock::now();
        Padm_Node_Solver padm(*M_padm_problem);
        typename Padm_Node_Solver::Options padm_options;
        padm_options
          .time_limit(IntValue(std::max(Real(1),
            std::min(pool - M_padm_node_secs,
                     M_padm_opts.bnb_time_limit - data_out->running_time))))
          .max_iteration(IntValue(20))
          .initial_penalty_param(M_padm_penalty0)
          .terminate_first_feasible(false)
          .objective_cut(false)
          .compute_hpr_bound(false)
          .recover_localization(false)
          .strong_duality_error_tol(Real(1e-8));
        if (M_padm_opts.seed_primal)
          padm.warmstart_1st(node_primals);
        else
          padm.warmstart_2nd(node_duals);
        typename Padm_Node_Solver::Visitor padm_visitor;
        try
          {
            Cout_Silencer silence;   // hide native PADM solver output
            padm.solve(padm_options, padm_visitor);
          }
        catch (const std::exception&)
          {
            // resume()'s epilogue never ran: unrestrict the models
            M_padm_problem->clear_pattern();
            M_padm_problem->clear_trust_region();
            return;
          }

        const Real padm_secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - padm_t0).count();
        M_padm_node_secs += padm_secs;
        ++M_padm_node_runs;

        const Real_Vector xy = padm.primal_solution();
        const Real_Vector& duals = padm.incumbent_solution_2nd();
        const bool improved = padm.best_upper_bound() < Real(1e40)
          && (!have_ub || padm.best_upper_bound() < ub)
          && Index(xy.size()) >= M_data.num_primal_vars
          && Index(duals.size()) == n_duals;
        bool injected = false;
        if (improved)
          injected = M_inject_padm_point(xy, duals, data_in, "[padm-node]");
        if (injected)
          {
            M_padm_node_backoff = Count(1);
            M_padm_node_nonimp = Count(0);
            std::cout << "[padm-node] run " << M_padm_node_runs
                      << ": improved incumbent to " << padm.best_upper_bound()
                      << " (" << padm_secs << "s, pool "
                      << M_padm_node_secs << "/" << pool << "s)\n";
          }
        else if (++M_padm_node_nonimp >= Count(2))
          {
            // self-throttle: repeated dry runs double the skip cadence
            M_padm_node_backoff = std::min(Count(64),
                                           M_padm_node_backoff * Count(2));
            M_padm_node_nonimp = Count(0);
          }
      }

      // Strong-duality residual of a (primal xy, LL-dual duals) pair:
      // b^T lambda - lb^T lambda_lb + ub^T lambda_ub - (Cx)^T lambda - d_l^T y.
      // Zero at an exact bilevel point; also used to resolve the sign
      // convention of externally computed duals (e.g. the greedy heuristic).
      Real
      M_strong_duality_residual(const Real_Vector& xy,
                                const Real_Vector& duals) const
      {
        Real sd_error = Real(0);
        for (Count p = 0; p < M_data.b.num_nonzeros(); ++p)
          {
            const Index pos =
              M_data.b.index(p) - M_data.ul_num_primal_constraints;
            sd_error += M_data.b.value(p) * duals[pos];
          }
        for (Index p = 0; p < M_data.ll_num_var_with_lb; ++p)
          sd_error -= ::highs::bilevel::util::hgs_lb(M_model, M_data.ll_var_with_lb_idxs[p])
            * duals[M_data.ll_num_primal_constraints + p];
        for (Index p = 0; p < M_data.ll_num_var_with_ub; ++p)
          sd_error += ::highs::bilevel::util::hgs_ub(M_model, M_data.ll_var_with_ub_idxs[p])
            * duals[M_data.ll_num_primal_constraints
                    + M_data.ll_num_var_with_lb + p];
        for (Count p = 0; p < M_data.C.num_nonzeros(); ++p)
          sd_error -= M_data.C.value(p)
            * duals[M_data.C.row(p) - M_data.ul_num_primal_constraints]
            * xy[M_data.C.col(p)];
        for (Count p = 0; p < M_data.dl.num_nonzeros(); ++p)
          sd_error -= M_data.dl.value(p) * xy[M_data.dl.index(p)];
        return sd_error;
      }

      // Shared injection tail: sd-error gate for the lin_sd row, assembly,
      // and the user-solution handoff. Returns true when the point was
      // handed to HiGHS.
      bool
      M_inject_padm_point(const Real_Vector& xy, const Real_Vector& duals,
                          HighsCallbackInput* data_in, const char* tag)
      {
        Real_Vector sol = M_assemble_kkt_solution(xy, duals);

        // The lin_sd VI row (-R) absorbs the strong-duality error of the
        // point: with the z auxiliaries at their exact products the row
        // residual equals -sd_error, so a not-quite-exact point would be
        // rejected by the row feasibility check anyway -- skip it early.
        if (M_has_lin_sd)
          {
            const Real sd_error = M_strong_duality_residual(xy, duals);
            if (std::fabs(sd_error) > Real(5e-7))
              {
                std::cout << tag << " point not exact enough for the "
                          << "lin_sd row (sd error " << sd_error
                          << "); skipping injection\n";
                return false;
              }
          }

        HighsStatus status =
          data_in->setSolution(HighsInt(sol.size()), sol.data());
        if (status != HighsStatus::kOk)
          {
            std::cout << tag << " HiGHS rejected the solution vector\n";
            return false;
          }
        return true;
      }

      // Assemble a full KKT-space point from a PADM (primal, dual) pair:
      // primal block and dual block are direct copies; explicit slack
      // columns and lin_sd z auxiliaries follow from their defining rows.
      Real_Vector
      M_assemble_kkt_solution(const Real_Vector& xy, const Real_Vector& duals)
      {
        Real_Vector sol(::highs::bilevel::util::hgs_num_vars(M_model), Real(0));
        for (Index v = 0; v < M_data.num_primal_vars; ++v)
          sol[v] = xy[v];
        const Index n_duals = M_data.ll_num_primal_constraints
          + M_data.ll_num_var_with_lb + M_data.ll_num_var_with_ub;
        for (Index k = 0; k < n_duals; ++k)
          sol[M_first_dual_var_idx + k] = duals[k];

        // slack columns in the creation order of add_complementarity_slacks
        Index slack_idx = M_first_lb_slack_var_idx;
        for (Index var_idx : M_data.ll_var_with_lb_idxs)
          {
            const Real lb = ::highs::bilevel::util::hgs_lb(M_model, var_idx);
            if (std::abs(lb) <= 1e-12)
              continue;  // no-slack drop-in pair
            sol[slack_idx++] = xy[var_idx] - lb;         // y_j - s_lb = lb
          }
        for (Index var_idx : M_data.ll_var_with_ub_idxs)
          sol[slack_idx++] = ::highs::bilevel::util::hgs_ub(M_model, var_idx) - xy[var_idx];  // y_j + s_ub = ub

        // z auxiliaries of the linearized SD VI: z_p = lambda_p * (C_p x)
        if (M_has_lin_sd)
          for (Count p = 0; p < M_data.C.num_nonzeros(); ++p)
            {
              const Index pos =
                M_data.C.row(p) - M_data.ul_num_primal_constraints;
              sol[M_first_aux_var_idx + pos] +=
                duals[pos] * M_data.C.value(p) * xy[M_data.C.col(p)];
            }

        return sol;
      }

      Highs M_model;
      Highs M_separation_model;   // primal (HPR) block: Cix bounds
      Highs M_sep_dual_model;     // dual-feasibility block: λ bounds
      bool M_sep_ready = false;             // separation models built
      // Per-LL-row bound data retained by the OE builders (for the
      // projected z-free SD cut): Cix+/-, lambda-/+ (infinity = absent).
      Real_Vector M_vi_cix_plus, M_vi_cix_minus, M_vi_lam_lo, M_vi_lam_hi;
      Instance_Data   M_data;
      std::string     M_mps_filename;
      std::string     M_aux_filename;

      Index M_first_dual_var_idx;
      Index M_first_slack_var_idx;
      Index M_first_lb_slack_var_idx;
      Index M_first_ub_slack_var_idx;
      Index M_first_aux_var_idx;

      std::vector<Compl_Pair> M_compl_pairs;      // column-based (var-bound) pairs
      std::vector<Compl_Kind> M_compl_kind;       // kind of each col pair (lockstep)
      std::vector<Compl_Pair> M_compl_row_pairs;  // (row_idx, dual_col) constraint pairs
      std::vector<Sparse_Vector> M_C_rows_for_primal_var_idxs;

      bool M_has_lin_sd;                 // lin_sd row + z auxiliaries present (-R)
      bool M_product_triples_registered = false;  // z=lambda*(Cx) links registered
      bool M_sd_template_installed = false;        // z-free SD projected-cut template
      bool M_padm_done;                  // PADM root heuristic already ran
      Padm_Root_Options M_padm_opts;
      std::unique_ptr<Padm_Problem> M_padm_problem;  // persistent across invocations

      // Greedy follower-response heuristic (root, peer of PADM).  HiGHS owns
      // the incumbent; greedy proposes through the same user-solution channel.
      bool M_greedy_enabled = false;
      Real M_root_best_obj = Real(1e300);   // best obj injected this root cb
      Real M_greedy_secs = Real(0);         // wall time of the last greedy run
      // Cooperative cancel for the concurrent greedy root run: set once PADM
      // has finished and greedy has had its grace period, so a greedy pass much
      // longer than PADM is abandoned instead of blocking the callback.
      std::atomic<bool> M_greedy_cancel{false};
      std::unique_ptr<Greedy_Heuristic> M_greedy;
      int  M_sc_diag_nodes = 0;             // strat-cut diagnostic node counter

      // One aggregated root-heuristics table instead of per-heuristic spew.
      struct Heur_Result
      {
        std::string name;
        bool   has_obj;   // heuristic produced a bilevel point
        Real   obj;
        Real   secs;
      };
      std::vector<Heur_Result> M_heur_results;

      // RAII: silence std::cout for its lifetime (hides native PADM solver
      // output -- "Iterate ignored", "Improvement round", etc.).
      struct Cout_Silencer
      {
        std::streambuf* M_old;
        std::ostringstream M_sink;
        Cout_Silencer() : M_old(std::cout.rdbuf()) { std::cout.rdbuf(M_sink.rdbuf()); }
        ~Cout_Silencer() { std::cout.rdbuf(M_old); }
      };

      void
      M_print_heuristics_table()
      {
        if (M_heur_results.empty())
          return;
        Real best = Real(1e300);
        for (const auto& h : M_heur_results)
          if (h.has_obj) best = std::min(best, h.obj);
        const std::ios_base::fmtflags f = std::cout.flags();
        const std::streamsize p = std::cout.precision();
        std::cout << "[heuristics] root\n";
        std::cout << "  " << std::left << std::setw(14) << "heuristic"
                  << std::right << std::setw(14) << "objective"
                  << std::setw(10) << "time(s)" << "  used\n";
        std::cout << std::fixed << std::setprecision(4);
        for (const auto& h : M_heur_results)
          {
            std::cout << "  " << std::left << std::setw(14) << h.name
                      << std::right << std::setw(14);
            if (h.has_obj) std::cout << h.obj; else std::cout << "--";
            std::cout << std::setw(10) << h.secs << "  "
                      << ((h.has_obj && h.obj <= best + Real(1e-9)) ? "*" : "")
                      << "\n";
          }
        std::cout.flags(f);
        std::cout.precision(p);
      }
      // Distinct problems for the parallel root PADM portfolio (one per worker,
      // single-threaded subproblems); built once, cached across invocations.
      std::vector<std::unique_ptr<Padm_Problem>> M_padm_portfolio_problems;
      Real  M_padm_penalty0 = Real(64);  // scale-aware penalty from the root run
      Real  M_padm_node_secs = Real(0);  // cumulative node-run wall clock
      Count M_padm_node_runs = Count(0);
      Count M_padm_node_seen = Count(0); // published node points seen
      Count M_padm_node_backoff = Count(1);  // skip cadence after dry runs
      Count M_padm_node_nonimp = Count(0);   // consecutive non-improving runs

      RelaxationMode M_relaxation_mode;

      // Optional MIP warm-start vector (HBS_LOAD_SOL); applied at run_mip's
      // optimize (formerly wrapper Start()/optimize()).
      Real_Vector M_mip_start;

    }; // class MPS_AUX_Problem
  } // namespace highs_bilevel
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_MPS_AUX_PROBLEM_CCT
