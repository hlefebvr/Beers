// -----------------------------------------------------------------------------
/// @file
/// @brief  Strong-duality (SD) unit test for the analytic dual-bound work
///         (task-brief Section 6, test 1): for a real inter-fire instance and
///         many random binary leader fixings,
///
///           follower primal LP value  ==  follower dual LP value
///
///         (strong duality itself), and repeating the dual solve with the
///         cap-row multipliers' certified analytic bound (h_v <= M_v,
///         strategy_cuts::analytic_interfire_bounds) vs. left unbounded must
///         give the SAME dual optimum -- this is exactly what certifies that
///         M_v is a valid bound (not merely a bound that happens not to
///         bind on some point).
///
///         No B&C machinery is spun up here: the follower LP (for FIXED
///         leader columns) is built directly via ModelBuilder::lower_level
///         (primal) and ModelBuilder::dual_lower_level (dual, plus the same
///         bound-dual objective terms HBS_SD_EXACT's persistent row needs --
///         see kkt_reformulation.hpp's add_exact_sd_row() derivation comment
///         for why those terms are required for a fixed-leader instance
///         whose a_v columns carry a redundant explicit upper bound).
///
///         Usage: TestSdBound <instance-stem> [num-samples (default 100)]
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <random>
#include <string>
#include <vector>

#include <bilevel/core/strategy_cuts.hpp>
#include <bilevel/data/file_handling.hpp>
#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/instance_loader.hpp>
#include <bilevel/data/model_builder.hpp>

namespace
{
  int failures = 0;

  void check(bool ok, const std::string& what)
  {
    if (!ok)
      {
        std::fprintf(stderr, "FAIL: %s\n", what.c_str());
        ++failures;
      }
    else
      {
        std::printf("ok:   %s\n", what.c_str());
      }
  }

  bool near(double a, double b, double tol = 1e-6) { return std::fabs(a - b) <= tol; }

  using Real         = double;
  using Index        = int;
  using InstanceData = highs::bilevel::util::InstanceData<double, int, int>;
  using ModelBuilder  = highs::bilevel::util::ModelBuilder;
  using Consensus     = highs::bilevel::core::strategy_cuts::Consensus;
  namespace hgs = highs::bilevel::util;

  // Follower primal LP value with the leader columns in y_col_of fixed to
  // the given 0/1 assignment (in the SAME order as y_col_of's iteration).
  //
  // InstanceData's variable types are the ORIGINAL (typically all-binary)
  // instance declarations -- the "LP-LP" relaxation is an explicit step
  // (KktReformulation::relax_all_vars(), which mutates the BUILT model's
  // column types, never InstanceData itself) that must be reproduced here:
  // without it, `m` silently solves an INTEGER follower response, which can
  // differ from the true LP relaxation on non-tree (cyclic) graphs where
  // the follower polytope isn't guaranteed integral -- caught by comparing
  // against the from-scratch dual LP below, which has no such vars to relax.
  Real
  solve_primal(const InstanceData& data, const std::vector<Index>& leader_cols,
               const std::vector<double>& assignment)
  {
    Highs m;
    hgs::hgs_init(m);
    hgs::hgs_param(m, hgs::SolverIntParam::OUTPUT_FLAG, 0, false);
    ModelBuilder::lower_level(m, data);
    for (Index v = 0; v < hgs::hgs_num_vars(m); ++v)
      {
        const char vtype = hgs::hgs_vtype(m, v);
        if (vtype == hgs::hgs_integer() || vtype == hgs::hgs_binary())
          hgs::hgs_vtype(m, v, hgs::hgs_continuous());
      }
    for (std::size_t k = 0; k < leader_cols.size(); ++k)
      {
        hgs::hgs_lb(m, leader_cols[k], assignment[k]);
        hgs::hgs_ub(m, leader_cols[k], assignment[k]);
      }
    hgs::hgs_optimize(m);
    if (std::getenv("HBS_SDTEST_DEBUG"))
      std::fprintf(stderr, "[sdtest-debug] primal status=%d obj=%.10f\n",
                   (int) hgs::hgs_status(m), hgs::hgs_obj_val(m));
    return hgs::hgs_obj_val(m);
  }

  // Follower dual LP value for the SAME fixed leader assignment, optionally
  // with each cap-row multiplier's upper bound set to its certified M_v
  // (apply_M = true) or left unbounded (apply_M = false). Mirrors
  // kkt_reformulation.hpp's add_exact_sd_row() objective derivation, with
  // the McCormick u_v/y_v terms replaced by the NUMERIC (1 - assignment)
  // factor since the leader is fixed here, not a decision variable.
  Real
  solve_dual(const InstanceData& data, const Consensus& S, const std::vector<int>& M,
             const std::vector<Index>& leader_cols, const std::vector<double>& assignment,
             bool apply_M)
  {
    std::map<Index, double> fixed;
    for (std::size_t k = 0; k < leader_cols.size(); ++k) fixed[leader_cols[k]] = assignment[k];

    Highs m;
    hgs::hgs_init(m);
    hgs::hgs_param(m, hgs::SolverIntParam::OUTPUT_FLAG, 0, false);
    ModelBuilder::dual_lower_level(m, data, /*first_dual_var_idx=*/0);
    hgs::hgs_model_sense(m, hgs::hgs_minimize());

    const Index n_ll = data.ll_num_primal_constraints;
    std::vector<double> obj(hgs::hgs_num_vars(m), 0.0);

    // Lambda*p (follower's own budget row).
    const Real Lambda_val = [&] {
      const Index ul_row = data.ul_num_primal_constraints;
      for (int k = 0; k < data.b.num_nonzeros(); ++k)
        if (data.b.index(k) == ul_row + S.budget_row) return data.b.value(k);
      return Real(0);
    }();
    obj[S.budget_row] += Lambda_val;

    // sum_v (1 - x_v)*h_v, x_v = the FIXED leader value for node v's cap
    // partner; optionally cap h_v's column bound at M_v.
    for (Index v = 0; v < (Index) S.node_col.size(); ++v)
      {
        if (S.node_cap_row[v] < 0) continue;
        const Index h_col = S.node_cap_row[v];
        obj[h_col] += (1.0 - fixed.at(S.node_y[v]));
        if (apply_M) hgs::hgs_ub(m, h_col, Real(M[v]));
      }

    // Bound-dual terms (see add_exact_sd_row()'s derivation in
    // kkt_reformulation.hpp): + sum_k ub_k*lambda_ub_k - sum_k lb_k*lambda_lb_k.
    for (Index k = 0; k < data.ll_num_var_with_lb; ++k)
      obj[n_ll + k] -= data.primal_vars.lb(data.ll_var_with_lb_idxs[k]);
    for (Index k = 0; k < data.ll_num_var_with_ub; ++k)
      obj[n_ll + data.ll_num_var_with_lb + k] += data.primal_vars.ub(data.ll_var_with_ub_idxs[k]);

    hgs::hgs_obj_coeffs(m, obj);
    hgs::hgs_optimize(m);
    if (std::getenv("HBS_SDTEST_DEBUG"))
      std::fprintf(stderr, "[sdtest-debug] dual(applyM=%d) status=%d obj=%.10f\n",
                   (int) apply_M, (int) hgs::hgs_status(m), hgs::hgs_obj_val(m));
    return hgs::hgs_obj_val(m);
  }
}  // namespace

int
main(int argc, char** argv)
{
  if (argc < 2)
    {
      std::fprintf(stderr, "usage: %s <instance-stem> [num-samples]\n", argv[0]);
      return 2;
    }
  const std::string stem(argv[1]);
  const int num_samples = argc >= 3 ? std::atoi(argv[2]) : 100;

  InstanceData data;
  Consensus S;
  try
    {
      using FileHandling = highs::bilevel::util::FileHandling;
      const std::string mps = FileHandling::get_mps_filename(stem);
      const std::string aux = FileHandling::get_aux_filename(stem);
      highs::bilevel::util::InstanceLoader loader(mps, aux);
      data = loader.get_instance_data();

      Highs hpr;
      hgs::hgs_init(hpr);
      hgs::hgs_param(hpr, hgs::SolverIntParam::OUTPUT_FLAG, 0, false);
      ModelBuilder::hpr(hpr, data);
      S = highs::bilevel::core::strategy_cuts::detect(hpr, data);
    }
  catch (const highs::bilevel::util::DefaultException& e)
    {
      std::fprintf(stderr, "EXCEPTION IN %s: %s\n", e.where().c_str(), e.message().c_str());
      return 2;
    }
  check(S.ok, "instance matches the strict inter-fire structural fingerprint");
  if (!S.ok) return failures ? 1 : 0;

  const std::vector<int> M = highs::bilevel::core::strategy_cuts::analytic_interfire_bounds(S);
  const Real Phi = highs::bilevel::core::strategy_cuts::find_leader_budget_row(data, S);
  check(Phi >= 0, "leader budget row (sum y <= Phi) located");
  if (Phi < 0) return failures ? 1 : 0;

  std::vector<Index> leader_cols;
  for (Index v = 0; v < (Index) S.node_col.size(); ++v)
    if (S.node_cap_row[v] >= 0 &&
        std::find(leader_cols.begin(), leader_cols.end(), S.node_y[v]) == leader_cols.end())
      leader_cols.push_back(S.node_y[v]);

  std::mt19937 rng(12345);  // fixed seed: reproducible across runs
  std::uniform_int_distribution<int> pick_count(0, (int) std::min<Real>(Phi, leader_cols.size()));

  int sd_checked = 0, m_checked = 0;
  for (int s = 0; s < num_samples; ++s)
    {
      const int k = pick_count(rng);
      std::vector<Index> idx(leader_cols.size());
      for (std::size_t i = 0; i < idx.size(); ++i) idx[i] = (Index) i;
      std::shuffle(idx.begin(), idx.end(), rng);

      std::vector<double> assignment(leader_cols.size(), 0.0);
      for (int i = 0; i < k; ++i) assignment[idx[i]] = 1.0;

      if (std::getenv("HBS_SDTEST_DEBUG"))
        {
          std::fprintf(stderr, "[sdtest-debug] sample %d k=%d cols-set:", s, k);
          for (std::size_t i = 0; i < leader_cols.size(); ++i)
            if (assignment[i] > 0.5) std::fprintf(stderr, " %d", leader_cols[i]);
          std::fprintf(stderr, "\n");
        }

      const Real primal_val = solve_primal(data, leader_cols, assignment);
      const Real dual_val_M = solve_dual(data, S, M, leader_cols, assignment, /*apply_M=*/true);
      const Real dual_val_noM = solve_dual(data, S, M, leader_cols, assignment, /*apply_M=*/false);

      check(near(primal_val, dual_val_M),
            "sample " + std::to_string(s) + " (k=" + std::to_string(k) +
                "): primal == dual (with M), " + std::to_string(primal_val) +
                " vs " + std::to_string(dual_val_M));
      ++sd_checked;

      check(near(dual_val_M, dual_val_noM),
            "sample " + std::to_string(s) +
                ": dual unaffected by h<=M (M validity), " + std::to_string(dual_val_M) +
                " vs " + std::to_string(dual_val_noM));
      ++m_checked;
    }
  std::printf("checked strong duality on %d samples, M-validity on %d samples\n",
              sd_checked, m_checked);

  if (failures)
    {
      std::fprintf(stderr, "%d check(s) FAILED\n", failures);
      return 1;
    }
  std::printf("all checks passed\n");
  return 0;
}
