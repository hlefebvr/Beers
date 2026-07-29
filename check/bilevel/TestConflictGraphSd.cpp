// -----------------------------------------------------------------------------
/// @file
/// @brief  Conflict-graph (bcpins-shaped) counterpart to TestSdBound.cpp: the
///         ONLY coverage of conflict_graph::detect() and of the row math in
///         KktReformulation::build_sd_row_spec()'s conflict_graph::Consensus
///         overload.
///
///         Why this exists: that overload is dead code in practice. The
///         LPBoundProvider it depends on never certifies, for two independent
///         reasons measured on bcpins -- `max h_r` over the raw dual polytope
///         is genuinely unbounded, and the separation presolve turns that into
///         a hard LP error rather than a clean Unbounded (see solver_options.md's
///         HBS_SD_EXACT entry for both, and for why fixing them is not
///         currently worth it). Should either be addressed, this row math goes
///         live in production having never executed. This test pins it down
///         beforehand, without depending on the provider certifying.
///
///         What is checked, for every budget-feasible binary leader
///         assignment:
///           1. the strict fingerprint matches, with the expected shape
///              (K = 2, three leader-gated rows, one fixed row), and it
///              covers EVERY lower-level row -- see the coverage note below;
///           2. follower primal LP value == the dual LP value assembled from
///              exactly the terms build_sd_row_spec() emits, i.e.
///                sum_r [ (K-1) + (1 - x_r) ] h_r        (leader-gated rows)
///              + sum_r (K-1) h_r                        (fixed rows)
///              + sum_k ub_k lambda_ub_k - sum_k lb_k lambda_lb_k
///              A sign or (K-1) error in that overload breaks this equality;
///           3. capping every h_r at a provably valid M leaves the dual
///              optimum unchanged (M-validity, as in TestSdBound.cpp).
///
///         The M used is sum_v w_v, the total follower objective weight,
///         which is valid here by a short argument: every row's effective
///         rhs is >= K-1 = 1 > 0 and every bound-dual term is >= 0 (all
///         follower lower bounds are 0), so the dual objective is at least
///         1 * h_r for each r; since the dual optimum equals the primal
///         optimum, which is at most sum_v w_v, no optimal dual solution
///         needs h_r above that. This is deliberately NOT the bound
///         LPBoundProvider computes -- the point is to exercise the row math
///         under *a* valid M without waiting on the provider.
///
///         COVERAGE NOTE: unlike gated_network::detect(), which rejects the
///         instance when a lower-level row touching its columns fails to
///         match, conflict_graph::detect() silently skips non-matching rows
///         ("unrelated LL row: harmless") and build_sd_row_spec() then omits
///         their dual terms. For a row with nonzero rhs that understates the
///         dual objective, which -- with complementarity dropped under
///         HBS_SD_EXACT -- would stop the SD row from enforcing follower
///         optimality. Check 1 therefore asserts full row coverage on this
///         instance, so the gap cannot be reached silently from here.
///
///         Usage: TestConflictGraphSd <instance-stem>
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>
#include <string>
#include <vector>

#include <bilevel/core/conflict_graph_structure.hpp>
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
  using ModelBuilder = highs::bilevel::util::ModelBuilder;
  using Consensus    = highs::bilevel::core::conflict_graph::Consensus;
  namespace hgs = highs::bilevel::util;

  // Follower primal LP value with the leader columns fixed to the given 0/1
  // assignment. Integrality is relaxed for the same reason as in
  // TestSdBound.cpp's solve_primal(): InstanceData carries the ORIGINAL
  // (all-binary) declarations, and the reformulation actually solved under
  // -r lp-lp relaxes them.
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
    return hgs::hgs_obj_val(m);
  }

  // Follower dual LP value, with the objective assembled from exactly the
  // terms build_sd_row_spec(conflict_graph::Consensus) emits. The McCormick
  // u_r column of add_exact_sd_row() equals h_r * (1 - x_r) at binary x, so
  // with the leader FIXED here it is folded into h_r's coefficient directly.
  Real
  solve_dual(const InstanceData& data, const Consensus& CG,
             const std::vector<Index>& leader_cols,
             const std::vector<double>& assignment, bool apply_M, Real M)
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

    for (std::size_t i = 0; i < CG.row.size(); ++i)
      {
        const Index h_col = CG.row[i];
        // Direct (K-1) term on every matched row, plus the (1 - x_r) part
        // that only leader-gated rows carry (fixed rows have no leader var).
        obj[h_col] += CG.K - 1.0;
        if (CG.linking_var[i] >= 0)
          obj[h_col] += 1.0 - fixed.at(CG.linking_var[i]);
        if (apply_M) hgs::hgs_ub(m, h_col, M);
      }

    // Bound-dual terms, matching add_exact_sd_row():
    //   + sum_k ub_k lambda_ub_k  -  sum_k lb_k lambda_lb_k
    for (Index k = 0; k < data.ll_num_var_with_lb; ++k)
      obj[n_ll + k] -= data.primal_vars.lb(data.ll_var_with_lb_idxs[k]);
    for (Index k = 0; k < data.ll_num_var_with_ub; ++k)
      obj[n_ll + data.ll_num_var_with_lb + k] += data.primal_vars.ub(data.ll_var_with_ub_idxs[k]);

    hgs::hgs_obj_coeffs(m, obj);
    hgs::hgs_optimize(m);
    return hgs::hgs_obj_val(m);
  }
}  // namespace

int
main(int argc, char** argv)
{
  if (argc < 2)
    {
      std::fprintf(stderr, "usage: %s <instance-stem>\n", argv[0]);
      return 2;
    }
  const std::string stem(argv[1]);

  InstanceData data;
  Consensus CG;
  try
    {
      using FileHandling = highs::bilevel::util::FileHandling;
      highs::bilevel::util::InstanceLoader loader(FileHandling::get_mps_filename(stem),
                                                  FileHandling::get_aux_filename(stem));
      data = loader.get_instance_data();

      Highs hpr;
      hgs::hgs_init(hpr);
      hgs::hgs_param(hpr, hgs::SolverIntParam::OUTPUT_FLAG, 0, false);
      ModelBuilder::hpr(hpr, data);
      CG = highs::bilevel::core::conflict_graph::detect(hpr, data);
    }
  catch (const highs::bilevel::util::DefaultException& e)
    {
      std::fprintf(stderr, "EXCEPTION IN %s: %s\n", e.where().c_str(), e.message().c_str());
      return 2;
    }

  // ---- 1. fingerprint shape -------------------------------------------------
  check(CG.ok, "instance matches the strict conflict-graph structural fingerprint");
  if (!CG.ok) return 1;
  check(near(CG.K, 2.0), "detected leader-gated RHS K == 2, got " + std::to_string(CG.K));

  int gated = 0, fixed_rows = 0;
  for (std::size_t i = 0; i < CG.row.size(); ++i)
    (CG.linking_var[i] >= 0 ? gated : fixed_rows)++;
  check(gated == 3, "3 leader-gated conflict rows, got " + std::to_string(gated));
  check(fixed_rows == 1, "1 fixed conflict row, got " + std::to_string(fixed_rows));

  // Coverage: build_sd_row_spec() only emits dual terms for MATCHED rows, and
  // conflict_graph::detect() skips non-matching rows instead of rejecting the
  // instance. Assert every lower-level row is matched, so the omitted-term
  // gap described in the file header cannot be reached from this instance.
  check((Index) CG.row.size() == data.ll_num_primal_constraints,
        "fingerprint covers every LL row (" + std::to_string(CG.row.size()) + "/" +
            std::to_string(data.ll_num_primal_constraints) + ")");

  // ---- valid M (see header for the argument) --------------------------------
  Real total_weight = 0.0;
  for (int p = 0; p < data.dl.num_nonzeros(); ++p)
    if (data.dl.index(p) < data.num_primal_vars) total_weight += std::fabs(data.dl.value(p));
  check(total_weight > 0.0, "follower objective has positive total weight");
  const Real M = total_weight;

  // ---- 2./3. strong duality and M-validity over all leader assignments ------
  const std::vector<Index>& leader_cols = data.linking_vars_idxs;
  const int n = (int) leader_cols.size();
  check(n > 0 && n <= 15, "small binary linking-variable set (enumerable)");

  Highs feas_proto;
  hgs::hgs_init(feas_proto);
  hgs::hgs_param(feas_proto, hgs::SolverIntParam::OUTPUT_FLAG, 0, false);

  Real brute_opt = std::numeric_limits<Real>::infinity();
  int checked = 0;
  for (int mask = 0; mask < (1 << n); ++mask)
    {
      std::vector<double> assignment(n);
      for (int i = 0; i < n; ++i) assignment[i] = (mask >> i) & 1;

      // Budget feasibility w.r.t. the leader's own UL rows, read off the model
      // rather than assuming a particular Phi.
      Highs feas;
      hgs::hgs_init(feas);
      hgs::hgs_param(feas, hgs::SolverIntParam::OUTPUT_FLAG, 0, false);
      ModelBuilder::hpr(feas, data);
      for (int i = 0; i < n; ++i)
        {
          hgs::hgs_lb(feas, leader_cols[i], assignment[i]);
          hgs::hgs_ub(feas, leader_cols[i], assignment[i]);
        }
      for (Index v = 0; v < hgs::hgs_num_vars(feas); ++v)
        {
          const char vtype = hgs::hgs_vtype(feas, v);
          if (vtype == hgs::hgs_integer() || vtype == hgs::hgs_binary())
            hgs::hgs_vtype(feas, v, hgs::hgs_continuous());
        }
      hgs::hgs_optimize(feas);
      if (hgs::hgs_status(feas) != highs::bilevel::MIPSolverExitCode::OPTIMAL) continue;

      const Real primal = solve_primal(data, leader_cols, assignment);
      const Real dual_M = solve_dual(data, CG, leader_cols, assignment, true, M);
      const Real dual_noM = solve_dual(data, CG, leader_cols, assignment, false, M);

      const std::string tag = "mask " + std::to_string(mask);
      check(near(primal, dual_M),
            tag + ": primal == SdRowSpec dual (with M), " + std::to_string(primal) +
                " vs " + std::to_string(dual_M));
      check(near(dual_M, dual_noM),
            tag + ": dual unaffected by h <= M (M-validity), " + std::to_string(dual_M) +
                " vs " + std::to_string(dual_noM));
      ++checked;
      brute_opt = std::min(brute_opt, primal);
    }

  check(checked > 0, "at least one budget-feasible leader assignment exists");
  // Pins the instance's semantics: interdicting the X1-X4 edge is the unique
  // best leader move (see the derivation in the .mps comment / SCOPE above),
  // so a silent change to the instance data cannot go unnoticed.
  check(near(brute_opt, 2.0),
        "brute-force leader optimum == 2, got " + std::to_string(brute_opt));
  std::printf("checked %d budget-feasible leader assignments, M = %.6f\n", checked, M);

  if (failures)
    {
      std::fprintf(stderr, "%d check(s) FAILED\n", failures);
      return 1;
    }
  std::printf("all checks passed\n");
  return 0;
}
