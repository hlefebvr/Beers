// -----------------------------------------------------------------------------
/// @file
/// @brief  Brute-force acceptance test for the SD-bounding work: on a small
///         hand-built synthetic inter-fire instance (synthetic/synth_sdbrute,
///         a 3-node star: root 1, children 2 and 3, Phi=1, Lambda=1),
///         enumerate every binary leader assignment respecting the budget,
///         compute the true bilevel optimum by brute force, and assert the
///         real B&C solver reproduces that exact optimum both with
///           (a) the DEFAULT config (root-aggregated SD block,
///               complementarity kept) -- this arm used to set HBS_SD_CUT=1,
///               a knob deleted in 2026-09 with the lazy SD path it fed, and
///           (b) HBS_SD_EXACT=1 (persistent exact SD row, leader binarized,
///               complementarity dropped).
///
///         Registered TWICE by CMake: leader declared binary
///         (synth_sdbrute) and CONTINUOUS (synth_sdbrute_cont); config (b)
///         additionally asserts the structural certificate FIRED on both,
///         guarding against ever reintroducing a declared-type check.
///
///         SOUNDNESS regression guard, not a benefit demonstration:
///         baseline already solves this instance at 0 nodes.
///         (scope discussion: docs/sd_capacity_bound.md)
///
///         Derivation (hand-checked): with the leader choosing which single
///         node to interdict (or none), the follower's best response value
///         phi(y) is:
///           y = (0,0,0):  phi = 3  (a1=a2=a3=1, no cap active)
///           y = (1,0,0):  phi = 1  (a1<=0 forces a2<=g2, a3<=g3, g2+g3<=1)
///           y = (0,1,0):  phi = 2  (a2<=0, but a1=1 and a3<=a1+g3=1 with g3=0)
///           y = (0,0,1):  phi = 2  (symmetric to (0,1,0))
///         so the leader's optimum is y=(1,0,0) (interdict the shared root),
///         true bilevel optimum = 1.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string>
#include <vector>

#include <bilevel/data/file_handling.hpp>
#include <bilevel/data/highs_model_ops.hpp>
#include <bilevel/data/instance_data.hpp>
#include <bilevel/data/instance_loader.hpp>
#include <bilevel/data/mip_solver_exit_codes.hpp>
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
  namespace hgs = highs::bilevel::util;

  Real
  phi(const InstanceData& data, const std::vector<Index>& leader_cols,
      const std::vector<double>& assignment)
  {
    Highs m;
    hgs::hgs_init(m);
    hgs::hgs_param(m, hgs::SolverIntParam::OUTPUT_FLAG, 0, false);
    ModelBuilder::lower_level(m, data);
    // Relax to the true LP-LP follower response -- see TestSdBound.cpp's
    // solve_primal() for why this is required (InstanceData's types are the
    // original, typically all-binary, instance declarations).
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

  // Run a command, capture stdout, return it as a string.
  std::string
  run_capture(const std::string& cmd)
  {
    std::string out;
    FILE* p = popen(cmd.c_str(), "r");
    if (!p) return out;
    char buf[4096];
    while (fgets(buf, sizeof(buf), p)) out += buf;
    pclose(p);
    return out;
  }

  bool
  parse_after(const std::string& text, const std::string& label, double& value)
  {
    const auto pos = text.find(label);
    if (pos == std::string::npos) return false;
    try
      {
        value = std::stod(text.substr(pos + label.size()));
        return true;
      }
    catch (...) { return false; }
  }

  // Run the B&C solver under the given env prefix and check its reported
  // Primal/Dual bound matches brute_opt. require_optimal additionally
  // asserts Status == Optimal; note that on THIS instance every config
  // (baseline included) proves optimality, so that assertion guards against
  // a config regressing to a timeout, not against the feature being a no-op
  // -- see the SCOPE note in the file header.
  void
  check_bnb_config(const std::string& bnb_bin, const std::string& stem,
                    const std::string& env_prefix, const std::string& label,
                    double brute_opt, bool require_optimal,
                    bool require_sd_exact_fired = false)
  {
    const int before = failures;
    const std::string out = run_capture(
        env_prefix + " " + bnb_bin + " -i " + stem + " -r lp-lp -t 30 2>&1");
    // The certificate is STRUCTURAL only (leader_binarization_certified()
    // never reads declared variable types in data_), so on this instance
    // HBS_SD_EXACT must fire whether the leader vars are declared binary
    // (synth_sdbrute) or continuous (synth_sdbrute_cont) -- the latter is
    // the regression this line exists for.
    if (require_sd_exact_fired)
      check(out.find("[sd-exact] structural certificate fired") != std::string::npos,
            label + ": sd-exact structural certificate fired");
    double primal_bound = std::numeric_limits<double>::quiet_NaN();
    double dual_bound = std::numeric_limits<double>::quiet_NaN();
    const bool primal_parsed = parse_after(out, "Primal bound", primal_bound);
    const bool dual_parsed = parse_after(out, "Dual bound", dual_bound);
    check(primal_parsed && dual_parsed, label + ": reported primal and dual bounds");
    if (primal_parsed)
      check(near(primal_bound, brute_opt),
            label + ": primal bound matches brute force: " +
                std::to_string(primal_bound) + " vs " + std::to_string(brute_opt));
    if (dual_parsed)
      check(near(dual_bound, brute_opt),
            label + ": dual bound matches brute force: " +
                std::to_string(dual_bound) + " vs " + std::to_string(brute_opt));
    if (require_optimal)
      check(out.find("Status            Optimal") != std::string::npos,
            label + ": reached Status Optimal");
    if (failures != before)
      std::fprintf(stderr, "--- %s output ---\n%s\n", label.c_str(), out.c_str());
  }
}  // namespace

int
main(int argc, char** argv)
{
  if (argc < 3)
    {
      std::fprintf(stderr, "usage: %s <instance-stem> <highs-bilevel-bin>\n", argv[0]);
      return 2;
    }
  const std::string stem(argv[1]);
  const std::string bnb_bin(argv[2]);

  using FileHandling = highs::bilevel::util::FileHandling;
  const std::string mps = FileHandling::get_mps_filename(stem);
  const std::string aux = FileHandling::get_aux_filename(stem);
  highs::bilevel::util::InstanceLoader loader(mps, aux);
  InstanceData data = loader.get_instance_data();

  check(data.num_linking_variables > 0 && data.num_linking_variables <= 15,
        "leader has a small (n<=15) linking-variable set (brute-forceable)");
  const std::vector<Index>& leader_cols = data.linking_vars_idxs;
  const int n = (int) leader_cols.size();

  // Brute force: enumerate ALL 2^n binary assignments, keep the feasible
  // ones (respecting the leader's own UL budget rows, read generically off
  // the model rather than assuming a specific Phi), track the minimum phi.
  Highs hpr_check;
  hgs::hgs_init(hpr_check);
  hgs::hgs_param(hpr_check, hgs::SolverIntParam::OUTPUT_FLAG, 0, false);
  ModelBuilder::hpr(hpr_check, data);

  Real brute_opt = std::numeric_limits<Real>::infinity();
  int feasible_count = 0;
  for (int mask = 0; mask < (1 << n); ++mask)
    {
      std::vector<double> assignment(n);
      for (int i = 0; i < n; ++i) assignment[i] = (mask >> i) & 1;
      // Feasibility w.r.t. the leader's OWN UL rows: fix the leader columns
      // on a fresh HPR copy and check the UL block is satisfiable (bounds
      // only touch leader columns, so any UL-row violation is immediate).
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
      ++feasible_count;

      const Real v = phi(data, leader_cols, assignment);
      if (v < brute_opt) brute_opt = v;
    }
  check(feasible_count > 0, "at least one budget-feasible leader assignment exists");
  std::printf("brute force: %d/%d assignments feasible, optimum = %.10f\n",
              feasible_count, 1 << n, brute_opt);

  // (a) default config: root-aggregated SD block -- bound-consistent, not
  // necessarily proven optimal on every run.  The env string is empty because
  // the knob this arm used to set (HBS_SD_CUT) was deleted in 2026-09.
  //
  // NOT distinct coverage from (b): HBS_SD_EXACT defaults to 1 and (b)
  // asserts it fires on these same stems, so (a) takes the identical
  // SD-exact path, binarizing the leader and dropping complementarity.  It
  // was equally redundant before the deletion (HBS_SD_CUT=1 did not suppress
  // SD-exact either).  Arm (c) is the genuine complementarity-KEPT case.
  check_bnb_config(bnb_bin, stem, "",
                    "default", brute_opt, /*require_optimal=*/false);

  // (b) HBS_SD_EXACT: the persistent exact SD row, leader binarized,
  // complementarity dropped entirely. Must still reproduce the brute-forced
  // optimum -- the point of the test. It reaches Optimal here, but so does
  // baseline on an instance this small, so that is not evidence of the
  // feature working; see the file header's SCOPE note.
  check_bnb_config(bnb_bin, stem, "HBS_SD_EXACT=1", "sd_exact", brute_opt,
                    /*require_optimal=*/true, /*require_sd_exact_fired=*/true);

  // (c) HBS_SD_EXACT=0 reference: the un-binarized complementarity path
  // must reach the same optimum. This breaks a circularity in (b) on the
  // continuous-leader stems: the brute force enumerates only BINARY
  // leader assignments -- exactly the implied binariness the certificate
  // claims -- so a wrongly-firing certificate and the binarized solver
  // could agree with each other while both miss a fractional true
  // optimum. The reference solve makes no binariness assumption and
  // cannot be fooled the same way.
  check_bnb_config(bnb_bin, stem, "HBS_SD_EXACT=0", "reference", brute_opt,
                    /*require_optimal=*/false);

  if (failures)
    {
      std::fprintf(stderr, "%d check(s) FAILED\n", failures);
      return 1;
    }
  std::printf("all checks passed\n");
  return 0;
}
