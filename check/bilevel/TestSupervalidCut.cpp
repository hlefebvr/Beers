// -----------------------------------------------------------------------------
/// @file
/// @brief  Validity test for the supervalid interdiction inequality
///         (highs/bilevel/core/supervalid_interdiction_cuts.hpp).
///
///         The inequality claims: if S is the survivor set of an OPTIMAL
///         follower response a* to a leader assignment y*, then every y'
///         with y'_{p(v)} = 0 for all v in S satisfies phi(y') >= phi(y*).
///         Cutting such y' away is therefore safe once a solution of value
///         phi(y*) is held.
///
///         That claim is what this test checks DIRECTLY, rather than checking
///         that the code runs: for many random leader assignments y*, it
///         computes phi(y*) exactly, reads off S, then samples many y'
///         DISJOINT FROM S (exactly the assignments the cut removes) and
///         verifies phi(y') >= phi(y*) - tol every time. A single violation
///         would mean the cut removes a strictly better leader assignment,
///         i.e. it can lose the optimum.
///
///         It also pins the two guard conditions that make the inequality
///         emittable at all: detect() must certify the structure, and
///         build_cut() must REFUSE when the survivor set is empty (there the
///         inequality would read 0 >= 1 and cut off the entire space).
///
///         Usage: TestSupervalidCut <instance-stem> [num-samples]
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

#include <bilevel/core/supervalid_interdiction_cuts.hpp>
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
    if (!ok) { std::fprintf(stderr, "FAIL: %s\n", what.c_str()); ++failures; }
    else     { std::printf("ok:   %s\n", what.c_str()); }
  }

  using Real         = double;
  using Index        = int;
  using InstanceData = highs::bilevel::util::InstanceData<double, int, int>;
  using ModelBuilder = highs::bilevel::util::ModelBuilder;
  namespace hgs = highs::bilevel::util;
  namespace sv  = highs::bilevel::core::supervalid;
}  // namespace

int
main(int argc, char** argv)
{
  setvbuf(stdout, nullptr, _IONBF, 0);
  if (argc < 2)
    {
      std::fprintf(stderr, "usage: %s <instance-stem> [num-samples]\n", argv[0]);
      return 2;
    }
  const std::string stem(argv[1]);
  const int samples = argc >= 3 ? std::atoi(argv[2]) : 30;

  using FileHandling = highs::bilevel::util::FileHandling;
  highs::bilevel::util::InstanceLoader loader(FileHandling::get_mps_filename(stem),
                                              FileHandling::get_aux_filename(stem));
  InstanceData data = loader.get_instance_data();

  const sv::Certificate cert = sv::detect(data);
  check(cert.ok, "instance certifies for the supervalid inequality");
  check(data.zero_sum_interdiction_certificate().ok, "zero-sum certificate holds");
  if (!cert.ok) return 1;
  std::printf("      cap rows: %zu of %d coupled\n",
              cert.cap_row.size(), cert.coupled_rows);

  // Follower model, integrality relaxed (the -r lp-lp response), rebuilt once
  // and re-solved with the leader columns fixed.
  Highs* F = new Highs();
  hgs::hgs_init(*F);
  hgs::hgs_param(*F, hgs::SolverIntParam::OUTPUT_FLAG, 0, false);
  ModelBuilder::lower_level(*F, data);
  for (Index v = 0; v < hgs::hgs_num_vars(*F); ++v)
    {
      const char t = hgs::hgs_vtype(*F, v);
      if (t == hgs::hgs_integer() || t == hgs::hgs_binary())
        hgs::hgs_vtype(*F, v, hgs::hgs_continuous());
    }

  const std::vector<Index>& leader = data.linking_vars_idxs;
  auto phi = [&](const std::vector<double>& y, std::vector<double>* sol) -> Real
  {
    for (std::size_t k = 0; k < leader.size(); ++k)
      { hgs::hgs_lb(*F, leader[k], y[k]); hgs::hgs_ub(*F, leader[k], y[k]); }
    hgs::hgs_optimize(*F);
    if (sol)
      {
        sol->assign(hgs::hgs_num_vars(*F), 0.0);
        for (Index v = 0; v < hgs::hgs_num_vars(*F); ++v) (*sol)[v] = hgs::hgs_x(*F, v);
      }
    return hgs::hgs_obj_val(*F);
  };

  // leader column -> its index within `leader`, to build disjoint samples
  std::vector<int> pos_of(data.num_primal_vars, -1);
  for (std::size_t k = 0; k < leader.size(); ++k) pos_of[leader[k]] = int(k);

  std::mt19937 rng(4242);
  std::bernoulli_distribution coin(0.5);
  const Real tol = 1e-7;

  int checked = 0, empty_S = 0;
  Real worst_violation = 0.0;
  for (int s = 0; s < samples; ++s)
    {
      std::vector<double> ystar(leader.size());
      for (auto& b : ystar) b = coin(rng) ? 1.0 : 0.0;
      std::vector<double> sol;
      const Real phi_star = phi(ystar, &sol);

      sv::Cut cut;
      if (!sv::build_cut(cert, sol, tol, cut)) { ++empty_S; continue; }

      // Sample leader assignments the cut REMOVES: zero on every leader column
      // in the cut, free elsewhere.
      std::vector<char> in_cut(leader.size(), 0);
      for (int c : cut.idx) if (pos_of[c] >= 0) in_cut[pos_of[c]] = 1;

      for (int t = 0; t < 8; ++t)
        {
          std::vector<double> yprime(leader.size());
          for (std::size_t k = 0; k < leader.size(); ++k)
            yprime[k] = in_cut[k] ? 0.0 : (coin(rng) ? 1.0 : 0.0);
          const Real phi_prime = phi(yprime, nullptr);
          ++checked;
          if (phi_prime < phi_star - 1e-6)
            worst_violation = std::max(worst_violation, phi_star - phi_prime);
        }
    }

  check(worst_violation == 0.0,
        "no removed assignment beats phi(y*) (worst violation " +
            std::to_string(worst_violation) + ")");
  check(checked > 0, "sampled some removed assignments (" +
                         std::to_string(checked) + ")");

  // Guard: an all-zero follower solution must NOT produce a cut (0 >= 1).
  {
    sv::Cut dummy;
    std::vector<double> zeros(data.num_primal_vars, 0.0);
    check(!sv::build_cut(cert, zeros, tol, dummy),
          "build_cut refuses an empty survivor set");
  }

  std::printf("checked %d removed assignments over %d leader samples "
              "(%d had an empty survivor set)\n", checked, samples, empty_S);
  if (failures) { std::fprintf(stderr, "%d check(s) FAILED\n", failures); std::_Exit(1); }
  std::printf("all checks passed\n");
  std::_Exit(0);
}
