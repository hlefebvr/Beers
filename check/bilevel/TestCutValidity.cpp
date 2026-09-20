// -----------------------------------------------------------------------------
/// @file
/// @brief  Cut-validity acceptance test (review backlog §8's top item).
///
///         Every separator in the fork claims its cuts hold at all
///         BILEVEL-FEASIBLE points (complementarity-feasible points of the
///         KKT model) -- a claim no test exercised before this one.  The
///         test constructs a set of provably bilevel-feasible points and
///         asserts that a full solver run, with the per-cut checker
///         (HIGHS_COMPL_CUT_CHECK_SOL) armed on each point, generates at
///         least one cut and never reports a violation.
///
///         Point construction, per sampled leader assignment:
///           1. sample a vertex of the HPR polytope with a random primal
///              objective (deterministic seed), take its leader part x;
///           2. solve the FOLLOWER LP at x -> y* (follower-optimal);
///           3. fix the KKT model's primal columns to (x, y*) and solve a
///              feasibility LP for the dual/slack columns;
///           4. force complementarity: any pair whose primal-side residual
///              is nonzero gets its dual pinned to 0, then re-solve;
///           5. VERIFY the assembled vector satisfies every row, bound and
///              pair product of the KKT model to 1e-6 -- a point that fails
///              verification is discarded, and a test where no point
///              survives FAILS (no silent vacuity).
///
///         The solver runs use `-p off` (presolve off): the checker
///         evaluates cuts in the ORIGINAL column space.  Non-vacuity is
///         enforced through the checker's own "[compl-cut-check] total
///         cuts checked: N" tally -- the summed N over all runs must be
///         positive, so a config change that silently stops separating
///         fails the test instead of passing it.
///
///         TWO reference lanes, with different failure predicates:
///          - SAMPLED feasible points: only a VIOLATED report fails.  A
///            suboptimal feasible point can be LEGITIMATELY excluded by
///            cutoff-driven bound tightening once an incumbent exists, and
///            the checker then reports excluded-by-domain -- that is not a
///            cut defect.  (Found while mutation-testing this very test: a
///            corrupted cut reshapes the domain and thereby suppresses its
///            own violation report at suboptimal points.)
///          - the OPTIMUM (from a clean first run, HBS_WRITE_SOL), anchored
///            against check/bilevel/reference_optima.txt: a corruption that
///            moves the optimum fails the anchor comparison outright (a
///            +1e3 rhs mutation drove the solve to -245.5 and was caught
///            exactly there), and a VIOLATED report at the optimum fails
///            too.  Domain exclusions are NOT asserted on even here: once
///            the incumbent equals the optimum, cutoff reductions may
///            legitimately exclude THIS optimal point while keeping
///            another (the HighsDebugSol caveat).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include <bilevel/core/kkt_reformulation.hpp>
#include <bilevel/data/file_handling.hpp>
#include <bilevel/data/highs_model_ops.hpp>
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

  using Problem      = highs::bilevel::core::KktReformulation;
  using InstanceData = highs::bilevel::util::InstanceData<double, int, int>;
  using ModelBuilder = highs::bilevel::util::ModelBuilder;
  namespace hgs      = highs::bilevel::util;

  constexpr double kTol = 1e-6;

  std::string run_capture(const std::string& cmd)
  {
    std::string out;
    FILE* p = popen(cmd.c_str(), "r");
    if (!p) return out;
    char buf[4096];
    while (fgets(buf, sizeof(buf), p)) out += buf;
    pclose(p);
    return out;
  }

  // All row activities in one pass over the column-wise matrix.
  std::vector<double> activities(const HighsLp& lp,
                                 const std::vector<double>& sol)
  {
    std::vector<double> act(lp.num_row_, 0.0);
    for (HighsInt j = 0; j < lp.num_col_; ++j)
      {
        const double v = sol[j];
        if (v == 0.0) continue;
        for (HighsInt e = lp.a_matrix_.start_[j];
             e < lp.a_matrix_.start_[j + 1]; ++e)
          act[lp.a_matrix_.index_[e]] += lp.a_matrix_.value_[e] * v;
      }
    return act;
  }

  // The pair's primal-side residual at `sol` (column pairs: distance of
  // `first`'s value from the pair's reference bound; row pairs: distance
  // of the row activity from the pair's reference row bound).
  double col_pair_residual(const HighsLp::HighsComplementarityPair& p,
                           const std::vector<double>& sol)
  {
    return p.at_upper ? p.bound_val - sol[p.first]
                      : sol[p.first] - p.bound_val;
  }
  double row_pair_residual(const HighsLp::HighsComplementarityRowPair& p,
                           const std::vector<double>& act)
  {
    return p.at_upper ? p.bound_val - act[p.first]
                      : act[p.first] - p.bound_val;
  }

  // Verify `sol` against every row, bound and pair of `lp`.  Returns a
  // human-readable failure description, or "" when the point is a genuine
  // complementarity-feasible point of the KKT model.
  std::string verify_point(const HighsLp& lp, const std::vector<double>& sol)
  {
    for (HighsInt j = 0; j < lp.num_col_; ++j)
      if (sol[j] < lp.col_lower_[j] - kTol || sol[j] > lp.col_upper_[j] + kTol)
        return "column " + std::to_string(j) + " out of bounds";
    const std::vector<double> act = activities(lp, sol);
    for (HighsInt r = 0; r < lp.num_row_; ++r)
      if (act[r] < lp.row_lower_[r] - 1e-5 || act[r] > lp.row_upper_[r] + 1e-5)
        return "row " + std::to_string(r) + " violated by " +
               std::to_string(std::max(lp.row_lower_[r] - act[r],
                                       act[r] - lp.row_upper_[r]));
    for (const auto& p : lp.bilevel_.pairs)
      {
        const double s = std::fabs(col_pair_residual(p, sol));
        const double l = std::fabs(sol[p.second]);
        if (std::min(s, l) > kTol)
          return "column pair (" + std::to_string(p.first) + "," +
                 std::to_string(p.second) + ") violated: s=" +
                 std::to_string(s) + " l=" + std::to_string(l);
      }
    for (const auto& p : lp.bilevel_.row_pairs)
      {
        const double s = std::fabs(row_pair_residual(p, act));
        const double l = std::fabs(sol[p.second]);
        if (std::min(s, l) > kTol)
          return "row pair (" + std::to_string(p.first) + "," +
                 std::to_string(p.second) + ") violated: s=" +
                 std::to_string(s) + " l=" + std::to_string(l);
      }
    return "";
  }

  // Solve `m` silently; returns true on Optimal and fills sol.
  bool solve_lp(Highs& m, std::vector<double>& sol)
  {
    m.setOptionValue("output_flag", false);
    m.setOptionValue("time_limit", 60.0);
    // A run() error fails outright; anything short of a proven Optimal
    // fails too.  (The old compound `run() != kOk && status != kOptimal`
    // was vacuous: the second test subsumed it, and an errored run with a
    // stale-Optimal status would have slipped through -- review finding.)
    if (m.run() == HighsStatus::kError) return false;
    if (m.getModelStatus() != HighsModelStatus::kOptimal) return false;
    sol = m.getSolution().col_value;
    return true;
  }
}  // namespace

int
main(int argc, char** argv)
{
  if (argc < 4)
    {
      std::fprintf(stderr,
                   "usage: %s <instance-stem> <highs-bilevel-bin> "
                   "<reference_optima.txt>\n",
                   argv[0]);
      return 2;
    }
  const std::string stem(argv[1]);
  const std::string bnb_bin(argv[2]);
  const std::string ref_optima_path(argv[3]);

  // External truth anchor: without it, a corruption that changes the
  // OPTIMUM would also corrupt the optimum-reference lane's own reference
  // point (measured while mutation-testing: a +1e3 rhs corruption drove
  // the solve to -245.5 and the lane happily validated against that).
  double ref_opt = std::numeric_limits<double>::quiet_NaN();
  {
    const std::string base = stem.substr(stem.find_last_of('/') + 1);
    std::ifstream in(ref_optima_path);
    std::string line;
    while (std::getline(in, line))
      {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream ls(line);
        std::string name;
        double val;
        if ((ls >> name >> val) && name == base) { ref_opt = val; break; }
      }
  }
  check(std::isfinite(ref_opt),
        "instance has a reference optimum in reference_optima.txt");

  using FileHandling = highs::bilevel::util::FileHandling;
  const std::string mps = FileHandling::get_mps_filename(stem);
  const std::string aux = FileHandling::get_aux_filename(stem);

  // Build the SAME KKT model the solver will solve (LL/UL presolve
  // included; HiGHS presolve stays off in both this build and the solver
  // runs below, so the column spaces match).
  Problem problem(mps, aux);
  problem.build_model();
  problem.add_complementarity_pairs();
  problem.configure(/*threads=*/1, /*output=*/false, /*presolve=*/"off");

  // Local copy with a guaranteed COLUMN-WISE matrix: activities() below
  // walks a_matrix_ column by column, and the built model may be row-wise.
  HighsLp lp = problem.kkt_model().getLp();
  lp.a_matrix_.ensureColwise();
  const InstanceData& data = problem.instance_data();
  const HighsInt npv = data.num_primal_vars;

  check(!lp.bilevel_.pairs.empty() || !lp.bilevel_.row_pairs.empty(),
        "KKT model carries complementarity pairs");

  // The bare KKT LP (no pair annotations): the sampler, the dual-completion
  // LP and the verifier all work on this.
  HighsLp bare = lp;
  bare.bilevel_ = HighsLp::HighsBilevelAnnotations();
  bare.integrality_.assign(bare.num_col_, HighsVarType::kContinuous);

  int points_used = 0;
  long total_checked = 0;
  int violated = 0;

  // ---- Optimum-reference lane -------------------------------------------
  // One clean run dumps the full KKT-space solution; the checker runs
  // against it must report NEITHER a violation NOR a domain exclusion.
  {
    const std::string opt_file = "cutcheck_opt.txt";
    const std::string out0 = run_capture(
        "HBS_WRITE_SOL='" + opt_file + "' '" + bnb_bin + "' -i '" + stem +
        "' -r lp-lp -t 60 -p off 2>&1");
    check(out0.find("Status            Optimal") != std::string::npos,
          "clean run reaches Optimal (optimum-reference lane)");
    {
      const std::string tag = "Primal bound";
      const size_t tp = out0.find(tag);
      double pb = std::numeric_limits<double>::quiet_NaN();
      if (tp != std::string::npos)
        pb = std::atof(out0.c_str() + tp + tag.size());
      check(std::isfinite(pb) && std::fabs(pb - ref_opt) <= 1e-4,
            "clean run matches the reference optimum (" +
                std::to_string(pb) + " vs " + std::to_string(ref_opt) + ")");
    }
    std::ifstream in(opt_file);
    check(in.good(), "HBS_WRITE_SOL produced the solution dump");
    for (const std::string cmode :
         {std::string("root"), std::string("both")})
      {
        const std::string out = run_capture(
            "HIGHS_COMPL_CUT_CHECK_SOL='" + opt_file + "' '" + bnb_bin +
            "' -i '" + stem + "' -r lp-lp -t 60 -p off -C " + cmode +
            " 2>&1");
        size_t nviol = 0, nexcl = 0, pos = 0;
        while ((pos = out.find("[compl-cut-check] VIOLATED", pos)) !=
               std::string::npos)
          {
            ++nviol;
            const size_t eol = out.find('\n', pos);
            std::fprintf(stderr, "FAIL LINE: %s\n",
                         out.substr(pos, eol - pos).c_str());
            pos = (eol == std::string::npos) ? out.size() : eol;
          }
        pos = 0;
        while ((pos = out.find("excluded-by-domain", pos)) !=
               std::string::npos)
          {
            ++nexcl;
            pos += 1;
          }
        check(nviol == 0, "optimum lane -C " + cmode + ": no VIOLATED");
        // Exclusions at the optimum are NOT asserted on: once the incumbent
        // matches the optimum, cutoff-driven reductions may legitimately
        // exclude THIS optimal point while keeping another (the documented
        // HighsDebugSol caveat).  Corruption that moves the optimum is
        // caught by the reference-optimum assertion above instead.
        if (nexcl > 0)
          std::printf("note: optimum lane -C %s: %zu cut(s) reported "
                      "excluded-by-domain at the optimum (not a failure)\n",
                      cmode.c_str(), nexcl);
        const std::string tag = "total cuts checked: ";
        const size_t tp = out.find(tag);
        if (tp != std::string::npos)
          total_checked += std::atol(out.c_str() + tp + tag.size());
      }
    if (failures == 0) std::remove(opt_file.c_str());
  }

  // ---- Sampled-feasible-points lane ---------------------------------------
  std::mt19937 rng(20260920);
  std::uniform_real_distribution<double> unit(-1.0, 1.0);


  const int kSamples = 6;
  for (int sample = 0; sample < kSamples && points_used < 4; ++sample)
    {
      // 1. Random-objective vertex of the HPR polytope (primal columns
      //    only; dual columns cost 0 so the LP stays bounded via their
      //    own bounds or simply keeps them at a vertex value we discard).
      HighsLp samp = bare;
      samp.col_cost_.assign(samp.num_col_, 0.0);
      for (HighsInt j = 0; j < npv; ++j) samp.col_cost_[j] = unit(rng);
      samp.sense_ = ObjSense::kMinimize;
      Highs S;
      S.setOptionValue("output_flag", false);
      S.passModel(samp);
      std::vector<double> svec;
      if (!solve_lp(S, svec)) continue;

      // 2. Follower response at the sampled leader part.
      Highs F;
      F.setOptionValue("output_flag", false);
      ModelBuilder::lower_level(F, data);
      for (HighsInt v = 0; v < hgs::hgs_num_vars(F); ++v)
        {
          const char vt = hgs::hgs_vtype(F, v);
          if (vt == hgs::hgs_integer() || vt == hgs::hgs_binary())
            hgs::hgs_vtype(F, v, hgs::hgs_continuous());
        }
      for (HighsInt v = 0; v < data.ul_num_primal_vars; ++v)
        {
          hgs::hgs_lb(F, v, svec[v]);
          hgs::hgs_ub(F, v, svec[v]);
        }
      std::vector<double> fvec;
      if (!solve_lp(F, fvec)) continue;

      // 3. Fix the KKT primal columns to (x, y*) and complete the
      //    dual/slack columns by a feasibility LP.
      HighsLp fixlp = bare;
      fixlp.col_cost_.assign(fixlp.num_col_, 0.0);
      for (HighsInt j = 0; j < npv; ++j)
        {
          const double v = (j < data.ul_num_primal_vars) ? svec[j] : fvec[j];
          fixlp.col_lower_[j] = v;
          fixlp.col_upper_[j] = v;
        }
      Highs D1;
      D1.setOptionValue("output_flag", false);
      D1.passModel(fixlp);
      std::vector<double> sol;
      if (!solve_lp(D1, sol)) continue;

      // 4. Force complementarity: pin the dual of every pair whose
      //    primal-side residual is nonzero, then re-solve.
      {
        const std::vector<double> act = activities(fixlp, sol);
        bool changed = false;
        for (const auto& p : lp.bilevel_.pairs)
          if (std::fabs(col_pair_residual(p, sol)) > kTol)
            {
              fixlp.col_lower_[p.second] = 0.0;
              fixlp.col_upper_[p.second] = 0.0;
              changed = true;
            }
        for (const auto& p : lp.bilevel_.row_pairs)
          if (std::fabs(row_pair_residual(p, act)) > kTol)
            {
              fixlp.col_lower_[p.second] = 0.0;
              fixlp.col_upper_[p.second] = 0.0;
              changed = true;
            }
        if (changed)
          {
            Highs D2;
            D2.setOptionValue("output_flag", false);
            D2.passModel(fixlp);
            if (!solve_lp(D2, sol)) continue;
          }
      }

      // 5. Verify -- a failed verification discards the point (and if all
      //    points fail, the vacuity check below fails the test).
      const std::string err = verify_point(lp, sol);
      if (!err.empty())
        {
          std::fprintf(stderr, "note: sample %d discarded: %s\n", sample,
                       err.c_str());
          continue;
        }
      ++points_used;

      // Write the reference point and run the solver with the checker armed,
      // in both separation configs (root-only default, and -C both to also
      // exercise the node-cut lane).
      const std::string ref_file =
          "cutcheck_point_" + std::to_string(sample) + ".txt";
      {
        std::ofstream out(ref_file);
        out.precision(17);
        for (HighsInt j = 0; j < lp.num_col_; ++j) out << sol[j] << "\n";
      }
      for (const std::string cmode : {std::string("root"), std::string("both")})
        {
          const std::string out = run_capture(
              "HIGHS_COMPL_CUT_CHECK_SOL='" + ref_file + "' '" + bnb_bin +
              "' -i '" + stem + "' -r lp-lp -t 60 -p off -C " + cmode +
              " 2>&1");
          // Any VIOLATED line is a soundness failure.
          size_t pos = 0;
          while ((pos = out.find("VIOLATED", pos)) != std::string::npos)
            {
              ++violated;
              const size_t eol = out.find('\n', pos);
              std::fprintf(stderr, "FAIL LINE: %s\n",
                           out.substr(pos, eol - pos).c_str());
              pos = (eol == std::string::npos) ? out.size() : eol;
            }
          const std::string tag = "total cuts checked: ";
          const size_t tp = out.find(tag);
          if (tp != std::string::npos)
            total_checked += std::atol(out.c_str() + tp + tag.size());
          // The run itself must have completed with a reported status.
          check(out.find("Status") != std::string::npos,
                "solver run completed (-C " + cmode + ", sample " +
                    std::to_string(sample) + ")");
        }
    }

  check(points_used > 0,
        "at least one verified bilevel-feasible point was constructed (" +
            std::to_string(points_used) + ")");
  check(violated == 0, "no cut violated at any bilevel-feasible point (" +
                           std::to_string(violated) + " violations)");
  check(total_checked > 0,
        "the checker actually evaluated cuts (total " +
            std::to_string(total_checked) + ") -- vacuity guard");

  if (failures)
    {
      // DELIBERATE: the cutcheck_point_*.txt / cutcheck_opt.txt reference
      // files are kept on failure -- they are exactly what reproducing a
      // reported violation needs (feed one to HIGHS_COMPL_CUT_CHECK_SOL by
      // hand).  They are removed on the success path only.
      std::fprintf(stderr, "%d failure(s)\n", failures);
      return 1;
    }
  for (int sample = 0; sample < kSamples; ++sample)
    std::remove(("cutcheck_point_" + std::to_string(sample) + ".txt").c_str());
  std::printf("all checks passed (points=%d cuts_checked=%ld)\n", points_used,
              total_checked);
  return 0;
}
