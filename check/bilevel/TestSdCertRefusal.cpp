// -----------------------------------------------------------------------------
/// @file
/// @brief  Negative acceptance tests for leader_binarization_certified():
///         three near-miss variants of synth_sdbrute_cont, each violating
///         exactly one leg of the "leader polytope is box + integral
///         cardinality" claim, must make the certificate REFUSE -- the
///         default-on HBS_SD_EXACT path must not fire, and the solver must
///         reproduce the true LP-LP optimum (which is fractional-leader on
///         two of them, so a wrongly-fired binarization would visibly move
///         the proven bounds).
///
///           synth_sdcert_ulrow    a second UL row Y1+Y2+Y3 <= 0.5 beside
///                                 LEADBUD <= 1 (integral-rhs leg of the
///                                 laminar UL-block check -- a fractional
///                                 touching row cuts the box+cardinality
///                                 polytope; contrast synth_sdbrute_twobud,
///                                 where a nested INTEGER second budget
///                                 must keep the certificate firing);
///                                 true optimum 2.5 at y = (0.5, 0, 0).
///           synth_sdcert_fracphi  LEADBUD rhs 0.5 (Phi-integrality leg);
///                                 true optimum 2.5 at y = (0.5, 0, 0).
///           synth_sdcert_lbbox    Y2, Y3 boxed to [0.4, 1] (exact-[0,1]
///                                 leg); binarizing a [0.4, 1] var
///                                 manufactures inconsistent bounds and a
///                                 false "Infeasible" verdict.
///           synth_sdcert_mixrow   a UL row W1 + Y1 <= 1 mixing a
///                                 pure-leader column into a touching row
///                                 (only-linking-vars leg); true optimum 1.
///           synth_sdcert_nonlam   overlapping non-nested supports
///                                 {Y1,Y2} <= 1, {Y2,Y3} <= 1 with integer
///                                 rhs (laminarity leg; this interval
///                                 structure happens to be TU, so the
///                                 refusal is conservative -- the test
///                                 pins the conservatism, and both arms
///                                 agree on the optimum of 1).
///
///         Each of these fired the certificate and produced a wrong
///         proven-"Optimal" or a false "Infeasible" before the guards
///         (adversarial review of the structure-only certificate,
///         2026-08-04). The positive twin lives in TestSdBruteForce.cpp,
///         which asserts the certificate DOES fire on synth_sdbrute and
///         synth_sdbrute_cont.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string>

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

  // Looser than TestSdBruteForce's 1e-6: these bounds come out of a full
  // B&B run at its gap tolerance (measured: 2.499999 for a true 2.5), not
  // out of a single LP.
  bool near(double a, double b, double tol = 1e-4) { return std::fabs(a - b) <= tol; }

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
}  // namespace

int
main(int argc, char** argv)
{
  if (argc < 4)
    {
      std::fprintf(stderr, "usage: %s <instance-stem> <highs-bilevel-bin> <true-optimum>\n",
                   argv[0]);
      return 2;
    }
  const std::string stem(argv[1]);
  const std::string bnb_bin(argv[2]);
  const double true_opt = std::atof(argv[3]);

  const std::string out =
      run_capture(bnb_bin + " -i " + stem + " -r lp-lp -t 30 2>&1");

  // The certificate must REFUSE: this instance violates one leg of the
  // box+integral-cardinality claim, so firing here is exactly the wrong
  // answer the guards exist to prevent.
  check(out.find("[sd-exact] structural certificate fired") == std::string::npos,
        "certificate refused (no [sd-exact] fired line)");

  double primal_bound = std::numeric_limits<double>::quiet_NaN();
  double dual_bound = std::numeric_limits<double>::quiet_NaN();
  const bool primal_parsed = parse_after(out, "Primal bound", primal_bound);
  const bool dual_parsed = parse_after(out, "Dual bound", dual_bound);
  check(primal_parsed && dual_parsed, "reported primal and dual bounds");
  if (primal_parsed)
    check(near(primal_bound, true_opt),
          "primal bound matches true optimum: " + std::to_string(primal_bound) +
              " vs " + std::to_string(true_opt));
  if (dual_parsed)
    check(near(dual_bound, true_opt),
          "dual bound matches true optimum: " + std::to_string(dual_bound) +
              " vs " + std::to_string(true_opt));
  check(out.find("Status            Optimal") != std::string::npos,
        "reached Status Optimal");

  if (failures)
    {
      std::fprintf(stderr, "%d check(s) FAILED\n--- output ---\n%s\n", failures,
                   out.c_str());
      return 1;
    }
  std::printf("all checks passed\n");
  return 0;
}
