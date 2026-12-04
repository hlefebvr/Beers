// -----------------------------------------------------------------------------
/// @file
/// @brief  An unbounded relaxation (complementarity and integrality relaxed)
///         is reported as "Unbounded relaxation", exit 10, dual bound -inf,
///         with a Reason row saying the bilevel problem is not decided --
///         through the Solver API and the command line (issue #156).  main
///         reported HiGHS's "infeasible or unbounded" verdict as Infeasible,
///         exit 2, so an unbounded bilevel problem and one with a finite
///         optimum were both called infeasible.  A model that solves as a
///         plain LP is the exception: that LP is the whole problem, so its
///         ray proves the problem unbounded, "Unbounded", exit 11.
///
///         beers-test-unbounded-relaxation <beers binary> <synthetic dir>
///
///         The synth_unbrel_* models (follower: min y s.t. y >= f(x)):
///           unbounded   bilevel unbounded (y = x, leader min -x, x >= 0)
///           finite      bilevel optimum -2 (x = -1, y = 0), relaxation
///                       unbounded in y; presolve on closes it, and so does
///                       the strong-duality root row with presolve off
///           infeasible  bilevel infeasible (leader row y >= x + 1 against
///                       the follower's y = x), relaxation unbounded through
///                       a free leader pair z <= w
///           relinf      relaxation infeasible (x1+x2, x2+x3, x1+x3 <= 1,
///                       x1+x2+x3 >= 1.6) behind a dual-infeasible column:
///                       presolve says "infeasible or unbounded"
///           plainlp     no follower row, follower min y over [0, 5]:
///                       lower-level presolve fixes y, the KKT model is a
///                       plain LP with a ray (leader min -x, x >= 0):
///                       "Unbounded", exit 11
///           plainmip    plainlp with x integer: under mip-lp the model
///                       solves as a MIP, whose LP ray does not prove the
///                       MIP unbounded, so "Unbounded relaxation", exit 10;
///                       under lp-lp integrality is relaxed, exit 11
///           infctrl     plainly infeasible (no ray)
///
///         Checked besides status and exit code: the decision line
///         "Infeasible or unbounded: the relaxation is ..." where the
///         relaxation is solved once more, the dual bound (inf for
///         Infeasible, -inf for an unbounded relaxation, an unbounded plain
///         LP and a plain LP's iteration-limit stop), the primal bound, and
///         the Reason row of both unbounded statuses.
// -----------------------------------------------------------------------------

#include <beers/core/kkt_reformulation.h>
#include <beers/core/solver.h>
#include <beers/data/file_handling.hpp>
#include <beers/data/log_layout.hpp>

#include "TestUtil.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

namespace {
using beers_test::check;
using beers::core::StatusCode;

std::string g_beers, g_dir;

enum class Expect {
  kUnboundedRelaxation,
  kUnbounded,
  kInfeasible,
  kOptimal,
  kSolutionLimit
};

const char* name(Expect e) {
  switch (e) {
    case Expect::kUnboundedRelaxation: return "Unbounded relaxation";
    case Expect::kUnbounded: return "Unbounded";
    case Expect::kInfeasible: return "Infeasible";
    case Expect::kOptimal: return "Optimal";
    case Expect::kSolutionLimit: return "Solution limit reached";
  }
  return "?";
}
int exitOf(Expect e) {
  switch (e) {
    case Expect::kUnboundedRelaxation: return 10;
    case Expect::kUnbounded: return 11;
    case Expect::kInfeasible: return 2;
    case Expect::kOptimal: return 0;
    case Expect::kSolutionLimit: return 8;
  }
  return -1;
}

// The rest of a report row after its label (empty without it).
std::string reportRow(const std::string& out, const std::string& label) {
  const size_t at = out.rfind("Solving report");
  if (at == std::string::npos) return std::string();
  const size_t row = out.find("\n  " + label + " ", at);
  if (row == std::string::npos) return std::string();
  size_t k = row + 3 + label.size();
  while (k < out.size() && out[k] == ' ') ++k;
  return out.substr(k, out.find('\n', k) - k);
}

// The dual bound a report row must read: inf for Infeasible, -inf for an
// unbounded relaxation, an unbounded plain LP and a plain LP's limit stop
// (nullptr: not checked).
const char* dualBoundOf(Expect e) {
  switch (e) {
    case Expect::kInfeasible: return "inf";
    case Expect::kUnboundedRelaxation:
    case Expect::kUnbounded:
    case Expect::kSolutionLimit: return "-inf";
    case Expect::kOptimal: return nullptr;
  }
  return nullptr;
}

// The decision line of a run whose "infeasible or unbounded" verdict is
// settled by solving the relaxation once more.
const char* kDecisionLine = "Infeasible or unbounded: the relaxation is ";

// `incumbent`: the primal bound the run must report (NAN: inf, no
// incumbent).  `decision`: the verdict the decision line must name
// ("infeasible", "unbounded"), "" when the run must not print one.
void cliCase(const std::string& stem, const std::string& extra, Expect expect,
             const char* decision, double incumbent = NAN,
             bool mip_lp = false) {
  const std::string what = "CLI, " + stem + (extra.empty() ? "" : " " + extra) +
                           (mip_lp ? " (mip-lp)" : "");
  const std::string out = beers_test::run_capture(
      std::string(mip_lp ? "BEERS_ALLOW_MIP_LP=1 " : "") + "\"" + g_beers +
      "\" -i \"" + g_dir + "/" + stem + "\" -r " +
      (mip_lp ? "mip-lp" : "lp-lp") + " -j 1 -t 60 " + extra +
      " 2>&1; echo \"EXIT=$?\"");
  const size_t at = out.rfind("EXIT=");
  const int code = at == std::string::npos ? -1 : std::atoi(out.c_str() + at + 5);
  const int failures_before = beers_test::failures;
  check(code == exitOf(expect), what + ": exit code " + std::to_string(code) +
                                    ", want " + std::to_string(exitOf(expect)));
  check(reportRow(out, "Status") == name(expect),
        what + ": the report's status \"" + reportRow(out, "Status") + "\"");
  if (expect == Expect::kUnboundedRelaxation) {
    check(reportRow(out, "Reason") == beers::util::kUnboundedRelaxationReason,
          what + ": the Reason row says the bilevel problem is not decided");
  }
  if (expect == Expect::kUnbounded) {
    check(reportRow(out, "Reason") == beers::util::kUnboundedReason,
          what + ": the Reason row says the problem is unbounded");
  }
  if (const char* dual = dualBoundOf(expect))
    check(reportRow(out, "Dual bound") == dual,
          what + ": dual bound \"" + reportRow(out, "Dual bound") +
              "\", want " + dual);
  const size_t line = out.find(kDecisionLine);
  if (*decision == '\0') {
    check(line == std::string::npos, what + ": no decision line");
  } else {
    const std::string want = std::string(kDecisionLine) + decision + " (";
    check(line != std::string::npos && out.compare(line, want.size(), want) == 0,
          what + ": decision line names \"" + decision + "\"");
  }
  const std::string primal = reportRow(out, "Primal bound");
  if (std::isnan(incumbent))
    check(primal == "inf", what + ": primal bound \"" + primal + "\", want inf");
  else
    check(!primal.empty() &&
              beers_test::near(std::strtod(primal.c_str(), nullptr), incumbent),
          what + ": primal bound \"" + primal + "\", want " +
              std::to_string(incumbent));
  if (beers_test::failures > failures_before)
    std::fprintf(stderr, "%s\n", out.c_str());
}

void apiCase(const std::string& stem, const std::string& presolve,
             Expect expect, double incumbent = NAN, bool mip_lp = false) {
  const std::string what = "API, " + stem + " presolve=" + presolve +
                           (mip_lp ? " (mip-lp)" : "");
  const std::string path = g_dir + "/" + stem;
  beers::core::KktReformulation problem(
      beers::util::FileHandling::get_mps_filename(path),
      beers::util::FileHandling::get_aux_filename(path),
      mip_lp ? beers::core::RelaxationMode::MIP_LP
             : beers::core::RelaxationMode::LP_LP);
  beers::core::Solver solver(problem);
  beers::core::Options options;
  options.time_limit(60);
  options.threads(1);
  options.add_highs_option("presolve", presolve);
  solver.solve(options);
  const StatusCode want = expect == Expect::kUnboundedRelaxation
                              ? StatusCode::UNBOUNDED_RELAXATION
                          : expect == Expect::kUnbounded ? StatusCode::UNBOUNDED
                          : expect == Expect::kInfeasible ? StatusCode::INFEASIBLE
                          : expect == Expect::kSolutionLimit
                              ? StatusCode::SOLUTION_LIMIT
                              : StatusCode::OPTIMAL;
  check(solver.status() == want,
        what + ": status " + beers::core::Solver::exit_msg(solver.status()));
  check(beers::core::Solver::exit_msg(solver.status()) == name(expect),
        what + ": message matches the solving report");
  if (const char* dual = dualBoundOf(expect))
    check(solver.best_bound() == (std::strcmp(dual, "inf") == 0 ? INFINITY
                                                                : -INFINITY),
          what + ": dual bound " + std::to_string(solver.best_bound()) +
              ", want " + dual);
  if (std::isnan(incumbent))
    check(solver.incumbent() == INFINITY,
          what + ": incumbent " + std::to_string(solver.incumbent()));
  else
    check(beers_test::near(solver.incumbent(), incumbent),
          what + ": incumbent " + std::to_string(solver.incumbent()) +
              ", want " + std::to_string(incumbent));
}
}  // namespace

int main(int argc, char** argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: %s <beers> <synthetic dir>\n", argv[0]);
    return 2;
  }
  g_beers = argv[1];
  g_dir = argv[2];
  const std::string off = "-o presolve=off";
  const Expect kUnb = Expect::kUnboundedRelaxation;
  const char* none = "";

  // Bilevel unbounded (a model that keeps its lower level: the ray is the
  // relaxation's, exit 10, never the plain-LP exit 11).  Presolve on: presolve's "infeasible or unbounded",
  // decided by the relaxation solve (main: Infeasible, exit 2).  Off: the
  // root LP's ray after the LP's own point was accepted, so the incumbent 0
  // stays (main: "Unbounded", numerical trouble, exit 4).
  cliCase("synth_unbrel_unbounded", "", kUnb, "unbounded");
  cliCase("synth_unbrel_unbounded", off, kUnb, none, 0.0);
  cliCase("synth_unbrel_unbounded", "", kUnb, "unbounded", NAN,
          /*mip_lp=*/true);
  apiCase("synth_unbrel_unbounded", "on", kUnb);
  apiCase("synth_unbrel_unbounded", "off", kUnb, 0.0);
  setenv("BEERS_ALLOW_MIP_LP", "1", 1);
  apiCase("synth_unbrel_unbounded", "on", kUnb, NAN, /*mip_lp=*/true);
  unsetenv("BEERS_ALLOW_MIP_LP");

  // Finite bilevel optimum -2 behind an unbounded relaxation.  Presolve
  // closes the ray.  Without presolve the strong-duality root block closes
  // it: the block is derived over the bounds that one propagation of the
  // model's rows implies, which give the link a finite box, so the link is
  // covered and its corner row, which bounds y, is appended (over the
  // presolved bounds alone the block skips the link as having no
  // overestimator; with bilevel_sd_root_block=off the relaxation stays
  // unbounded; complementarity propagation is not needed for it).  Both
  // arms must find the optimum -2 (an unbounded relaxation reported as
  // Infeasible, exit 2, was the wrong verdict this case was written for;
  // the other synth_unbrel_* models keep the "Unbounded relaxation" status
  // covered).
  cliCase("synth_unbrel_finite", "", Expect::kOptimal, none, -2.0);
  cliCase("synth_unbrel_finite", off, Expect::kOptimal, none, -2.0);
  apiCase("synth_unbrel_finite", "off", Expect::kOptimal, -2.0);

  // Bilevel infeasible: presolve proves it (control); without presolve the
  // relaxation's ray is all the solve knows, and it says no more.
  cliCase("synth_unbrel_infeasible", "", Expect::kInfeasible, none);
  cliCase("synth_unbrel_infeasible", off, kUnb, "unbounded");

  // Controls: an infeasible relaxation behind a dual-infeasible column (the
  // relaxation solve proves infeasibility: the decision line tells it from
  // main, which reached exit 2 from the undecided verdict) and a plainly
  // infeasible model.  Both print dual bound inf, as the API returns it.
  cliCase("synth_unbrel_relinf", "", Expect::kInfeasible, "infeasible");
  cliCase("synth_unbrel_relinf", off, Expect::kInfeasible, none);
  apiCase("synth_unbrel_relinf", "on", Expect::kInfeasible);
  cliCase("synth_unbrel_infctrl", "", Expect::kInfeasible, none);
  cliCase("synth_unbrel_infctrl", off, Expect::kInfeasible, none);

  // The plain-LP path (lower level resolved by presolve): HiGHS decides the
  // LP itself, unbounded (main: numerical trouble, exit 4).  That LP is the
  // whole problem, so "Unbounded", exit 11, no incumbent, dual bound -inf,
  // with presolve on and off and under both relaxation modes.  An iteration
  // limit stops it as a solution limit, exit 8, with no bound claimed: the
  // report prints dual bound -inf, as the API returns it.
  const Expect kPlain = Expect::kUnbounded;
  cliCase("synth_unbrel_plainlp", "", kPlain, none);
  cliCase("synth_unbrel_plainlp", off, kPlain, none);
  cliCase("synth_unbrel_plainlp", "", kPlain, none, NAN, /*mip_lp=*/true);
  apiCase("synth_unbrel_plainlp", "on", kPlain);
  apiCase("synth_unbrel_plainlp", "off", kPlain);
  cliCase("synth_unbrel_plainlp", "-o simplex_iteration_limit=0",
          Expect::kSolutionLimit, none);

  // The same model with an integer leader column.  lp-lp relaxes
  // integrality, so it is the plain LP above, exit 11.  Under mip-lp it
  // solves as a MIP: the ray of its LP relaxation does not prove the MIP
  // unbounded, so it stays "Unbounded relaxation", exit 10.  Presolve on:
  // presolve's "infeasible or unbounded", decided by the relaxation solve.
  // Off: the primal heuristics find incumbents before the root LP's ray, so
  // the last one, -1, stays.
  cliCase("synth_unbrel_plainmip", "", kPlain, none);
  cliCase("synth_unbrel_plainmip", "", kUnb, "unbounded", NAN,
          /*mip_lp=*/true);
  cliCase("synth_unbrel_plainmip", off, kUnb, none, -1.0, /*mip_lp=*/true);
  setenv("BEERS_ALLOW_MIP_LP", "1", 1);
  apiCase("synth_unbrel_plainmip", "on", kUnb, NAN, /*mip_lp=*/true);
  unsetenv("BEERS_ALLOW_MIP_LP");

  return beers_test::failures == 0 ? 0 : 1;
}
