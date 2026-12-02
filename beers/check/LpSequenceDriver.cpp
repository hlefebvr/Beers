// Deterministic LP solve sequence on a raw Highs object, printing one line
// per solve: status, objective (17 digits), simplex iterations, and hashes
// of the basis statuses and of the primal and dual values (bitwise).
//
// The same source is compiled against the fork's in-tree HiGHS (target
// beers-lp-sequence-driver) and against pristine HiGHS 1.15.1 in the
// reference sub-build (beers_pristine_sequence_driver,
// beers/cmake/pristine-lp-reference.cmake).  The two outputs must be identical:
// that is the check that the in-tree LP side is 1.15.1 plus counters, fixes
// and bilevel code (beers/check/check_untuned_agreement.py).
//
// The in-tree build (compiled with BEERS_LP_SEQUENCE_IN_TREE) selects the
// built-in simplex with bilevel_simplex_solver = highs: the option's
// default is the Beers LP engine, which is not the solver under check.
// Pristine HiGHS has no such option and only the built-in simplex.
//
// Usage: driver run|optimizelp <model.mps>...
// Available under the MIT License.
#include <algorithm>
#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "Highs.h"
#include "parallel/HighsParallel.h"

namespace {

uint64_t fnv(uint64_t h, const void* data, size_t bytes) {
  const unsigned char* p = static_cast<const unsigned char*>(data);
  for (size_t i = 0; i < bytes; ++i) {
    h ^= p[i];
    h *= 1099511628211ULL;
  }
  return h;
}

uint64_t hashValues(const std::vector<double>& v) {
  uint64_t h = 1469598103934665603ULL;
  for (double x : v) {
    if (x == 0.0) x = 0.0;  // fold -0.0
    h = fnv(h, &x, sizeof(x));
  }
  return h;
}

uint64_t hashBasis(const HighsBasis& b) {
  uint64_t h = 1469598103934665603ULL;
  for (HighsBasisStatus s : b.col_status) {
    const int v = static_cast<int>(s);
    h = fnv(h, &v, sizeof(v));
  }
  for (HighsBasisStatus s : b.row_status) {
    const int v = static_cast<int>(s);
    h = fnv(h, &v, sizeof(v));
  }
  return h;
}

bool use_optimize_lp = false;
HighsProfiling profiling;

void solveAndPrint(Highs& h, const char* label) {
  const HighsStatus call = use_optimize_lp ? h.optimizeLp() : h.run();
  const HighsInfo& info = h.getInfo();
  const HighsSolution& sol = h.getSolution();
  std::printf("%-10s call=%d status=%d obj=%.17g it=%" PRId64
              " basis=%016" PRIx64 " x=%016" PRIx64 " y=%016" PRIx64
              " rd=%016" PRIx64 "\n",
              label, int(call), int(h.getModelStatus()),
              info.objective_function_value,
              int64_t(info.simplex_iteration_count),
              hashBasis(h.getBasis()), hashValues(sol.col_value),
              hashValues(sol.row_dual), hashValues(sol.col_dual));
}

// Halve column j's range towards its current value, or fix it when the
// value sits at a bound (the node-LP branching pattern).
void tightened(const Highs& h, HighsInt j, double& new_lo, double& new_up) {
  const double lo = h.getLp().col_lower_[j];
  const double up = h.getLp().col_upper_[j];
  const double x =
      h.getSolution().value_valid ? h.getSolution().col_value[j] : 0.0;
  new_lo = lo;
  new_up = up;
  if (std::isfinite(lo) && x > lo + 1e-6)
    new_up = lo + 0.5 * (x - lo);
  else if (std::isfinite(up) && x < up - 1e-6)
    new_lo = up - 0.5 * (up - x);
  else
    new_up = std::isfinite(lo) ? lo : (std::isfinite(up) ? up : 0.0),
    new_lo = new_up;
}

void sequence(const char* path) {
  Highs h;
#ifdef BEERS_LP_SEQUENCE_IN_TREE
  if (h.setOptionValue("bilevel_simplex_solver", "highs") !=
      HighsStatus::kOk) {
    std::printf("%s: cannot select the built-in simplex\n", path);
    std::exit(1);
  }
#endif
  h.setOptionValue("output_flag", false);
  h.setOptionValue("presolve", "off");
  h.setOptionValue("threads", 1);
  h.setOptionValue("solver", "simplex");
  if (use_optimize_lp) h.initializeSingleThreadedProfiling(&profiling);
  if (h.readModel(path) == HighsStatus::kError) {
    std::printf("%s: read error\n", path);
    return;
  }
  HighsLp lp = h.getLp();
  lp.integrality_.clear();
  h.passModel(lp);
  std::printf("# %s %d x %d\n", path, int(lp.num_row_), int(lp.num_col_));
  solveAndPrint(h, "cold");
  const HighsInt n = lp.num_col_;
  if (n == 0) return;
  // Warm re-solves after bound tightenings (the node-LP pattern).
  for (int k = 1; k <= 6; ++k) {
    const HighsInt j = HighsInt((37 * k) % n);
    double new_lo, new_up;
    tightened(h, j, new_lo, new_up);
    h.changeColBounds(j, new_lo, new_up);
    char label[16];
    std::snprintf(label, sizeof(label), "bound%d", k);
    solveAndPrint(h, label);
  }
  // A batched bound edit of up to three columns (changeColsBounds by set).
  {
    std::vector<HighsInt> set;
    for (int k = 1; k <= 3; ++k) set.push_back(HighsInt((53 * k + 7) % n));
    std::sort(set.begin(), set.end());
    set.erase(std::unique(set.begin(), set.end()), set.end());
    std::vector<double> lower(set.size()), upper(set.size());
    for (size_t k = 0; k < set.size(); ++k)
      tightened(h, set[k], lower[k], upper[k]);
    h.changeColsBounds(HighsInt(set.size()), set.data(), lower.data(),
                       upper.data());
    solveAndPrint(h, "batch");
  }
  // A warm re-solve after a bound tightening under an objective bound just
  // above the current objective (the cutoff every node LP solves under;
  // dual simplex checks it in phase 2 of a minimisation), then the same LP
  // without it.
  {
    const double obj = h.getInfo().objective_function_value;
    // The first column from (29 n / 31) on whose value lies strictly
    // inside its bounds, so the tightening cuts the current vertex off and
    // dual simplex has to climb towards the bound.
    HighsInt j = HighsInt((29 * n) / 31 % n);
    if (h.getSolution().value_valid) {
      for (HighsInt k = 0; k < n; ++k) {
        const HighsInt c = (j + k) % n;
        const double x = h.getSolution().col_value[c];
        if (x > h.getLp().col_lower_[c] + 1e-6 &&
            x < h.getLp().col_upper_[c] - 1e-6) {
          j = c;
          break;
        }
      }
    }
    double new_lo, new_up;
    tightened(h, j, new_lo, new_up);
    h.changeColBounds(j, new_lo, new_up);
    h.setOptionValue("objective_bound",
                     obj + 1e-7 * std::max(1.0, std::fabs(obj)));
    solveAndPrint(h, "cutoff");
    h.setOptionValue("objective_bound", kHighsInf);
    solveAndPrint(h, "uncut");
  }
  // A cost edit.
  h.changeColCost(0, h.getLp().col_cost_[0] + 1.0);
  solveAndPrint(h, "cost");
  // An appended cut on the first few columns.
  {
    const HighsInt len = n < 5 ? n : 5;
    std::vector<HighsInt> idx(len);
    std::vector<double> val(len, 1.0);
    double act = 0;
    for (HighsInt c = 0; c < len; ++c) {
      idx[c] = c;
      act += h.getSolution().value_valid ? h.getSolution().col_value[c] : 0.0;
    }
    const double rhs = act - 1e-3 * std::fabs(act) - 1e-3;
    h.addRow(-kHighsInf, rhs, len, idx.data(), val.data());
    solveAndPrint(h, "addrow");
  }
  // Re-install a stored basis after an edit (the backtrack pattern).
  {
    const HighsBasis basis = h.getBasis();
    const HighsInt j = HighsInt((11 * n) / 13 % n);
    h.changeColBounds(j, h.getLp().col_lower_[j], h.getLp().col_upper_[j]);
    h.setBasis(basis);
    solveAndPrint(h, "setbasis");
  }
  // Primal simplex once, then back to dual.
  h.setOptionValue("simplex_strategy", kSimplexStrategyPrimal);
  h.changeColCost(0, h.getLp().col_cost_[0] - 1.0);
  solveAndPrint(h, "primal");
  h.setOptionValue("simplex_strategy", kSimplexStrategyDual);
  // Delete the cut again.
  h.deleteRows(h.getLp().num_row_ - 1, h.getLp().num_row_ - 1);
  solveAndPrint(h, "delrow");
  // A cold solve of the edited model.
  h.clearSolver();
  solveAndPrint(h, "recold");
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) {
    std::fprintf(stderr, "usage: %s run|optimizelp <model.mps>...\n", argv[0]);
    return 2;
  }
  use_optimize_lp = std::strcmp(argv[1], "optimizelp") == 0;
  highs::parallel::initialize_scheduler(1);
  for (int a = 2; a < argc; ++a) sequence(argv[a]);
  return 0;
}
