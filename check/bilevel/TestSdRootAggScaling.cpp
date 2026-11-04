// Exact scaling must preserve the halfspace, including a tiny coefficient
// on an unbounded column: simply deleting that coefficient is unsound.
#include "Highs.h"
#include "mip/HighsSdRootAggregate.h"

#include <cmath>
#include <cstdio>
#include <limits>
#include <vector>

int main() {
  int failures = 0;
  auto check = [&](bool ok, const char* what) {
    std::printf("%s: %s\n", ok ? "ok" : "FAIL", what);
    failures += !ok;
  };
  const double tiny = 5e-10;
  std::vector<double> values{tiny};
  double rhs = 1;
  int power = -1;
  check(sdRootAggExactScaleRow(1e-9, 1e15, 1e20, values, rhs, power),
        "tiny unbounded-column row admits exact scaling");
  check(power > 0 && values[0] > 1e-9 &&
            std::scalbn(values[0], -power) == tiny &&
            std::scalbn(rhs, -power) == 1,
        "coefficient and RHS are the identical positive binary multiple");
  Highs h;
  h.setOptionValue("output_flag", false);
  h.setOptionValue("presolve", "off");
  h.addCol(1, 0, kHighsInf, 0, nullptr, nullptr);
  const HighsInt column = 0;
  check(h.addRow(rhs, kHighsInf, 1, &column, values.data()) == HighsStatus::kOk,
        "scaled row is accepted without coefficient deletion");
  check(h.run() == HighsStatus::kOk &&
            h.getModelStatus() == HighsModelStatus::kOptimal &&
            std::abs(h.getObjectiveValue() - 1 / tiny) < 1e-6 * (1 / tiny),
        "scaled LP retains the known feasible optimum on an unbounded column");
  Highs bad;
  bad.setOptionValue("output_flag", false);
  bad.addCol(1, 0, kHighsInf, 0, nullptr, nullptr);
  check(bad.addRow(1, kHighsInf, 1, &column, &tiny) == HighsStatus::kWarning &&
            bad.getNumNz() == 0,
        "live negative control: ordinary insertion loses the tiny term");

  auto refuses_unchanged = [&](std::vector<double> a, double b,
                               double large, double infinity) {
    auto original = a;
    const double old_rhs = b;
    int exponent = -1;
    return !sdRootAggExactScaleRow(1e-9, large, infinity, a, b, exponent) &&
        a == original && b == old_rhs;
  };
  check(refuses_unchanged({1e-300, 1}, 1, 1e15, 1e20),
        "impossible dynamic range refuses without a partial mutation");
  check(refuses_unchanged({tiny}, 1e19, 1e15, 1e20),
        "a finite RHS cannot become a backend infinity");
  check(refuses_unchanged({1e15}, 1, 1e15, 1e20),
        "backend large-matrix equality refuses");
  values = {-tiny, 0, 2}; rhs = -3;
  check(sdRootAggExactScaleRow(1e-9, 1e15, 1e20, values, rhs, power) &&
            values[0] < 0 && values[1] == 0 && rhs < 0,
        "negative coefficients, zeros and a negative side preserve signs");
  values = {1, 2}; rhs = 3;
  check(sdRootAggExactScaleRow(1e-9, 1e15, 1e20, values, rhs, power) &&
            power == 0 && values == std::vector<double>({1, 2}) && rhs == 3,
        "ordinary rows stay byte-identical");
  return failures ? 1 : 0;
}
