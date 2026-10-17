#include <iomanip>
#include <iostream>

#include "Highs.h"
int main() {
  Highs h;
  h.setOptionValue("output_flag", false);
  h.setOptionValue("presolve", "off");
  h.setOptionValue("threads", 1);
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 1;
  lp.col_cost_ = {-1, -2};
  lp.col_lower_ = {0, 0};
  lp.col_upper_ = {4, 4};
  lp.row_lower_ = {-kHighsInf};
  lp.row_upper_ = {5};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.start_ = {0, 1, 2};
  lp.a_matrix_.index_ = {0, 0};
  lp.a_matrix_.value_ = {1, 1};
  h.passModel(lp);
  for (int k = 0; k < 3; k++) {
    if (k == 1) h.changeColBounds(1, 0, 1);
    if (k == 2) h.changeColBounds(1, 0, 4);
    if (h.run() != HighsStatus::kOk ||
        h.getModelStatus() != HighsModelStatus::kOptimal)
      return 1;
    std::cout << std::setprecision(17) << h.getInfo().objective_function_value
              << " " << h.getInfo().simplex_iteration_count;
    for (double x : h.getSolution().col_value) std::cout << " " << x;
    std::cout << "\n";
  }
}
