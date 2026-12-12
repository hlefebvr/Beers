// A square Hessian passed to the solver object, which holds it in
// triangular form; a model with a quadratic objective is refused, since
// there is no QP solver.  The model is that of upstream's case of the same
// name in check/TestQpSolver.cpp of HiGHS 1.16.
// Available under the MIT License; see LICENSE.
#include "Highs.h"
#include "catch.hpp"
#include "model/HighsHessian.h"

const bool dev_run = false;

// A square Hessian is stored in triangular form: passHessian and
// passModel with the square form of a triangular Hessian give the same
// model, and run() refuses the model, since there is no QP solver.
TEST_CASE("pass-square-hessian", "[highs_hessian]") {
  Highs h;
  h.setOptionValue("output_flag", dev_run);
  HighsModel model;
  HighsLp& lp = model.lp_;
  HighsHessian& hessian = model.hessian_;
  lp.num_col_ = 5;
  lp.num_row_ = 3;
  lp.col_cost_ = {0, -4, -4, -2, -2};
  lp.col_lower_ = {0, 0, 0, 0, 0};
  lp.col_upper_ = {kHighsInf, kHighsInf, kHighsInf, kHighsInf, kHighsInf};
  lp.row_lower_ = {4, 0, 0};
  lp.row_upper_ = {4, 0, 0};
  lp.a_matrix_.start_ = {0, 1, 3, 4, 5, 7};
  lp.a_matrix_.index_ = {0, 0, 2, 1, 1, 1, 2};
  lp.a_matrix_.value_ = {1, 3, 1, 1, 1, -2, -1};
  hessian.dim_ = lp.num_col_;
  hessian.start_ = {0, 3, 6, 9, 11, 12};
  hessian.index_ = {0, 1, 3, 1, 2, 3, 2, 3, 4, 3, 4, 4};
  hessian.value_ = {4, -1, 1, 8, -2, 3, 9, -3, 2, 6, -4, 5};
  REQUIRE(h.passModel(model) == HighsStatus::kOk);
  const HighsHessian triangular = h.getModel().hessian_;
  REQUIRE(triangular.format_ == HessianFormat::kTriangular);
  HighsHessian square_hessian = triangular.toSquare();
  REQUIRE(h.passHessian(square_hessian) == HighsStatus::kOk);
  REQUIRE(h.getModel().hessian_ == triangular);
  model.hessian_ = square_hessian;
  REQUIRE(h.passModel(model) == HighsStatus::kOk);
  REQUIRE(h.getModel().hessian_ == triangular);
  REQUIRE(h.run() == HighsStatus::kError);
  REQUIRE(h.getModelStatus() == HighsModelStatus::kModelError);
}
