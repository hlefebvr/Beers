/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/HStruct.h
 * @brief Structs for HiGHS
 */
#ifndef LP_DATA_HSTRUCT_H_
#define LP_DATA_HSTRUCT_H_

#include <unordered_map>
#include <vector>

#include "lp_data/HConst.h"
#include "util/HighsTimer.h"

struct HighsSolution {
  bool value_valid = false;
  bool dual_valid = false;
  std::vector<double> col_value;
  std::vector<double> col_dual;
  std::vector<double> row_value;
  std::vector<double> row_dual;
  bool hasUndefined() const;
  void invalidate();
  void clear();
  void print(const std::string& prefix = "",
             const std::string& message = "") const;
  bool isModelRow(HighsInt row) const {
    return static_cast<size_t>(row) < row_value.size();
  }
};

struct HighsObjectiveSolution {
  double objective;
  std::vector<double> col_value;
  void clear();
};

struct RefactorInfo {
  bool use = false;
  std::vector<HighsInt> pivot_row;
  std::vector<HighsInt> pivot_var;
  std::vector<int8_t> pivot_type;
  double build_synthetic_tick;
  void clear();
};

// Unused, but retained since there is a const reference to this in a
// deprecated method
struct HotStart {
  bool valid = false;
  RefactorInfo refactor_info;
  std::vector<int8_t> nonbasicMove;
};

struct HighsBasis {
  // Logical flags for a HiGHS basis:
  //
  // valid: has been factored by HiGHS
  //
  // alien: a basis that's been set externally, so cannot be assumed
  // to even have the right number of basic and nonbasic variables
  //
  // useful: a basis that may be useful
  //
  // Need useful since, by default, a basis is alien but not useful
  bool valid = false;
  bool alien = true;
  bool useful = false;
  bool was_alien = true;
  HighsInt debug_id = -1;
  HighsInt debug_update_count = -1;
  std::string debug_origin_name = "None";
  std::vector<HighsBasisStatus> col_status;
  std::vector<HighsBasisStatus> row_status;
  // Dual steepest-edge weights belonging to THIS basis, carried so that
  // re-installing a stored basis (the MIP does so on ~44% of nodes when it
  // backtracks) does not force HEkkDual to recompute them from scratch at a
  // cost of one BTRAN per row.
  //
  // Stored SCATTERED by variable index (size num_col+num_row; only the basic
  // positions are meaningful), because dual_edge_weight_ is indexed by basis
  // ROW POSITION and re-installing a basis from col_status/row_status rebuilds
  // basicIndex_ in a different order.  Scattering by variable is the same
  // device HEkk already uses to carry weights across an INVERT permutation.
  //
  // Only usable while dse_generation still matches the simplex instance's
  // matrix generation: any change to the constraint matrix (cuts added or
  // deleted, scaling) changes B and hence every weight.
  // Rows appended after these weights were taken are a special case: appending
  // a row whose logical is basic gives
  //     B_new = [ B  0 ]   so   B_new^-1 = [   B^-1    0 ]
  //             [ a  1 ]                   [ -a B^-1   1 ]
  // i.e. row i < m of B_new^-1 is just [ B^-1_i, 0 ] and its weight
  // ||B^-1_i||^2 is UNCHANGED.  Column indices are unaffected by a row append
  // and the new logicals take fresh indices at the end of the variable space,
  // so a shorter carried vector is exactly a prefix of the current one.
  // dse_num_col pins the column count, since adding columns would renumber
  // every row variable and invalidate that reasoning.
  std::vector<double> scattered_dual_edge_weight;
  HighsInt dse_generation = -1;
  HighsInt dse_num_col = -1;
  void print(const std::string& prefix = "",
             const std::string& message = "") const;
  void printScalars(const std::string& prefix = "",
                    const std::string& message = "") const;
  void invalidate();
  void clear();
};

struct HighsScale {
  HighsInt strategy;
  bool has_scaling;
  HighsInt num_col;
  HighsInt num_row;
  double cost;
  std::vector<double> col;
  std::vector<double> row;
};

struct HighsLpMods {
  // Semi-variables with zero lower bound that are treated as non-semi
  std::vector<HighsInt> save_non_semi_variable_index;

  // Semi-variables with inconsistent bounds that are fixed at zero
  std::vector<HighsInt> save_inconsistent_semi_variable_index;
  std::vector<double> save_inconsistent_semi_variable_lower_bound_value;
  std::vector<double> save_inconsistent_semi_variable_upper_bound_value;
  std::vector<HighsVarType> save_inconsistent_semi_variable_type;

  // Semi-variables whose lower bound is ignored when solving the
  // relaxation
  std::vector<HighsInt> save_relaxed_semi_variable_lower_bound_index;
  std::vector<double> save_relaxed_semi_variable_lower_bound_value;

  // Semi-variables whose upper bound is too large to be used as a
  // big-M when converting them to an integer variables plus an
  // integer/continuous variables as appropriate
  std::vector<HighsInt> save_tightened_semi_variable_upper_bound_index;
  std::vector<double> save_tightened_semi_variable_upper_bound_value;

  // Variables with infinite costs that are fixed during solve
  std::vector<HighsInt> save_inf_cost_variable_index;
  std::vector<double> save_inf_cost_variable_cost;
  std::vector<double> save_inf_cost_variable_lower;
  std::vector<double> save_inf_cost_variable_upper;

  void clear();
  bool isClear();
};

struct HighsNameHash {
  std::unordered_map<std::string, int> name2index;
  void form(const std::vector<std::string>& name);
  bool hasDuplicate(const std::vector<std::string>& name);
  void update(int index, const std::string& old_name,
              const std::string& new_name);
  void clear();
};

struct HighsPresolveRuleLog {
  HighsInt call;
  HighsInt col_removed;
  HighsInt row_removed;
};

struct HighsPresolveLog {
  std::vector<HighsPresolveRuleLog> rule;
  void clear();
};

struct HighsIllConditioningRecord {
  HighsInt index;
  double multiplier;
};

struct HighsIllConditioning {
  std::vector<HighsIllConditioningRecord> record;
  void clear();
};

struct HighsLinearObjective {
  double weight = 0;
  double offset = 0;
  std::vector<double> coefficients;
  double abs_tolerance = -1;
  double rel_tolerance = -1;
  HighsInt priority = 0;
  void clear();
};

struct HighsProfilingRecord {
  std::vector<HighsInt> num_call;
  std::vector<double> run_time;
  std::vector<double> start_time;
};

struct HighsProfiling {
  HighsTimer* timer = nullptr;
  bool multi_threaded = true;
  std::string model_name_ = "";
  bool sub_solver_ = false;
  bool mip_ = false;
  HighsInt num_profiling_clock_ = -1;
  std::vector<std::string> name;
  // These vectors are over threads
  std::vector<uint8_t> submip;
  std::vector<HighsProfilingRecord> record;
  std::vector<HighsProfilingRecord> submip_record;
  bool initialized = false;

  void initialize(HighsTimer& timer_, const bool subsolver_profiling,
                  const bool mip_profiling = false);
  void clear();
  HighsInt numThread();
  HighsInt myThread();
  void setSubMip(const bool submip);
  bool isSubMip();
  HighsProfilingRecord* getHighsProfilingRecord(
      const HighsInt record_type = kChooseRecord);
  void start(const HighsInt profiling_clock, const bool restart = false);
  void stop(const HighsInt profiling_clock);
  double read(const HighsInt profiling_clock,
              const HighsInt record_type = kChooseRecord);
  bool running(const HighsInt profiling_clock,
               const HighsInt record_type = kChooseRecord);
  HighsInt numCall(const HighsInt profiling_clock,
                   const HighsInt record_type = kChooseRecord);
  void solveCall(const std::string& model, const bool submip);
  //  HighsInt getSepaClockIndex(const std::string& name);
};

struct HighsSimplexStats {
  bool valid;
  HighsInt iteration_count;
  HighsInt num_invert;
  HighsInt last_invert_num_el;
  HighsInt last_factored_basis_num_el;
  double col_aq_density;
  double row_ep_density;
  double row_ap_density;
  double row_DSE_density;
  void report(FILE* file, const std::string message = "") const;
  void initialise(const HighsInt iteration_count_ = 0);
};

struct HighsUserScaleData {
  HighsInt user_objective_scale = 0;
  HighsInt user_bound_scale = 0;
  double infinite_cost;
  double infinite_bound;
  double small_matrix_value;
  double large_matrix_value;
  HighsInt num_infinite_costs;
  HighsInt num_infinite_hessian_values;
  HighsInt num_infinite_col_bounds;
  HighsInt num_infinite_row_bounds;
  HighsInt num_small_matrix_values;
  HighsInt num_large_matrix_values;
  HighsInt suggested_user_objective_scale;
  HighsInt suggested_user_bound_scale;
  bool applied = false;
  void initialise(const HighsInt& user_objective_scale_,
                  const HighsInt& user_bound_scale_,
                  const double& infinite_cost_, const double& infinite_bound_,
                  const double& small_matrix_value_,
                  const double& large_matrix_value_);
  bool scaleError(std::string& message) const;
  bool scaleWarning(std::string& message) const;
};

#endif /* LP_DATA_HSTRUCT_H_ */
