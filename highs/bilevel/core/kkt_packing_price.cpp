#include <bilevel/core/kkt_reformulation.h>

#include <cmath>
#include <limits>
#include <stdexcept>

namespace highs::bilevel::core {
namespace {

// These resource bounds hold at every KKT point of the detected packing
// formulation. Keep the same row-index oracle contract as other providers.
class PackingResourceBoundProvider : public DualBoundProvider {
 public:
  explicit PackingResourceBoundProvider(std::vector<double> bounds)
      : bounds_(std::move(bounds)) {}
  bool certified() const override { return !bounds_.empty(); }
  double M(int row) const override {
    return row >= 0 && row < int(bounds_.size()) ? bounds_[row] : -1.0;
  }

 private:
  std::vector<double> bounds_;
};

double round_up(double value) {
  return std::nextafter(value, std::numeric_limits<double>::infinity());
}
}  // namespace

void KktReformulation::configure_packing_price_support(
    const std::vector<std::pair<std::string, std::string>>& highs_options) {
  for (const auto& option : highs_options) {
    if (option.first != "mip_packing_price_bounds" &&
        option.first != "mip_packing_response_pairs") continue;
    if (model_.setOptionValue(option.first, option.second) != HighsStatus::kOk)
      throw std::invalid_argument("Invalid HiGHS option " + option.first +
                                  "=" + option.second);
  }
}

void KktReformulation::publish_packing_price_support() {
  if (!packing_detected_) return;
  const auto& packing = packing_data_;
  const auto& lp = model_.getLp();
  const int n = packing.item_count;
  const int num_resources = int(packing.follower_rows.size());
  if (packing.follower_row.size() != size_t(num_resources) ||
      packing.cap_row.size() != size_t(n)) return;

  // Bilevel presolve may release bounds or turn follower rows into
  // equalities. Check the ACTUAL dual boxes and objective terms after those
  // reductions. A genuinely free row dual or a nonzero lower-bound term
  // invalidates the nonnegative dual-budget proof, so refuse conservatively.
  auto nonnegative_dual = [&](int local) {
    const int col = first_dual_var_idx_ + local;
    return col >= 0 && col < lp.num_col_ && lp.col_lower_[col] >= 0.0;
  };
  for (int row : packing.follower_row)
    if (!nonnegative_dual(row)) return;
  for (int row : packing.cap_row)
    if (!nonnegative_dual(row)) return;
  for (int x : packing.leader_column)
    if (lp.col_lower_[x] < 0.0 || lp.col_upper_[x] > 1.0) return;

  std::vector<int> lower_dual(n, -1), upper_dual(n, -1);
  for (int k = 0; k < data_.ll_num_var_with_lb; ++k) {
    const int y = data_.ll_var_with_lb_idxs[k];
    const int local = data_.lb_dual_pos(k);
    const int col = first_dual_var_idx_ + local;
    if (!nonnegative_dual(local) || y < data_.ul_num_primal_vars ||
        y >= data_.num_primal_vars) return;
    if (lp.col_lower_[y] != 0.0 && lp.col_upper_[col] != 0.0) return;
    lower_dual[y - data_.ul_num_primal_vars] = col;
  }
  for (int k = 0; k < data_.ll_num_var_with_ub; ++k) {
    const int y = data_.ll_var_with_ub_idxs[k];
    const int local = data_.ub_dual_pos(k);
    const int col = first_dual_var_idx_ + local;
    if (!nonnegative_dual(local) || y < data_.ul_num_primal_vars ||
        y >= data_.num_primal_vars) return;
    if ((!std::isfinite(lp.col_upper_[y]) || lp.col_upper_[y] < 0.0 ||
         lp.col_upper_[y] >= kHighsInf) && lp.col_upper_[col] != 0.0) return;
    upper_dual[y - data_.ul_num_primal_vars] = col;
  }

  // Strong duality is p'y = b'pi + sum_j(1-x_j)q_j +
  // sum_j ub_j*mu_ub_j - sum_j lb_j*mu_lb_j. All terms on the
  // right are nonnegative after the checks above. The cap rows and x>=0
  // give y<=1, hence b_i*pi_i <= p'y <= sum_j p_j. Upward rounding
  // at EACH operation prevents a floating-point cap from rounding inward.
  double total_profit = 0.0;
  for (double profit : packing.p) total_profit = round_up(total_profit + profit);
  if (!std::isfinite(total_profit)) return;

  HighsLp::HighsPackingPriceData annotation;
  annotation.total_profit = total_profit;
  std::vector<double> resource_bounds(data_.ll_num_primal_constraints, -1.0);
  bool apply_bounds = true;
  model_.getOptionValue("mip_packing_price_bounds", apply_bounds);
  for (int i = 0; i < num_resources; ++i) {
    const double cap = round_up(total_profit / packing.b[i]);
    if (!std::isfinite(cap) || cap >= kHighsInf) return;
    double influence = 0.0;
    for (const auto& entry : packing.follower_rows[i])
      influence += entry.value / packing.p[entry.column];
    // Price times row coefficient is invariant under rescaling a resource
    // inequality; ranking should not depend on its arbitrary units.
    influence *= cap;
    if (!std::isfinite(influence)) return;
    annotation.resources.push_back(
        {first_dual_var_idx_ + packing.follower_row[i], packing.b[i],
         influence, cap});
    resource_bounds[packing.follower_row[i]] = cap;
  }
  for (int j = 0; j < n; ++j) {
    HighsLp::HighsPackingPriceData::Item item;
    item.leader_col = packing.leader_column[j];
    item.follower_col = data_.ul_num_primal_vars + j;
    item.cap_dual_col = first_dual_var_idx_ + packing.cap_row[j];
    item.lower_dual_col = lower_dual[j];
    item.upper_dual_col = upper_dual[j];
    item.profit = packing.p[j];
    annotation.items.push_back(std::move(item));
  }
  for (int i = 0; i < num_resources; ++i)
    for (const auto& entry : packing.follower_rows[i])
      annotation.items[entry.column].coefficients.push_back({i, entry.value});

  // Column-bound edits invalidate structural annotations, so publish only
  // after all initial cap writes. The oracle advertises only committed caps.
  if (apply_bounds) {
    for (const auto& resource : annotation.resources) {
      const double upper = std::min(model_.getLp().col_upper_[resource.dual_col],
                                    resource.initial_cap);
      if (model_.changeColBounds(resource.dual_col,
                                model_.getLp().col_lower_[resource.dual_col],
                                upper) != HighsStatus::kOk)
        throw std::runtime_error("Cannot apply packing resource-price bound");
    }
    lambda_oracle_.add(std::make_shared<PackingResourceBoundProvider>(
        std::move(resource_bounds)));
  }
  if (model_.setBilevelPackingPriceData(annotation) != HighsStatus::kOk)
    throw std::runtime_error("Cannot publish packing resource-price metadata");

  bool response_pairs = true;
  model_.getOptionValue("mip_packing_response_pairs", response_pairs);
  if (response_pairs && !sd_exact_mode_) {
    for (const auto& item : annotation.items) {
      const int q = item.cap_dual_col, mu = item.lower_dual_col;
      const auto& current = model_.getLp();
      if (mu < 0 || current.col_lower_[item.follower_col] != 0.0 ||
          current.col_lower_[q] != 0.0 || current.col_lower_[mu] != 0.0 ||
          current.col_upper_[q] == 0.0 || current.col_upper_[mu] == 0.0)
        continue;
      // A simultaneous subtraction from q and mu preserves stationarity.
      // At an original KKT point both positive implies y=0 and x+y=1,
      // hence x=1: reducing q changes its dual-objective term by zero.
      // Thus these globally installed pairs retain every feasible primal.
      if (model_.addComplementarityPair(q, mu, false) != HighsStatus::kOk)
        throw std::runtime_error("Cannot register packing response pair");
      packing_response_pairs_.emplace_back(q, mu);
    }
    if (util::hbs_verbose() && !packing_response_pairs_.empty())
      std::cout << "[packing-response] registered "
                << packing_response_pairs_.size() << " canonical dual pairs\n";
  }
}

void KktReformulation::normalize_packing_response_duals(RealVector& full) const {
  if (full.size() != size_t(model_.getNumCol())) return;
  for (const auto& pair : packing_response_pairs_) {
    const double q = full[pair.first], mu = full[pair.second];
    if (!std::isfinite(q) || !std::isfinite(mu) || q <= 0 || mu <= 0) continue;
    // Assign one exact zero and preserve q-mu with one subtraction.
    if (q > mu) { full[pair.first] = q - mu; full[pair.second] = 0.0; }
    else { full[pair.first] = 0.0; full[pair.second] = mu - q; }
  }
}
}  // namespace highs::bilevel::core
