// Research-only observer. No production CMake entry, rows, candidate submissions,
// follower-response services, auxiliary solves, or changed branching policy.
// See docs/primal_maximality_cuts.md for build/run/provenance instructions.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <bilevel/core/bilevel_heuristic.h>
#include <bilevel/core/kkt_heuristics.h>
#include <bilevel/core/kkt_reformulation.h>
#include <bilevel/core/solver.h>
#include <bilevel/core/vector_price_bound.h>
#include <bilevel/data/file_handling.hpp>
#include "mip/HighsMipHeuristicHook.h"

namespace hb = highs::bilevel;
using Problem = hb::core::KktReformulation;
using Solver = hb::core::HiGHSBilevelSolver;

namespace {
void number(std::ostream& stream, double value) {
  if (std::isfinite(value)) stream << value;
  else stream << "null";
}

struct JointObserver final : HighsMipHeuristicHook {
  Problem& problem;
  const std::string instance;
  const int nx, ny;
  hb::core::vector_price_bound::Data packing;
  std::vector<std::string> names;
  std::vector<std::string> records;
  int first_native = 0, root_done = 0, rejected = 0, delegate_errors = 0;
  bool installed = false;

  JointObserver(Problem& p, std::string name) : problem(p), instance(std::move(name)),
      nx(p.instance_data().ul_num_primal_vars),
      ny(p.instance_data().ll_num_primal_vars) {
    const auto& raw = p.instance_data();
    std::string refusal;
    if (!hb::core::vector_price_bound::detect(raw, packing, refusal))
      throw std::runtime_error("joint observer requires strict packing structure: "+refusal);
    if (nx != ny || packing.item_count != ny || packing.leader_column.size() != size_t(ny))
      throw std::runtime_error("packing gate-map dimensions differ");
    for (int i = 0; i < raw.num_primal_vars; ++i)
      names.push_back(raw.primal_vars.name(i));
  }

  void capture(const char* stage, bool exact_native_stage,
               const std::vector<double>& point, double bound, double upper,
               double seconds, int occurrence) {
    const auto& data = problem.instance_data();
    const auto& lp = problem.kkt_model().getLp();
    if (data.num_primal_vars != nx+ny || point.size() != size_t(lp.num_col_) ||
        names.size() != size_t(nx+ny)) { ++rejected; return; }
    for (int i = 0; i < nx+ny; ++i) {
      if (data.primal_vars.name(i) != names[i] || !std::isfinite(point[i])) {
        ++rejected; return;
      }
    }
    // The detector's follower-item order is original follower column order.
    // Its leader_column[j] is the unit gate partner, NOT necessarily j.
    std::vector<double> availability(ny), follower(ny);
    double box_violation = 0., cap_violation = 0.;
    for (int j = 0; j < ny; ++j) {
      const int xcol = packing.leader_column[j];
      if (xcol < 0 || xcol >= nx) { ++rejected; return; }
      availability[j] = 1.-point[xcol];
      follower[j] = point[nx+j];
      box_violation = std::max(box_violation,
          std::max(std::max(-availability[j], availability[j]-1.),
                   std::max(-follower[j], follower[j]-1.)));
      cap_violation = std::max(cap_violation, follower[j]-availability[j]);
    }
    std::ostringstream out;
    out << std::setprecision(17) << "{\"instance\":" << std::quoted(instance)
        << ",\"stage\":" << std::quoted(stage)
        << ",\"exact_native_stage\":" << (exact_native_stage ? "true" : "false")
        << ",\"occurrence\":" << occurrence << ",\"original_kkt_columns\":" << point.size()
        << ",\"dual_bound\":";
    number(out, bound); out << ",\"incumbent\":"; number(out, upper);
    out << ",\"running_seconds\":"; number(out, seconds);
    out << ",\"max_unit_box_violation\":" << box_violation
        << ",\"max_gate_violation\":" << cap_violation << ",\"leader_names\":[";
    for (int i = 0; i < nx; ++i) { if (i) out << ','; out << std::quoted(names[i]); }
    out << "],\"leader_point\":[";
    for (int i = 0; i < nx; ++i) { if (i) out << ','; out << point[i]; }
    out << "],\"follower_names\":[";
    for (int j = 0; j < ny; ++j) { if (j) out << ','; out << std::quoted(names[nx+j]); }
    out << "],\"gate_partner_names\":[";
    for (int j = 0; j < ny; ++j) { if (j) out << ','; out << std::quoted(names[packing.leader_column[j]]); }
    out << "],\"availability\":[";
    for (int j = 0; j < ny; ++j) { if (j) out << ','; out << availability[j]; }
    out << "],\"follower\":[";
    for (int j = 0; j < ny; ++j) { if (j) out << ','; out << follower[j]; }
    out << "],\"point\":{";
    for (int i = 0; i < nx+ny; ++i) {
      if (i) out << ',';
      out << std::quoted(names[i]) << ':' << point[i];
    }
    out << "},\"resource_price_values\":[";
    for (int k = 0; k < int(packing.follower_row.size()); ++k) {
      const int col = nx+ny+packing.follower_row[k];
      const std::string expected = "lambda_"+std::to_string(data.ul_num_primal_constraints+packing.follower_row[k]);
      if (col >= int(point.size()) || lp.col_names_.size() <= size_t(col) || lp.col_names_[col] != expected) {
        ++rejected; return;
      }
      if (k) out << ','; number(out, point[col]);
    }
    out << "],\"raw_resource_capacities\":[";
    for (int k = 0; k < int(packing.b.size()); ++k) { if (k) out << ','; out << packing.b[k]; }
    out << "],\"raw_resource_matrix\":[";
    for (int k = 0; k < int(packing.follower_rows.size()); ++k) {
      if (k) out << ','; out << '[';
      std::vector<double> row(ny, 0.);
      for (const auto& e : packing.follower_rows[k]) row[e.column] = e.value;
      for (int i = 0; i < ny; ++i) { if (i) out << ','; out << row[i]; }
      out << ']';
    }
    out << "],\"raw_profits\":[";
    for (int i = 0; i < ny; ++i) { if (i) out << ','; out << packing.p[i]; }
    out << "],\"original_kkt_col_names\":[";
    for (int j = 0; j < lp.num_col_; ++j) { if (j) out << ','; out << std::quoted(lp.col_names_[j]); }
    out << "],\"original_kkt_point\":[";
    for (int j = 0; j < int(point.size()); ++j) { if (j) out << ','; number(out, point[j]); }
    out << "]}";
    records.push_back(out.str());
  }

  void runHeuristics(HighsMipHeuristicCallPoint cp,
                     const HighsCallbackOutput& out,
                     HighsCallbackInput& in) override {
    if (cp == HighsMipHeuristicCallPoint::kFirstRootLp) {
      ++first_native;
      capture("kFirstRootLp", true, out.mip_solution, out.mip_dual_bound,
              out.mip_primal_bound, out.running_time, first_native);
    } else if (cp == HighsMipHeuristicCallPoint::kRootDone) {
      ++root_done;
      // Native query fires BEFORE applyDeferredObjectiveFloor. This is the
      // ordinary root endpoint, not a post-deferred-cut point.
      capture("kRootDone-before-deferred", true, out.mip_solution,
              out.mip_dual_bound, out.mip_primal_bound, out.running_time, root_done);
    }
    // Same implementation and exception policy as HeurHookAdapter. Capture
    // does not replace the normal root/node heuristic engines or certifier.
    try {
      hb::core::KktHeuristics(problem).run_heuristics(cp, &out, &in);
    } catch (const std::exception& e) {
      ++delegate_errors;
      std::cerr << "[joint-observer] native heuristics aborted: " << e.what() << '\n';
    } catch (...) {
      ++delegate_errors;
      std::cerr << "[joint-observer] native heuristics aborted: unknown exception\n";
    }
  }
};

class InstallObserver final : public hb::BilevelHeuristic {
  std::shared_ptr<JointObserver> observer_;
 public:
  explicit InstallObserver(std::shared_ptr<JointObserver> o) : observer_(std::move(o)) {}
  std::string name() const override { return "capture-joint-no-submission"; }
  hb::HeuristicSchedule schedule() const override {
    hb::HeuristicSchedule s;
    s.call_points = unsigned(hb::HeuristicCallPoint::kRoot);
    s.root_slot = hb::RootSlot::kFirst;
    s.time_cap = .1;
    return s;
  }
  void run(const hb::BilevelHeuristicContext& ctx,
           hb::BilevelCandidateSink&) override {
    if (observer_->installed) return;
    // Public kRoot normally means kFirstRootLp, but can be the defensive
    // late first pass when no initial usable LP seed was published. The API
    // does not expose that distinction; do not claim exact native timing.
    observer_->capture("kRoot-kFirst-native-origin-unasserted", false,
                       ctx.lp_point(), ctx.dual_bound(), ctx.incumbent_objective(),
                       std::numeric_limits<double>::quiet_NaN(), 1);
    // Diagnostic-only access: the underlying Highs is actually nonconst.
    // Its public setter changes ONLY the callback pointer, no model data.
    // The first native adapter continues its active invocation normally;
    // future call points use this forwarding observer.
    auto& model = const_cast<Highs&>(observer_->problem.kkt_model());
    if (model.setMipHeuristicHook(observer_.get()) != HighsStatus::kOk)
      throw std::runtime_error("joint observer hook installation refused");
    observer_->installed = true;
  }
};
}  // namespace

int main(int argc, char** argv) {
  if (argc < 2 || argc > 4) {
    std::cerr << "usage: capture_root_joint INSTANCE_STEM [seconds=30] [seed=0]\n";
    return 1;
  }
  try {
    const double seconds = argc >= 3 ? std::stod(argv[2]) : 30.;
    const int seed = argc >= 4 ? std::stoi(argv[3]) : 0;
    if (!std::isfinite(seconds) || seconds <= 0 || seed < 0)
      throw std::invalid_argument("seconds must be positive and seed nonnegative");
    const std::string stem(argv[1]);
    const auto slash = stem.find_last_of("/\\");
    const std::string name = stem.substr(slash == std::string::npos ? 0 : slash+1);
    Solver::Options options;
    options.time_limit(seconds).threads(1).random_seed(seed);
    Solver::print_config_banner(options, hb::core::RelaxationMode::LP_LP);
    Problem problem(hb::util::FileHandling::get_mps_filename(stem),
                    hb::util::FileHandling::get_aux_filename(stem));
    auto observer = std::make_shared<JointObserver>(problem, name);
    Solver solver(problem);
    solver.add_heuristic(std::make_shared<InstallObserver>(observer));
    solver.solve(options);
    // Native heuristics silence cout during callback bodies: write buffered
    // records only after solve, retaining full binary-to-decimal precision.
    for (const auto& json : observer->records)
      std::cout << "ROOT_JOINT_JSON " << json << '\n';
    std::cout << "CAPTURE_JOINT_END status=" << Solver::exit_msg(solver.status())
              << " installed=" << observer->installed
              << " records=" << observer->records.size()
              << " native_first=" << observer->first_native
              << " native_root_done=" << observer->root_done
              << " rejected=" << observer->rejected
              << " delegate_errors=" << observer->delegate_errors << '\n';
    // Exit0 means capture succeeded, NOT that the bilevel solve is optimal.
    return observer->installed && !observer->records.empty() &&
           !observer->rejected && !observer->delegate_errors ? 0 : 2;
  } catch (const std::exception& e) {
    std::cerr << "[joint-observer] " << e.what() << '\n';
    return 1;
  }
}
