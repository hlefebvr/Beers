// Research-only observer: no candidate submission and no auxiliary LP calls.
// Compile against an already built libhighs; do not add this to production CMake.
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>

#include <bilevel/core/bilevel_heuristic.h>
#include <bilevel/core/kkt_reformulation.h>
#include <bilevel/core/solver.h>
#include <bilevel/data/file_handling.hpp>

namespace hb = highs::bilevel;
class CaptureRoot final : public hb::BilevelHeuristic {
 public:
  std::string name() const override { return "capture-root-leader"; }
  hb::HeuristicSchedule schedule() const override {
    hb::HeuristicSchedule s;
    s.call_points = unsigned(hb::HeuristicCallPoint::kRoot);
    s.root_slot = hb::RootSlot::kFirst;
    s.time_cap = .1;
    return s;
  }
  void run(const hb::BilevelHeuristicContext& ctx,
           hb::BilevelCandidateSink&) override {
    if (captured_) return;
    const auto x = ctx.lp_leader();
    if (x.size() != std::size_t(ctx.num_leader())) return;
    for (double v : x) if (!std::isfinite(v)) return;
    std::ostringstream line;
    line << std::setprecision(17)
         << "ROOT_LEADER_JSON {\"stage\":\"kRoot-kFirst\",\"point\":{";
    for (int i = 0; i < ctx.num_leader(); ++i) {
      if (i) line << ',';
      line << std::quoted(ctx.instance().primal_vars.name(i)) << ':' << x[i];
    }
    line << "},\"dual_bound\":";
    if (std::isfinite(ctx.dual_bound())) line << ctx.dual_bound();
    else line << "null";
    line << ",\"incumbent\":";
    if (std::isfinite(ctx.incumbent_objective())) line << ctx.incumbent_objective();
    else line << "null";
    line << "}";
    json_ = line.str();
    captured_ = true;
  }
  bool captured() const { return captured_; }
  const std::string& json() const { return json_; }
 private:
  bool captured_ = false;
  std::string json_;
};

int main(int argc, char** argv) {
  if (argc < 2 || argc > 3) {
    std::cerr << "usage: capture_root_leader INSTANCE_STEM [seconds]\n";
    return 1;
  }
  const double seconds = argc == 3 ? std::atof(argv[2]) : 3.;
  if (!std::isfinite(seconds) || seconds <= 0) return 1;
  using Problem = hb::core::KktReformulation;
  using Solver = hb::core::HiGHSBilevelSolver;
  Solver::Options options;
  options.time_limit(seconds).threads(1).random_seed(0)
         .builtin_root_heuristics(false);
  Solver::print_config_banner(options, hb::core::RelaxationMode::LP_LP);
  Problem problem(hb::util::FileHandling::get_mps_filename(argv[1]),
                  hb::util::FileHandling::get_aux_filename(argv[1]));
  Solver solver(problem);
  auto capture = std::make_shared<CaptureRoot>();
  solver.add_heuristic(capture);
  solver.solve(options);
  if (capture->captured()) std::cout << capture->json() << '\n';
  std::cout << "CAPTURE_END status=" << Solver::exit_msg(solver.status())
            << " captured=" << capture->captured() << '\n';
  return capture->captured() ? 0 : 2;
}
