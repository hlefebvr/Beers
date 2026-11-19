// -----------------------------------------------------------------------------
/// @file
/// @brief  Example: a tailored primal heuristic registered on the bilevel
///         solver NEXT TO the built-in portfolio (greedy completion, PADM,
///         DVS, ...) -- without touching KktHeuristics or the MIP search.
///
///         The heuristic ("leader-bound-walk") is a small leader-space local
///         search: it starts from the published LP point's leader x, asks
///         the solver for the follower's optimal response at x
///         (BilevelHeuristicContext::follower_response), and then walks
///         single leader columns to their bounds, keeping a move when the
///         completed point's LEADER objective improves.  The best leader it
///         finds is handed back through submit_leader, i.e. through the
///         solver's own certification gate, so a wrong idea can cost time but
///         never correctness.
///
///         It runs in the root heuristic pass AFTER the built-ins (kLast)
///         and every 4th published node point, each call on a 2 s cap that
///         is NOT charged to the built-ins' pool, and its incumbents show
///         the letter 'K' in the tree table's Src column.
///
///         Usage:  bilevel_user_heuristic <instance-without-extension> [secs]
///                 [--no-builtin]
///         e.g.    bilevel_user_heuristic \
///                   check/bilevel/instances/benchmark-interdiction/general20-20-10-20-20-4
///
///         --no-builtin switches the built-in ROOT heuristics off
///         (Options::builtin_root_heuristics(false)), so the root pass runs
///         this heuristic alone.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include <bilevel/core/bilevel_heuristic.h>
#include <bilevel/core/kkt_reformulation.h>
#include <bilevel/core/solver.h>
#include <bilevel/data/file_handling.hpp>

namespace hb = highs::bilevel;

class LeaderBoundWalk final : public hb::BilevelHeuristic
{
public:
  std::string name() const override { return "leader-bound-walk"; }

  hb::HeuristicSchedule schedule() const override
  {
    hb::HeuristicSchedule s;
    s.call_points = hb::HeuristicCallPoint::kRoot | hb::HeuristicCallPoint::kNode;
    s.root_slot = hb::RootSlot::kLast;  // after the built-ins
    s.time_cap = 2.0;                   // wall seconds per call
    s.source_letter = 'K';
    s.node_freq = 4;                    // every 4th published node point
    return s;
  }

  void on_solve_start(const hb::BilevelHeuristicContext&) override
  {
    calls_ = 0;
    submitted_ = 0;
    accepted_ = 0;
  }

  void run(const hb::BilevelHeuristicContext& ctx,
           hb::BilevelCandidateSink& sink) override
  {
    ++calls_;
    std::vector<double> x = ctx.lp_leader();
    if (x.empty())
      return;  // no LP point published at this call
    hb::FollowerResponse best = ctx.follower_response(x);
    if (best.status != hb::FollowerResponse::Status::kOk)
      return;
    x = best.leader;

    // Leader columns with a finite box -- in ORIGINAL KKT indices, which
    // for the leader block are simply 0 .. num_leader()-1.
    for (int pass = 0; pass < 2 && !ctx.should_stop(); ++pass)
      {
        bool moved = false;
        for (int j = 0; j < ctx.num_leader() && !ctx.should_stop(); ++j)
          {
            for (const double target : {ctx.col_lower(j), ctx.col_upper(j)})
              {
                if (!std::isfinite(target) || target == x[j])
                  continue;
                std::vector<double> trial = x;
                trial[j] = target;
                const hb::FollowerResponse r = ctx.follower_response(trial);
                // leader_objective is the value the solver minimises
                if (r.status == hb::FollowerResponse::Status::kOk
                    && r.leader_objective
                         < best.leader_objective
                             - 1e-9 * std::max(1.0,
                                               std::fabs(best.leader_objective)))
                  {
                    best = r;
                    x = r.leader;
                    moved = true;
                  }
                if (ctx.should_stop())
                  break;
              }
          }
        if (!moved)
          break;
      }

    // Only worth offering when it can beat the incumbent.
    if (best.leader_objective >= ctx.incumbent_objective())
      return;
    ++submitted_;
    const hb::SubmitStatus st = sink.submit_leader(x);
    // kQueued at the root (certified after run() returns), kAccepted /
    // kRejected at a node, kInvalid only for a malformed vector.
    if (st == hb::SubmitStatus::kAccepted)
      ++accepted_;
    else if (st == hb::SubmitStatus::kRejected)
      std::cerr << "[leader-bound-walk] rejected: " << sink.last_reason()
                << "\n";
  }

  int calls_ = 0, submitted_ = 0, accepted_ = 0;
};

int
main(int argc, char** argv)
{
  if (argc < 2)
    {
      std::cerr << "usage: " << argv[0]
                << " <instance-without-extension> [secs] [--no-builtin]\n";
      return 1;
    }
  const std::string path = argv[1];
  double secs = 60.0;
  bool builtin = true;
  for (int a = 2; a < argc; ++a)
    {
      if (std::strcmp(argv[a], "--no-builtin") == 0)
        builtin = false;
      else
        secs = std::atof(argv[a]);
    }

  using Problem = hb::core::KktReformulation;
  using Solver = hb::core::HiGHSBilevelSolver;
  using hb::util::FileHandling;

  Solver::Options options;
  options.time_limit(secs).builtin_root_heuristics(builtin);
  Solver::print_config_banner(options, hb::core::RelaxationMode::LP_LP);

  Problem problem(FileHandling::get_mps_filename(path),
                  FileHandling::get_aux_filename(path));
  Solver solver(problem);

  // The registration: the solver shares ownership for the solve, and we
  // keep our handle to read the heuristic's own counters afterwards.
  auto walk = std::make_shared<LeaderBoundWalk>();
  solver.add_heuristic(walk);

  solver.solve(options);

  std::cout << "\nleader-bound-walk: " << walk->calls_ << " call(s), "
            << walk->submitted_ << " point(s) submitted, " << walk->accepted_
            << " accepted at nodes\n"
            << "status " << Solver::exit_msg(solver.status())
            << ", objective " << solver.incumbent() << "\n";
  return solver.status() == hb::core::StatusCode::OPTIMAL ? 0 : 2;
}
