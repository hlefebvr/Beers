// -----------------------------------------------------------------------------
/// @file
/// @brief  User-defined bilevel heuristics (beers/core/
///         bilevel_heuristic.h, Solver::add_heuristic).
///
///         Every case runs its solve in a CHILD process (this binary,
///         `child <case> ...`): the bilevel driver is a one-solve-per-process
///         program (the env cadence knobs, the HiGHS thread scheduler), and
///         several assertions are about the LOG -- the Heuristics table's row
///         order and injection star, the tree table's Src letter -- which the
///         parent captures through popen.  The child prints `RESULT key=value`
///         lines with what its heuristics observed; the parent asserts on
///         both.
///
///         Cases (ctest beers_user_heur_<case>):
///           order      four registrations, kFirst/kLast, registration order
///                      within a slot, and their rows around the built-ins'
///           node       kNode dispatch, node_freq and node_min_depth
///           nodepub    user-owned node publication cadence (min node_freq)
///           det        a deterministic user heuristic gives the same verdicts,
///                      row, objective and nodes with the machine loaded
///           primal     submit_primal completes its duals (SD-exact rows)
///           response   follower_response: objective constant, single seed
///           respopt    every kOk follower_response is the follower's optimum
///                      (an independent LP over the instance's follower data)
///           nodebudget node certifications draw on the effort account
///           flood      400 queued points on a 0.05 s cap: certification
///                      stays bounded, the best accepted point wins
///           sepa       kRootSepaRound dispatch and its cumulative pool
///           rootdone   kRootDone runs in the end-of-root second pass
///           nodeaccept a node kAccepted point survives a later rejection
///           bogus      a rejected integral point below the root bound
///                      changes no built-in decision
///           nodeindep  user node runs survive the built-in dry-streak latch
///           cap        the per-call cap: time_left / should_stop / effort
///           throw      a throwing heuristic is disabled after 3 throws and
///                      does not stop the one registered after it
///           accept     with the built-in root heuristics OFF, a kFirst
///                      submission is the injected point (star) and the
///                      incumbent's Src letter is the heuristic's own
///           accept_miplp  the same under -r mip-lp with an integer leader:
///                      the heuristic runs and its response is integral
///           reject     a point that is linearly feasible but NOT follower
///                      optimal is refused by the certification gate
///           invalid    wrong sizes / NaN never reach the MIP (kInvalid)
///           portfolio  two no-op registrations leave the built-in log
///                      unchanged against beers with none
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <atomic>
#include <vector>

#ifdef __linux__
#include <sched.h>
#endif

#include <beers/core/bilevel_heuristic.h>
#include <beers/core/kkt_reformulation.h>
#include <beers/core/solver.h>
#include <beers/data/file_handling.hpp>

#include "TestUtil.hpp"
#include "beers/lp_iface/LpRouteTally.h"

namespace hb = beers;
using hb::BilevelCandidateSink;
using hb::BilevelHeuristicContext;
using hb::FollowerResponse;
using hb::HeuristicCallPoint;
using hb::HeuristicSchedule;
using hb::RootSlot;
using hb::SubmitStatus;
using beers_test::check;

namespace
{
  // The CPUs this process may run on (taskset, a cpuset), not every CPU of
  // the machine; elsewhere than Linux, every CPU.
  unsigned allowed_cpus()
  {
#ifdef __linux__
    cpu_set_t set;
    CPU_ZERO(&set);
    if (sched_getaffinity(0, sizeof(set), &set) == 0 && CPU_COUNT(&set) > 0)
      return static_cast<unsigned>(CPU_COUNT(&set));
#endif
    return std::max(1u, std::thread::hardware_concurrency());
  }

  const char* status_name(SubmitStatus s)
  {
    switch (s)
      {
      case SubmitStatus::kQueued:   return "Queued";
      case SubmitStatus::kAccepted: return "Accepted";
      case SubmitStatus::kRejected: return "Rejected";
      case SubmitStatus::kInvalid:  return "Invalid";
      }
    return "?";
  }

  const char* cp_name(HeuristicCallPoint c)
  {
    switch (c)
      {
      case HeuristicCallPoint::kRoot:          return "root";
      case HeuristicCallPoint::kRootSepaRound: return "sepa";
      case HeuristicCallPoint::kRootDone:      return "rootdone";
      case HeuristicCallPoint::kNode:          return "node";
      }
    return "?";
  }

  // A heuristic whose behaviour is a lambda: one class for every case.
  class Lambda final : public hb::BilevelHeuristic
  {
  public:
    using Body = std::function<void(const BilevelHeuristicContext&,
                                    BilevelCandidateSink&)>;
    Lambda(std::string name, HeuristicSchedule s, Body body)
      : name_(std::move(name)), sched_(s), body_(std::move(body)) {}
    std::string name() const override { return name_; }
    HeuristicSchedule schedule() const override { return sched_; }
    void on_solve_start(const BilevelHeuristicContext&) override
    {
      ++starts;
      if (throw_on_start)
        throw std::runtime_error("deliberate on_solve_start failure");
    }
    bool throw_on_start = false;
    void run(const BilevelHeuristicContext& ctx,
             BilevelCandidateSink& sink) override
    {
      ++calls;
      body_(ctx, sink);
    }
    int calls = 0;
    int starts = 0;

  private:
    std::string name_;
    HeuristicSchedule sched_;
    Body body_;
  };

  HeuristicSchedule
  sched(unsigned bits, RootSlot slot = RootSlot::kLast, double cap = 0.0)
  {
    HeuristicSchedule s;
    s.call_points = bits;
    s.root_slot = slot;
    s.time_cap = cap;
    return s;
  }

  const unsigned kRootBit = unsigned(HeuristicCallPoint::kRoot);
  const unsigned kNodeBit = unsigned(HeuristicCallPoint::kNode);

  // The full KKT vector for a follower response: [x | y] in the primal
  // block and the response's duals in the dual block; every other column
  // (none on the LP-LP models used here) left at 0 for the certifier.
  std::vector<double>
  kkt_from(const BilevelHeuristicContext& ctx, const FollowerResponse& fr)
  {
    std::vector<double> full(ctx.num_kkt_cols(), 0.0);
    for (std::size_t j = 0; j < fr.leader.size(); ++j) full[j] = fr.leader[j];
    for (std::size_t j = 0; j < fr.y.size(); ++j)
      full[fr.leader.size() + j] = fr.y[j];
    for (std::size_t k = 0; k < fr.duals.size(); ++k)
      full[ctx.first_dual_col() + int(k)] = fr.duals[k];
    return full;
  }

  // `full` moved along one CONTINUOUS primal column with a nonzero leader
  // cost, by `step` in the direction that LOWERS the leader objective: an
  // integral point (integer columns untouched) that is far outside the
  // feasible set and better than anything feasible.  False when no such
  // column exists.
  bool
  lower_objective(const BilevelHeuristicContext& ctx, std::vector<double>& full,
                  double step)
  {
    std::vector<double> zero(ctx.num_primal(), 0.0);
    const double base = ctx.leader_objective_value(zero);
    for (int j = 0; j < ctx.num_primal(); ++j)
      {
        if (ctx.is_integer(j)) continue;
        std::vector<double> e(zero);
        e[j] = 1.0;
        const double c = ctx.leader_objective_value(e) - base;
        if (std::fabs(c) < 1e-9) continue;
        full[j] -= (c > 0 ? step : -step);
        return true;
      }
    return false;
  }

  int UH_DET_MOVES = 0;   // det case leaders: 0 = one coordinate to a bound

  // The follower's optimal value at leader x, solved independently of the
  // service: min follower_objective_min() . y over the follower rows (in the
  // stored <= / = form) and the instance's follower boxes -- no bound from
  // the KKT model, so nothing derived from leader rows.  NaN when the LP is
  // not solved to optimality.
  double
  true_follower_value(const BilevelHeuristicContext& ctx,
                      const std::vector<double>& x)
  {
    const int nl = ctx.num_leader(), nf = ctx.num_follower();
    const auto& d = ctx.instance();
    const int r0 = d.ul_num_primal_constraints;
    const int nr = d.ll_num_primal_constraints;
    // rhs b - C x, and D over the follower columns (both stored over GLOBAL
    // row / column indices)
    std::vector<double> bx = ctx.follower_rhs();
    for (int p = 0; p < d.C.num_nonzeros(); ++p)
      {
        const int r = d.C.row(p) - r0, j = d.C.col(p);
        if (r >= 0 && r < nr && j >= 0 && j < nl && j < int(x.size()))
          bx[r] -= d.C.value(p) * x[j];
      }
    std::vector<std::vector<std::pair<int, double>>> cols(nf);
    for (int p = 0; p < d.D.num_nonzeros(); ++p)
      {
        const int r = d.D.row(p) - r0, j = d.D.col(p) - nl;
        if (r >= 0 && r < nr && j >= 0 && j < nf)
          cols[j].push_back({r, d.D.value(p)});
      }
    HighsLp lp;
    lp.num_col_ = nf;
    lp.num_row_ = nr;
    lp.col_cost_ = ctx.follower_objective_min();
    for (int j = 0; j < nf; ++j)
      {
        lp.col_lower_.push_back(d.primal_vars.lb(nl + j));
        lp.col_upper_.push_back(d.primal_vars.ub(nl + j));
      }
    lp.a_matrix_.format_ = MatrixFormat::kColwise;
    lp.a_matrix_.start_.assign(1, 0);   // (a default matrix already holds {0})
    for (int j = 0; j < nf; ++j)
      {
        // merge repeated (row, column) entries: the activity sums them
        std::map<int, double> merged;
        for (const auto& e : cols[j]) merged[e.first] += e.second;
        for (const auto& e : merged)
          {
            lp.a_matrix_.index_.push_back(e.first);
            lp.a_matrix_.value_.push_back(e.second);
          }
        lp.a_matrix_.start_.push_back(int(lp.a_matrix_.index_.size()));
      }
    for (int r = 0; r < nr; ++r)
      {
        lp.row_upper_.push_back(bx[r]);
        lp.row_lower_.push_back(ctx.follower_row_sense(r) == '=' ? bx[r] : -kHighsInf);
      }
    lp.a_matrix_.num_col_ = nf;
    lp.a_matrix_.num_row_ = nr;
    // On its own thread: an auxiliary solve must not run on the MIP engine
    // thread (its HiGHS scheduler is the solve's).
    Highs h;
    bool solved = false;
    std::thread([&] {
      h.setOptionValue("output_flag", false);
      h.setOptionValue("threads", 1);
      solved = h.passModel(lp) != HighsStatus::kError
               && h.run() != HighsStatus::kError;
    }).join();
    if (!solved || h.getModelStatus() != HighsModelStatus::kOptimal)
      return std::numeric_limits<double>::quiet_NaN();
    return h.getInfo().objective_function_value;
  }

  // ---- the child: one solve with the case's registrations ----------------
  int
  child(const std::string& which, const std::string& path)
  {
    // These two controls intentionally test wall-cap polling. Deterministic
    // service/pool exhaustion has separate work-based controls.
    if (which == "cap" || which == "sepa")
      setenv("BEERS_DETERMINISTIC", "0", 1);
    using Problem = hb::core::KktReformulation;
    using Solver = hb::core::Solver;
    Solver::Options options;
    options.time_limit(60);
    std::vector<std::shared_ptr<Lambda>> hs;
    std::ostringstream res;   // RESULT lines, printed after the solve

    if (which == "order")
      {
        // registration order A(kFirst) B(kLast) C(kFirst) D(kLast): the
        // calls must come out A C B D
        auto log = std::make_shared<std::string>();
        for (const char* n : {"uh-A", "uh-B", "uh-C", "uh-D"})
          {
            const bool first = n[3] == 'A' || n[3] == 'C';
            const std::string name = n;
            hs.push_back(std::make_shared<Lambda>(
              name, sched(kRootBit, first ? RootSlot::kFirst : RootSlot::kLast),
              [log, name](const BilevelHeuristicContext&, BilevelCandidateSink&) {
                *log += (log->empty() ? "" : ",") + name;
              }));
          }
        options.add_highs_option("bilevel_padm_node", "off");
        Problem problem(hb::util::FileHandling::get_mps_filename(path),
                        hb::util::FileHandling::get_aux_filename(path));
        Solver solver(problem);
        for (auto& h : hs) solver.add_heuristic(h);
        solver.solve(options);
        std::cout << "RESULT order=" << *log << "\n";
        std::cout << "RESULT starts=" << hs[0]->starts + hs[1]->starts
                       + hs[2]->starts + hs[3]->starts << "\n";
        std::cout << "RESULT status=" << Solver::exit_msg(solver.status())
                  << "\n";
        return 0;
      }

    // Every other case: the bodies record into these.
    int root_calls = 0, node_calls = 0, min_depth = 1 << 30;
    double sepa_total = 0.0;
    std::string notes;
    auto note = [&notes](const std::string& kv) { notes += "RESULT " + kv + "\n"; };

    if (which == "detservice")
      {
        options.builtin_root_heuristics(false);
        hs.push_back(std::make_shared<Lambda>(
          "uh-service", sched(kRootBit, RootSlot::kFirst, 0.02),
          [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink&) {
            int calls = 0, found = 0;
            bool decreasing = ctx.deterministic();
            double before = ctx.time_left();
            while (!ctx.should_stop() && calls < 4096)
              {
                const auto response = ctx.follower_response(ctx.lp_leader());
                if (response.status == FollowerResponse::Status::kOk) ++found;
                const double after = ctx.time_left();
                decreasing = decreasing && after < before;
                before = after;
                ++calls;
              }
            note("service_calls=" + std::to_string(calls));
            note("service_found=" + std::to_string(found));
            note(std::string("service_progress=") + (decreasing ? "1" : "0"));
            note(std::string("service_stopped=") +
                 (ctx.should_stop() && ctx.time_left() <= 0 ? "1" : "0"));
          }));
      }
    else if (which == "node")
      {
        setenv("BEERS_VERBOSE", "1", 1);  // observe final node-call counts
        options.padm_node_freq(5);
        HeuristicSchedule s = sched(kRootBit | kNodeBit);
        s.node_start = 0.0;   // no node warm-up
        s.node_min_depth = 2;
        s.node_freq = 2;
        s.backoff = false;
        hs.push_back(std::make_shared<Lambda>(
          "uh-node", s,
          [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink&) {
            if (ctx.call_point() == HeuristicCallPoint::kNode)
              {
                ++node_calls;
                min_depth = std::min(min_depth, ctx.node_depth());
                if (ctx.lp_point().size() != std::size_t(ctx.num_kkt_cols()))
                  note("bad_node_point=1");
              }
            else
              ++root_calls;
          }));
      }
    else if (which == "cap")
      {
        hs.push_back(std::make_shared<Lambda>(
          "uh-cap", sched(kRootBit, RootSlot::kFirst, 0.3),
          [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink&) {
            const auto t0 = std::chrono::steady_clock::now();
            std::ostringstream os;
            os << "tl0=" << ctx.time_left() << "\nRESULT effort="
               << ctx.effort_budget() << "\nRESULT stop0="
               << (ctx.should_stop() ? 1 : 0);
            note(os.str());
            while (!ctx.should_stop())
              std::this_thread::sleep_for(std::chrono::milliseconds(5));
            std::ostringstream o2;
            o2 << "elapsed="
               << std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - t0).count()
               << "\nRESULT tl1=" << ctx.time_left();
            note(o2.str());
          }));
        // default cap: 5 % of the (prep-reduced) 60 s budget
        hs.push_back(std::make_shared<Lambda>(
          "uh-defcap", sched(kRootBit, RootSlot::kLast),
          [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink&) {
            std::ostringstream os;
            os << "deftl=" << ctx.time_left();
            note(os.str());
          }));
      }
    else if (which == "throw")
      {
        options.padm_node_freq(5);
        HeuristicSchedule s = sched(kRootBit | kNodeBit, RootSlot::kFirst);
        s.node_start = 0.0;
        hs.push_back(std::make_shared<Lambda>(
          "uh-thrower", s,
          [](const BilevelHeuristicContext&, BilevelCandidateSink&) {
            throw std::runtime_error("deliberate test failure");
          }));
        hs.push_back(std::make_shared<Lambda>(
          "uh-after", s,
          [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink&) {
            if (ctx.call_point() == HeuristicCallPoint::kNode) ++node_calls;
            else ++root_calls;
          }));
        // on_solve_start throws ONCE: logged, counted, not disabled
        hs.push_back(std::make_shared<Lambda>(
          "uh-badstart", sched(kRootBit, RootSlot::kLast),
          [](const BilevelHeuristicContext&, BilevelCandidateSink&) {}));
        hs.back()->throw_on_start = true;
      }
    else if (which == "accept" || which == "accept_miplp")
      {
        options.builtin_root_heuristics(false);
        HeuristicSchedule s = sched(kRootBit, RootSlot::kFirst);
        s.source_letter = 'Q';
        // and one asking for a built-in letter (B = Branching): 'E' instead
        HeuristicSchedule sb = sched(kRootBit, RootSlot::kLast);
        sb.source_letter = 'B';
        hs.push_back(std::make_shared<Lambda>(
          "uh-letter-b", sb,
          [](const BilevelHeuristicContext&, BilevelCandidateSink&) {}));
        hs.push_back(std::make_shared<Lambda>(
          "uh-accept", s,
          [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink& sink) {
            const std::vector<double> x = ctx.lp_leader();
            const FollowerResponse fr = ctx.follower_response(x);
            note(std::string("fr=") +
                 (fr.status == FollowerResponse::Status::kOk ? "ok" : "fail"));
            if (fr.status != FollowerResponse::Status::kOk) return;
            {
              // accept_miplp (a leader of integer columns only): the
              // response's leader is integral, whatever the LP leader is
              bool lp_frac = false, fr_int = true;
              for (double v : x)
                lp_frac = lp_frac || std::fabs(v - std::round(v)) > 1e-6;
              for (double v : fr.leader)
                fr_int = fr_int && std::fabs(v - std::round(v)) <= 1e-9;
              note(std::string("lp_frac=") + (lp_frac ? "1" : "0"));
              note(std::string("fr_int=") + (fr_int ? "1" : "0"));
            }
            // the full-vector format and the leader-only format
            note(std::string("kkt=") + status_name(sink.submit_kkt(kkt_from(ctx, fr))));
            note(std::string("leader=") + status_name(sink.submit_leader(x)));
            std::ostringstream os;
            os << std::setprecision(12) << "fr_obj=" << fr.leader_objective
               << "\nRESULT fr_obj_check="
               << ctx.leader_objective_value([&] {
                    std::vector<double> xy(fr.leader);
                    xy.insert(xy.end(), fr.y.begin(), fr.y.end());
                    return xy;
                  }());
            note(os.str());
          }));
      }
    else if (which == "reject")
      {
        options.padm_node_freq(1);
        HeuristicSchedule s = sched(kNodeBit);
        s.backoff = false;
        s.node_start = 0.0;
        bool done = false;
        hs.push_back(std::make_shared<Lambda>(
          "uh-reject", s,
          [&, done](const BilevelHeuristicContext& ctx,
                    BilevelCandidateSink& sink) mutable {
            if (done) return;
            const std::vector<double> x = ctx.lp_leader();
            const std::vector<double> y = ctx.lp_follower();
            if (x.empty()) return;
            std::vector<double> xy(x);
            xy.insert(xy.end(), y.begin(), y.end());
            // LINEARLY feasible: the node LP point satisfies every primal
            // row and bound (checked here, not assumed) ...
            const std::vector<double> act = ctx.follower_row_activity(xy);
            const std::vector<double> rhs = ctx.follower_rhs();
            for (std::size_t r = 0; r < act.size(); ++r)
              if (act[r] > rhs[r] + 1e-6
                  || (ctx.follower_row_sense(int(r)) == '='
                      && std::fabs(act[r] - rhs[r]) > 1e-6))
                return;
            for (int j = 0; j < ctx.num_primal(); ++j)
              if (xy[j] < ctx.col_lower(j) - 1e-6 || xy[j] > ctx.col_upper(j) + 1e-6
                  || (ctx.is_integer(j)
                      && std::fabs(xy[j] - std::round(xy[j])) > 1e-6))
                return;
            // ... and the LEADER rows A x + B y (>= or =) a, stored as is
            {
              const auto& d = ctx.instance();
              const int ul = d.ul_num_primal_constraints;
              std::vector<double> act_ul(ul, 0.0), rhs_ul(ul, 0.0);
              for (const auto* M : {&d.A, &d.B})
                for (int q = 0; q < M->num_nonzeros(); ++q)
                  if (M->row(q) < ul)
                    act_ul[M->row(q)] += M->value(q) * xy[M->col(q)];
              for (int q = 0; q < d.a.num_nonzeros(); ++q)
                if (d.a.index(q) < ul) rhs_ul[d.a.index(q)] = d.a.value(q);
              for (int r = 0; r < ul; ++r)
                {
                  const char sense = d.constraint_sense[r];
                  const double tol = 1e-6 * std::max(1.0, std::fabs(rhs_ul[r]));
                  if ((sense == '>' && act_ul[r] < rhs_ul[r] - tol)
                      || (sense == '<' && act_ul[r] > rhs_ul[r] + tol)
                      || (sense == '=' && std::fabs(act_ul[r] - rhs_ul[r]) > tol))
                    return;
                }
              note("leader_rows_checked=" + std::to_string(ul));
            }
            // ... but its y is NOT the follower's optimum at x
            const FollowerResponse fr = ctx.follower_response(x);
            if (fr.status != FollowerResponse::Status::kOk) return;
            std::vector<double> opt(fr.leader);
            opt.insert(opt.end(), fr.y.begin(), fr.y.end());
            const double f_lp = ctx.follower_objective_value_min(xy);
            const double f_opt = ctx.follower_objective_value_min(opt);
            if (!(f_lp > f_opt + 1e-4 * std::max(1.0, std::fabs(f_opt)))) return;
            if (!(ctx.leader_objective_value(xy) < ctx.incumbent_objective()))
              return;   // the improvement bar would refuse it first
            done = true;
            const SubmitStatus st = sink.submit_primal(x, y);
            std::ostringstream os;
            os << "tested=1\nRESULT verdict=" << status_name(st)
               << "\nRESULT reason=" << sink.last_reason()
               << "\nRESULT gap=" << (f_lp - f_opt);
            note(os.str());
          }));
      }
    else if (which == "sepa" || which == "rootdone")
      {
        // built-ins off: no incumbent before the tree, so the separation
        // rounds fire the sepa call point, and the moved root point the
        // end-of-root second pass
        options.builtin_root_heuristics(false);
        if (which == "sepa")
          {
            HeuristicSchedule s =
              sched(unsigned(HeuristicCallPoint::kRootSepaRound), RootSlot::kLast, 0.05);
            hs.push_back(std::make_shared<Lambda>(
              "uh-sepa-count",
              sched(unsigned(HeuristicCallPoint::kRootSepaRound)),
              [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink&) {
                ++node_calls;   // (reused counter: sepa dispatches)
                if (ctx.call_point() != HeuristicCallPoint::kRootSepaRound)
                  note("bad_cp=1");
              }));
            hs.push_back(std::make_shared<Lambda>(
              "uh-sepa", s,
              [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink&) {
                ++root_calls;
                if (ctx.call_point() != HeuristicCallPoint::kRootSepaRound)
                  note("bad_cp=1");
                const auto t0 = std::chrono::steady_clock::now();
                while (!ctx.should_stop())
                  std::this_thread::sleep_for(std::chrono::milliseconds(2));
                sepa_total += std::chrono::duration<double>(
                  std::chrono::steady_clock::now() - t0).count();
              }));
          }
        else
          {
            hs.push_back(std::make_shared<Lambda>(
              "uh-done", sched(unsigned(HeuristicCallPoint::kRootDone)),
              [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink&) {
                note(std::string("done_cp=") + cp_name(ctx.call_point()));
              }));
            hs.push_back(std::make_shared<Lambda>(
              "uh-first", sched(kRootBit),
              [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink&) {
                note(std::string("first_cp=") + cp_name(ctx.call_point()));
              }));
          }
      }
    else if (which == "nodeaccept")
      {
        // built-ins off, user-owned cadence (every node); at the first node
        // where the completion of the LP leader improves the incumbent: one
        // ACCEPTED point, then one far better but infeasible point that
        // the gate REJECTS -- the accepted one must still become the
        // incumbent (re-armed), shown by its letter 'V'
        options.builtin_root_heuristics(false);
        options.add_highs_option("bilevel_padm_node", "off");
        HeuristicSchedule s = sched(kNodeBit);
        s.node_start = 0.0;
        s.backoff = false;
        s.source_letter = 'V';
        bool done = false;
        hs.push_back(std::make_shared<Lambda>(
          "uh-nodeacc", s,
          [&, done](const BilevelHeuristicContext& ctx,
                    BilevelCandidateSink& sink) mutable {
            if (done) return;
            const std::vector<double> x = ctx.lp_leader();
            const FollowerResponse fr = ctx.follower_response(x);
            if (fr.status != FollowerResponse::Status::kOk) return;
            const SubmitStatus s1 = sink.submit_kkt(kkt_from(ctx, fr));
            if (s1 != SubmitStatus::kAccepted) return;
            done = true;
            std::vector<double> bad = kkt_from(ctx, fr);
            if (!lower_objective(ctx, bad, 1e4)) return;
            const SubmitStatus s2 = sink.submit_kkt(bad);
            std::ostringstream os;
            os << "first=" << status_name(s1) << "\nRESULT second="
               << status_name(s2) << "\nRESULT reason2=" << sink.last_reason();
            note(os.str());
          }));
      }
    else if (which == "bogus")
      {
        // a kFirst point that is integral, far below the root bound and
        // INFEASIBLE: rejected by the gate, it must not move any built-in
        // decision (the parent compares the log with beers's)
        hs.push_back(std::make_shared<Lambda>(
          "uh-bogus", sched(kRootBit, RootSlot::kFirst),
          [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink& sink) {
            std::vector<double> full = ctx.lp_point();
            if (full.empty() || !lower_objective(ctx, full, 1e6)) return;
            const double obj = ctx.leader_objective_value(
              std::vector<double>(full.begin(), full.begin() + ctx.num_primal()));
            std::ostringstream os;
            os << "below_bound=" << (obj < ctx.dual_bound() ? 1 : 0)
               << "\nRESULT bogus=" << status_name(sink.submit_kkt(full));
            note(os.str());
          }));
      }
    else if (which == "det")
      {
        // DETERMINISTIC user heuristics (fixed iteration counts, no wall
        // reads), built-ins off.  The parent runs this twice, once with
        // every core loaded by busy threads, and requires identical verdict
        // lines, drop counts, user row, objective and nodes.
        //  uh-det: UH_DET_N follower responses on a budget that binds (the
        //    later ones fail once the tick account is spent); every
        //    successful response is queued with a WORSE infeasible twin,
        //    so the best response is certified first, ACCEPTED, and wins
        //    (letter M on the incumbent row).  Which response is best
        //    depends on how many fit the budget.
        //  uh-det-flood: 100 BETTER infeasible points on the same budget:
        //    certification stops on its account, the rest are dropped.
        setenv("BEERS_VERBOSE", "1", 1);   // the "[user-heur] ... dropped" lines
        options.builtin_root_heuristics(false);
        // On miblp_20_20_50_0110_15_5: ~500 of the 1000 leaders have a
        // response; the 0.02 effort-s account fits ~215 of them, so it
        // binds.  The flood heuristic's 0.002 account stops the
        // certification of its 1000 queued points part-way.  (With BEERS_DETERMINISTIC=0 the
        // same caps are wall budgets, and the pair's verdicts then vary
        // with load -- the manual discrimination check.)
        double cap = 0.02, flood_cap = 0.002;
        if (const char* c = std::getenv("UH_DET_CAP")) cap = std::atof(c);
        if (const char* c = std::getenv("UH_DET_FLOOD_CAP")) flood_cap = std::atof(c);
        int n_iter = 1000;
        if (const char* c = std::getenv("UH_DET_N")) n_iter = std::atoi(c);
        if (const char* c = std::getenv("UH_DET_MOVES")) UH_DET_MOVES = std::atoi(c);
        HeuristicSchedule s = sched(kRootBit, RootSlot::kFirst, cap);
        s.source_letter = 'M';
        hs.push_back(std::make_shared<Lambda>(
          "uh-det", s,
          [&, n_iter](const BilevelHeuristicContext& ctx,
                      BilevelCandidateSink& sink) {
            const std::vector<double> x0 = ctx.lp_leader();
            if (x0.empty()) return;
            std::ostringstream os;
            os << std::setprecision(12);
            int ok = 0, failed = 0;
            for (int k = 0; k < n_iter; ++k)
              {
                // a deterministic pseudo-random leader in its box (an LCG
                // seeded by k), so the responses -- and the best of them --
                // differ with how many fit the budget
                std::vector<double> x(x0);
                if (UH_DET_MOVES == 0)
                  {
                    // coordinate k % n to its lower / upper bound
                    const int j = k % ctx.num_leader();
                    const double b = (k / ctx.num_leader()) % 2
                      ? ctx.col_upper(j) : ctx.col_lower(j);
                    if (std::isfinite(b)) x[j] = b;
                  }
                unsigned long long r = 0x9E3779B97F4A7C15ULL * (k + 1);
                for (int t = 0; t < UH_DET_MOVES; ++t)
                  {
                    r = r * 6364136223846793005ULL + 1442695040888963407ULL;
                    const int j = int((r >> 33) % unsigned(ctx.num_leader()));
                    r = r * 6364136223846793005ULL + 1442695040888963407ULL;
                    const double lo = ctx.col_lower(j), hi = ctx.col_upper(j);
                    if (!std::isfinite(lo) || !std::isfinite(hi)) continue;
                    const double u = double(r >> 11) / double(1ULL << 53);
                    x[j] = lo + u * (hi - lo);
                    if (ctx.is_integer(j)) x[j] = std::round(x[j]);
                  }
                const FollowerResponse fr = ctx.follower_response(x);
                const bool good = fr.status == FollowerResponse::Status::kOk;
                (good ? ok : failed)++;
                os << "UHDET k=" << k << " ok=" << good << " obj="
                   << (good ? fr.leader_objective : 0.0) << "\n";
                if (!good) continue;
                std::vector<double> worse = kkt_from(ctx, fr);
                if (lower_objective(ctx, worse, -1e3))   // raise: worse
                  os << "UHDET worse=" << status_name(sink.submit_kkt(worse)) << "\n";
                os << "UHDET good=" << status_name(sink.submit_kkt(kkt_from(ctx, fr)))
                   << "\n";
              }
            note("det_ok=" + std::to_string(ok) + "\nRESULT det_failed="
                 + std::to_string(failed));
            notes += os.str();
          }));
        hs.push_back(std::make_shared<Lambda>(
          "uh-det-flood", sched(kRootBit, RootSlot::kLast, flood_cap),
          [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink& sink) {
            // integral infeasible points: perturbations of a completed one
            const FollowerResponse fr = ctx.follower_response(ctx.lp_leader());
            note(std::string("flood_fr=")
                 + (fr.status == FollowerResponse::Status::kOk ? "ok" : "fail"));
            if (fr.status != FollowerResponse::Status::kOk) return;
            const std::vector<double> base = kkt_from(ctx, fr);
            for (int k = 0; k < 1000; ++k)
              {
                std::vector<double> v(base);
                if (!lower_objective(ctx, v, 1e3 * (k + 1))) return;
                sink.submit_kkt(v);
              }
          }));
      }
    else if (which == "primal")
      {
        // An SD-exact instance (exact strong-duality rows next to the
        // pairs, so a completed point also needs its product columns).
        // submit_primal with the
        // follower's optimal response at the LP leader must be completed,
        // certified and injected; the same leader with a worse follower
        // (y = 0, checked to be worse) has no completion.
        options.builtin_root_heuristics(false);
        hs.push_back(std::make_shared<Lambda>(
          "uh-primal", sched(kRootBit, RootSlot::kFirst),
          [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink& sink) {
            note(std::string("pairs=") + std::to_string(ctx.column_pairs().size()
                                                        + ctx.row_pairs().size()));
            // The all-zero leader, not the LP leader: the rounded LP leader
            // depends on the root LP vertex, and on the untuned LP side it
            // breaks the interdiction budget row (no follower response).
            // x = 0 always meets the budget.
            const std::vector<double> x_all0(ctx.lp_leader().size(), 0.0);
            const FollowerResponse fr = ctx.follower_response(x_all0);
            if (fr.status != FollowerResponse::Status::kOk) return;
            std::ostringstream os;
            os << std::setprecision(12) << "fr_obj=" << fr.leader_objective;
            note(os.str());
            note(std::string("opt=") + status_name(sink.submit_primal(fr.leader, fr.y)));
            // A finite value at/over infinite_bound right after a valid
            // submission: HiGHS would refuse it as a bound and keep the
            // completion LP at the PREVIOUS request, so the earlier point
            // must not be queued again in its place.
            {
              std::vector<double> xbig(fr.leader);
              if (!xbig.empty()) xbig[0] = 1e30;
              note(std::string("huge=") + status_name(sink.submit_primal(xbig, fr.y)));
            }
            // the same leader with the follower at 0: strictly worse for
            // the follower (checked), so no KKT completion exists
            const std::vector<double> y0(fr.y.size(), 0.0);
            std::vector<double> xy(fr.leader), opt(fr.leader);
            xy.insert(xy.end(), y0.begin(), y0.end());
            opt.insert(opt.end(), fr.y.begin(), fr.y.end());
            if (ctx.follower_objective_value_min(xy)
                > ctx.follower_objective_value_min(opt) + 1e-6)
              {
                note(std::string("subopt=")
                     + status_name(sink.submit_primal(fr.leader, y0)));
                note("subopt_reason=" + sink.last_reason());
              }
          }));
      }
    else if (which == "primaldeadline")
      {
        // submit_primal past the -t deadline: under BEERS_DETERMINISTIC the
        // call's tick account is untouched (the heuristic only waited), so
        // only the wall clamp can stop the dual completion.  It must be
        // refused without starting it.  Cap far above the time limit, so
        // should_stop() turns true at the deadline itself.
        options.builtin_root_heuristics(false);
        options.time_limit(3);
        hs.push_back(std::make_shared<Lambda>(
          "uh-primaldl", sched(kRootBit, RootSlot::kFirst, 1000.0),
          [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink& sink) {
            // The all-zero leader, not the LP leader: the rounded LP leader
            // depends on the root LP vertex, and on the untuned LP side it
            // breaks the interdiction budget row (no follower response).
            // x = 0 always meets the budget.
            const std::vector<double> x_all0(ctx.lp_leader().size(), 0.0);
            const FollowerResponse fr = ctx.follower_response(x_all0);
            note(std::string("dl_fr=")
                 + (fr.status == FollowerResponse::Status::kOk ? "ok" : "fail"));
            if (fr.status != FollowerResponse::Status::kOk) return;
            note(std::string("dl_det=") + (ctx.deterministic() ? "1" : "0"));
            while (!ctx.should_stop())
              std::this_thread::sleep_for(std::chrono::milliseconds(5));
            note(std::string("dl=") + status_name(sink.submit_primal(fr.leader, fr.y)));
            note("dl_reason=" + sink.last_reason());
          }));
      }
    else if (which == "respopt")
      {
        // follower_response must be the follower's optimum at the leader it
        // reports: compared with an independently solved follower LP that
        // knows nothing of the KKT model's (effective) bounds, which are
        // valid only where a bilevel-feasible point exists.  Leaders: the
        // root LP leader, the box corners, and points inside the box.
        options.builtin_root_heuristics(false);
        hs.push_back(std::make_shared<Lambda>(
          "uh-respopt", sched(kRootBit, RootSlot::kFirst, 30.0),
          [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink&) {
            const int nl = ctx.num_leader();
            const auto& d = ctx.instance();
            std::vector<std::vector<double>> xs;
            xs.push_back(ctx.lp_leader());
            for (int t = 0; t <= 4; ++t)
              {
                std::vector<double> x(nl);
                bool finite = true;
                for (int j = 0; j < nl; ++j)
                  {
                    const double lo = d.primal_vars.lb(j), hi = d.primal_vars.ub(j);
                    if (!std::isfinite(lo) || !std::isfinite(hi)
                        || std::fabs(lo) > 1e6 || std::fabs(hi) > 1e6)
                      { finite = false; break; }
                    // t = 0: all lower, 4: all upper, else a stripe pattern
                    const double w = t == 0 ? 0.0 : t == 4 ? 1.0
                                   : ((j + t) % 3 == 0 ? 1.0 : 0.0);
                    x[j] = lo + w * (hi - lo);
                  }
                if (finite) xs.push_back(x);
              }
            // and deterministic pseudo-random points in the box
            unsigned long long seed = 12345;
            auto unit = [&seed] {
              seed = seed * 6364136223846793005ULL + 1442695040888963407ULL;
              return double(seed >> 11) / double(1ULL << 53);
            };
            for (int t = 0; t < 200; ++t)
              {
                std::vector<double> x(nl);
                bool finite = true;
                for (int j = 0; j < nl && finite; ++j)
                  {
                    const double lo = d.primal_vars.lb(j), hi = d.primal_vars.ub(j);
                    if (!std::isfinite(lo) || !std::isfinite(hi)
                        || std::fabs(lo) > 1e6 || std::fabs(hi) > 1e6)
                      finite = false;
                    else
                      x[j] = lo + unit() * (hi - lo);
                  }
                if (finite) xs.push_back(x);
              }
            int ok = 0, wrong = 0;
            std::ostringstream os;
            os << std::setprecision(12);
            for (const std::vector<double>& x : xs)
              {
                if (int(x.size()) != nl) continue;
                const FollowerResponse fr = ctx.follower_response(x);
                if (fr.status != FollowerResponse::Status::kOk) continue;
                ++ok;
                std::vector<double> xy(fr.leader);
                xy.insert(xy.end(), fr.y.begin(), fr.y.end());
                // the y-part only: the reference LP is over y (dl may carry
                // terms on leader columns, a constant at fixed x)
                const std::vector<double> cf = ctx.follower_objective_min();
                double got = 0.0;
                for (std::size_t j = 0; j < cf.size() && j < fr.y.size(); ++j)
                  got += cf[j] * fr.y[j];
                const double want = true_follower_value(ctx, fr.leader);
                if (std::isfinite(want)
                    && std::fabs(got - want) > 1e-6 * std::max(1.0, std::fabs(want)))
                  {
                    ++wrong;
                    // how far the service's (x, y) is from the follower's
                    // own feasible set (rows and the instance's boxes)
                    const std::vector<double> act = ctx.follower_row_activity(xy);
                    const std::vector<double> rhs = ctx.follower_rhs();
                    double rv = 0, bv = 0;
                    for (std::size_t r = 0; r < act.size(); ++r)
                      rv = std::max(rv, ctx.follower_row_sense(int(r)) == '='
                                          ? std::fabs(act[r] - rhs[r])
                                          : act[r] - rhs[r]);
                    for (int j = 0; j < ctx.num_follower(); ++j)
                      bv = std::max({bv, d.primal_vars.lb(nl + j) - fr.y[j],
                                     fr.y[j] - d.primal_vars.ub(nl + j)});
                    os << "\nRESULT ro_mismatch=" << got << " vs " << want
                       << " rowviol " << rv << " bndviol " << bv;
                  }
              }
            // follower columns whose published (effective) box is tighter
            // than the instance's: where the old service could go wrong
            int tighter = 0;
            if (ctx.has_valid_bounds())
              for (int j = 0; j < ctx.num_follower(); ++j)
                if (ctx.col_lower(nl + j) > d.primal_vars.lb(nl + j) + 1e-9
                    || ctx.col_upper(nl + j) < d.primal_vars.ub(nl + j) - 1e-9)
                  ++tighter;
            note("ro_ok=" + std::to_string(ok) + "\nRESULT ro_wrong="
                 + std::to_string(wrong) + "\nRESULT ro_eff="
                 + std::to_string(ctx.has_valid_bounds()) + "\nRESULT ro_tighter="
                 + std::to_string(tighter) + os.str());
          }));
      }
    else if (which == "response")
      {
        // synth_uh_response: leader min Y - Z + 2W - 100 over X, Z in
        // [0,1], follower max Y + W s.t. Y <= X, Y <= 1.5 - X/2, W <= Z,
        // W <= 1.5 - Z/2 (the second rows only split the duals, so the
        // relaxation is not tight).  The response at
        // (X, Z) = (1, 0) is (Y, W) = (1, 0) with leader objective
        // 1 - 100 = -99 (the constant included); the all-lb corner (0, 0)
        // would report -100.  Both presolves off: they would solve
        // the whole model before any heuristic call point.
        // ... and the SD root rows, which make the relaxation exact here:
        // the hook only fires on a root LP that is not bilevel feasible
        options.add_highs_option("bilevel_presolve_lower_level", "off");
        options.add_highs_option("bilevel_sd_root_block", "off");
        options.presolve("off");
        options.add_highs_option("mip_heuristic_run_feasibility_jump", "false");
        hs.push_back(std::make_shared<Lambda>(
          "uh-response", sched(kRootBit, RootSlot::kFirst),
          [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink&) {
            const FollowerResponse fr = ctx.follower_response({1.0, 0.0});
            std::ostringstream os;
            os << std::setprecision(12) << "rs="
               << (fr.status == FollowerResponse::Status::kOk ? "ok" : "fail")
               << "\nRESULT rs_x=" << (fr.leader.empty() ? -1.0 : fr.leader[0])
               << "\nRESULT rs_y=" << (fr.y.empty() ? -1.0 : fr.y[0])
               << "\nRESULT rs_obj=" << fr.leader_objective
               << "\nRESULT rs_value="
               << ctx.leader_objective_value({1.0, 0.0, 1.0, 0.0});
            note(os.str());
          }));
      }
    else if (which == "nodebudget")
      {
        // Immediate NODE certifications are charged to the call's effort
        // account like the root's: on a 0.0005 effort-s cap a flood of
        // integral infeasible points that pass the improvement bar is
        // certified only until the account is spent; after that
        // submissions and services are refused.
        options.builtin_root_heuristics(false);
        options.add_highs_option("bilevel_padm_node", "off");
        HeuristicSchedule s = sched(kNodeBit, RootSlot::kLast, 0.0005);
        s.node_start = 0.0;
        s.backoff = false;
        bool done = false;
        hs.push_back(std::make_shared<Lambda>(
          "uh-nodebudget", s,
          [&, done](const BilevelHeuristicContext& ctx,
                    BilevelCandidateSink& sink) mutable {
            if (done) return;
            const FollowerResponse fr0 = ctx.follower_response(ctx.lp_leader());
            if (fr0.status != FollowerResponse::Status::kOk) return;
            done = true;
            const std::vector<double> base = kkt_from(ctx, fr0);
            int gate = 0, budget = 0, limit = 0, other = 0;
            for (int k = 0; k < 100; ++k)
              {
                std::vector<double> v(base);
                if (!lower_objective(ctx, v, 1e3 * (k + 1))) break;
                const SubmitStatus st = sink.submit_kkt(v);
                const std::string& why = sink.last_reason();
                if (st != SubmitStatus::kRejected) ++other;
                else if (why.find("certification gate") != std::string::npos) ++gate;
                else if (why.find("no budget") != std::string::npos) ++budget;
                else if (why.find("limit") != std::string::npos) ++limit;
                else ++other;
              }
            const FollowerResponse fr1 = ctx.follower_response(ctx.lp_leader());
            std::ostringstream os;
            os << "nb_gate=" << gate << "\nRESULT nb_budget=" << budget
               << "\nRESULT nb_limit=" << limit << "\nRESULT nb_other=" << other
               << "\nRESULT nb_fr1="
               << (fr1.status == FollowerResponse::Status::kOk ? "ok" : "fail");
            note(os.str());
          }));
      }
    else if (which == "flooddet")
      {
        // BEERS_DETERMINISTIC (the default): N infeasible, better-objective
        // points with a broken complementarity pair on a 0.05 s cap.  The certifications one call buys are bounded by
        // the per-call count limit (64) whatever the model size.
        setenv("BEERS_VERBOSE", "1", 1);   // the "dropped" line
        options.builtin_root_heuristics(false);
        int n = 5000;
        if (const char* c = std::getenv("UH_FLOOD_N")) n = std::atoi(c);
        hs.push_back(std::make_shared<Lambda>(
          "uh-flooddet", sched(kRootBit, RootSlot::kFirst, 0.05),
          [&, n](const BilevelHeuristicContext& ctx, BilevelCandidateSink& sink) {
            // base: a completed point when there is one, else the LP point
            const FollowerResponse fr = ctx.follower_response(ctx.lp_leader());
            const std::vector<double> base =
              fr.status == FollowerResponse::Status::kOk ? kkt_from(ctx, fr)
                                                         : ctx.lp_point();
            if (base.empty()) return;
            int queued = 0;
            const auto& pairs = ctx.column_pairs();
            for (int k = 0; k < n; ++k)
              {
                // infeasible, better objective, and a broken pair: the
                // certifier pays its checks and (where reachable) the repair
                std::vector<double> v(base);
                if (!lower_objective(ctx, v, 1.0 + k)) return;
                if (!pairs.empty())
                  {
                    const auto& pr = pairs[std::size_t(k) % pairs.size()];
                    v[pr.second] = std::max(v[pr.second], 1.0 + k % 5);
                  }
                queued += sink.submit_kkt(v) == SubmitStatus::kQueued;
              }
            note("fd_queued=" + std::to_string(queued));
          }));
      }
    else if (which == "flood")
      {
        // 400 queued points per call on a small cap must not buy 400
        // repair LPs.  uh-flood-good: one good point among 400 WORSE
        // infeasible ones -- certified best-first, accepted at once, and it
        // wins the injection (letter M).  uh-flood-bad: 400 BETTER
        // infeasible ones -- certification stops at the cap.  Built-ins off
        // so the star is decided between these two.
        options.builtin_root_heuristics(false);
        setenv("BEERS_VERBOSE", "1", 1);   // the "[user-heur] ... dropped" line
        // (a cap its own follower LP fits under load; the 0.05 s bound is
        // asserted on uh-flood-bad)
        HeuristicSchedule sg = sched(kRootBit, RootSlot::kFirst, 2.0);
        sg.source_letter = 'M';
        hs.push_back(std::make_shared<Lambda>(
          "uh-flood-good", sg,
          [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink& sink) {
            const FollowerResponse fr = ctx.follower_response(ctx.lp_leader());
            if (fr.status != FollowerResponse::Status::kOk) return;
            const std::vector<double> good = kkt_from(ctx, fr);
            for (int k = 0; k < 400; ++k)
              {
                std::vector<double> v(good);
                if (!lower_objective(ctx, v, -1e3 * (k + 1))) return;  // raise
                sink.submit_kkt(v);
              }
            note(std::string("good=") + status_name(sink.submit_kkt(good)));
          }));
        hs.push_back(std::make_shared<Lambda>(
          "uh-flood-bad", sched(kRootBit, RootSlot::kLast, 0.05),
          [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink& sink) {
            const std::vector<double> lp = ctx.lp_point();
            if (lp.empty()) return;
            int queued = 0;
            for (int k = 0; k < 400; ++k)
              {
                std::vector<double> v(lp);
                if (!lower_objective(ctx, v, 1e3 * (k + 1))) return;
                queued += sink.submit_kkt(v) == SubmitStatus::kQueued;
              }
            note("bad_queued=" + std::to_string(queued));
          }));
      }
    else if (which == "nodepub")
      {
        // the built-in node engines publish nothing (bilevel_padm_node=off): the
        // user heuristics own the cadence -- every 3rd node (the smaller
        // node_freq), uh-pub3 firing at each, uh-pub6 at every second one
        options.add_highs_option("bilevel_padm_node", "off");
        for (int f : {3, 6})
          {
            HeuristicSchedule s = sched(kNodeBit);
            s.node_freq = f;
            s.node_start = 0.0;
            s.backoff = false;
            hs.push_back(std::make_shared<Lambda>(
              "uh-pub" + std::to_string(f), s,
              [](const BilevelHeuristicContext&, BilevelCandidateSink&) {}));
          }
      }
    else if (which == "nodeindep")
      {
        // the built-in node heuristics latch off after ONE dry pass
        // (BEERS_NODE_HEUR_DRY_MAX=1, set by ctest); the user one, on its own
        // budget, must keep running after that
        setenv("BEERS_NODE_HEUR_START", "0", 1);
        setenv("BEERS_VERBOSE", "1", 1);  // observe the built-in latch
        options.padm_node_freq(1);
        HeuristicSchedule s = sched(kNodeBit);
        s.node_start = 0.0;
        s.backoff = false;
        hs.push_back(std::make_shared<Lambda>(
          "uh-indep", s,
          [&](const BilevelHeuristicContext&, BilevelCandidateSink&) {
            ++node_calls;
            std::cout << "UHCALL" << std::endl;
          }));
      }
    else if (which == "invalid")
      {
        hs.push_back(std::make_shared<Lambda>(
          "uh-invalid", sched(kRootBit, RootSlot::kFirst),
          [&](const BilevelHeuristicContext& ctx, BilevelCandidateSink& sink) {
            std::vector<double> full(ctx.num_kkt_cols() - 1, 0.0);
            note(std::string("short_kkt=") + status_name(sink.submit_kkt(full)));
            full.assign(ctx.num_kkt_cols(), 0.0);
            full[0] = std::numeric_limits<double>::quiet_NaN();
            note(std::string("nan_kkt=") + status_name(sink.submit_kkt(full)));
            note(std::string("short_primal=") +
                 status_name(sink.submit_primal(
                   std::vector<double>(ctx.num_leader() + 1, 0.0),
                   std::vector<double>(ctx.num_follower(), 0.0))));
            note(std::string("inf_primal=") +
                 status_name(sink.submit_primal(
                   std::vector<double>(ctx.num_leader(), 0.0),
                   std::vector<double>(ctx.num_follower(),
                                       std::numeric_limits<double>::infinity()))));
            note(std::string("short_leader=") +
                 status_name(sink.submit_leader(std::vector<double>())));
            note(std::string("fr_short=") +
                 (ctx.follower_response(std::vector<double>()).status
                      == FollowerResponse::Status::kUnavailable
                    ? "unavailable" : "other"));
            note("reason=" + sink.last_reason());
          }));
      }
    else if (which == "portfolio")
      {
        // two do-nothing registrations, one per slot
        hs.push_back(std::make_shared<Lambda>(
          "uh-noop-first", sched(kRootBit, RootSlot::kFirst),
          [](const BilevelHeuristicContext&, BilevelCandidateSink&) {}));
        hs.push_back(std::make_shared<Lambda>(
          "uh-noop-last", sched(kRootBit, RootSlot::kLast),
          [](const BilevelHeuristicContext&, BilevelCandidateSink&) {}));
      }
    else
      {
        std::fprintf(stderr, "unknown case %s\n", which.c_str());
        return 2;
      }

    // UH_LOAD=1: busy threads on every CPU this process may use for the
    // whole solve
    std::atomic<bool> hog_stop{false};
    std::vector<std::thread> hogs;
    if (std::getenv("UH_LOAD"))
      for (unsigned t = 0; t < 2 * allowed_cpus(); ++t)
        hogs.emplace_back([&hog_stop] {
          volatile double z = 1.0;
          while (!hog_stop.load(std::memory_order_relaxed)) z = z * 1.0000001 + 1e-9;
        });
    // accept_miplp: the internal -r mip-lp (BEERS_ALLOW_MIP_LP=1 in the
    // test's environment), where the leader keeps its integrality
    Problem problem(hb::util::FileHandling::get_mps_filename(path),
                    hb::util::FileHandling::get_aux_filename(path),
                    which == "accept_miplp" ? hb::core::RelaxationMode::MIP_LP
                                            : hb::core::RelaxationMode::LP_LP);
    Solver solver(problem);
    for (auto& h : hs) solver.add_heuristic(h);
    solver.solve(options);
    std::cout << "RESULT relax="
              << (problem.relaxation_mode() == hb::core::RelaxationMode::MIP_LP
                    ? "mip-lp" : "lp-lp")
              << "\nRESULT kkt_mip=" << (problem.model_is_mip() ? 1 : 0) << "\n";
    hog_stop.store(true);
    for (std::thread& t : hogs) t.join();
    std::cout << notes;
    {
      // The dual completion LP's route (tally row `user duals`): its
      // requests of this solve, answered by the engine / offered.
      LpRouteCounts routes;
      lpRouteTallyRead(routes);
      const LpRouteClassCounts& ud = routes.cls[int(LpRouteClass::kUserDuals)];
      std::cout << "RESULT user_duals=" << ud.answered << "/" << ud.offered
                << "\n";
    }
    std::cout << "RESULT sepa_total=" << sepa_total << "\n";
    std::cout << "RESULT root_calls=" << root_calls << "\n"
              << "RESULT node_calls=" << node_calls << "\n"
              << "RESULT min_depth=" << min_depth << "\n";
    for (std::size_t k = 0; k < hs.size(); ++k)
      std::cout << "RESULT calls" << k << "=" << hs[k]->calls << "\n";
    std::cout << std::setprecision(12) << "RESULT status="
              << Solver::exit_msg(solver.status()) << "\nRESULT obj="
              << solver.incumbent() << "\n";
    return 0;
  }

  // ---- the parent ------------------------------------------------------------
  std::string
  result(const std::string& out, const std::string& key)
  {
    const std::string tag = "RESULT " + key + "=";
    const std::size_t p = out.find(tag);
    if (p == std::string::npos) return "<missing>";
    const std::size_t e = out.find('\n', p);
    return out.substr(p + tag.size(), e - p - tag.size());
  }

  double num(const std::string& s) { return std::strtod(s.c_str(), nullptr); }

  // The root Heuristics table's row names, in print order.
  std::vector<std::string>
  table_rows(const std::string& out)
  {
    std::vector<std::string> rows;
    std::istringstream is(out);
    std::string line;
    bool in = false;
    const std::regex row(R"(^  [ *] (\S.*?)\s{2,}(-?[0-9.e+-]+|--)\s+[0-9.]+$)");
    while (std::getline(is, line))
      {
        if (line.rfind("  Heuristics ", 0) == 0 && line.find("objective") != std::string::npos)
          { in = true; continue; }
        if (!in) continue;
        std::smatch m;
        // strip ANSI accents (a terminal never runs ctest, but be safe)
        line = std::regex_replace(line, std::regex("\x1b\\[[0-9;]*m"), "");
        if (std::regex_match(line, m, row))
          rows.push_back((line[2] == '*' ? "*" : "") + m[1].str());
        else
          in = false;
      }
    return rows;
  }

  int index_of(const std::vector<std::string>& v, const std::string& s)
  {
    for (std::size_t k = 0; k < v.size(); ++k)
      if (v[k] == s || v[k] == "*" + s) return int(k);
    return -1;
  }

  std::vector<std::string>
  normalized(const std::string& out, bool from_presolve)
  {
    std::vector<std::string> lines;
    std::istringstream is(out);
    std::string line;
    bool on = !from_presolve;
    while (std::getline(is, line))
      {
        if (line.rfind("Bilevel Presolve", 0) == 0) on = true;
        if (!on) continue;
        if (line.find("uh-") != std::string::npos) continue;
        // the gate's own report on a rejected user point
        if (line.find("User-supplied solution") != std::string::npos) continue;
        // the engine's solves of the gate's dual repair LP for a rejected
        // user point (tally row `user duals`): the routes block's
        // request count, its user-duals row and its workspace loads
        if (line.find("hinted solves answered by the engine") !=
            std::string::npos)
          continue;
        if (line.find("user duals:") != std::string::npos) continue;
        if (line.find(" bootstrap: ") != std::string::npos) continue;
        if (line.find("User heuristics") != std::string::npos) continue;
        if (line.rfind("RESULT", 0) == 0) continue;
        if (line.find("P-D integral") != std::string::npos) continue;
        // the process's peak resident set varies from run to run
        if (line.find("Peak memory") != std::string::npos) continue;
        // the report's heuristic run count includes the user rows
        if (std::regex_match(line, std::regex(R"(^  Heuristics\s+[0-9]+ runs, .*)")))
          continue;
        line = std::regex_replace(line, std::regex(R"([0-9]+\.[0-9]+s)"), "Ts");
        line = std::regex_replace(line, std::regex(R"(\b[0-9]+s\b)"), "Ts");
        line = std::regex_replace(line, std::regex(R"(\([0-9]+\.[0-9]+\))"), "(T)");
        line = std::regex_replace(line, std::regex(R"((\s)[0-9]+\.[0-9]{4}$)"), "$1T");
        lines.push_back(line);
      }
    return lines;
  }

  int
  parent(const std::string& self, const std::string& which,
         const std::string& inst, const std::string& binary)
  {
    const std::string out =
      beers_test::run_capture("\"" + self + "\" child " + which + " \"" + inst
                            + "\" 2>&1");
    const std::string status = result(out, "status");
    // primaldeadline runs into its time limit on purpose
    if (which == "primaldeadline")
      check(status == "Time limit reached" || status == "Optimal",
            which + ": solve status (" + status + ")");
    else if (which != "portfolio")
      check(status == "Optimal", which + ": solve status Optimal (" + status + ")");

    if (which == "detservice")
      {
        check(num(result(out, "service_calls")) > 0 &&
              num(result(out, "service_calls")) < 4096,
              "service: deterministic account stops before fixed loop guard");
        check(num(result(out, "service_found")) > 0,
              "service: follower LP actually completed before exhaustion");
        check(result(out, "service_progress") == "1" &&
              result(out, "service_stopped") == "1",
              "service: time_left decreases and should_stop sees spent work");
        const std::string again = beers_test::run_capture(
          "\"" + self + "\" child detservice \"" + inst + "\" 2>&1");
        check(result(out, "service_calls") == result(again, "service_calls") &&
              result(out, "service_found") == result(again, "service_found"),
              "service: same backend repeats admission/verdict counts");
      }
    else if (which == "order")
      {
        check(result(out, "order") == "uh-A,uh-C,uh-B,uh-D",
              "order: kFirst entries in registration order, then kLast ("
              + result(out, "order") + ")");
        check(result(out, "starts") == "4", "order: on_solve_start once each");
        const std::vector<std::string> rows = table_rows(out);
        std::string all;
        for (const auto& r : rows) all += "[" + r + "]";
        const int a = index_of(rows, "uh-A"), c = index_of(rows, "uh-C"),
                  b = index_of(rows, "uh-B"), d = index_of(rows, "uh-D");
        // first built-in row of the pass, and PADM (alt), the last engine
        // before the kLast slot on this instance
        int first_builtin = -1;
        for (std::size_t k = 0; k < rows.size(); ++k)
          if (rows[k].find("uh-") == std::string::npos) { first_builtin = int(k); break; }
        const int alt = index_of(rows, "PADM (alt)");
        check(a == 0 && c == 1, "order: kFirst rows open the table " + all);
        check(first_builtin == 2, "order: built-in rows follow kFirst " + all);
        check(alt > 0 && b == alt + 1 && d == alt + 2,
              "order: kLast rows follow the alternate-seed pass " + all);
      }
    else if (which == "node")
      {
        check(result(out, "root_calls") == "1", "node: one root call");
        check(num(result(out, "node_calls")) >= 1, "node: dispatched at nodes ("
              + result(out, "node_calls") + ")");
        check(num(result(out, "min_depth")) >= 2,
              "node: node_min_depth respected (" + result(out, "min_depth") + ")");
        check(result(out, "bad_node_point") == "<missing>",
              "node: node LP point published in full");
        check(out.find("uh-node (nodes)") != std::string::npos,
              "node: report lists the node runs");
      }
    else if (which == "cap")
      {
        const double tl0 = num(result(out, "tl0"));
        const double el = num(result(out, "elapsed"));
        check(tl0 > 0.2 && tl0 <= 0.3 + 1e-9, "cap: time_left starts at the 0.3 s cap ("
              + result(out, "tl0") + ")");
        check(result(out, "stop0") == "0", "cap: should_stop false at entry");
        check(el >= 0.25 && el < 1.0, "cap: should_stop ends the loop at the cap ("
              + result(out, "elapsed") + ")");
        check(num(result(out, "tl1")) <= 0.0, "cap: time_left 0 once stopped");
        check(num(result(out, "effort")) > 0.0 && num(result(out, "effort")) <= 0.3 + 1e-9,
              "cap: effort budget published (" + result(out, "effort") + ")");
        const double def = num(result(out, "deftl"));
        check(def > 0.5 && def <= 3.0 + 1e-9,
              "cap: default cap 5 % of the 60 s budget (" + result(out, "deftl") + ")");
      }
    else if (which == "throw")
      {
        check(result(out, "calls0") == "3",
              "throw: thrower disabled after 3 consecutive throws (calls "
              + result(out, "calls0") + ")");
        check(result(out, "root_calls") == "1",
              "throw: the heuristic after it still ran at the root");
        check(num(result(out, "node_calls")) >= 2,
              "throw: ... and at nodes (" + result(out, "node_calls") + ")");
        check(out.find("deliberate test failure") != std::string::npos,
              "throw: the exception is logged");
        check(out.find("disabled for the rest of the solve") != std::string::npos,
              "throw: the disable is logged");
        check(out.find("on_solve_start threw: deliberate on_solve_start failure")
                != std::string::npos, "throw: a throwing on_solve_start is logged");
        check(result(out, "calls2") == "1",
              "throw: ... and that heuristic still runs (one throw, not disabled)");
      }
    else if (which == "accept" || which == "accept_miplp")
      {
        if (which == "accept_miplp")
          {
            // the user heuristic runs under -r mip-lp with integer leader
            // columns (issue #104) and its response is integral
            check(result(out, "relax") == "mip-lp" && result(out, "kkt_mip") == "1",
                  "accept_miplp: the solve ran -r mip-lp on a model with "
                  "integer columns");
            check(out.find("registered heuristic(s) disabled") == std::string::npos,
                  "accept_miplp: the user heuristic was not dropped");
            check(result(out, "fr_int") == "1",
                  "accept_miplp: follower_response's leader is integral");
          }
        check(result(out, "fr") == "ok", "accept: follower_response at the LP leader");
        check(result(out, "kkt") == "Queued", "accept: submit_kkt queued at the root");
        check(result(out, "leader") == "Queued", "accept: submit_leader queued at the root");
        check(std::fabs(num(result(out, "fr_obj")) - num(result(out, "fr_obj_check")))
                <= 1e-6 * std::max(1.0, std::fabs(num(result(out, "fr_obj")))),
              "accept: leader_objective_value matches the response's objective");
        const std::vector<std::string> rows = table_rows(out);
        check(index_of(rows, "*uh-accept") >= 0,
              "accept: the user row carries the injection star");
        check(index_of(rows, "Completion") < 0 && index_of(rows, "PADM") < 0
                && index_of(rows, "CLNS") < 0,
              "accept: no built-in root engine ran");
        check(std::regex_search(out, std::regex(R"(\n  Q +[0-9]+s )")),
              "accept: the incumbent row shows the source letter Q");
        check(out.find("uh-letter-b: source letter 'B' is not available")
                != std::string::npos && out.find("using 'E'") != std::string::npos,
              "accept: a built-in letter falls back to 'E' with a warning");
      }
    else if (which == "reject")
      {
        check(num(result(out, "leader_rows_checked")) >= 1,
              "reject: leader rows checked too");
        check(result(out, "tested") == "1",
              "reject: a linearly feasible, not follower-optimal node point was found");
        check(result(out, "verdict") == "Rejected",
              "reject: certification refuses it (" + result(out, "verdict") + ")");
        // refused for having no KKT completion (submit_primal's dual
        // completion) or by the gate -- not by the improvement bar
        check(result(out, "reason").find("no KKT completion") != std::string::npos
                || result(out, "reason").find("certification") != std::string::npos,
              "reject: refused as not follower-optimal, not by the bar ("
              + result(out, "reason") + ")");
      }
    else if (which == "sepa")
      {
        check(num(result(out, "node_calls")) >= 2,
              "sepa: dispatched at every separation round ("
              + result(out, "node_calls") + ")");
        check(num(result(out, "root_calls")) >= 1,
              "sepa: the pool-bound heuristic ran");
        check(result(out, "bad_cp") == "<missing>", "sepa: call_point kRootSepaRound");
        check(num(result(out, "sepa_total")) <= 0.05 + 0.05,
              "sepa: one cumulative 0.05 s pool over all rounds ("
              + result(out, "sepa_total") + ")");
      }
    else if (which == "rootdone")
      {
        check(result(out, "first_cp") == "root", "rootdone: kRoot entry in the first pass");
        check(result(out, "done_cp") == "rootdone",
              "rootdone: kRootDone entry in the second pass (" + result(out, "done_cp") + ")");
        check(result(out, "calls0") == "1" && result(out, "calls1") == "1",
              "rootdone: each runs once, in its own pass");
      }
    else if (which == "nodeaccept")
      {
        check(result(out, "first") == "Accepted", "nodeaccept: node point accepted ("
              + result(out, "first") + ")");
        check(result(out, "second") == "Rejected"
                && result(out, "reason2").find("certification") != std::string::npos,
              "nodeaccept: the later infeasible point is refused by the gate ("
              + result(out, "second") + ": " + result(out, "reason2") + ")");
        check(std::regex_search(out, std::regex(R"(\n  V +[0-9]+s )")),
              "nodeaccept: the accepted point was re-armed and became the incumbent (V)");
      }
    else if (which == "bogus")
      {
        check(result(out, "below_bound") == "1", "bogus: the point beats the root bound");
        check(result(out, "bogus") == "Queued", "bogus: queued at the root");
        // The gate's dual repair LP of the rejected point is the engine's
        // (tally row `user duals`): its solves answered, none on the
        // built-in simplex (the log comparison below keeps that row).
        const std::string ud = result(out, "user_duals");
        const std::size_t slash = ud.find('/');
        check(slash != std::string::npos
                && ud.substr(0, slash) == ud.substr(slash + 1)
                && num(ud.substr(0, slash)) >= 1,
              "bogus: the engine answers the repair LP (" + ud + ")");
        check(std::regex_search(out,
                                std::regex(R"(\n +built-in simplex: 0 solves, 0 it\n)")),
              "bogus: no built-in simplex solve");
        const std::string ref = beers_test::run_capture(
          "\"" + binary + "\" -i \"" + inst + "\" -t 60 2>&1");
        const std::vector<std::string> a = normalized(ref, true);
        const std::vector<std::string> b = normalized(out, true);
        std::size_t k = 0;
        while (k < a.size() && k < b.size() && a[k] == b[k]) ++k;
        check(a == b, "bogus: built-in log unchanged by a rejected bogus point"
              + (a == b ? std::string()
                        : " (first difference at line " + std::to_string(k)
                          + ":\n  ref: " + (k < a.size() ? a[k] : "<eof>")
                          + "\n  new: " + (k < b.size() ? b[k] : "<eof>") + ")"));
        const std::vector<std::string> rows = table_rows(out);
        check(index_of(rows, "uh-bogus") == 0, "bogus: its row reports no point");
      }
    else if (which == "det")
      {
        const std::string loaded = beers_test::run_capture(
          "UH_LOAD=1 \"" + self + "\" child det \"" + inst + "\" 2>&1");
        auto lines = [](const std::string& o, const std::string& tag) {
          std::string r;
          std::istringstream is(o);
          std::string l;
          while (std::getline(is, l))
            if (l.rfind(tag, 0) == 0) r += l + "\n";
          return r;
        };
        auto row = [](const std::string& o) {
          std::smatch m;
          return std::regex_search(o, m, std::regex(R"(\n  ([ *]) uh-det +(\S+) )"))
            ? m[1].str() + m[2].str() : std::string("<none>");
        };
        auto nodes = [](const std::string& o) {
          std::smatch m;
          return std::regex_search(o, m, std::regex(R"(\n  Nodes +([0-9]+))"))
            ? m[1].str() : std::string("<none>");
        };
        // ~500 leaders have a response; the budget must stop well short
        check(num(result(out, "det_ok")) >= 1 && num(result(out, "det_ok")) < 400,
              "det: the effort budget binds (" + result(out, "det_ok") + " ok, "
              + result(out, "det_failed") + " failed)");
        check(lines(out, "UHDET") == lines(loaded, "UHDET") && !lines(out, "UHDET").empty(),
              "det: identical follower responses / submissions under load");
        // (the drop lines only: -V also prints wall-clock overrun notes)
        const std::string drops = lines(out, "[user-heur] uh-det-flood:");
        check(drops == lines(loaded, "[user-heur] uh-det-flood:")
                && drops.find("dropped") != std::string::npos,
              "det: identical certification drops under load (" + drops + ")");
        check(row(out).rfind("*", 0) == 0,
              "det: a certified user point is accepted and injected (" + row(out) + ")");
        check(std::regex_search(out, std::regex(R"(\n  M +[0-9]+s )"))
                || std::regex_search(out, std::regex(R"(\n M +[0-9]+ )")),
              "det: ... and is the incumbent (letter M)");
        check(row(out) == row(loaded), "det: identical table row (" + row(out)
              + " vs " + row(loaded) + ")");
        check(result(out, "obj") == result(loaded, "obj") && nodes(out) == nodes(loaded),
              "det: identical objective and nodes (" + result(out, "obj") + "/"
              + nodes(out) + " vs " + result(loaded, "obj") + "/" + nodes(loaded) + ")");
        check(result(loaded, "status") == "Optimal", "det: loaded run Optimal");
      }
    else if (which == "primal")
      {
        check(result(out, "pairs") != "0",
              "primal: the exact-rows model keeps its complementarity pairs ("
              + result(out, "pairs") + ")");
        check(result(out, "opt") == "Queued", "primal: optimal (x, y) queued ("
              + result(out, "opt") + ")");
        std::smatch rm;
        check(std::regex_search(out, rm, std::regex(R"(\n  \* uh-primal +(\S+) )"))
                && std::fabs(num(rm[1].str()) - num(result(out, "fr_obj")))
                     <= 1e-6 * std::max(1.0, std::fabs(num(result(out, "fr_obj")))),
              "primal: ... completed, certified and injected at the response's "
              "objective " + result(out, "fr_obj"));
        check(result(out, "subopt") == "Rejected"
                && result(out, "subopt_reason").find("no KKT completion")
                     != std::string::npos,
              "primal: a non-follower-optimal y has no KKT completion ("
              + result(out, "subopt_reason") + ")");
        check(result(out, "huge") == "Invalid",
              "primal: a value at infinite_bound is invalid, not the previous "
              "point queued again (" + result(out, "huge") + ")");
        // The completions' LP is the engine's: every request offered to
        // it, every one answered.
        const std::string ud = result(out, "user_duals");
        const std::size_t slash = ud.find('/');
        check(slash != std::string::npos && ud.substr(0, slash) == ud.substr(slash + 1)
                && num(ud.substr(0, slash)) >= 1,
              "primal: the engine answers the dual completion LP (" + ud + ")");
      }
    else if (which == "primaldeadline")
      {
        check(result(out, "dl_fr") == "ok", "primaldeadline: a response to submit");
        check(result(out, "dl_det") == "1",
              "primaldeadline: deterministic mode (the tick account alone would not stop it)");
        check(result(out, "dl") == "Rejected"
                && result(out, "dl_reason").find("time limit") != std::string::npos,
              "primaldeadline: refused past the -t deadline without a completion ("
              + result(out, "dl") + ": " + result(out, "dl_reason") + ")");
      }
    else if (which == "respopt")
      {
        check(num(result(out, "ro_ok")) >= 1,
              "respopt: responses to compare (" + result(out, "ro_ok") + ")");
        check(result(out, "ro_wrong") == "0",
              "respopt: every kOk response is the follower's optimum ("
              + result(out, "ro_wrong") + " wrong, e.g. "
              + result(out, "ro_mismatch") + ")");
      }
    else if (which == "response")
      {
        check(result(out, "rs") == "ok", "response: follower_response at x = 1");
        check(num(result(out, "rs_x")) == 1.0 && num(result(out, "rs_y")) == 1.0,
              "response: the response at x = 1 is y = 1 (leader "
              + result(out, "rs_x") + ", follower " + result(out, "rs_y") + ")");
        check(std::fabs(num(result(out, "rs_obj")) + 99.0) < 1e-9
                && std::fabs(num(result(out, "rs_value")) + 99.0) < 1e-9,
              "response: leader objective -99 incl. the constant ("
              + result(out, "rs_obj") + ", value " + result(out, "rs_value") + ")");
      }
    else if (which == "nodebudget")
      {
        const double gate = num(result(out, "nb_gate"));
        check(gate >= 1 && gate < 64,
              "nodebudget: node certifications stop on the effort account ("
              + result(out, "nb_gate") + " certified)");
        check(num(result(out, "nb_budget")) >= 1,
              "nodebudget: later submissions refused for lack of budget ("
              + result(out, "nb_budget") + ")");
        check(result(out, "nb_other") == "0", "nodebudget: no other verdicts");
        check(result(out, "nb_fr1") == "fail",
              "nodebudget: follower_response refused once the account is spent");
      }
    else if (which == "flooddet")
      {
        const double q = num(result(out, "fd_queued"));
        std::smatch dm;
        const bool has_drop = std::regex_search(
          out, dm, std::regex(R"(uh-flooddet: ([0-9]+) queued point\(s\) dropped)"));
        const double certified = has_drop ? q - num(dm[1].str()) : q;
        check(q >= 1000, "flooddet: points queued (" + result(out, "fd_queued") + ")");
        check(certified <= 64, "flooddet: at most 64 certifications per call ("
              + std::to_string(certified) + " of " + result(out, "fd_queued") + ")");
        std::smatch tm;
        const bool has_row = std::regex_search(
          out, tm, std::regex(R"(\n  [ *] uh-flooddet +\S+ +([0-9.]+)\n)"));
        check(has_row && num(tm[1].str()) < 1.0,
              "flooddet: bounded time (" + (has_row ? tm[1].str() : std::string("?")) + " s)");
      }
    else if (which == "flood")
      {
        check(result(out, "good") == "Queued", "flood: good point queued");
        check(result(out, "bad_queued") == "400", "flood: 400 bad points queued");
        // the rows' time column includes the certification
        auto row_secs = [&out](const std::string& name) {
          std::smatch m;
          const std::regex re("\n  [ *] " + name + R"( +\S+ +([0-9.]+)\n)");
          return std::regex_search(out, m, re) ? num(m[1].str()) : 1e9;
        };
        const double tg = row_secs("uh-flood-good"), tb = row_secs("uh-flood-bad");
        // load-robust: the number of points NOT certified (a repair LP is a
        // few ms here, so the 0.05 s cap leaves most of the 400 untouched)
        std::smatch dm;
        const bool has_drop = std::regex_search(
          out, dm, std::regex(R"(uh-flood-bad: ([0-9]+) queued point\(s\) dropped)"));
        check(has_drop && num(dm[1].str()) >= 200,
              "flood: certification stopped at the cap (dropped "
              + (has_drop ? dm[1].str() : std::string("none")) + " of 400)");
        check(out.find("uh-flood-good: ") == std::string::npos
                || out.find("uh-flood-good: ") == out.find("uh-flood-good: source"),
              "flood: the good call stopped at its first acceptance (nothing dropped)");
        check(tg < 2.0 + 0.5 && tb < 1.0,
              "flood: certification bounded by the cap (" + std::to_string(tg)
              + " s, " + std::to_string(tb) + " s for 400 points each)");
        const std::vector<std::string> rows = table_rows(out);
        check(index_of(rows, "*uh-flood-good") >= 0,
              "flood: the best ACCEPTED point is the injected one");
        // (-V prints HiGHS's raw tree table, Src in the first column)
        check(std::regex_search(out, std::regex(R"(\n  M +[0-9]+s )"))
                || std::regex_search(out, std::regex(R"(\n M +[0-9]+ )")),
              "flood: ... and the incumbent (letter M)");
      }
    else if (which == "nodepub")
      {
        const double c3 = num(result(out, "calls0")), c6 = num(result(out, "calls1"));
        check(c3 >= 2 && c6 >= 1, "nodepub: both fire on user-owned publication ("
              + result(out, "calls0") + ", " + result(out, "calls1") + ")");
        check(std::fabs(c3 - 2.0 * c6) <= 1.0,
              "nodepub: node_freq 6 fires half as often as node_freq 3");
        check(out.find("PADM (nodes)") == std::string::npos,
              "nodepub: no built-in engine ran");
      }
    else if (which == "nodeindep")
      {
        const std::size_t off = out.find("disabling node heuristics");
        check(off != std::string::npos,
              "nodeindep: the built-in node heuristics latched off");
        check(off != std::string::npos
                && out.find("UHCALL", off) != std::string::npos,
              "nodeindep: the user heuristic keeps running after the latch");
      }
    else if (which == "invalid")
      {
        for (const char* k : {"short_kkt", "nan_kkt", "short_primal",
                              "inf_primal", "short_leader"})
          check(result(out, k) == "Invalid",
                std::string("invalid: ") + k + " -> kInvalid (" + result(out, k) + ")");
        check(result(out, "fr_short") == "unavailable",
              "invalid: follower_response refuses a malformed leader");
        check(result(out, "reason").find("submit_leader") != std::string::npos,
              "invalid: last_reason names the call");
      }
    else if (which == "portfolio")
      {
        const std::string ref = beers_test::run_capture(
          "\"" + binary + "\" -i \"" + inst + "\" -t 60 2>&1");
        const std::vector<std::string> a = normalized(ref, true);
        const std::vector<std::string> b = normalized(out, true);
        std::size_t k = 0;
        while (k < a.size() && k < b.size() && a[k] == b[k]) ++k;
        const bool same = a == b;
        check(same, "portfolio: built-in log unchanged by two no-op registrations"
              + (same ? std::string()
                      : " (first difference at line " + std::to_string(k)
                        + ":\n  ref: " + (k < a.size() ? a[k] : "<eof>")
                        + "\n  new: " + (k < b.size() ? b[k] : "<eof>") + ")"));
        check(status == "Optimal", "portfolio: solve status Optimal");
        const std::vector<std::string> rows = table_rows(out);
        check(index_of(rows, "uh-noop-first") == 0,
              "portfolio: kFirst row opens the table");
      }
    if (beers_test::failures)
      std::fprintf(stderr, "---- child output ----\n%s\n", out.c_str());
    return beers_test::failures ? 1 : 0;
  }
}  // namespace

int
main(int argc, char** argv)
{
  if (argc >= 4 && std::string(argv[1]) == "child")
    return child(argv[2], argv[3]);
  if (argc < 3)
    {
      std::fprintf(stderr,
                   "usage: %s <case> <instance> [beers binary]\n",
                   argv[0]);
      return 2;
    }
  return parent(argv[0], argv[1], argv[2], argc > 3 ? argv[3] : "");
}
