// -----------------------------------------------------------------------------
/// @file
/// @brief  KktHeuristics bodies for reporting: the strategy-cut diagnostic,
///         improvement attribution, display names, and the heuristics table
///         and summary (see kkt_heuristics.h).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------


#include <beers/core/kkt_heuristics.h>

#include <beers/data/aux_lp.h>
#include <beers/util/log_layout.hpp>

// kSolutionSource* -- the lane letters an injected candidate reports with.
#include "mip/HighsMipSolverData.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <atomic>
#include <future>
#include <iomanip>
#include <limits>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

#include <beers/util/env_flag.hpp>
#include <beers/data/instance_data.h>
#include <beers/data/model_ops.h>
#include <beers/core/bilevel_greedy.h>
#include <beers/core/bilevel_rounding.h>
#include <beers/core/strategy_cuts.h>
#include <beers/padm/padm_reformulation.h>
#include <beers/padm/padm_heuristic.h>
#include "beers/util/det_effort.hpp"
#include "beers/mip/root_primal.hpp"

namespace beers
{
  namespace core
  {
      void
      KktHeuristics::stratcut_diag(const char* where, const HighsCallbackOutput* data_out)
      {
        if (!::beers::util::beers_env_on("BEERS_STRATCUT_DIAG", false))
          return;
        if (Dimension(data_out->mip_solution.size()) < v_.data.num_primal_vars)
          return;
        if (std::string(where) == "node" && heur_.sc_diag_nodes_ >= 20)
          return;
        bool structured = false;
        const Real viol = strategy_cuts::family_cut_violation(
          v_.model, v_.data, data_out->mip_solution, structured);
        if (!structured)
          {
            if (heur_.sc_diag_nodes_ == 0)
              std::cout << "[stratcut-diag] family not present on this "
                           "instance\n";
            heur_.sc_diag_nodes_ = 21;   // suppress further prints
            return;
          }
        std::cout << "[stratcut-diag] " << where
                  << " LP obj=" << data_out->objective_function_value
                  << " family-cut violation=" << viol
                  << (viol > Real(1e-6) ? "  (UNDER-SEPARATED)"
                                        : "  (at closure)") << "\n";
        if (std::string(where) == "node") ++heur_.sc_diag_nodes_;
      }

      bool
      KktHeuristics::attr_on()
      {
        static const bool v =
          ::beers::util::beers_env_on("BEERS_HEUR_ATTR", false)
          || ::beers::util::beers_env_on("BEERS_HEUR_INJECT_DEBUG",
                                                false);
        return v;
      }

      void
      KktHeuristics::emit_attribution(const char* phase, Real entry_bound, size_t from) const
      {
        if (!attr_on())
          return;
        const auto num = [](Real v) {
          std::ostringstream os;
          if (!(std::fabs(v) < Real(1e30)))
            os << "inf";
          else
            os << std::setprecision(10) << double(v);
          return os.str();
        };
        Real best_before = std::fabs(entry_bound) < Real(1e30)
          ? entry_bound : Real(1e300);
        const Real entry = best_before;
        for (size_t i = from; i < heur_.results.heur_results_.size(); ++i)
          {
            const auto& h = heur_.results.heur_results_[i];
            const Real obj = h.has_obj ? h.obj : Real(1e300);
            const char* verdict = "NONE";
            if (h.has_obj)
              {
                if (!(std::fabs(entry) < Real(1e30))) verdict = "CREATED";
                else if (obj < entry)                 verdict = "IMPROVED";
                else                                  verdict = "DOMINATED";
              }
            const Real d_entry = (h.has_obj && std::fabs(entry) < Real(1e30))
              ? entry - obj : Real(1e300);
            const Real d_best =
              (h.has_obj && std::fabs(best_before) < Real(1e30))
              ? best_before - obj : Real(1e300);
            std::cerr << "[heur-attr] phase=" << phase
                      << " engine=" << h.name
                      << " secs=" << std::setprecision(6) << double(h.secs)
                      << " found=" << (h.has_obj ? 1 : 0)
                      << " obj=" << num(obj)
                      << " verdict=" << verdict
                      << " entry=" << num(entry)
                      << " best_before=" << num(best_before)
                      << " d_entry=" << num(d_entry)
                      << " d_best=" << num(d_best)
                      << "\n";
            if (h.has_obj && obj < best_before)
              best_before = obj;
          }
      }

      // Row label for the log.  The INTERNAL tags (greedy-root, round-cand,
      // padm-alt, ...) stay exactly as they are -- env knobs, docs, the
      // attribution diagnostics and every benchmark script key on them -- but
      // what the tags name is the mechanism, so the table says that instead:
      // the greedy lane COMPLETES a leader assignment into a bilevel-feasible
      // point, round-cand POLISHES such a point by decoding its sigma and
      // re-solving LP(sigma) (it is not a rounding of the LP relaxation; those
      // lanes were culled), and PADM is PADM.  The suffix names the pass.
      std::string
      KktHeuristics::display_heur_name(const std::string& tag)
      {
        auto suffix = [&](const char* base, const char* pass) {
          return std::string(base) + (pass[0] ? std::string(" (") + pass + ")"
                                              : std::string());
        };
        if (tag == "greedy-root")     return suffix("Completion", "");
        if (tag == "greedy-alt")      return suffix("Completion", "alt");
        if (tag == "greedy-sepa")     return suffix("Completion", "sepa");
        if (tag == "round-cand")      return suffix("Polish", "");
        if (tag == "round-cand-alt")  return suffix("Polish", "alt");
        if (tag == "round-node")      return suffix("Polish", "nodes");
        if (tag == "padm-root")       return suffix("PADM", "");
        if (tag == "padm-alt")        return suffix("PADM", "alt");
        if (tag == "padm-node")       return suffix("PADM", "nodes");
        if (tag == "padm-rescue")     return suffix("PADM", "rescue");
        if (tag == "padm-dual-first")  return suffix("PADM", "dual seed");
        if (tag == "padm-scale-aware") return suffix("PADM", "penalty");
        // DVS, like PADM: "Dual vertex search (fallback)" is 29 characters
        // against the table's 17-wide name column and pushed its figures
        // out of line (the W source letter's legend spells it out).
        //
        // The suffix names WHAT THE WALK IS SEEDED FROM, not where in the
        // chain it sits.  "lane" and "fallback" named the call site, which
        // said nothing about the mechanism and was actively wrong for the
        // fallback: its early call point (on with bilevel_dvs_no_point, by
        // default) fires inside the lane, AHEAD of PADM, so a
        // position-based name would have read "end of root" for a run that
        // is not at the end of root.  On the 434-instance rpv2-300 run all
        // 14 fallback calls came from that early path and the kRootDone one
        // fired zero times.  The seed, by contrast, is the real mechanical
        // difference between the three and never moves.
        if (tag == "dvs-seeded")             return suffix("DVS", "seeded");
        if (tag == "dvs-lane")               return suffix("DVS", "lane");
        if (tag == "dvs-rootlp")        return suffix("DVS", "root LP");
        if (tag == "dvs-nopoint")    return suffix("DVS", "no point");
        // the same runs from the leader-lifted root point
        if (tag == "greedy-lift")       return suffix("Completion", "lift");
        if (tag == "dvs-rootlp-lift")   return suffix("DVS", "lifted LP");
        if (tag == "dvs-nopoint-lift")  return suffix("DVS", "lift, no pt");
        if (tag == "padm-lift")         return suffix("PADM", "lift");
        return tag;  // anything new shows its tag rather than vanishing
      }

      // Which solution source a candidate's tag belongs to.  Mirrors
      // display_heur_name: the tags are the interface, the lanes are what the
      // log reports.  An unmapped tag keeps the generic user-solution source
      // rather than borrowing a letter that means something else.
      int
      KktHeuristics::source_for_tag(const std::string& tag)
      {
        if (tag.rfind("[greedy", 0) == 0 || tag.rfind("greedy", 0) == 0)
          return kSolutionSourceBilevelCompletion;
        if (tag.rfind("[round", 0) == 0 || tag.rfind("round", 0) == 0)
          return kSolutionSourceBilevelPolish;
        if (tag.rfind("[padm", 0) == 0 || tag.rfind("padm", 0) == 0)
          return kSolutionSourceBilevelPadm;
        if (tag.rfind("[dvs", 0) == 0 || tag.rfind("dvs", 0) == 0)
          return kSolutionSourceBilevelVertex;
        return kSolutionSourceUserSolution;
      }

      void
      KktHeuristics::print_heuristics_table()
      {
        if (heur_.results.heur_results_.empty())
          return;
        const std::ios_base::fmtflags f = std::cout.flags();
        const std::streamsize p = std::cout.precision();
        // A row of the Root block whose value is a small table (shape:
        // beers/util/log_layout.hpp): the label sits in the block's label
        // column, the per-heuristic rows one level deeper, and the injection
        // marker takes the two columns before them -- it belongs to the row it
        // marks, and as a trailing "used" column it was a header-width of
        // mostly-empty space.
        namespace lg = ::beers::util;
        std::cout << lg::log_row(
          "Heuristics",
          lg::log_dim(std::string(7, ' ') + "objective   time(s)"));
        // Ten significant digits for the objective, not four decimals: the
        // value printed here is the one a reader (or a log parser) matches
        // against the final primal in the report, which carries full
        // precision.  At four decimals a root incumbent that IS the reported
        // optimum reads as different from it -- 2155.7370 vs 2155.73700787 --
        // and ownership of the primal becomes unprovable from the log.
        auto num = [](double v, int prec, bool fixed) {
          std::ostringstream os;
          if (fixed) os << std::fixed;
          os << std::setprecision(prec) << v;
          return os.str();
        };
        // The star marks the candidate the manager actually INJECTED (the
        // one the B&B received as first incumbent), not the lowest
        // objective: an uninjectable fractional candidate can carry a
        // relaxation-grade objective no feasible point beats.
        for (const auto& h : heur_.results.heur_results_)
          {
            const bool injected = h.name == heur_.results.injected_heur_;
            std::cout << "  " << (injected ? lg::log_accent("*")
                                           : std::string(" "))
                      << " " << std::left << std::setw(17)
                      << display_heur_name(h.name) << std::right
                      << std::setw(16)
                      << (h.has_obj ? num(h.obj, 10, false) : std::string("--"))
                      << std::setw(10) << num(h.secs, 4, true) << "\n";
          }
        std::cout.flags(f);
        std::cout.precision(p);
      }

      void
      KktHeuristics::print_heuristics_report(
        const MipHeuristicReport& mip) const
      {
        if (!::beers::util::beers_verbose()) return;
        using Tally = MipHeuristicTally;
        // The bilevel rows first, in the order they first ran; their letter
        // follows from the row tag, the account each engine charged comes
        // with its tally.
        std::vector<Tally> rows;
        {
          HeuristicResults& r = heur_.results;
          std::lock_guard<std::mutex> lk(r.heur_progress_mutex_);
          for (const Tally& t : r.tallies_)
            {
              Tally d = t;
              d.name = display_heur_name(t.name);
              char letter = 0;
              for (const UserHeuristicState::UserHeuristic& u :
                     heur_.user.heuristics)
                if (t.name.rfind(u.name, 0) == 0)
                  letter = u.letter;
              if (!letter)
                switch (source_for_tag(t.name))
                  {
                    case kSolutionSourceBilevelCompletion: letter = 'G'; break;
                    case kSolutionSourceBilevelPolish:     letter = 'O'; break;
                    case kSolutionSourceBilevelPadm:       letter = 'A'; break;
                    case kSolutionSourceBilevelVertex:     letter = 'W'; break;
                    default: break;
                  }
              d.source = letter;
              rows.push_back(std::move(d));
            }
        }
        for (const Tally& t : mip.rows)
          rows.push_back(t);
        if (rows.empty()) return;

        // Final-incumbent credit, an approximation: the first row of the
        // final incumbent's letter whose best accepted point has the final
        // objective (relative 1e-6).  No such row: nobody.
        int credit = -1;
        if (mip.final_source)
          for (int k = 0; k < int(rows.size()); ++k)
            if (rows[k].source == mip.final_source && rows[k].accepted > 0
                && std::fabs(rows[k].best_accepted - mip.final_objective)
                     <= 1e-6 * std::max(1.0, std::fabs(mip.final_objective)))
              {
                credit = k;
                break;
              }

        namespace lg = ::beers::util;
        // The effort column is what each engine charges: effort seconds
        // under BEERS_DETERMINISTIC, its budget's wall seconds otherwise.
        const char* unit = det_effort() ? "effort-s" : "budget-s";
        long long runs = 0;
        double effort = 0.0, wall = 0.0;
        for (const Tally& t : rows)
          {
            if (!t.points_measured) continue;   // stock: invocations
            runs += t.calls;
            if (t.books_effort) effort += t.effort;
            wall += t.wall;
          }
        std::ostringstream head;
        head << std::fixed << std::setprecision(3) << runs << " runs, "
             << effort << " " << unit << " booked, " << wall << " s wall"
             << " (stock HiGHS heuristics not counted)";
        std::cout << lg::log_row("Heuristics", head.str());
        {
          std::ostringstream w;
          w << std::fixed << std::setprecision(3) << "W " << mip.work_end
            << " effort-s at the end";
          if (mip.work_root >= 0.0)
            w << ", " << mip.work_root << " at the end of the root";
          std::cout << lg::log_row_cont(w.str());
        }
        // Columns: runs, runs with a point in hand at their start, runs that
        // found a point, runs with an accepted point, what was charged, wall,
        // the stop reasons (own, pool, cap, clamp, probe, deadline, skipped),
        // the account charged.  "-": not measured for that engine.
        std::ostringstream hdr;
        hdr << "    " << std::left << std::setw(20) << "" << std::right
            << std::setw(6) << "calls" << std::setw(5) << "pt0"
            << std::setw(6) << "found" << std::setw(5) << "acc"
            << std::setw(10) << unit << std::setw(9) << "wall-s"
            << "  own/pool/cap/clamp/probe/deadline/skipped  charges\n";
        std::cout << hdr.str();
        static const char* const kAccount[] = {"none", "root pool",
                                               "node pool", "own"};
        for (int k = 0; k < int(rows.size()); ++k)
          {
            const Tally& t = rows[k];
            std::ostringstream os;
            std::string nm = t.name;
            if (nm.size() > 19) nm = nm.substr(0, 19);
            os << "    " << std::left << std::setw(20) << nm << std::right
               << std::setw(6) << t.calls;
            if (t.points_measured)
              os << std::setw(5) << t.with_point << std::setw(6) << t.points
                 << std::setw(5) << t.accepted;
            else
              os << std::setw(5) << "-" << std::setw(6) << "-"
                 << std::setw(5) << "-";
            if (t.books_effort || t.effort > 0.0)
              os << std::setw(10) << std::fixed << std::setprecision(3)
                 << t.effort;
            else
              os << std::setw(10) << "-";
            os << std::setw(9) << std::fixed << std::setprecision(3)
               << t.wall << "  ";
            for (int s = 0; s < Tally::kStopCount; ++s)
              os << (s ? "/" : "") << t.stops[s];
            os << "  " << kAccount[t.account];
            if (!t.points_measured)
              os << " (calls are invocations; books no effort)";
            else if (!t.books_effort)
              os << (t.effort > 0.0 ? " (LP work, not booked)"
                                    : " (books no effort)");
            if (t.lp_iterations >= 0)
              os << ", " << t.lp_iterations << " LP it.";
            if (k == credit) os << "  final incumbent";
            std::cout << os.str() << "\n";
          }
        {
          std::ostringstream os;
          os << "final incumbent (by letter and objective) ";
          if (mip.final_source)
            os << mip.final_source << ": "
               << (credit >= 0 ? rows[credit].name
                               : std::string("no heuristic row matches"));
          else
            os << "none";
          std::cout << lg::log_row_cont(os.str());
        }
        if (!mip.incumbents_by_source.empty())
          {
            std::ostringstream os;
            os << "incumbents by source";
            for (const auto& e : mip.incumbents_by_source)
              os << " " << e.first << " " << e.second;
            std::cout << lg::log_row_cont(os.str());
          }
        // The rows that charge a pool add up to what the pool was charged,
        // in the same units in both modes.
        {
          double root_rows = 0.0, node_rows = 0.0;
          for (const Tally& t : rows)
            if (t.account == Tally::kRootPool) root_rows += t.effort;
            else if (t.account == Tally::kNodePool) node_rows += t.effort;
          std::ostringstream os;
          os << std::setprecision(10) << "pools charged: root "
             << double(heur_.budget.heur_charged_total_) << " (rows "
             << root_rows << "), node " << double(heur_.padm.padm_node_.secs)
             << " (rows " << node_rows << ")";
          std::cout << lg::log_row_cont(os.str());
        }
      }

  } // namespace core
} // namespace beers
