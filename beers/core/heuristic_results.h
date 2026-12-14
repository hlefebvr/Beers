// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicResults: the root heuristics table -- one row per engine
///         run, the engines running now for the terminal's live row, and the
///         row of the candidate that was injected.  One member of
///         HeuristicManager (`results`).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_HEURISTIC_RESULTS_H
#define BEERS_HEURISTIC_RESULTS_H 1

#include <algorithm>
#include <iomanip>
#include <mutex>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace beers { namespace core {
  struct HeuristicResults
  {
      using Real = double;

      // One aggregated root-heuristics table instead of per-heuristic spew.
      struct HeurResult
      {
        std::string name;
        bool   has_obj;   // heuristic produced a bilevel point
        Real   obj;
        Real   secs;
      };
      std::vector<HeurResult> heur_results_;

      // Live view of the root pass, for the terminal's Heuristics row
      // (util::LiveRow): which engines are running now, and the rows in so
      // far.  The engines run on their own lanes and the row is drawn on
      // another thread, so everything here is taken under the lock --
      // record_heur_result() is the only way into heur_results_.
      std::mutex heur_progress_mutex_;
      std::vector<std::string> heur_running_;   // display names, one per run
      void record_heur_result(HeurResult r)
      {
        std::lock_guard<std::mutex> lk(heur_progress_mutex_);
        heur_results_.push_back(std::move(r));
      }
      void clear_heur_results()
      {
        std::lock_guard<std::mutex> lk(heur_progress_mutex_);
        heur_results_.clear();
      }
      void heur_begin(const std::string& name)
      {
        std::lock_guard<std::mutex> lk(heur_progress_mutex_);
        heur_running_.push_back(name);
      }
      void heur_end(const std::string& name)
      {
        std::lock_guard<std::mutex> lk(heur_progress_mutex_);
        for (auto it = heur_running_.begin(); it != heur_running_.end(); ++it)
          if (*it == name) { heur_running_.erase(it); break; }
      }
      // "PADM running · 2 done, best -0.1174136655"
      std::string heur_progress_text()
      {
        std::lock_guard<std::mutex> lk(heur_progress_mutex_);
        std::vector<std::string> names;
        for (const std::string& n : heur_running_)
          if (std::find(names.begin(), names.end(), n) == names.end())
            names.push_back(n);
        std::string out;
        for (size_t k = 0; k < names.size(); ++k)
          out += (k ? ", " : "") + names[k];
        if (!out.empty()) out += " running";
        if (!heur_results_.empty())
          {
            bool have = false;
            Real best = Real(0);
            for (const HeurResult& h : heur_results_)
              if (h.has_obj && (!have || h.obj < best))
                { best = h.obj; have = true; }   // the KKT MIP minimises
            std::ostringstream os;
            os << (out.empty() ? "" : " \u00b7 ") << heur_results_.size()
               << " done";
            if (have) os << ", best " << std::setprecision(10) << best;
            out += os.str();
          }
        return out;
      }
      // Marks one engine run as live for the row above, for its scope.
      struct HeurRunning
      {
        HeuristicResults& m; std::string name;
        HeurRunning(HeuristicResults& m_, std::string n)
          : m(m_), name(std::move(n)) { m.heur_begin(name); }
        ~HeurRunning() { m.heur_end(name); }
      };

      // Table row name of the candidate inject_best actually injected
      // (empty: nothing injected).  Drives the report table's "used" star.
      std::string injected_heur_;
  };

}}  // namespace beers::core

#endif  // BEERS_HEURISTIC_RESULTS_H
