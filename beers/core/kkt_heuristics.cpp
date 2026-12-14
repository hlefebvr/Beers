// -----------------------------------------------------------------------------
/// @file
/// @brief  Bodies for KktHeuristics and RootHeuristicPass (see
///         kkt_heuristics.h) plus the two
///         KktReformulation forwarders that construct it -- the
///         HeurHookAdapter::runHeuristics override and print_heuristics_summary.
///         The .cpp includes the complete KktReformulation, so these bodies see
///         the owner's members directly (the fat-reference style); the header
///         only forward-declares nothing (it includes the owner) and carries
///         the declarations and their contract comments.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <beers/core/kkt_heuristics.h>

#include <beers/data/aux_lp.h>
#include <beers/data/log_layout.hpp>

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

#include <beers/data/env_flag.hpp>
#include <beers/data/instance_data.h>
#include <beers/data/model_ops.h>
#include <beers/core/bilevel_greedy.h>
#include <beers/core/bilevel_rounding.h>
#include <beers/padm/padm_reformulation.h>
#include <beers/padm/padm_heuristic.h>
#include "beers/core/det_effort.hpp"
#include "beers/core/root_primal.hpp"

namespace beers
{
  namespace core
  {
      std::vector<KktHeuristics::Index>
      KktHeuristics::certified_integer_primal_cols() const
      {
        std::vector<Index> cols;
        const HighsLp& lp = r_.model_.getLp();
        for (Index j = 0; j < Index(lp.integrality_.size()) &&
                          j < r_.data_.num_primal_vars; ++j)
          if (lp.integrality_[j] != HighsVarType::kContinuous)
            cols.push_back(j);
        return cols;
      }

      void
      KktHeuristics::apply_padm_integrality(PadmProblem& p) const
      {
        const std::vector<Index> cols = certified_integer_primal_cols();
        if (!cols.empty())
          p.impose_integrality(cols);
      }

      void
      KktHeuristics::padm_dual_bound_snapshot(RealVector& lb,
                                              RealVector& ub) const
      {
        const Index n_duals = r_.data_.num_ll_duals();
        lb.assign(n_duals, Real(0));
        ub.assign(n_duals, Real(0));
        for (Index k = 0; k < n_duals; ++k)
          {
            const Index col = r_.first_dual_var_idx_ + k;
            lb[k] = eff_lb(col);
            ub[k] = eff_ub(col);
          }
      }

      void
      KktHeuristics::padm_primal_bound_snapshot(RealVector& lb,
                                                RealVector& ub) const
      {
        lb.clear();
        ub.clear();
        if (r_.heur_.eff_lb_.empty()) return;
        const Index n = r_.data_.num_primal_vars;
        lb.assign(r_.heur_.eff_lb_.begin(), r_.heur_.eff_lb_.begin() + n);
        ub.assign(r_.heur_.eff_ub_.begin(), r_.heur_.eff_ub_.begin() + n);
      }

      KktHeuristics::Real
      KktHeuristics::eff_lb(Index col) const
      {
        return r_.heur_.eff_lb_.empty()
                 ? ::beers::util::hgs_lb(r_.model_, col)
                 : r_.heur_.eff_lb_[col];
      }

      KktHeuristics::Real
      KktHeuristics::eff_ub(Index col) const
      {
        return r_.heur_.eff_ub_.empty()
                 ? ::beers::util::hgs_ub(r_.model_, col)
                 : r_.heur_.eff_ub_[col];
      }

      // ---- the leader-lifted root point ------------------------------------
      // Twins: a leader primal column x and a follower primal column y whose
      // KKT columns are identical (the same rows with bitwise the same
      // coefficients, at least one row), with the same leader cost and
      // integrality, and follower cost 0 on y.  The roles come from the
      // instance layout (leader columns first), never from names.
      //
      // Validity.  Because the two columns are identical, every row of the
      // KKT model reads x and y only through a * (x + y), and the objective
      // only through c * (x + y).  Moving t from y to x therefore leaves
      // every row activity and the objective value unchanged, and t is
      // clipped so that x stays inside its effective upper bound and y
      // inside its effective lower bound.  So the lifted point satisfies
      // every KKT row and the effective box with the root point's
      // objective: it is feasible and optimal for the KKT LP relaxation
      // over the effective box whenever the root point is.  That is not
      // the root LP itself: the root LP's own column bounds (root
      // propagation and probing, pins) can be tighter than the effective
      // box, and the rows the MIP adds at the root are not KKT rows, so
      // either may cut the lifted point off, as the rows cut off the
      // SD-free alternate seed.  It is only a seed: every candidate a
      // heuristic builds from it goes through the MIP's own acceptance.
      //
      // Why move toward the leader: the follower re-optimises its own
      // columns at a fixed leader, so the value a follower twin carries in
      // the root point is not the leader's to keep.  Held by the leader
      // twin, the same value is a leader decision the follower has to
      // respond to.
      // Twin classes among `free_followers` (cost-free follower columns) and
      // the leader columns, into r_.heur_.twin_leaders_ / twin_followers_.
      // A column's key is an order-independent hash of its entries, its
      // cost and its integrality, computed without allocation.  The
      // follower keys go into one sorted array; a sorted copy of a column
      // is built only for a leader column whose key matches a follower key
      // (and for those followers), and the twin test compares the copies
      // exactly.
      void
      KktHeuristics::detect_twins(const std::vector<Index>& free_followers)
      {
        HeuristicManager& m = r_.heur_;
        const HighsLp& lp = r_.model_.getLp();
        const Index n_ul = r_.data_.ul_num_primal_vars;
        HighsSparseMatrix colwise;
        const HighsSparseMatrix* a = &lp.a_matrix_;
        if (!a->isColwise())
          {
            colwise = lp.a_matrix_;
            colwise.ensureColwise();
            a = &colwise;
          }
        auto vartype = [&](Index j) {
          return lp.integrality_.empty() ? HighsVarType::kContinuous
                                         : lp.integrality_[j];
        };
        auto mix = [](std::uint64_t h) {
          h ^= h >> 33;
          h *= 0xff51afd7ed558ccdULL;
          h ^= h >> 33;
          h *= 0xc4ceb9fe1a85ec53ULL;
          h ^= h >> 33;
          return h;
        };
        auto bits = [](double d) {
          std::uint64_t u;
          std::memcpy(&u, &d, sizeof u);
          return u;
        };
        auto key = [&](Index j) {
          std::uint64_t h = 0;
          for (HighsInt k = a->start_[j]; k < a->start_[j + 1]; ++k)
            h += mix(mix(std::uint64_t(a->index_[k])) ^ bits(a->value_[k]));
          h ^= mix(bits(lp.col_cost_[j]) + 0x9e3779b97f4a7c15ULL);
          h ^= mix(std::uint64_t(int(vartype(j))) + 0x632be59bd9b4e019ULL);
          return h;
        };
        using Column = std::vector<std::pair<HighsInt, double>>;
        auto column = [&](Index j) {
          Column c;
          for (HighsInt k = a->start_[j]; k < a->start_[j + 1]; ++k)
            c.emplace_back(a->index_[k], a->value_[k]);
          std::sort(c.begin(), c.end());
          return c;
        };
        auto same = [&](Index i, Index j) {
          return lp.col_cost_[i] == lp.col_cost_[j]
            && vartype(i) == vartype(j);
        };
        // the cost-free follower columns by key, in one sorted array
        std::vector<std::pair<std::uint64_t, Index>> fkeys;
        for (const Index j : free_followers)
          if (a->start_[j + 1] > a->start_[j])
            fkeys.emplace_back(key(j), j);
        if (fkeys.empty())
          return;
        std::sort(fkeys.begin(), fkeys.end());
        struct TwinClass
        {
          Column col;
          Index rep;
          std::vector<int> leaders, followers;
        };
        std::vector<TwinClass> classes;
        std::unordered_map<std::uint64_t, std::vector<std::size_t>> class_of;
        for (Index j = 0; j < n_ul; ++j)
          {
            if (a->start_[j + 1] == a->start_[j]) continue;
            const std::uint64_t h = key(j);
            auto lo = std::lower_bound(
              fkeys.begin(), fkeys.end(),
              std::make_pair(h, std::numeric_limits<Index>::min()));
            if (lo == fkeys.end() || lo->first != h) continue;
            Column c = column(j);
            bool joined = false;
            for (const std::size_t k : class_of[h])
              if (classes[k].col == c && same(classes[k].rep, j))
                {
                  classes[k].leaders.push_back(int(j));
                  joined = true;
                  break;
                }
            if (joined) continue;
            TwinClass tc;
            for (auto it = lo; it != fkeys.end() && it->first == h; ++it)
              if (same(it->second, j) && column(it->second) == c)
                tc.followers.push_back(int(it->second));
            if (tc.followers.empty()) continue;
            tc.col = std::move(c);
            tc.rep = j;
            tc.leaders.push_back(int(j));
            class_of[h].push_back(classes.size());
            classes.push_back(std::move(tc));
          }
        for (TwinClass& tc : classes)
          if (!tc.leaders.empty())
            {
              m.twin_leaders_.push_back(std::move(tc.leaders));
              m.twin_followers_.push_back(std::move(tc.followers));
            }
      }

      bool
      KktHeuristics::leader_lift(const RealVector& point, RealVector& lifted)
      {
        HeuristicManager& m = r_.heur_;
        if (!m.leader_twins_found_)
          {
            m.leader_twins_found_ = true;
            const HighsLp& lp = r_.model_.getLp();
            const Index n_ul = r_.data_.ul_num_primal_vars;
            const Index n_pv = r_.data_.num_primal_vars;
            if (n_ul > 0
                && n_pv > n_ul && Index(lp.num_col_) >= n_pv)
              {
                RealVector fcost(n_pv, Real(0));
                for (Count p = 0; p < r_.data_.dl.num_nonzeros(); ++p)
                  if (r_.data_.dl.index(p) < n_pv)
                    fcost[r_.data_.dl.index(p)] = r_.data_.dl.value(p);
                // the follower side first: cost-free follower columns; with
                // none there is nothing to compare and nothing to build
                std::vector<Index> free_followers;
                for (Index j = n_ul; j < n_pv; ++j)
                  if (fcost[j] == Real(0))
                    free_followers.push_back(j);
                if (!free_followers.empty())
                  detect_twins(free_followers);
              }
            if (root_primal_config().log && !m.twin_leaders_.empty())
              {
                std::size_t nl = 0, nf = 0;
                for (std::size_t k = 0; k < m.twin_leaders_.size(); ++k)
                  {
                    nl += m.twin_leaders_[k].size();
                    nf += m.twin_followers_[k].size();
                  }
                std::fprintf(stderr, "[leader-lift] twins classes=%d "
                             "leader=%d follower=%d\n",
                             int(m.twin_leaders_.size()), int(nl), int(nf));
              }
          }
        if (m.twin_leaders_.empty()
            || Dimension(point.size()) != ::beers::util::hgs_num_vars(r_.model_))
          return false;
        double tol = 1e-6;
        r_.model_.getOptionValue("mip_feasibility_tolerance", tol);
        RealVector out(point);
        int moved = 0;
        for (std::size_t k = 0; k < m.twin_leaders_.size(); ++k)
          for (const int y : m.twin_followers_[k])
            {
              const Real ly = eff_lb(y);
              if (!std::isfinite(ly)) continue;
              for (const int x : m.twin_leaders_[k])
                {
                  if (!(out[y] - ly > Real(tol))) break;   // y is empty
                  const Real t = std::min(out[y] - ly, eff_ub(x) - out[x]);
                  if (!(t > Real(tol))) continue;
                  out[x] += t;
                  out[y] -= t;
                  ++moved;
                }
            }
        if (moved == 0)
          return false;
        if (root_primal_config().log)
          std::fprintf(stderr, "[leader-lift] moves=%d\n", moved);
        lifted.swap(out);
        return true;
      }

      void
      KktHeuristics::adopt_effective_bounds(const HighsCallbackOutput* data_out)
      {
        if (!r_.heur_.eff_lb_.empty()) return;   // once
        if (!data_out || !data_out->effective_col_lower ||
            !data_out->effective_col_upper)
          return;
        const HighsLp& lp = r_.model_.getLp();
        const std::vector<double>& pl = *data_out->effective_col_lower;
        const std::vector<double>& pu = *data_out->effective_col_upper;
        const Index n = Index(lp.num_col_);
        if (Index(pl.size()) != n || Index(pu.size()) != n) return;
        RealVector lb(lp.col_lower_), ub(lp.col_upper_);
        const Index n_pv = r_.data_.num_primal_vars;
        const Index d0 = r_.first_dual_var_idx_;
        const Index d1 = d0 + Index(r_.data_.num_ll_duals());
        Count primal = 0, dual = 0, other = 0, pins = 0;
        for (Index j = 0; j < n; ++j)
          {
            const Real nl = std::max(lb[j], Real(pl[j]));
            const Real nu = std::min(ub[j], Real(pu[j]));
            if (nl > nu) continue;   // never cross a box (numerical dust)
            if (!(nl > lb[j] || nu < ub[j])) continue;
            if (nl == nu && lb[j] < ub[j]) ++pins;
            if (j < n_pv) ++primal;
            else if (j >= d0 && j < d1) ++dual;
            else ++other;
            lb[j] = nl;
            ub[j] = nu;
          }
        r_.heur_.eff_lb_ = std::move(lb);
        r_.heur_.eff_ub_ = std::move(ub);
        const bool log =
          ::beers::util::beers_env_on("BEERS_PADM_DEBUG", false) ||
          ::beers::util::beers_verbose();
        if (log)
          std::cerr << "[padm-dbg] effective KKT bounds: " << primal
                    << " primal + " << dual << " dual + " << other
                    << " other column(s) tightened vs the KKT model (" << pins
                    << " of them pins)\n";
        // Every other heuristic LP takes the same effective box.  PADM reads
        // eff_lb_/eff_ub_ at build time (padm_*_bound_snapshot).  DVS and the
        // rounding polish are built lazily on a later call and pick it up
        // then (ensure_rounding / the DVS construction); an instance built
        // EARLIER is reset or re-pointed here.  Greedy exists since setup,
        // so its LPs are updated in place.
        if (r_.heur_.dvs_) r_.heur_.dvs_.reset();
        if (r_.heur_.rounding_ &&
            !r_.heur_.rounding_->set_column_bounds(&r_.heur_.eff_lb_,
                                                   &r_.heur_.eff_ub_))
          r_.heur_.rounding_.reset();
        if (r_.heur_.greedy_ && r_.heur_.greedy_->ok())
          {
            Index nl = 0, nf = 0;
            r_.heur_.greedy_->apply_column_bounds(r_.heur_.eff_lb_,
                                                  r_.heur_.eff_ub_,
                                                  r_.first_dual_var_idx_,
                                                  nl, nf);
            double gate_tol = 1e-6;
            r_.model_.getOptionValue("mip_feasibility_tolerance", gate_tol);
            r_.heur_.greedy_->set_gate_tolerance(Real(gate_tol));
            if (log)
              std::cerr << "[eff-bounds] greedy: " << nl << " leader + " << nf
                        << " follower column(s) tightened\n";
          }
        // NOT the follower_response service's greedy (user_greedy_): see
        // user_follower_response.
        if (log)
          std::cerr << "[eff-bounds] DVS and rounding polish: "
                    << (primal + dual + other)
                    << " column(s) tightened (PADM: " << primal
                    << " primal in the 1st block, " << dual
                    << " dual in the 2nd)\n";
      }

      void
      KktHeuristics::restrict_padm_duals(PadmProblem& p, const RealVector& lb,
                                         const RealVector& ub,
                                         std::size_t num_pinned)
      {
        const Count n = p.restrict_dual_columns(lb, ub);
        // stderr: the root heuristics build their PADM instances inside a
        // CoutSilencer, which would swallow a std::cout line here.
        if (n > 0 && ::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
          std::cerr << "[padm-dbg] adopted " << n << " of " << lb.size()
                    << " KKT dual column bound(s) in the 2nd block ("
                    << num_pinned
                    << " of them LL-presolve zero pins)\n";
      }

      void
      KktHeuristics::apply_padm_dual_bounds(PadmProblem& p) const
      {
        RealVector lb, ub;
        padm_dual_bound_snapshot(lb, ub);
        restrict_padm_duals(p, lb, ub, r_.ll_presolve_.pinned_dual_ids().size());
      }

      KktHeuristics::PadmBuildInputs
      KktHeuristics::padm_build_inputs() const
      {
        PadmBuildInputs in;
        in.int_cols = certified_integer_primal_cols();
        padm_dual_bound_snapshot(in.dual_lb, in.dual_ub);
        in.num_pinned = r_.ll_presolve_.pinned_dual_ids().size();
        padm_primal_bound_snapshot(in.primal_lb, in.primal_ub);
        return in;
      }

      std::unique_ptr<KktHeuristics::PadmProblem>
      KktHeuristics::build_padm_instance(IntValue threads,
                                         const PadmBuildInputs* in,
                                         bool quiet) const
      {
        std::unique_ptr<PadmProblem> p(
          new PadmProblem(r_.data_));
        // Output stays OFF regardless of -V.  -V is the HOST solve's
        // verbosity; PADM's two block LPs are internal machinery re-solved
        // once per ADM iteration, so forwarding it printed a full HiGHS
        // solve banner per iteration per block.  Measured: on
        // ctg-paper-defaults-R the single log for exp-1-500-5-5_50_50
        // reached 37 MB, 65205 copies of "Solving LP with useful basis so
        // presolve not used" -- `-V` runs averaged 64.8 MB/run against
        // 3.5 MB without it, 84% of the whole results archive.  PADM block
        // logging keeps its own dedicated opt-in, BEERS_PADM_SOLVER_LOG, which
        // build_models() applies after this call and so still wins -- unless
        // `quiet` (a run off the MIP thread, see set_quiet).
        p->configure_models(threads, false);
        // The LPs inside a block solve go to the solver the host's simplex
        // solver controls select, as the host's own LPs do.
        p->set_solver_controls(
          simplex_solver_controls(r_.feature_controls()));
        p->set_quiet(quiet);
        p->build_models();
        if (!in)
          {
            apply_padm_integrality(*p);
            apply_padm_dual_bounds(*p);
            RealVector plb, pub;
            padm_primal_bound_snapshot(plb, pub);
            if (!plb.empty()) p->restrict_primal_columns(plb, pub);
            return p;
          }
        if (!in->int_cols.empty())
          p->impose_integrality(in->int_cols);
        restrict_padm_duals(*p, in->dual_lb, in->dual_ub, in->num_pinned);
        if (!in->primal_lb.empty())
          p->restrict_primal_columns(in->primal_lb, in->primal_ub);
        return p;
      }

      void
      KktHeuristics::ensure_padm_problem()
      {
        if (r_.heur_.padm_problem_) return;
        // same thread count as the host solve: HiGHS has one global thread
        // scheduler and a mismatching LP solve breaks later ones
        r_.heur_.padm_problem_ = build_padm_instance(
          IntValue(r_.heur_.padm_opts_.threads), nullptr);
      }

      void
      KktHeuristics::run_heuristics(const MipHeuristicCallPoint call_point,
                     const HighsCallbackOutput* data_out,
                     HighsCallbackInput* data_in)
      {
        // ONE anchor per callback: every wall cap below reads
        // r_.heur_.wall_left(), which measures from here.  See note_callback_entry.
        r_.heur_.note_callback_entry(data_out);
        // Before any engine (and any PADM instance) is built on this call.
        adopt_effective_bounds(data_out);
        // User heuristics' reset hook, once per solve, before their first
        // run() (none registered: never entered).
        if (!r_.heur_.user_heuristics_.empty() && !r_.heur_.user_solve_started_)
          user_solve_start(data_out);
        switch (call_point)
          {
            case MipHeuristicCallPoint::kFirstRootLp:
              root_lp_heuristics(data_out, data_in);
              break;
            case MipHeuristicCallPoint::kRootSepaRound:
              sepa_round_heuristics(data_out, data_in);
              break;
            case MipHeuristicCallPoint::kRootDone:
              root_done_heuristics(data_out, data_in);
              break;
            case MipHeuristicCallPoint::kNode:
              node_heuristics(data_out, data_in);
              break;
          }
        // Last, after the call point's own heuristics: a callback takes one
        // injection, and theirs come first.
        if (call_point != MipHeuristicCallPoint::kFirstRootLp)
          continue_paced_padm(data_out, data_in);
      }

      bool
      KktHeuristics::seed_differs(const RealVector& a, const RealVector& b) const
      {
        if (a.size() != b.size())
          return true;
        Real tol = Real(1e-6);
        r_.model_.getOptionValue("mip_feasibility_tolerance", tol);
        for (size_t i = 0; i < a.size(); ++i)
          if (std::fabs(a[i] - b[i]) > tol)
            return true;
        return false;
      }

      void
      KktHeuristics::root_lp_heuristics(const HighsCallbackOutput* data_out,
                         HighsCallbackInput* data_in)
      {
        if (r_.heur_.heur_root_done_)
          return;
        r_.heur_.heur_root_seed_ = data_out->mip_solution;
        // Two latches, because "the portfolio has had its shot" and "the
        // portfolio completed" are different questions and the two consumers
        // ask different ones.
        //
        // heur_root_attempted_ is set BEFORE the pass and gates the cheap
        // per-round lane, whose gate reads `if (!attempted) return;` -- the
        // lane is waiting its TURN, so a portfolio that threw has still had
        // its turn.  Gating that lane on completion instead would silently
        // disable it for the whole solve whenever the pass throws: measured
        // on biella1_0_100 with an injected throw, 1 node -> 714, because
        // the lane is what produced the incumbent there.
        //
        // heur_root_done_ is set AFTER the pass and gates re-running the
        // portfolio.  The hook adapter now catches, so a throw no longer
        // unwinds the search; leaving this clear on a throw gives
        // root_done_heuristics exactly one more attempt, from the
        // cut-strengthened end-of-root vertex.  Bounded (both call points
        // fire at most once per root) and free on the success path.
        r_.heur_.heur_root_attempted_ = true;
        // With the built-in root heuristics off the pass holds only the user
        // heuristics; with none of those either there is nothing to run.
        if (r_.heur_.builtin_root_
            || r_.heur_.has_user(unsigned(HeuristicCallPoint::kRoot)))
          run_root_heuristic_pass(data_out, data_in);
        r_.heur_.heur_root_done_ = true;
      }

      void
      KktHeuristics::root_done_heuristics(const HighsCallbackOutput* data_out,
                           HighsCallbackInput* data_in)
      {
        root_done_portfolio(data_out, data_in);
      }

      void
      KktHeuristics::root_done_portfolio(const HighsCallbackOutput* data_out,
                          HighsCallbackInput* data_in)
      {
        if (!r_.heur_.heur_root_done_)
          {
            // defensive: kFirstRootLp did not fire (it publishes nothing
            // when the first root LP came back without a usable point)
            r_.heur_.heur_root_seed_ = data_out->mip_solution;
            r_.heur_.heur_root_attempted_ = true;   // before the pass, as above
            // The first pass, run late: a user heuristic of either root bit
            // takes part.
            const unsigned bits = HeuristicCallPoint::kRoot
                                  | HeuristicCallPoint::kRootDone;
            if (r_.heur_.builtin_root_ || r_.heur_.has_user(bits))
              run_root_heuristic_pass(data_out, data_in, bits);
            r_.heur_.heur_root_done_ = true;        // after the pass, as above
            if (r_.heur_.builtin_root_)
              dvs_nopoint(data_out, data_in, true);
            return;
          }
        if (std::fabs(data_out->mip_primal_bound) < Real(1e30))
          return;   // an incumbent exists: the tree improves it from here
        bool after_pass = false;
        if (seed_differs(data_out->mip_solution, r_.heur_.heur_root_seed_)
            && (r_.heur_.builtin_root_
                || r_.heur_.has_user(unsigned(HeuristicCallPoint::kRootDone))))
          {
            // a second pass from a different root point (the same point
            // would replay the first pass)
            r_.heur_.heur_root_seed_ = data_out->mip_solution;
            run_root_heuristic_pass(data_out, data_in,
                                    unsigned(HeuristicCallPoint::kRootDone));
            after_pass = true;
          }
        if (r_.heur_.builtin_root_)
          dvs_nopoint(data_out, data_in, after_pass);
      }

      double
      KktHeuristics::dvs_nopoint_cap() const
      {
        // 30 s keeps every measured hit (5.6-26 s at -t 300) and halves the
        // burn where the start LP alone costs 40-55 s (ex9/ex10)
        //
        // Sized from the NOMINAL -t (#27): bnb_time_limit used to be -t
        // minus the wall preparation time in every mode, so 0.1 of it moved
        // with machine load, and a fallback that runs to its cap
        // (mine-90-10_50_50: result=time-nofeas) stopped its last LP at a
        // load-dependent iteration under BEERS_DETERMINISTIC.  Deterministic
        // mode now keeps bnb_time_limit nominal anyway
        // (set_budget_after_preparation); nominal_time_limit makes this cap
        // the same in wall mode.  heur_budget still clamps the cap to the
        // effort and wall actually left.
        const double t = root_primal_config().dvs_nopoint_time;
        if (t >= 0.0)
          return t;
        return std::min(30.0,
          0.1 * double(r_.heur_.padm_opts_.nominal_time_limit));
      }

      // bilevel_dvs_no_point (default ON, feature_controls.h): the root is done (this call point is
      // only reached when the root LP is not infeasible), the whole root
      // portfolio ran -- both passes -- and there is still NO point: run the
      // root-LP DVS once more, seeded at the last root point the portfolio
      // saw, in feasibility mode with the large cap (dvs_nopoint_cap,
      // clamped to the effort and wall left), start presolve and dual-start
      // IPM.  Once per solve.
      void
      KktHeuristics::dvs_nopoint(const HighsCallbackOutput* data_out,
                                  HighsCallbackInput* data_in,
                                  bool after_pass)
      {
        if (!r_.heur_.features_.bilevel_dvs_no_point || r_.heur_.dvs_nopoint_done_)
          return;
        r_.heur_.dvs_nopoint_done_ = true;
        // data_out is the ENTRY snapshot: a portfolio pass run in this same
        // callback may have injected a point it does not show yet.
        if (std::fabs(data_out->mip_primal_bound) < Real(1e30)
            || (after_pass && r_.heur_.last_pass_found_))
          return;
        // the end-of-root bound is at least as tight as the first root
        // LP's (the fallback stops at it, to the solver's gap)
        if (std::fabs(data_out->mip_dual_bound) < Real(1e30))
          r_.heur_.root_dual_bound_ = data_out->mip_dual_bound;
        std::vector<HeurCandidate> cands;
        r_.heur_.clear_heur_results();
        // up to 30 s: the Heuristics row is live meanwhile on a terminal,
        // as in the root portfolio pass (stopped before the injection)
        ::beers::util::LiveRow live_row(
          "Heuristics", [this] { return r_.heur_.heur_progress_text(); });
        dvs_from_rootlp(cands, data_out, dvs_nopoint_cap(), true, true,
                   "dvs-nopoint");
        live_row.stop();
        if (r_.heur_.heur_results_.empty())
          return;
        inject_best(cands, data_in, data_out->mip_primal_bound);
        print_heuristics_table();
        data_in->user_printed_log = true;
      }

      unsigned long long
      KktHeuristics::vec_fingerprint(const RealVector& v)
      {
        unsigned long long h = 1469598103934665603ULL;
        for (const Real x : v)
          {
            unsigned long long bits = 0;
            static_assert(sizeof(bits) >= sizeof(double), "fp width");
            std::memcpy(&bits, &x, sizeof(double));
            for (int b = 0; b < 8; ++b)
              {
                h ^= (bits >> (8 * b)) & 0xffULL;
                h *= 1099511628211ULL;
              }
          }
        return h;
      }

      bool
      KktHeuristics::round2_diff_on()
      {
        static const bool v =
          ::beers::util::beers_env_on("BEERS_ROUND2_DIFF", false);
        return v;
      }

      void
      KktHeuristics::sepa_round_heuristics(const HighsCallbackOutput* data_out,
                            HighsCallbackInput* data_in)
      {
        if (!r_.heur_.heur_root_attempted_)
          return;   // the portfolio owns the first shot -- its TURN, not its
                    // success: a portfolio that threw has still had it
        // ONE candidate vector and ONE inject_best for the round: the
        // completion lane's point and the opt-in user entries' points
        // compete in the same best-first injection, so a user point can
        // neither overwrite nor disarm the lane's.
        std::vector<HeurCandidate> cands;
        // This lane APPENDS to heur_results_ (only the portfolio pass clears
        // it), so attribution has to start where the lane did.
        const size_t attr_from = r_.heur_.heur_results_.size();
        bool ran = false;
        if (r_.heur_.builtin_root_)
          ran = sepa_round_builtin(data_out, cands);
        if (!r_.heur_.user_heuristics_.empty())
          ran = sepa_round_user(data_out, data_in, cands) || ran;
        if (!ran)
          return;
        inject_best(cands, data_in, data_out->mip_primal_bound);
        emit_attribution("sepa", data_out->mip_primal_bound, attr_from);
        for (const HeurCandidate& c : cands)
          if (c.cert == HeurCandidate::Cert::kAccepted)
            {
              std::cout << "[heur-sepa] injected " << c.tag << " objective "
                        << c.obj << " during root separation\n";
              data_in->user_printed_log = true;
              break;
            }
      }

      bool
      KktHeuristics::sepa_round_builtin(const HighsCallbackOutput* data_out,
                                        std::vector<HeurCandidate>& cands)
      {
        // greedy is this lane's ONLY producer (round-relax, the other one,
        // was deleted), so rounding_enabled_ cannot keep it useful.  With
        // the second disjunct still in, the 103 coupling-gated instances
        // -- greedy off, rounding on by default -- passed this guard on
        // EVERY separation round and paid ensure_rounding(), an O(nnz)
        // decode_key, a sepa_round_sigmas_ insert and a root_dual_bound_
        // overwrite, to then inject_best over an empty vector.
        if (!r_.heur_.greedy_enabled_)
          return false;
        if (Dimension(data_out->mip_solution.size())
            != ::beers::util::hgs_num_vars(r_.model_))
          return false;   // no point published
        // Same sizing as the portfolio pass, via the one shared formula: this
        // lane used to re-grow the pool with the root-work multiplier of its
        // own, so by the late separation rounds it disagreed with the pass
        // about how big the budget was.  With the fraction-of-limit pool the
        // re-grow is a no-op, which is the point.
        r_.heur_.heur_pool_ = std::max(r_.heur_.heur_pool_, r_.heur_.heur_pool_size());
        if (r_.heur_.heur_pool_ > Real(0) && r_.heur_.heur_pool_left() <= Real(0))
          return false;
        ensure_rounding();
        const std::string key =
          r_.heur_.rounding_->decode_key(data_out->mip_solution);
        if (!r_.heur_.sepa_round_sigmas_.insert(key).second)
          return false;   // face already tried at an earlier round
        r_.heur_.root_dual_bound_ = data_out->mip_dual_bound;
        {
          CoutSilencer silence;
          if (r_.heur_.greedy_enabled_)
            {
              // fresh thread: aux solves must not run on the engine thread
              // (thread-local scheduler mismatch; see polish_candidate)
              auto gfut = std::async(std::launch::async,
                [this, data_out]
                { return greedy_compute_root(data_out); });
              bool gfound = false;
              try { gfound = gfut.get(); }
              catch (const std::exception&) { gfound = false; }
              cands.push_back(
                greedy_candidate(gfound, "[greedy-sepa]", "greedy-sepa"));
              // NOTE: this candidate carries producer == kGreedy and is NOT
              // polished -- see polish_candidate's header.  Anyone writing
              // "polish every kGreedy candidate" wires this lane by accident
              // and pays a 5 s cap PER SEPARATION ROUND; on biella1_0_100
              // that is 35 s against a 1.75 s solve.
            }
        }
        return true;   // the caller injects
      }

      // ---------------------------------------------------------------------
      // RootHeuristicPass -- ONE heuristic round (see kkt_heuristics.h).
      //
      // Nothing here is new behaviour: these are the bodies the single
      // 892-line root_portfolio_pass held as fifteen capture-all lambdas
      // over ten mutable locals, with the locals now members and the
      // lambdas now methods, in the same order, under the same gates.
      // ---------------------------------------------------------------------

      const RootHeuristicPass::LaneDef RootHeuristicPass::lane_defs_[2] = {
        {true,  false, "[padm-dual-first]",  "padm-dual-first"},
        {false, true,  "[padm-scale-aware]", "padm-scale-aware"},
      };

      RootHeuristicPass::RootHeuristicPass(KktHeuristics& h,
                                           HeuristicManager& m, Highs& model,
                                           const HighsCallbackOutput* data_out,
                                           HighsCallbackInput* data_in,
                                           unsigned user_bits)
        : h_(h), m_(m), model_(model), data_out_(data_out), data_in_(data_in),
          rpc_(root_primal_config()),
          entry_primal_bound_(data_out->mip_primal_bound),
          padm_nopoint_cap_(rpc_.padm_nopoint_cap),
          user_bits_(user_bits),
          user_cp_(user_bits == unsigned(HeuristicCallPoint::kRootDone)
                     ? HeuristicCallPoint::kRootDone
                     : HeuristicCallPoint::kRoot)
      {}

      // ---- the round -------------------------------------------------------

      void
      RootHeuristicPass::run()
      {
        h_.stratcut_diag("root", data_out_);
        m_.clear_heur_results();
        // The pass runs for tens of seconds on hard roots and its table can
        // only print once every engine is back (the injected row's star is
        // decided last).  On a terminal the Heuristics row is live meanwhile:
        // engines running, rows in, best objective so far.  Stopped before
        // the injection, whose incumbent can start a probe with a row of its
        // own.
        ::beers::util::LiveRow live_row(
          "Heuristics", [this] { return m_.heur_progress_text(); });
        note_entry_state();
        // Options::builtin_root_heuristics(false): no built-in engine runs
        // and none is built -- the round is the user heuristics' slots.
        const bool builtin = m_.builtin_root_;
        // The leader-lifted root point, the second seed of the completion,
        // the DVS root-LP runs and PADM (KktHeuristics::leader_lift).  Null
        // on a model without twins, and whenever the lift moves nothing.
        {
          RealVector lifted;
          if (builtin && !stopped_at_bound_
              && h_.leader_lift(data_out_->mip_solution, lifted))
            {
              lifted_.reset(new HighsCallbackOutput(*data_out_));
              lifted_->mip_solution.swap(lifted);
              lifted_->mip_solution_alt.clear();
            }
        }
        {
          // silence native PADM solver output; each heuristic records its
          // result, and one aggregated table is printed below.
          CoutSilencer silence;
          // The lanes start inside the silencer and join inside it
          // (join_padm_lanes below): swapping std::cout's buffer is an
          // unlocked write of the stream, so it must not happen while a lane
          // runs.  Lanes write nothing to std::cout (issue #445).
          if (builtin)
            start_padm_lanes();

          // USER HEURISTICS, kFirst slot: ahead of every built-in engine.
          // Their own caps, never the pool -- so the check after them can
          // only latch on the wall deadline (or on a pool the round entered
          // with already spent), exactly the stop the next engine would
          // have taken anyway.  No registered kFirst entry: not reached.
          if (run_user_slot(RootSlot::kFirst) && builtin)
            budget_check();

          if (builtin)
            {
              // Greedy first: complete the root LP leader point to the
              // follower's rational response BEFORE PADM starts, so PADM
              // opens warm-started at a bilevel feasible point with its
              // objective already cut off, instead of cold at the LP vertex.
              //
              // ...unless the coupling gate says otherwise.  On a coupling-heavy
              // model an arbitrary completion probably cannot satisfy the
              // upper-level rows, and a weak point taken FIRST costs PADM both
              // the opening slot and the "no point exists yet" cap override
              // below -- so there PADM opens and greedy runs after it
              // (see the coupling gate in
              // kkt_reformulation.hpp for the two measured instances).  The two
              // engines are the same in either order; only the order changes.
              m_.have_greedy_seed_ = false;
              // Pool state at the start of the SEED-DEPENDENT block, so a
              // second seed pass (below) can be handed exactly the budget
              // the first one saw instead of the first one's leftovers --
              // otherwise the alternate pass's budget would depend on how
              // long the primary happened to take.
              heur_spent_before_seed_pass_ = m_.heur_spent_;

              // ORDER: completion, then PADM.  There is no longer a second
              // order to choose between -- the coupling gate disables greedy
              // entirely above its threshold, so a greedy that RUNS is always a
              // greedy below the threshold, and the PADM-first arm was
              // unreachable at any default.  See the gate in
              // kkt_reformulation.hpp.
              run_greedy(data_out_, "[greedy-root]", "greedy-root",
                         "[round-cand]", lifted_.get());
              stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
              stop_lanes_at_bound();
              // FIRST between-engine check: the completion (and its polish) are
              // through.  Over budget with a point -> the chain is done and the
              // tree gets the rest.  Over budget with nothing -> PADM still runs.
              budget_check();
              run_dvs_lane();
              stop_lanes_at_bound();
              // The lane sits between the check above and PADM, so re-take the
              // WALL half of it (only): PADM must not start once the lane has
              // spent the -t deadline.  The pool half is deliberately not
              // re-evaluated here -- a lane point must not newly stop PADM.
              if (dvs_rootlp_ran_ && !stop_ && wall_left_now() <= Real(0))
                stop_ = true;
              // whether the run from the root point starts on the no-point
              // allowance, which the run from the lifted point then shares
              padm_root_min_cap_ = padm_min_cap();
              run_padm(data_out_, "[padm-root]", "padm-root");
              run_padm_lifted();
              // SECOND between-engine check: PADM is through.
              budget_check();

              run_alt_seed_pass();

              budget_check();
            }

          // USER HEURISTICS, kLast slot: after the alternate-seed pass and
          // its check, before the lanes join.  The pool latch above does not
          // suppress them -- only the bound and the wall deadline do.
          run_user_slot(RootSlot::kLast);

          if (builtin)
            {
              stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();

              stop_lanes_at_bound();

              join_padm_lanes();
            }
        }
        if (builtin)
          run_dvs_seeded();
        note_pass_found();
        live_row.stop();
        publish();
      }

      // User heuristics of one root slot.  Registration order; each one on
      // its own per-call cap -- nothing is charged to heur_spent_, and
      // stop_ (the pool latch) is deliberately NOT consulted: the user
      // heuristics are skipped only once the round is at the root bound or
      // the -t wall deadline has passed.
      bool
      RootHeuristicPass::run_user_slot(RootSlot slot)
      {
        if (m_.user_heuristics_.empty())
          return false;
        bool ran = false;
        for (HeuristicManager::UserHeuristic& u : m_.user_heuristics_)
          {
            if (u.disabled || (u.sched.call_points & user_bits_) == 0
                || u.sched.root_slot != slot)
              continue;
            if (stopped_at_bound_ || wall_left_now() <= Real(0))
              {
                if (::beers::util::beers_verbose())
                  std::cerr << "[user-heur] " << u.name << " skipped: "
                            << (stopped_at_bound_ ? "root bound attained"
                                                  : "no wall time left")
                            << "\n";
                continue;
              }
            // The defensive late first pass takes both bits: report the one
            // this entry registered for (kRoot when it has both).
            const HeuristicCallPoint cp =
              (user_bits_ & unsigned(HeuristicCallPoint::kRoot))
                && (user_bits_ & unsigned(HeuristicCallPoint::kRootDone))
              ? ((u.sched.call_points & unsigned(HeuristicCallPoint::kRoot))
                   ? HeuristicCallPoint::kRoot
                   : HeuristicCallPoint::kRootDone)
              : user_cp_;
            const std::size_t n0 = cands_.size();
            const KktHeuristics::UserRunResult res =
              h_.run_user_heuristic(u, cp, data_out_, data_in_, &cands_);
            ran = ran || res.ran;
            // A user point at the root bound ends the round like any other
            // (the stop rules see user candidates; only the SEEDS do not).
            if (cands_.size() > n0)
              stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
          }
        if (ran)
          stop_lanes_at_bound();
        return ran;
      }

      // ---- the round's entry facts -----------------------------------------

      void
      RootHeuristicPass::note_entry_state()
      {
        // The root DUAL bound published with this call is valid whenever
        // it fires -- at kFirstRootLp it is the plain root LP bound (cuts
        // may still lift it, but can never invalidate it).  So a heuristic
        // point that attains it is already optimal: the tree closes at
        // node 0 and every further root heuristic is pure wall clock.
        // Measured on ex9_0_100:
        // greedy-root hits the root bound 81 at 15s, after which PADM
        // spends 58s and rounding 5s producing nothing.
        //
        // The bar is the solver's OWN gap tolerance, so this only skips
        // work the solver was going to declare finished anyway; it never
        // decides optimality itself (the tree still proves it) and never
        // suppresses a heuristic that could still improve the incumbent.
        m_.root_dual_bound_ = data_out_->mip_dual_bound;
        // bilevel_root_dual_overlay (default ON): the MIP side ran the lambda
        // overlay on the root LP point before this callback, and the tree
        // may already hold an incumbent at the root bound -- then the whole
        // portfolio is pure cost (the tree closes at the root).
        stopped_at_bound_ = m_.features_.bilevel_root_dual_overlay
          && h_.at_root_bound(double(data_out_->mip_primal_bound));
        if (stopped_at_bound_ && rpc_.log)
          std::fprintf(stderr, "[root-stack] skip-at-bound incumbent=%.10g "
                       "bound=%.10g: root portfolio skipped\n",
                       double(data_out_->mip_primal_bound),
                       double(m_.root_dual_bound_));

        // The SOFT budget for the whole consecutive chain (see
        // m_.heur_pool_size).  A fraction of the user's time limit, not a
        // multiple of the root work: the budget exists to protect the TREE,
        // and how hard the root LP was says nothing about how much of the
        // limit the tree needs.
        m_.heur_spent_ = Real(0);
        m_.heur_pool_ = m_.heur_pool_size();
      }

      //
      // The candidate has to be one the solver will actually TAKE, not
      // merely one that reports a good objective.  Attaining the bound
      // is checked first because it is free; the point is then put to
      // the MIP side's own acceptance gate (try_candidate ->
      // trySolution), which both answers the question and arms the
      // point.  Skipping the remaining heuristics for a candidate that
      // is afterwards discarded abandons the search for nothing --
      // observed on atlanta-ip_0_100, where "root bound attained" was
      // printed immediately before the rejection warning for that very
      // point.  With no certifier installed the verdict is unavailable
      // and the short-circuit simply does not fire.
      bool
      RootHeuristicPass::heur_proves_optimal()
      {
        if (!(std::fabs(m_.root_dual_bound_) < Real(1e30)))
          return false;   // no usable bound: never short-circuit
        // at_root_bound IS the solver's own stop (mip_rel_gap against |obj|,
        // floored by mip_abs_gap).  This used to test
        // `opt_gap_tol_ * max(1, |obj|)` instead -- the very form
        // at_root_bound's comment argues against, because below |obj| = 1 it
        // is an absolute 1e-4 the solver does not grant.  On such a root it
        // latched stopped_at_bound_ and skipped the remaining engines on a
        // bound the tree still had to close, contradicting this function's
        // own claim to "only skip work the solver was going to declare
        // finished anyway".
        for (HeurCandidate& c : cands_)
          if (in_hand(c) && h_.candidate_integral(c)
              && h_.at_root_bound(c.obj)
              && h_.try_candidate(c, data_in_))
            return true;
        return false;
      }

      // A point the round may DECIDE on: every built-in candidate that was
      // produced, but a user candidate only once the gate accepted it
      // (run_user_heuristic certifies them when the call ends).
      bool
      RootHeuristicPass::in_hand(const HeurCandidate& c)
      {
        return c.found && (c.producer != HeurCandidate::Producer::kUser
                           || c.cert == HeurCandidate::Cert::kAccepted);
      }

      // --- the between-engine stop --------------------------------------
      // Checked BETWEEN engines, never inside one.  Truncating an engine
      // mid-run is what makes a budget waste work (a half-finished follower
      // LP yields nothing at all), so the chain either lets an engine
      // finish or does not start it.
      //
      // The old check was `heur_pool_left() <= 0` with NO point condition,
      // which is the wrong half: it quit the chain empty-handed exactly
      // where the remaining engines were the only thing that could still
      // produce a primal.  The condition is a CONJUNCTION -- over budget
      // AND holding a point.
      //
      // ...but "holding a point" was EXISTENCE-aware and not QUALITY-aware,
      // and that is the other wrong half.  MEASURED on neos-933966_50_50:
      // greedy's completion produced a point whose relative gap to the root
      // dual bound was 99.93%, and on the strength of that the chain both
      // latched its stop and denied PADM the "no point yet" cap override --
      // padm-alt fell from 25.45 s (finding 12320) to 3.37 s (finding
      // nothing) and the 99.93%-gap point shipped.  A point that bad is not
      // a reason to stop searching; it is barely better than no point.
      //
      // So the predicate is "holding a point GOOD ENOUGH to stop on":
      //
      //     gap = (best - root_dual_bound) / max(1, |best|)
      //
      // with `best` the smallest objective in hand (the tree's incumbent
      // and every found candidate; the KKT MIP is a minimisation, which is
      // the same sense inject_best sorts in) and the bound the root dual
      // bound this callback published.  Denominator `max(1, |best|)` --
      // absolute below 1, relative above -- guards `best == 0` and errs
      // toward the OLD answer (a smaller gap is more likely to count as
      // good enough).  Deliberately NOT the solver's gap: this is a
      // "is the point in hand worth stopping the pass for" bar, not a
      // claim about optimality, so at_root_bound (which rejects the
      // max(1, ...) form for that purpose) is the wrong tool here.
      //
      // One case cannot be judged and therefore keeps the old answer,
      // "good enough": no usable root dual bound.  `best` itself is never
      // inf here -- the existence test comes first.  The bar kHeurSkipGap
      // = 0.50 was measured and isolated on 19 instances.

      RootHeuristicPass::Real
      RootHeuristicPass::best_point_obj(bool with_user) const
      {
        Real best = Real(1e300);
        if (std::fabs(data_out_->mip_primal_bound) < Real(1e30))
          best = Real(data_out_->mip_primal_bound);  // the tree's incumbent
        for (const HeurCandidate& c : cands_)
          if (in_hand(c) && c.obj < best
              && (with_user || c.producer != HeurCandidate::Producer::kUser))
            best = c.obj;
        return best;
      }

      bool
      RootHeuristicPass::have_point() const
      {
        const Real best = best_point_obj();
        if (!(std::fabs(best) < Real(1e30)))
          return false;                 // no point at all
        if (!(std::fabs(m_.root_dual_bound_) < Real(1e30)))
          return true;                  // no bound: quality unjudgeable
        const Real gap = (best - m_.root_dual_bound_)
          / std::max(Real(1), std::fabs(best));
        constexpr Real kHeurSkipGap = Real(0.50);
        return gap <= kHeurSkipGap;
      }

      // Is this candidate worth SEEDING from?  See the seed sites.
      bool
      RootHeuristicPass::seed_improves(Real obj) const
      {
        // User candidates are NOT in the bar: they never seed PADM, so
        // greedy must seed it exactly as it would without registrations.
        const Real bar = best_point_obj(/*with_user=*/false);
        return obj < bar - Real(1e-6) * std::max(Real(1), std::fabs(bar));
      }

      // The one stop that does NOT wait for a point: the user's wall
      // deadline.  data_out->running_time is the reading at callback ENTRY
      // and the chain can run for minutes after that, so the live wall has
      // to be reconstructed here.
      //
      // Every engine cap goes through heur_budget, which FLOORS at 1 s --
      // so with the time already gone each remaining engine still starts,
      // with a 1 s allowance it cannot honour.  MEASURED on
      // neos-5049753-cuanza_0_100 (-t 300, 642674 columns, no point exists
      // at any budget): the completion runs to the deadline, padm-root then
      // starts on a 1 s wall cap and takes 17.89 s inside one block LP,
      // and the solve reports 318.65 s.  Not starting an engine whose whole
      // allowance is already spent is not truncation -- it is the same
      // between-engine decision, made against the deadline instead of
      // against the soft pool.
      // Forwards to the ONE definition (HeuristicManager::wall_left,
      // anchored at note_callback_entry).  This used to be the only live
      // wall read in the chain; the other three sites read the stale
      // snapshot.
      RootHeuristicPass::Real
      RootHeuristicPass::wall_left_now() const
      {
        return m_.wall_left(data_out_);
      }

      void
      RootHeuristicPass::budget_check()
      {
        if (stop_)
          return;
        if (wall_left_now() <= Real(0))
          {
            stop_ = true;   // the time is up; a point cannot buy more
            return;
          }
        if (!(m_.heur_pool_ > Real(0)))
          return;                      // no pool: no stop
        if (m_.heur_spent_ < m_.heur_pool_)
          return;                      // still inside the budget
        if (!have_point())
          return;                      // a point outranks the budget
        stop_ = true;
        return;
      }

      RootHeuristicPass::StopReason
      RootHeuristicPass::stop_reason() const
      {
        if (stopped_at_bound_)
          return StopReason::kAtBound;
        if (stop_)
          return StopReason::kBudget;
        return StopReason::kNone;
      }

      // ---- PADM twin lanes (bilevel_padm_lanes) ----------------------------
      // At -j >= 2, cold PADM runs start HERE, beside the serial chain
      // below, each on its own instance from the published root LP point
      // (never the alternate seed): "dual first" seeds the root DUALS, so
      // the alternation opens on the primal block; "scale-aware" seeds the
      // primal and opens at the scale-aware penalty.  The first at
      // -j >= 2, both at -j >= 3.  The chain is lane 0: the lanes never
      // write its state, and its engines and their order are unchanged
      // (what the lanes can still move is listed in the design record).
      // The lanes join after the chain's seeded DVS and are appended
      // to `cands` after the chain's candidates, in this fixed order, so
      // inject_best's stable sort hands an objective tie to the chain,
      // then to the first lane.  Budget: the pass-entry soft pool (plus
      // the wall clamp), and NEVER charged to heur_spent_ -- the sepa
      // lane's `heur_pool_left() <= 0` gate reads it.
      //
      // bilevel_padm_lanes (default on) runs them on spare threads only.
      // The test hook BEERS_TEST_PADM_LANES_SEQUENTIAL=1 runs the same two
      // runs with the same budgets one after the other on the pass's
      // timeline after the alternate pass, at any -j (ctest
      // beers_deterministic_backend); it is no feature control.
      // (design record: docs/heuristics.md, "PADM twin lanes (2026-09-29)")
      void
      RootHeuristicPass::start_padm_lanes()
      {
        const bool lanes_on = m_.features_.bilevel_padm_lanes;
        lanes_seq_ = lanes_on && ::beers::util::beers_env_on(
                                     "BEERS_TEST_PADM_LANES_SEQUENTIAL", false);
        const int host_threads = int(m_.padm_opts_.threads);
        n_lanes_ = 0;
        if (lanes_seq_)
          n_lanes_ = 2;
        else if (lanes_on)
          n_lanes_ = host_threads >= 3 ? 2 : (host_threads >= 2 ? 1 : 0);
        if (n_lanes_ > 0)
          {
            // Each lane instance is a full InstanceData copy plus two HiGHS
            // models, so a model above the nnz gate gets none (memory gate).
            constexpr double max_nnz = 5e6;
            const double nnz = double(model_.getLp().a_matrix_.numNz());
            std::string skip;
            if (!m_.padm_opts_.root)
              skip = "PADM off";
            else if (stopped_at_bound_)
              skip = "incumbent at the root bound";
            else if (Dimension(data_out_->mip_solution.size())
                     != ::beers::util::hgs_num_vars(model_))
              skip = "no root point";
            else if (nnz > max_nnz)
              {
                std::ostringstream os;
                os << "KKT model nnz " << std::setprecision(10) << nnz
                   << " > lane limit " << max_nnz;
                skip = os.str();
              }
            else if (wall_left_now() <= Real(0))
              skip = "no wall time left";
            if (!skip.empty())
              {
                n_lanes_ = 0;
                if (::beers::util::beers_verbose())
                  std::cerr << "[padm-lanes] skipped: " << skip << "\n";
              }
          }
        if (n_lanes_ > 0)
          {
            lanes_.root_point = data_out_->mip_solution;
            lanes_.build = h_.padm_build_inputs();
            for (int k = 0; k < n_lanes_; ++k)
              lanes_.specs.push_back(h_.padm_lane_spec(
                data_out_, lane_defs_[k].seed_duals, lane_defs_[k].scale_aware,
                lane_defs_[k].tag, &lanes_.stop, lanes_.root_point,
                lanes_.build));
            if (!lanes_seq_)
              {
                for (int k = 0; k < n_lanes_; ++k)
                  {
                    const PadmLaneSpec* sp = &lanes_.specs[k];
                    // a thread that cannot start is a lane that did not run
                    try
                      {
                        lanes_.fut[k] = std::async(std::launch::async,
                          [this, sp] { return h_.padm_run_lane(*sp); });
                      }
                    catch (const std::exception&) {}
                  }
              }
          }
      }

      // The chain attained the root bound: nothing a lane finds can beat
      // it, so stop them (PadmReformulation::set_stop_flag -- they stop at
      // the next simplex iteration of a block LP).
      void
      RootHeuristicPass::stop_lanes_at_bound()
      {
        if (stopped_at_bound_)
          lanes_.stop.store(true);
      }

      // The polish is the only chain member that can sit OUTSIDE the soft
      // budget.  It is an IMPROVER -- it can only match or beat the
      // candidate it polishes -- so suppressing it is the hardest half
      // of a blanket stop to justify, and the knob ships OFF.
      // (This comment previously described the lane as sitting AFTER the
      // final budget_check(); the polish now runs FIRST, ahead of
      // PADM.)
      // POLISH SITS WITH GREEDY, AHEAD OF PADM.
      //
      // round-cand only ever improves greedy points (331 of 461; 0 of
      // 384 PADM candidates, ever -- PADM's primal block already
      // optimises the leader objective over its own pattern), so its
      // natural place is next to its only producer rather than at the
      // end of the chain.
      //
      // Running it here, not after PADM, is a DELIBERATE behaviour
      // change and not merely a tidy-up: the polished point is now what
      // PADM sees.  Two consequences, both wanted:
      //   * PADM runs in objective-cut improvement mode, so a better
      //     incumbent is a tighter cut.  On 33 of 130 instances the
      //     polished greedy point already beats padm-root outright.
      //   * a polished point has a SMALLER gap to the root dual bound,
      //     so have_point() is likelier to hold, and min_cap then hands
      //     PADM the pool LEFTOVERS instead of the whole remaining
      //     budget.  Intended: if greedy + polish is already good enough,
      //     PADM gets less effort.  Greedy only runs at coupling <= 0.10,
      //     so this cannot fire on the coupling-heavy models where PADM is
      //     the only producer.
      //
      //     PRECISELY, because the loose phrasing is misleading: PADM is
      //     never SKIPPED by have_point().  run_padm returns early
      //     only on stopped_at_bound_ || stop_, and stop_ needs
      //     heur_spent_ >= heur_pool_ AND have_point() -- while the polish
      //     does not charge heur_spent_.  So the polish can flip have_point() without ever
      //     contributing to the over-budget half: its only reachable
      //     effect is to SHRINK PADM's cap via min_cap, never to stop the
      //     chain.
      // Polish the greedy candidate we just produced, before PADM sees
      // it.  One call per candidate, at the point of production.
      // GUARD BLOCK.  This wrapper replaced `run_polish`, and the first
      // version of it inherited only two of that lambda's SIX
      // responsibilities -- call the polish, push the result -- silently
      // dropping four that each had a comment saying why they were there.
      // All four were live at the defaults:
      //
      //   bilevel_rounding=off stopped disabling the root polish entirely (a
      //     shipped, documented configuration, set by the six ctg-paper-*
      //     all-heuristics-off baselines, which were then running a
      //     polish LP per greedy candidate);
      //   stopped_at_bound stopped suppressing it, so a candidate already
      //     sitting ON the root bound -- ex9_0_100's 81, greedy's own win
      //     case -- got a full-cap polish it cannot improve;
      //   budget_check() was never called, so BEERS_HEUR_ROUND_BUDGETED
      //     lost its suppression arm while its row still documented one;
      //   and the cost accrual moved under `if (pol.found)`, so a polish
      //     that burned its whole cap and found NOTHING charged zero --
      //     the budget instrument going blind to exactly the spend it
      //     exists to catch.
      // The last two served the budgeted-polish arm, since removed with
      // its environment variable: the polish now runs outside the budget.
      //
      // The producer test uses HeurCandidate::Producer, not the display
      // tag.  That is what the enum is for, and it keeps the four call
      // sites from having to agree on a string.
      void
      RootHeuristicPass::polish_and_push(HeurCandidate&& c, const char* tag)
      {
        // PUSH FIRST.  Every predicate below reads `cands`, and the
        // candidate being judged has to be IN it.
        //
        // The previous version tested before pushing and hoisted
        // `stopped_at_bound = heur_proves_optimal()` above the call to
        // keep the flag fresh.  Fresh it was; meaningful it was not --
        // heur_proves_optimal() iterates `cands`, which on the primary
        // pass is EMPTY at that point, so the call returned false
        // unconditionally and the !stopped_at_bound term was dead on the
        // pass it was added for.  Measured on ex9_0_100, the instance the
        // guard names: greedy-root produced 81 = the root bound, and the
        // polish still ran 5.12 s on it -- more than twice greedy's own
        // 2.40 s -- before "(root bound 81 attained)" printed.
        //
        // The lesson is not about ordering.  Placing a guard by POSITION
        // ("before the reader") answers a control-flow question; what
        // matters is whether the STATE it reads is populated.  Moving it
        // earlier made it strictly more likely to be wrong, because
        // `cands` is emptiest at the start.
        const bool is_greedy =
          c.found && c.producer == HeurCandidate::Producer::kGreedy;
        cands_.push_back(std::move(c));
        if (!m_.rounding_enabled_ || !is_greedy)
          return;
        // Now that the candidate is in `cands`, both predicates mean
        // something.  Nothing to free once it already sits on the root
        // bound.
        stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
        if (stopped_at_bound_)
          return;
        // Outside the between-engine budget: the polish is an improver
        // (its candidate is feasible for the region it re-solves), so it
        // neither stops at the budget nor charges heur_spent_.
        HeurCandidate pol =
          h_.polish_candidate(cands_.back(), cands_, data_out_, tag);
        if (pol.found)
          {
            cands_.push_back(std::move(pol));
            stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
          }
      }

      // ---- the engines -----------------------------------------------------

      RootHeuristicPass::HeurCandidate
      RootHeuristicPass::complete_from(const HighsCallbackOutput* seed,
                                       const char* tag, const char* row)
      {
        // own thread: an aux solve on the engine thread hits the
        // thread-local scheduler mismatch (see polish_candidate)
        auto sfut = std::async(std::launch::async,
          [this, seed]
          { return h_.greedy_compute_root(seed); });
        bool gfound = false;
        try { gfound = sfut.get(); }
        catch (const std::exception&) { gfound = false; }
        return h_.greedy_candidate(gfound, tag, row);
      }

      void
      RootHeuristicPass::hand_greedy_seed(const HeurCandidate& gc)
      {
        // `found` means A POINT WAS PRODUCED (B9), so it can be a
        // DOMINATED point.  Right for attribution and right for
        // round-cand -- a dominated point is exactly what the polish
        // turns into a winning one -- but the SEED has three consumers
        // that must not take a worse point than what is in hand: PADM's
        // objective cut (add_or_update_objective_cut REPLACES the rhs, so
        // a dominated seed LOOSENS it between padm-root and padm-alt),
        // the pass best PADM cuts below, and warmstart_1st.
        //
        // The bar is best_point_obj(), NOT data_out->mip_primal_bound.
        // At the root pass the MIP bound is inf, so a bar built from it
        // degenerates to "any real objective passes" -- a guard in name
        // only, which is exactly what the first attempt at this shipped.
        // best_point_obj() takes the min over the MIP incumbent AND every
        // candidate already in `cands`, and this candidate has not been
        // pushed yet, so it reads as "best in hand, excluding me".
        if (gc.found && seed_improves(gc.obj))
          {
            m_.have_greedy_seed_   = true;
            m_.greedy_seed_obj_    = gc.obj;
            m_.greedy_seed_xy_     = gc.xy;
            m_.greedy_seed_duals_  = gc.duals;
          }
      }

      void
      RootHeuristicPass::run_greedy(const HighsCallbackOutput* seed,
                                    const char* tag, const char* row,
                                    const char* polish_tag,
                                    const HighsCallbackOutput* lifted)
      {
        // stopped_at_bound_ as well as the engine switch: note_entry_state
        // sets that flag when the tree already holds an incumbent at the
        // root bound, and then logs "root portfolio skipped".  Greedy used
        // to run anyway and push its candidate, so the log overstated what
        // was skipped by exactly this engine, and the completion plus its
        // polish were spent on a root the tree closes without them.  The
        // other four engines have always honoured it.
        if (!m_.greedy_enabled_ || stopped_at_bound_ || stop_)
          return;
        HeurCandidate gc = complete_from(seed, tag, row);
        // The leader-lifted second seed (docs/heuristics.md): only when the
        // completion from the root point misses the root bound, and before
        // its polish.  The better of the two completions gets the one
        // polish; the other is kept as it is.  Without a lifted point, or
        // with a completion at the bound, this is the plain path below.
        if (lifted
            && !(gc.found && h_.at_root_bound(double(gc.obj)))
            && wall_left_now() > Real(0))
          {
            HeurCandidate lc =
              complete_from(lifted, "[greedy-lift]", "greedy-lift");
            const bool lift_better =
              lc.found && (!gc.found || lc.obj < gc.obj);
            HeurCandidate& kept = lift_better ? gc : lc;
            HeurCandidate& best = lift_better ? lc : gc;
            hand_greedy_seed(kept);
            cands_.push_back(std::move(kept));
            hand_greedy_seed(best);
            polish_and_push(std::move(best), polish_tag);
            return;
          }
        hand_greedy_seed(gc);
        // The alternate seed used to be a TWIN of this call with its
        // own copy of the bar above, and that is how the first fix for the
        // dominated-seed defect came to patch only one of them.  Measured
        // on interKP-100-100-2-1: greedy-alt 578.3797 against 539.1208 in
        // hand, loosening PADM's cut from 562.64 to 578.32.  One method,
        // one bar.
        polish_and_push(std::move(gc), polish_tag);
      }

      // padm_nopoint_cap (45 seconds): caps the "no point
      // exists yet" override below IN TOTAL over padm-root, the lifted run
      // (run_padm_lifted) and padm-alt, so
      // a PADM that finds nothing leaves budget for the DVS fallback at
      // the end of root instead of taking all of the remaining effort.
      RootHeuristicPass::Real
      RootHeuristicPass::padm_min_cap() const
      {
        if (have_point())
          return Real(0);
        return nopoint_allowance_left();
      }

      // What is left of the no-point allowance, in the units it is charged
      // in (padm_charge_nopoint), clamped to the branch-and-bound effort
      // left.
      RootHeuristicPass::Real
      RootHeuristicPass::nopoint_allowance_left() const
      {
        const Real m = m_.bnb_time_left(data_out_);
        return std::min(m, std::max(Real(0), Real(padm_nopoint_cap_)
                                               - padm_nopoint_spent_));
      }

      void
      RootHeuristicPass::padm_charge_nopoint(const HeurCandidate& pc,
                                             bool had_point)
      {
        // budget units: deterministic PADM work under
        // BEERS_DETERMINISTIC, so the cap does not depend on load
        if (!had_point)
          padm_nopoint_spent_ += pc.effort;
      }

      void
      RootHeuristicPass::run_padm(const HighsCallbackOutput* seed,
                                  const char* tag, const char* row,
                                  bool alt_seed)
      {
        // The polish runs between greedy and here and can set
        // stopped_at_bound_ (its point may attain the root bound), so the
        // guard is re-taken on BOTH seeds.  It used to be duplicated into
        // two twins, and the second one had to be told about the first's
        // guard by hand.
        if (!m_.padm_opts_.root || stopped_at_bound_ || stop_)
          return;
        // PADM runs UNCONDITIONALLY when the chain reaches it.  With no
        // point in hand it is also handed the whole remaining effort
        // rather than the pool leftovers -- the completions may have
        // spent the pool, but a run floored at 1 s is not an attempt.
        const bool had_point = have_point();
        HeurCandidate pc = h_.padm_run_root(
          seed, padm_pass_best_, padm_min_cap(), tag, row, alt_seed);
        padm_charge_nopoint(pc, had_point);
        cands_.push_back(std::move(pc));
      }

      // The leader-lifted second seed of PADM (docs/heuristics.md,
      // "Leader-lifted second seed"): PADM again from the lifted root point,
      // only when the run from the root point missed the root bound, and
      // only when that run was seeded at the root point -- a completion in
      // hand is PADM's seed on both runs, so a second run would repeat the
      // first.  Under the literature preset PADM is the only root
      // heuristic, so this is the one place the lifted point is used there.
      // The run starts from the root run's recorded warm state, as the
      // alternate seed does, and leaves that record in place for it.
      // Budget: the lifted run is a second attempt at the root run's job and
      // shares the root run's allowance.  When the root run started with no
      // point in hand (the no-point override), the lifted run gets what is
      // left of the no-point allowance and is charged to the no-point total
      // like it, so padm_nopoint_cap stays a total over the root, lifted and
      // alternate runs; when nothing is left, the lifted run does not start.
      // Otherwise it gets the pool left, as any run.  The allowance matters
      // when the root run found a point short of the bound: on
      // satellites1-25_0_100 under the literature preset, root PADM finds
      // -18 against -20, and the lifted run needs seconds, not the pool's
      // leftovers, to reach -20.
      void
      RootHeuristicPass::run_padm_lifted()
      {
        // A paused root run (HeuristicManager::paced_padm_) holds the
        // instance; the lifted run is a second attempt at its job and is not
        // made while it waits.
        if (!lifted_ || m_.have_greedy_seed_ || !m_.padm_opts_.root
            || m_.paced_padm_)
          return;
        stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
        if (stopped_at_bound_ || stop_ || wall_left_now() <= Real(0))
          return;
        const bool nopoint_root = padm_root_min_cap_ > Real(0);
        const Real min_cap =
          nopoint_root ? nopoint_allowance_left() : Real(0);
        if (nopoint_root && !(min_cap > Real(0)))
          return;
        HeurCandidate pc = h_.padm_run_root(
          lifted_.get(), padm_pass_best_, min_cap, "[padm-lift]",
          "padm-lift", true);
        padm_charge_nopoint(pc, !nopoint_root);
        cands_.push_back(std::move(pc));
        stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
        stop_lanes_at_bound();
      }

      // VOCABULARY.  The three DVS runs are named for WHAT THEY WALK
      // FROM -- dvs-seeded / dvs-rootlp / dvs-nopoint, "DVS (seeded)" /
      // "DVS (root LP)" / "DVS (no point)" in the table.  "the lane"
      // below is this one, the root-LP lane; "the fallback" is the
      // no-point run.  Neither word is the NAME of a run: the names say
      // what the walk starts from.
      //
      // bilevel_dvs_root_lp (default ON, feature_controls.h): root-LP DVS as a regular lane AHEAD
      // of PADM, with the short cap (BEERS_DVS_TIME, default 1 s, no start
      // presolve), only where the completion
      // does not open the chain (coupling-heavy models, coupling > 0.10,
      // or bilevel_greedy=off) -- there PADM is otherwise the only
      // producer.  The lane is INDEPENDENT: its point neither cuts nor
      // seeds PADM, it competes in inject_best (and, as a point in hand,
      // shrinks PADM's no-point cap via have_point()).  Measured and
      // dropped (branch pa-stack): the lane point as PADM's objective cut
      // lost xuLarge600-7 (the cut moves padm-alt out of its -139.00
      // basin); the lane on every model (after the completion) added
      // 2AP05-15/-22 for +15 s lane time over rest60.
      void
      RootHeuristicPass::run_dvs_lane()
      {
        const bool dvs_rootlp = m_.features_.bilevel_dvs_root_lp;
        const double dvs_rootlp_time = rpc_.dvs_time;
        const bool completion_opens = m_.greedy_enabled_;
        // Skip the lane when the root LP itself was expensive: the lane's
        // cold start LP costs about as much as the root LP, so a root LP
        // of more than rootlp_cost_max x the lane cap (in effort seconds:
        // its simplex ticks at the calibrated rate) cannot fit the lane's
        // cap -- the lane only burns its cap (and overruns it: ex9_50_50,
        // root LP 14.8 s, lane 4.9 s against 1 s) and arms the early
        // fallback.
        const double rootlp_cost_max = 4.0;
        if (!dvs_rootlp || completion_opens || stopped_at_bound_ || stop_)
          return;
        // Early exit: the tree's incumbent, or a candidate the MIP side
        // ACCEPTS (heur_proves_optimal puts it through try_candidate --
        // a point merely reporting a good objective may still be
        // rejected), is within the solver's gap of the root bound.
        if (h_.at_root_bound(double(data_out_->mip_primal_bound))
            || heur_proves_optimal())
          {
            if (rpc_.log)
              std::fprintf(stderr, "[dvs-rootlp] result=skip-at-bound "
                           "best=%.10g time=0.000\n",
                           double(best_point_obj()));
            stopped_at_bound_ = true;
            return;
          }
        // The early no-point call (on whenever bilevel_dvs_no_point is): the
        // lane found nothing because its cold start ran out of its short
        // cap (no presolve: satellites2-40 spends the whole 1 s in the
        // start LPs) and no point is in hand -> run the fallback
        // configuration NOW, ahead of PADM's no-point override, instead
        // of at the end of root.
        // The early no-point fallback is the no-point search, run early.
        const bool early_fb = m_.features_.bilevel_dvs_no_point;
        const double root_eff =
          double(data_out_->synthetic_ticks) / double(det_ticks_per_sec());
        const bool skip_root_cost = root_eff > rootlp_cost_max * dvs_rootlp_time;
        const std::size_t n0 = cands_.size();
        bool nopoint_ran = false;
        if (skip_root_cost)
          {
            // the cold start cannot fit the lane's cap: with no point in
            // hand go straight to the early fallback (satellites2-40:
            // root LP 7.8 s, the lane burnt 1.1 s in its start LPs
            // before the fallback found the optimum)
            if (rpc_.log)
              std::fprintf(stderr, "[dvs-rootlp] result=skip-root-cost "
                           "root_eff=%.3f cap=%.1f time=0.000\n",
                           root_eff, dvs_rootlp_time);
            if (!early_fb)
              return;
          }
        else
          {
            dvs_rootlp_ran_ = true;
            h_.dvs_from_rootlp(cands_, data_out_, dvs_rootlp_time, 0, 0,
                               "dvs-rootlp");
          }
        // Why the root-LP run ended, read before any further run reuses the
        // DVS instance: the no-point run below depends on it.
        const std::string rootlp_result =
          skip_root_cost ? std::string("skip-root-cost")
          : m_.dvs_ ? std::string(m_.dvs_->stats().result) : std::string();
        // The root-LP run again from the leader-lifted root point, when the
        // run from the root point missed the root bound, and before the run
        // without a point.  The lifted run costs about as much as the
        // root-LP run (same short cap, a warm start from a point), while the
        // run without a point starts cold and has a cap of up to 30 s.  When
        // the lifted point leads to a point, the run without a point is not
        // needed.  Run first, it can spend its whole cap where the lifted
        // run finds the optimum at once (satellites: 15-42 s against
        // 0.1-0.4 s).
        bool lifted_rootlp_ran = false;
        stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
        if (lifted_ && !skip_root_cost && !stopped_at_bound_ && !stop_
            && wall_left_now() > Real(0))
          {
            const std::size_t nl = cands_.size();
            h_.dvs_from_rootlp(cands_, data_out_, dvs_rootlp_time, 0, 0,
                               "dvs-rootlp-lift", &lifted_->mip_solution);
            lifted_rootlp_ran = true;
            stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
            if (stopped_at_bound_)
              return;
            if (cands_.size() > nl && cands_.back().found)
              return;
          }
        if (early_fb && (cands_.size() == n0 || !cands_.back().found)
            && !have_point() && !m_.dvs_nopoint_done_
            && (skip_root_cost || m_.dvs_))
          {
            const char* res = rootlp_result.c_str();
            // the COLD START ran out (a start or gap LP hit the cap);
            // not a feasibility walk that spent the cap on a gap
            // plateau (time-nofeas: mine-90-10_50_50 is bilevel
            // infeasible and would burn the whole fallback cap)
            if (skip_root_cost || std::strcmp(res, "gap-lp-fail") == 0
                || std::strcmp(res, "dual-start-fail") == 0)
              {
                m_.dvs_nopoint_done_ = true;
                // This fallback is the lane's biggest single spend
                // (dvs_nopoint_cap, up to 30 s), so the lane counts as
                // having run and run()'s wall re-take charges it.  The flag
                // used to be set only where dvs-rootlp itself ran, so on the
                // skip-root-cost path the re-take never fired and PADM could
                // start on a deadline this call had already spent -- the
                // failure mode the wall stop in budget_check exists for.
                // Set HERE, next to the spend, rather than on entry to the
                // branch: the fallback is also gated on have_point() and
                // dvs_nopoint_done_, so an earlier set would claim a spend
                // that never happened.
                dvs_rootlp_ran_ = true;
                h_.dvs_from_rootlp(cands_, data_out_, h_.dvs_nopoint_cap(),
                                   true, true, "dvs-nopoint");
                nopoint_ran = true;
              }
          }
        stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
        // The run without a point again from the lifted root point (its
        // starting dual vertex is taken at that point), only when it ran
        // above, missed the root bound and left no point.
        if (!lifted_ || stopped_at_bound_ || stop_
            || wall_left_now() <= Real(0))
          return;
        const RealVector* from = &lifted_->mip_solution;
        const std::size_t n1 = cands_.size();
        if (!skip_root_cost && !lifted_rootlp_ran)
          h_.dvs_from_rootlp(cands_, data_out_, dvs_rootlp_time, 0, 0,
                             "dvs-rootlp-lift", from);
        if (nopoint_ran && (cands_.size() == n1 || !cands_.back().found)
            && !have_point() && wall_left_now() > Real(0))
          h_.dvs_from_rootlp(cands_, data_out_, h_.dvs_nopoint_cap(), true,
                             true, "dvs-nopoint-lift", from);
        stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
      }

      // ---- Alternate root seed, keep-best ----
      // The SD root aggregation appends dense rows BEFORE the root,
      // which moves the root LP to a different vertex of a lifted
      // relaxation.  greedy's completion and the PADM warm start
      // both read that vertex, and the displacement costs the root
      // incumbent on whole families (interKP: padm-root = the
      // optimum on 21 of 23 with the old static z-block, 1-28%
      // above it with the aggregated rows).  When the publisher
      // supplies a second, SD-free root point, re-run the two
      // SEED-DEPENDENT producers -- greedy completion and PADM --
      // from it too and let inject_best keep the better OBJECTIVE
      // (it already sorts every candidate on c.obj and puts the
      // winner through the MIP's own acceptance gate, so the
      // choice is on the real objective, never a proxy).
      //
      // Everything here is additive: with no alternate point the
      // block does not execute and behaviour is bit-identical.
      // Determinism: both passes are tick-budgeted, the alternate
      // pass is handed the primary's starting pool state, and the
      // winner is decided by objective, not by which finished
      // first.
      void
      RootHeuristicPass::run_alt_seed_pass()
      {
        const bool have_alt_seed =
          !data_out_->mip_solution_alt.empty()
          && data_out_->mip_solution_alt.size()
               == data_out_->mip_solution.size();
        // Not while a paused root PADM run holds the instance (see
        // run_padm_lifted).
        if (have_alt_seed && !stopped_at_bound_ && !stop_ && !m_.paced_padm_
            && !(stopped_at_bound_ = heur_proves_optimal()))
          {
            HighsCallbackOutput alt = *data_out_;
            alt.mip_solution = data_out_->mip_solution_alt;
            alt.mip_solution_alt.clear();
            const Real spent_primary = m_.heur_spent_;
            m_.heur_spent_ = heur_spent_before_seed_pass_;
            // Save the primary pass's greedy seed: node PADM must keep
            // seeing it, so the alternate pass only borrows the slot.
            const bool  save_have = m_.have_greedy_seed_;
            const Real  save_obj  = m_.greedy_seed_obj_;
            RealVector  save_xy   = m_.greedy_seed_xy_;
            RealVector  save_du   = m_.greedy_seed_duals_;
            m_.have_greedy_seed_ = false;
            // Same order decision as the primary pass, for the same
            // reason: the alternate pass is the primary pass on a second
            // root point, and it is where the 933966 loss was actually
            // measured (padm-alt 25.45 s -> 3.37 s once greedy had gone
            // first and drawn the pool down).
            run_greedy(&alt, "[greedy-alt]", "greedy-alt",
                       "[round-cand-alt]");
            run_padm(&alt, "[padm-alt]", "padm-alt", true);
            m_.have_greedy_seed_  = save_have;
            m_.greedy_seed_obj_   = save_obj;
            m_.greedy_seed_xy_    = std::move(save_xy);
            m_.greedy_seed_duals_ = std::move(save_du);
            // Charge BOTH passes to the pool (the alternate pass ran
            // on a rewound counter only so that its budget matched).
            m_.heur_spent_ =
              spent_primary
              + (m_.heur_spent_ - heur_spent_before_seed_pass_);
          }
      }

      // Join the PADM lanes, in fixed lane order whatever their finish
      // order (the table rows and BEERS_HEUR_ATTR list them that way),
      // inside the silencer, after the chain's own seeded DVS.
      void
      RootHeuristicPass::join_padm_lanes()
      {
        if (n_lanes_ > 0)
          {
            // Only the at-bound stop can have raised it by here.
            const bool stop_raised = lanes_.stop.load();
            for (int k = 0; k < n_lanes_; ++k)
              {
                HeurCandidate c;
                c.tag = lane_defs_[k].tag;
                c.producer = HeurCandidate::Producer::kPadm;
                try
                  {
                    if (lanes_seq_)
                      {
                        if (stopped_at_bound_ || wall_left_now() <= Real(0))
                          continue;
                        // own thread, as every lane: threads = 1 there
                        const PadmLaneSpec* sp = &lanes_.specs[k];
                        auto sfut = std::async(std::launch::async,
                          [this, sp] { return h_.padm_run_lane(*sp); });
                        c = sfut.get();
                      }
                    else if (lanes_.fut[k].valid())
                      c = lanes_.fut[k].get();
                    else
                      continue;   // never started
                  }
                catch (const std::exception&) {}
                // A dropped lane (below) shows no objective in the table
                // and attributes as NONE, so its point cannot read as an
                // improvement the injection then ignored; the -V line
                // still carries the value it held.
                const bool dropped = stop_raised || c.wall_cut;
                const bool keep = c.found && !dropped;
                m_.record_heur_result(
                  {lane_defs_[k].row, keep, keep ? c.obj : Real(0), c.secs});
                if (::beers::util::beers_verbose())
                  {
                    std::ostringstream os;
                    os << "[padm-lanes] " << lane_defs_[k].row
                       << " secs=" << std::setprecision(4) << c.secs
                       << " effort=" << c.effort
                       << " found=" << (c.found ? 1 : 0)
                       << " obj=" << std::setprecision(10)
                       << (c.found ? c.obj : Real(0))
                       << " stop=" << (stop_raised ? 1 : 0)
                       << " wall_cut=" << (c.wall_cut ? 1 : 0)
                       << (dropped ? " dropped" : "") << "\n";
                    std::cerr << os.str();
                  }
                // A lane cut short by the stop flag or by its wall safety
                // net holds whatever point it had reached when the stop
                // landed -- a function of thread timing and load, not of
                // its tick budget -- and it could take the injection
                // (at the bound it would even sort first), so the
                // incumbent and the star would change from run to run.
                // At the bound the chain already holds a point within the
                // gap; after a wall cut the lane simply contributes
                // nothing.  Keep the row (without its objective), drop
                // the candidate.
                if (!dropped)
                  lane_cands_.push_back(std::move(c));
              }
          }
      }

      // bilevel_dvs_seeded: last engine, on the best candidate the CHAIN produced --
      // the lane candidates are not in `cands` yet, so this call is the
      // one a lanes-off pass makes.  A lane's better objective is not a
      // better DVS seed: on 2AP05-2 the dual-seed lane's -29.5 walks to
      // nothing while padm-root's -25.75 walks to the optimum -47.375.
      // The chain's DVS source objective: dvs_root's own pick.
      void
      RootHeuristicPass::run_dvs_seeded()
      {
        Real chain_src = std::numeric_limits<Real>::infinity();
        for (const HeurCandidate& c : cands_)
          if (c.found && c.producer != HeurCandidate::Producer::kUser
              && h_.candidate_integral(c) && c.obj < chain_src)
            chain_src = c.obj;
        if (!stopped_at_bound_)
          h_.dvs_root(cands_, data_out_);
        // Then the lanes: appended (they compete in inject_best), and when
        // the best of them strictly beats the chain's own DVS source, a
        // second seeded DVS from it -- same cap and parameters, its own row
        // "dvs-lane" (a second "dvs-seeded" row would share the injection
        // star by name), src=<lane tag> on the -V line.  That chaining
        // is what took xuLarge500-1 and xuLarge600-7 to their optimum.
        if (!lane_cands_.empty())
          {
            const std::size_t first_lane = cands_.size();
            for (HeurCandidate& c : lane_cands_)
              cands_.push_back(std::move(c));
            stopped_at_bound_ = stopped_at_bound_ || heur_proves_optimal();
            if (!stopped_at_bound_)
              h_.dvs_root(cands_, data_out_, first_lane, chain_src,
                          "[dvs-lane]", "dvs-lane");
          }
      }

      // ---- the round's close -----------------------------------------------

      void
      RootHeuristicPass::note_pass_found()
      {
        m_.last_pass_found_ = false;
        for (const HeurCandidate& c : cands_)
          m_.last_pass_found_ = m_.last_pass_found_ || in_hand(c);
      }

      void
      RootHeuristicPass::publish()
      {
        h_.inject_best(cands_, data_in_, entry_primal_bound_);
        h_.print_heuristics_table();
        // Per-engine attribution (BEERS_HEUR_ATTR), after the injection so
        // the two channels agree about who won.  heur_results_ was cleared
        // at the top of this pass, so the whole vector is this pass's.
        h_.emit_attribution("root", entry_primal_bound_, 0);
        switch (stop_reason())
          {
            case StopReason::kAtBound:
              std::cout << "  (root bound " << m_.root_dual_bound_
                        << " attained: remaining root heuristics skipped)\n";
              break;
            case StopReason::kBudget:
              std::cout << "  (heuristic budget " << m_.heur_pool_
                        << "s spent (" << m_.heur_spent_ << "s), wall left "
                        << wall_left_now() << "s: chain stopped)\n";
              break;
            case StopReason::kNone:
              break;
          }
        // Tell the MIP display we wrote a log block, so it re-prints the
        // tree-table header afterwards (section break) -- see
        // queryExternalSolution. Only when the table actually printed.
        // The stop-reason line above is written whether or not any engine
        // ran, and since greedy began honouring stopped_at_bound_ a round
        // can enter with the flag already set and run NO engine -- empty
        // results, but a line on the log all the same.  Keying this on the
        // table alone left that line stranded mid-table.
        data_in_->user_printed_log =
          !m_.heur_results_.empty() || stop_reason() != StopReason::kNone;
      }

      // The one call point: one object, one round, and it dies here -- so
      // the lanes it started are joined before the ephemeral KktHeuristics
      // their futures capture goes away.
      void
      KktHeuristics::run_root_heuristic_pass(
        const HighsCallbackOutput* data_out, HighsCallbackInput* data_in,
        unsigned user_bits)
      {
        RootHeuristicPass pass(*this, r_.heur_, r_.model_, data_out, data_in,
                               user_bits);
        pass.run();
      }

      // Budget denomination of a DVS call.  Under BEERS_DETERMINISTIC
      // (default on) the caps are EFFORT seconds -- deterministic work at
      // the calibrated tick rate, every LP stopped by a tick clamp -- so the
      // walk, and every point it hands the tree, is independent of machine
      // load.  The live wall left before the -t deadline is only the safety
      // net (the same contract heur_budget's wall clamp keeps).
      void
      KktHeuristics::dvs_budget_mode(DualVertexSearch::Params& P,
                                     const HighsCallbackOutput* data_out) const
      {
        P.det = det_effort();
        P.ticks_per_sec = det_ticks_per_sec();
        P.wall_cap = double(std::max(Real(0), r_.heur_.wall_left(data_out)));
        // Hard wall safety clamp relative to the cap (kHeurWallFactor): the
        // work model underestimates huge cold LP solves / presolve / IPM
        // starts (ex9_50_50: a 1 s lane took 4.9 s), so a call may not
        // exceed max(1, factor x cap) + 0.05 s of wall (the floor keeps a
        // cap that heur_budget shrank from turning the clamp into a
        // load-dependent stop).
        if (!P.det)
          P.wall_cap = std::min(P.wall_cap,
                                std::max(1.0, kHeurWallFactor * P.time_cap) + 0.05);
        // DVS applies the same rule on its own copy of the two constants --
        // it must not reach into the model -- so they come from the one
        // place that reads them.
        P.stop_gap = opt_gap_tol();
        P.stop_abs_gap = abs_gap_tol();
      }

      double
      KktHeuristics::opt_gap_tol() const
      {
        Real tol = Real(1e-4);
        r_.model_.getOptionValue("mip_rel_gap", tol);
        return double(tol);
      }

      double
      KktHeuristics::abs_gap_tol() const
      {
        Real tol = Real(1e-6);
        r_.model_.getOptionValue("mip_abs_gap", tol);
        return double(tol);
      }

      bool
      KktHeuristics::at_root_bound(double obj) const
      {
        const double lb = double(r_.heur_.root_dual_bound_);
        if (!(std::fabs(lb) < 1e30) || !(std::fabs(obj) < 1e30))
          return false;
        // The solver's own stop (HighsMipSolverData::computeNewUpperLimit
        // for a continuous objective): lb >= ub - max(rel * |ub|, abs), with
        // |ub| the original-space objective.  NOT rel * max(1, |ub|): below
        // |ub| = 1 that is an absolute 1e-4 the solver does not grant, so
        // the root stack would skip its engines (PADM, DVS, the whole
        // portfolio under bilevel_root_dual_overlay) on a root the tree still has to
        // close.  The integral-objective rounding only makes the solver
        // stop earlier, so this test stays on the safe side of it.
        return obj - lb <= std::max(opt_gap_tol() * std::fabs(obj),
                                    abs_gap_tol());
      }

      // DVS stops once its best point reaches the root dual bound (to 1e-9
      // relative): nothing better exists, the rest of the walk is pure cost.
      double
      KktHeuristics::dvs_stop_obj() const
      {
        if (!(std::fabs(r_.heur_.root_dual_bound_) < Real(1e30)))
          return -1e300;
        return double(r_.heur_.root_dual_bound_);
      }

      // One DVS call: clamp the cap to the effort and live wall left
      // (heur_budget, NOT bnb_time_left: the latter reads the callback-ENTRY
      // snapshot and ignores the wall the chain has already burnt), run it
      // off the engine's thread (the aux Highs would bind the engine's
      // thread-local scheduler, see polish_candidate), and push the
      // candidate + its heuristics-table row.  `z_obj` < inf: seeded walk
      // from the bilevel-feasible `z`; inf: root-LP walk with the
      // feasibility phase.  Returns false when the budget left was too
      // small to start.
      bool
      KktHeuristics::dvs_call(std::vector<HeurCandidate>& cands,
                              const HighsCallbackOutput* data_out,
                              DualVertexSearch::Params& P,
                              const RealVector& z, double z_obj,
                              const char* tag, const char* row,
                              const char* src_tag)
      {
        const auto t0 = std::chrono::steady_clock::now();
        P.time_cap = double(r_.heur_.heur_budget(Real(P.time_cap), Real(0),
                                                 data_out));
        if (!(P.time_cap > 0.05))
          {
            // The only skip that used to be SILENT even at -V: every gate in
            // dvs_root/dvs_nopoint announces itself, but a call starved of
            // budget returned here without a line, so the log showed neither
            // a run nor a reason.  No table row either way -- a skip never
            // reaches record_heur_result, which is what keeps the Heuristics
            // table and the report tally counting runs, not attempts.
            if (root_primal_config().log)
              std::fprintf(stderr, "%s result=skip-budget cap=%.3f "
                           "time=0.000\n", tag, P.time_cap);
            return false;
          }
        P.stop_obj = dvs_stop_obj();
        // int_row_viol is printed only on the log line below
        P.count_row_viol = root_primal_config().log;
        dvs_budget_mode(P, data_out);
        HeuristicManager::HeurRunning live_mark(r_.heur_, "DVS");
        const bool seeded = z_obj < 1e300;
        bool ok = false;
        auto fut = std::async(std::launch::async, [&] {
          if (!r_.heur_.dvs_)
            r_.heur_.dvs_.reset(new DualVertexSearch(
              r_.model_, int(r_.first_dual_var_idx_),
              int(r_.data_.num_ll_duals()),
              r_.heur_.eff_lb_.empty() ? nullptr : &r_.heur_.eff_lb_,
              r_.heur_.eff_ub_.empty() ? nullptr : &r_.heur_.eff_ub_));
          return seeded ? r_.heur_.dvs_->run(z, z_obj, P)
                        : r_.heur_.dvs_->run_relax(z, P);
        });
        try { ok = fut.get(); }
        catch (const std::exception&) { ok = false; }
        HeurCandidate dc;
        dc.tag = tag;
        if (ok)
          {
            dc.found = true;
            dc.obj = Real(r_.heur_.dvs_->best_obj());
            dc.full = r_.heur_.dvs_->best_full();
            split_kkt_solution(dc.full, dc.xy, dc.duals);
          }
        dc.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        if (r_.heur_.dvs_ && root_primal_config().log)
          {
            // one line per call with the heuristic's own cost
            const auto& st = r_.heur_.dvs_->stats();
            char src[160] = "";
            if (src_tag)
              std::snprintf(src, sizeof(src), " src=%s src_obj=%.10g",
                            src_tag, z_obj);
            std::fprintf(stderr,
                    "%s%s start=%.10g best=%.10g result=%s "
                    "start_gap=%.4g min_gap=%.4g feas_lps=%d feas_moves=%d "
                    "t_feas=%.3f iters=%d moves=%d improving=%d lps=%d "
                    "lp_iters=%lld ftran=%d t_best=%.3f t_dstart=%.3f "
                    "t_startlp=%.3f cap=%.1f presolve=%d t_lp=%.3f t_move=%.3f "
                    "t_ftran=%.3f hits=%lld ticks=%.4g eff=%.3f time=%.3f "
                    "root_eff=%.3f max_dry=%.3f int_fixed=%d "
                    "int_row_viol=%d\n",
                    tag, src, st.start_obj, st.best_obj,
                    st.result, st.start_gap, st.min_gap, st.feas_lps,
                    st.feas_moves, st.t_feas, st.iters, st.moves, st.improving,
                    st.lps, (long long)st.lp_iters, st.ftran, st.t_best,
                    st.t_dual_start, st.t_start_lp, P.time_cap,
                    int(P.start_presolve), st.t_lp, st.t_move, st.t_ftran,
                    st.cache_hits, st.ticks, st.effort, double(dc.secs),
                    double(data_out->synthetic_ticks)
                      / double(det_ticks_per_sec()), st.max_dry,
                    st.int_fixed, st.int_row_viol);
          }
        r_.heur_.record_heur_result(
          {row, dc.found, dc.found ? dc.obj : Real(0), dc.secs});
        cands.push_back(std::move(dc));
        return true;
      }

      void
      KktHeuristics::dvs_root(std::vector<HeurCandidate>& cands,
                              const HighsCallbackOutput* data_out,
                              std::size_t first, Real beat,
                              const char* tag, const char* row)
      {
        const RootPrimalConfig& rpc = root_primal_config();
        if (!r_.heur_.features_.bilevel_dvs_seeded)
          return;
        // dvs_max_nnz: the seeded walk is DEAD on big models, so do not
        // pay its start LP there.  Measured over rpb-lean-434 and
        // rpb-mid-434 (434 instances each, 2026-09-27): above 10 000
        // presolved nonzeros the walk does 0 pivots and 1 LP in 97 of 97
        // calls on both runs -- median walk iterations collapse 153 (< 1k
        // nnz) -> 5 (1-10k) -> 0 (> 10k), median LPs 402 -> 94 -> 1 -- and
        // those calls carry 74.9 s, 91% of this lane's whole cost, for one
        // 0.15% move that owns no win.  The largest IMPROVING seeded call
        // sits at 4 174 nonzeros, so the threshold keeps 2.4x margin.  The
        // seeded lane's analogue of the lane's expensive-root-LP skip.
        {
          const HighsInt nnz = r_.model_.getLp().a_matrix_.value_.size();
          if (int64_t(nnz) > rpc.dvs_max_nnz)
            {
              if (rpc.log)
                std::fprintf(stderr, "%s result=skip-max-nnz nnz=%d "
                             "limit=%lld time=0.000\n", tag, int(nnz),
                             (long long)rpc.dvs_max_nnz);
              return;
            }
        }
        const HeurCandidate* src = nullptr;
        for (std::size_t i = first; i < cands.size(); ++i)
          {
            const HeurCandidate& c = cands[i];
            // user points never seed a built-in engine
            if (c.producer == HeurCandidate::Producer::kUser)
              continue;
            if (c.found && candidate_integral(c) && c.obj < beat
                && (!src || c.obj < src->obj))
              src = &c;
          }
        if (!src)
          return;
        // Universal early exit: the source (or the tree's incumbent) is
        // already within the solver's gap of the root bound.
        if (at_root_bound(double(src->obj))
            || at_root_bound(double(data_out->mip_primal_bound)))
          {
            if (rpc.log)
              std::fprintf(stderr, "%s src=%s src_obj=%.10g "
                           "result=skip-at-bound time=0.000\n",
                           tag, src->tag, double(src->obj));
            return;
          }
        // The source is the DVS lane's own point and the lane ended by
        // walking out its neighbourhood (dry / stuck / patience): the seeded
        // walk would restart at the same vertex and repeat the lane's walk.
        // A lane cut off by its cap or a numerically moved vertex
        // (move-infeasible) is still continued.
        if (std::strncmp(src->tag, "[dvs-rootlp", 11) == 0
            && r_.heur_.dvs_rootlp_walked_out_
            && double(src->obj) == r_.heur_.dvs_rootlp_best_)
          {
            if (rpc.log)
              std::fprintf(stderr, "%s src=%s src_obj=%.10g "
                           "result=skip-rootlp-walked time=0.000\n",
                           tag, src->tag, double(src->obj));
            return;
          }
        const RealVector z = src->full.empty()
          ? assemble_kkt_solution(src->xy, src->duals) : src->full;
        DualVertexSearch::Params P;
        P.time_cap = rpc.dvs_time;
        P.dry_secs = rpc.dvs_seeded_dry;
        dvs_call(cands, data_out, P, z, double(src->obj), tag, row, src->tag);
      }

      void
      KktHeuristics::dvs_from_rootlp(std::vector<HeurCandidate>& cands,
                                const HighsCallbackOutput* data_out,
                                double cap, bool presolve, bool ipm,
                                const char* row, const RealVector* from)
      {
        const RealVector& seed = from ? *from : r_.heur_.heur_root_seed_;
        if (Dimension(seed.size()) != ::beers::util::hgs_num_vars(r_.model_))
          return;
        const RootPrimalConfig& rpc = root_primal_config();
        // rows "dvs-rootlp" / "dvs-nopoint", and the same two runs from the
        // leader-lifted root point, "dvs-rootlp-lift" / "dvs-nopoint-lift"
        const bool rootlp = std::strncmp(row, "dvs-rootlp", 10) == 0;
        const bool lifted = std::strstr(row, "-lift") != nullptr;
        DualVertexSearch::Params P;
        P.time_cap = cap;
        P.start_presolve = presolve;
        P.dstart_ipm = ipm;
        P.dry_secs = rpc.dvs_dry;
        // The lane's dry window is relative: the time the walk took to its
        // last new best, floored at dvs_rootlp_dry_min and capped at
        // dvs_dry.  Measured on easy.txt: 71 lane calls spent 16.8 of
        // 23.1 effort seconds in the dry tail after their last improvement;
        // the general* wins improve last at ~0.01.
        if (rootlp)
          {
            P.dry_rel = 1.0;
            P.dry_min = rpc.dvs_rootlp_dry_min;
          }
        const char* tag = rootlp
          ? (lifted ? "[dvs-rootlp-lift]" : "[dvs-rootlp]")
          : (lifted ? "[dvs-nopoint-lift]" : "[dvs-nopoint]");
        if (!dvs_call(cands, data_out, P, seed, 1e300, tag, row))
          return;
        // A lifted run replaces the primary run's record only when it found
        // a strictly better point: the seeded walk starts from the best
        // point, so the record has to describe the run that produced it.
        if (rootlp && r_.heur_.dvs_
            && (!lifted
                || (cands.back().found
                    && double(cands.back().obj) < r_.heur_.dvs_rootlp_best_)))
          {
            const HeurCandidate& dc = cands.back();
            const char* res = r_.heur_.dvs_->stats().result;
            r_.heur_.dvs_rootlp_walked_out_ = dc.found
              && (std::strcmp(res, "dry") == 0 || std::strcmp(res, "stuck") == 0
                  || std::strcmp(res, "patience") == 0);
            r_.heur_.dvs_rootlp_best_ = dc.found ? double(dc.obj) : 1e300;
          }
      }

      void
      KktHeuristics::node_heuristics(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in)
      {
        if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
          std::cout << "[padm-node-debug] node query, published size="
                    << data_out->mip_solution.size() << "\n";
        stratcut_diag("node", data_out);
        // Warm-up gate for the node heuristics (PADM re-solve, user kNode
        // heuristics): hold off until the search has run past
        // BEERS_NODE_HEUR_START (default 5s). Easy instances finish inside
        // the warm-up and never pay; only genuinely hard instances, still
        // running after it, get node-level heuristic effort.
        const Real node_heur_start =
          Real(::beers::util::beers_env_number("BEERS_NODE_HEUR_START", 5));
        if (!r_.heur_.node_heur_off_ && r_.heur_.heur_clock(data_out) >= node_heur_start)
          {
            r_.heur_.node_heur_ran_this_call_ = false;
            r_.heur_.node_heur_improved_this_call_ = false;
            padm_run_node(data_out, data_in);
            // Hard-stop bookkeeping: only genuine RUNS (past each
            // heuristic's budget/backoff/dedup guards) count toward the
            // dry streak; a callback where both were skipped is not a
            // "dry pass".  An improvement resets the streak.
            //
            // NO-INCUMBENT EXEMPTION.  "No improvement" presupposes an
            // incumbent to improve: with best-sol = inf the test is
            // vacuously true on every pass, so the streak filled up and
            // permanently disabled the only remaining primal effort on
            // exactly the instances that never found a point (measured:
            // nidda_50_50 / mine-166-5_50_50, total heuristic time 0.07s of
            // 300s -- see the unsolved census in the review backlog).
            // Passes without an incumbent neither count nor reset; the
            // streak only runs once there is a solution to improve on.
            const bool have_incumbent =
              std::fabs(data_out->mip_primal_bound) < Real(1e30);
            if (r_.heur_.node_heur_dry_max_ > Count(0) &&
                r_.heur_.node_heur_ran_this_call_ && have_incumbent)
              {
                if (r_.heur_.node_heur_improved_this_call_)
                  r_.heur_.node_heur_dry_streak_ = Count(0);
                else if (++r_.heur_.node_heur_dry_streak_ >= r_.heur_.node_heur_dry_max_)
                  {
                    r_.heur_.node_heur_off_ = true;
                    if (::beers::util::beers_verbose())
                      std::cout << "[node-heur] no improvement in "
                                << r_.heur_.node_heur_dry_streak_
                                << " consecutive node passes -- disabling "
                                   "node heuristics for the rest of the "
                                   "solve\n";
                  }
              }
          }
        // User heuristics: OUTSIDE the built-ins' warm-up gate, dry-streak
        // bookkeeping and kill switch -- they have their own budget, their
        // own warm-up (HeuristicSchedule::node_start) and keep running after
        // the built-in node heuristics latch off.
        if (!r_.heur_.user_heuristics_.empty())
          user_run_node(data_out, data_in);
      }

      void
      KktHeuristics::ensure_rounding()
      {
        if (!r_.heur_.rounding_)
          {
            r_.heur_.rounding_.reset(new rounding::BilevelRounding(
              r_.model_, r_.compl_pairs_, r_.compl_row_pairs_,
              r_.compl_at_upper_, r_.compl_bound_val_));
            if (!r_.heur_.eff_lb_.empty())
              r_.heur_.rounding_->set_column_bounds(&r_.heur_.eff_lb_,
                                                    &r_.heur_.eff_ub_);
          }
      }

      void
      KktHeuristics::node_heur_scaffold(bool enabled, const HighsCallbackOutput* data_out,
                         const char* tag, Real& secs_acc, Count& runs,
                         Count& seen, Count& backoff, Count& nonimp,
                         const std::function<bool()>& prepare,
                         const std::function<int(Real, Real&)>& invoke)
      {
        if (!enabled)
          return;
        if (Dimension(data_out->mip_solution.size())
            != ::beers::util::hgs_num_vars(r_.model_))
          return;  // no point published for this dive
        const Real pool = Real(0.05) * r_.heur_.padm_opts_.bnb_time_limit;
        if (secs_acc >= pool || r_.heur_.node_heur_pool_exhausted())
          return;
        if ((++seen % backoff) != 0)
          return;
        if (!prepare())
          return;
        r_.heur_.node_heur_ran_this_call_ = true;  // committed to a real run
        const Real secs_before = secs_acc;
        Real injected_obj = Real(0);
        const int outcome = invoke(pool, injected_obj);
        if (outcome > 0)
          {
            r_.heur_.node_heur_improved_this_call_ = true;
            backoff = Count(1);
            nonimp = Count(0);
            if (::beers::util::beers_verbose())
              std::cout << tag << " run " << runs
                        << ": certified candidate " << injected_obj << " ("
                        << (secs_acc - secs_before) << "s, pool " << secs_acc
                        << "/" << pool << "s)\n";
          }
        else if (outcome == 0 && ++nonimp >= Count(2))
          {
            // self-throttle: repeated dry runs double the skip cadence
            backoff = std::min(Count(64), backoff * Count(2));
            nonimp = Count(0);
          }
        // outcome < 0: engine aborted; pool already charged by invoke, no
        // cadence bookkeeping.
      }

      bool
      KktHeuristics::point_integral(const RealVector& v) const
      {
        const HighsLp& lp = r_.model_.getLp();
        if (lp.integrality_.empty())
          return true;
        const Real tol = Real(1e-6);
        for (Index j = 0; j < Index(lp.integrality_.size()) &&
                          j < Index(v.size()); ++j)
          {
            if (lp.integrality_[j] == HighsVarType::kContinuous)
              continue;
            if (std::fabs(v[j] - std::round(v[j])) > tol)
              return false;
          }
        return true;
      }

      bool
      KktHeuristics::candidate_integral(const HeurCandidate& c) const
      {
        return point_integral(c.full.empty() ? c.xy : c.full);
      }

      bool
      KktHeuristics::try_candidate(HeurCandidate& c, HighsCallbackInput* data_in)
      {
        // A REJECTION is treated as final.  That is a POLICY, not a proven
        // property of the gate: repairAtFixedPrimal reuses a warm basis across
        // calls and its LP carries an iteration cap, so a re-ask could in
        // principle land on a different verdict (a kUnknown that resolves, or
        // the reverse).  Re-asking is not worth that -- it costs another
        // repair LP and, far more likely than not, repeats the same discard
        // report -- so the first answer stands.
        //
        // An ACCEPTANCE is re-offered every time, because the winner has to be
        // left ARMED and any candidate tried in between has disarmed the
        // buffer.  Re-offering the SAME point is cheap because the MIP side
        // caches its verdict keyed on the point -- but user_solution_cert_ is
        // a ONE-ENTRY cache, so that only holds while no OTHER candidate is
        // certified in between.  Interleaved candidates do evict it and do
        // re-solve the repair LP; inject_best's best-first order keeps that
        // rare rather than impossible.
        if (c.cert == HeurCandidate::Cert::kRejected)
          return false;
        // Name the lane BEFORE offering the point, so an accepted candidate
        // shows its own letter in the tree table's Src column instead of the
        // generic "X".  Root and node runs of a lane share a letter: the node
        // count in the same row already says which it was.
        if (c.producer == HeurCandidate::Producer::kUser)
          {
            // a user heuristic's own letter (HeuristicSchedule)
            data_in->user_solution_source = kSolutionSourceBilevelUser;
            data_in->user_solution_letter = c.letter;
          }
        else
          data_in->user_solution_source = source_for_tag(c.tag);
        bool accepted;
        if (!c.full.empty())
          accepted = data_in->trySolution(HighsInt(c.full.size()),
                                          c.full.data());
        else
          accepted = inject_padm_point(c.xy, c.duals, data_in, c.tag);
        c.cert = accepted ? HeurCandidate::Cert::kAccepted
                          : HeurCandidate::Cert::kRejected;
        return accepted;
      }

      void
      KktHeuristics::inject_best(std::vector<HeurCandidate>& cands,
                  HighsCallbackInput* data_in,
                  Real entry_bound)
      {
        // BEERS_HEUR_INJECT_DEBUG: who won the injection, and whether the win
        // CREATED the first feasible point or IMPROVED one that already
        // existed.  The distinction is not cosmetic -- both complementarity
        // probes are hard-gated on an incumbent existing, and `upper_limit`
        // only ever drops in addIncumbent, so a better incumbent is a
        // tighter cutoff and refutes strictly more pairs.  Any rule that
        // skips a producer therefore has to know which of the two it is
        // skipping.  stderr: CoutSilencer swallows cout on this path.
        const bool inj_dbg =
          ::beers::util::beers_env_on("BEERS_HEUR_INJECT_DEBUG", false);
        const bool had_point = std::fabs(entry_bound) < Real(1e30);
        // STABLE: on an exact tie the earlier producer is offered first, so
        // the "used" star is a fact about the run rather than about the sort
        // implementation.
        //
        // The motivating case turned out NOT to be a tie, and the check is
        // worth recording because the display hides it.  eil33-2_0_100 shows
        // round-cand and padm-root both as 817.2629 in the table, which looks
        // like PADM stealing credit for the polish's point.  At full
        // precision padm-root is 817.26287837555981 against round-cand's
        // 817.26287837556322 -- smaller by 3.4e-12, so it wins on merit.
        // Read objectives at 17 digits before concluding anything about ties
        // from this table.
        std::stable_sort(cands.begin(), cands.end(),
                  [](const HeurCandidate& a, const HeurCandidate& b)
                  { return a.obj < b.obj; });
        // User candidates not yet examined (the slot-end certification
        // stops at its first acceptance): at most kUserMaxCertifications of
        // them per injection, in case an accepted one's verdict flips.
        int user_unexamined = 0;
        for (HeurCandidate& c : cands)
          {
            if (!c.found)
              continue;
            if (!candidate_integral(c))
              continue;
            if (c.producer == HeurCandidate::Producer::kUser
                && c.cert == HeurCandidate::Cert::kUnknown
                && ++user_unexamined > kUserMaxCertifications)
              continue;
            if (try_candidate(c, data_in))
              {
                if (inj_dbg && had_point)
                  std::cerr << "[heur-inject] " << c.tag << " obj " << c.obj
                            << " IMPROVED entry-bound " << entry_bound
                            << " delta " << (entry_bound - c.obj) << "\n";
                else if (inj_dbg)
                  std::cerr << "[heur-inject] " << c.tag << " obj " << c.obj
                            << " CREATED (entry-bound inf)\n";
                // "[round-cand]" -> "round-cand" (table row name)
                r_.heur_.injected_heur_ = c.tag;
                if (r_.heur_.injected_heur_.size() >= 2 &&
                    r_.heur_.injected_heur_.front() == '[' &&
                    r_.heur_.injected_heur_.back() == ']')
                  r_.heur_.injected_heur_ =
                    r_.heur_.injected_heur_.substr(1, r_.heur_.injected_heur_.size() - 2);
                return;
              }
          }
      }


      KktHeuristics::HeurCandidate
      KktHeuristics::polish_candidate(const HeurCandidate& src,
                       const std::vector<HeurCandidate>& cands,
                       const HighsCallbackOutput* data_out,
                       const char* tag)
      {
        HeuristicManager::HeurRunning live_mark(r_.heur_, "Polish");
        HeurCandidate pc;
        pc.tag = tag;
        pc.producer = HeurCandidate::Producer::kRound;
        if (!src.found)
          return pc;
        // The improvement bar only counts INTEGRAL candidates: a fractional
        // one (uninjectable, see candidate_integral) carries a relaxation-
        // grade objective that would block recording the feasible point its
        // own polish produces -- exactly the case where the polish lane is
        // most valuable.  With no integral candidate the bar is +inf and any
        // feasible polish is kept.
        // `src` counts toward the bar, and it is NOT yet in `cands`: the
        // caller polishes at the point of production and pushes afterwards.
        // Scanning only `cands` made the very first call see an empty vector
        // and return without polishing -- which silently dropped the primary
        // pass's polish entirely and cost opm2-z7-s2_0_100 its -11259.2248389.
        Real best_obj = candidate_integral(src) ? src.obj : Real(1e300);
        for (const auto& c : cands)
          if (c.found && c.producer != HeurCandidate::Producer::kUser
              && candidate_integral(c))
            best_obj = std::min(best_obj, c.obj);
        ensure_rounding();

        // 5 s.  The cap was cut to 2 s on 2026-09-18 to contain round-cand's
        // cost after round-relax was removed; that was the wrong axis and it
        // is reverted here together with the producer gate below.
        //
        // What the cut cost: opm2-z7-s2_0_100 is the ONE instance in 434
        // where this lane changes the reported answer, and it runs
        // 1.73 / 1.80 / 1.08 s at caps 5 / 2 / 1 -- reporting
        // -11259.2248389 at 5 s and 2 s but -11026.9913784 at 1 s, i.e. back
        // to greedy-root's raw point.  A global cap taxes the lane that WORKS
        // in order to shorten the lane that cannot, and leaves the shipped
        // value one sample point from the cliff.  The producer gate removes
        // the futile work instead, so the cap no longer has to.
        //
        // The 5 s are effort seconds of the clock the cap was sized on.
        // Since 2026-11-16 the polish LP (presolve off) also books its PRICE /
        // CHUZC / CHUZR scans, so the same solve books more work:
        // honest / old = 1.086, the median over the 189 root polish runs of
        // the 2026-11-16 root census (326 cells, p10 1.038, p90 1.150).  The
        // cap keeps its allowance at that one measured ratio.  At 5 x 1 the
        // scan term cut air04_0_100's polish 5 of 5 seeds (old work 4.66-4.98
        // of 5.0) and its root incumbent with it (docs/determinism.md, "Size
        // effort budgets from deterministic quantities only").
        constexpr Real kPolishScanRatio = Real(1.086);
        const Real cap =
          r_.heur_.heur_budget(Real(5) * kPolishScanRatio, Real(1), data_out);

        const auto t0 = std::chrono::steady_clock::now();
        {
            const HeurCandidate& c = src;
            const RealVector vec = c.full.empty()
              ? assemble_kkt_solution(c.xy, c.duals)
              : c.full;
            // NEVER solve an aux Highs on the engine's thread: its
            // thread-local scheduler handle is the engine's j-thread
            // executor and a threads=1 instance errors against it
            // ("global scheduler has already been initialized").  A fresh
            // thread gets its own thread-local executor (this is also why
            // the greedy/rounding async lanes are safe).
            const Real wall_left = r_.heur_.wall_left(data_out);
            auto fut = std::async(std::launch::async,
              [&] { return r_.heur_.rounding_->run(vec, cap, wall_left); });
            bool ok = false;
            try { ok = fut.get(); }
            catch (const std::exception&) {}
            if (round2_diff_on())
              std::cerr << "[round2-diff] phase=cand src=" << c.tag
                        << " in=" << vec_fingerprint(vec)
                        << " found=" << (ok ? 1 : 0)
                        << " obj=" << std::setprecision(17)
                        << double(ok ? r_.heur_.rounding_->best_obj() : Real(1e300))
                        << " out="
                        << (ok ? vec_fingerprint(r_.heur_.rounding_->best_full())
                               : 0ULL)
                        << " src_obj=" << double(c.obj) << "\n";
            if (!ok)
              {
                // Record the FAILURE too.  The loop form this replaced used
                // `continue` and fell through to the accounting below; an
                // early return here skipped pc.secs AND the heur_results_ row,
                // so the expensive failure -- cap spent, nothing found --
                // vanished from both channels.  Measured on co-100_0_100: a
                // greedy candidate produced, the polish run, and no
                // round-cand line in the table or the attribution.
                pc.effort = Real(r_.heur_.rounding_->effort_used() / det_ticks_per_sec());
                pc.secs = std::chrono::duration<Real>(
                  std::chrono::steady_clock::now() - t0).count();
                r_.heur_.record_heur_result(
                  {std::string(tag).substr(1, std::strlen(tag) - 2),
                   false, Real(0), pc.secs});
                return pc;
              }
            const Real obj = r_.heur_.rounding_->best_obj();
            const Real tol =
              Real(1e-6) * std::max(Real(1), std::fabs(best_obj));
            // only worth keeping when it strictly improves on everything
            // already found (its source face optimum included)
            if (obj < best_obj - tol && obj < pc.obj)
              {
                pc.found = true;
                pc.obj = obj;
                pc.full = r_.heur_.rounding_->best_full();
                // Also keep the split halves: PADM's seed consumer
                // (warmstart_1st) takes xy/duals, not `full`.
                split_kkt_solution(pc.full, pc.xy, pc.duals);
              }
          }
        pc.effort = Real(r_.heur_.rounding_->effort_used() / det_ticks_per_sec());
        pc.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        r_.heur_.record_heur_result(
          {std::string(tag).substr(1, std::strlen(tag) - 2),
           pc.found, pc.found ? pc.obj : Real(0), pc.secs});
        return pc;
      }

      void
      KktHeuristics::stratcut_diag(const char* where, const HighsCallbackOutput* data_out)
      {
        if (!::beers::util::beers_env_on("BEERS_STRATCUT_DIAG", false))
          return;
        if (Dimension(data_out->mip_solution.size()) < r_.data_.num_primal_vars)
          return;
        if (std::string(where) == "node" && r_.heur_.sc_diag_nodes_ >= 20)
          return;
        bool structured = false;
        const Real viol = strategy_cuts::family_cut_violation(
          r_.model_, r_.data_, data_out->mip_solution, structured);
        if (!structured)
          {
            if (r_.heur_.sc_diag_nodes_ == 0)
              std::cout << "[stratcut-diag] family not present on this "
                           "instance\n";
            r_.heur_.sc_diag_nodes_ = 21;   // suppress further prints
            return;
          }
        std::cout << "[stratcut-diag] " << where
                  << " LP obj=" << data_out->objective_function_value
                  << " family-cut violation=" << viol
                  << (viol > Real(1e-6) ? "  (UNDER-SEPARATED)"
                                        : "  (at closure)") << "\n";
        if (std::string(where) == "node") ++r_.heur_.sc_diag_nodes_;
      }

      KktHeuristics::Real
      KktHeuristics::padm_penalty_auto() const
      {
        Real ul_scale = Real(0);
        for (Count p = 0; p < r_.data_.cu.num_nonzeros(); ++p)
          ul_scale = std::max(ul_scale, std::fabs(r_.data_.cu.value(p)));
        for (Count p = 0; p < r_.data_.du.num_nonzeros(); ++p)
          ul_scale = std::max(ul_scale, std::fabs(r_.data_.du.value(p)));
        Real ll_scale = Real(0);
        for (Count p = 0; p < r_.data_.dl.num_nonzeros(); ++p)
          ll_scale = std::max(ll_scale, std::fabs(r_.data_.dl.value(p)));
        return Real(64) * std::max(Real(1), ul_scale)
          / std::max(Real(1), ll_scale);
      }

      KktHeuristics::PadmSolver::Options
      KktHeuristics::padm_root_options(Real time_cap, Real wall_cap,
                                       Real penalty0) const
      {
        // Deterministic budget denomination (BEERS_DETERMINISTIC, default on):
        // the BUDGET is time_cap converted to synthetic ticks, and the
        // wall-clock limit is only the truncate-only OUTER deadline of the
        // solve (remaining -t budget), exactly like the node-level PADM run.
        // Handing time_cap itself to .time_limit made padm-root a race: on
        // a machine slower than the tick calibration the wall stop fires
        // first, and whether the run lands its feasible point before the
        // deadline depends on load / binary code layout (measured flip:
        // xuLarge1000-1, 119 vs 557 B&B nodes).
        const double budget_ticks = det_effort()
          ? double(time_cap) * det_ticks_per_sec()
          : 0.0;

        // Progress probe: abort a run that has closed ZERO ADM alternations.
        // 0.4 of what PADM is about to be given, AND an absolute ceiling --
        // the fraction alone is the wrong shape.
        //
        // The fraction was 0.25 while PADM work counted only factor ticks.
        // Since 2026-11 the measure also charges PRICE/CHUZC/CHUZR scan work
        // (the block clock of the block LPs), so a policy second is a wall second on
        // scan-heavy blocks too, and 0.25 no longer bought the wall the
        // probe was sized for: nursesched-sprint02_0_100's first
        // alternation (a 3523 x 10250 1st block, 15450 iterations) was cut
        // and root PADM lost 1089.5 / 1090.5 (B&B 5.2x).  A panel
        // (-t 300, seeds 0-4, both orders, fractions 0.25/0.33/0.4/0.5):
        // 0.33 restores 3 of 4 sprint02 seeds, 0.4 all of them (nodes
        // 1/1/286/1/176, the branch before), and on every espresso
        // instance whose root probe fires (air04-0.1, co-100, irp,
        // mushroom-best, neos-950242, nexp-150-20-8-5,
        // nursesched-medium-hint03, supportcase6, plus jarama) 0.4 changes
        // no incumbent (B&B 0.98-1.01, nodes 0.97-1.01); the dead runs pay
        // 1.0-2.0 s more wall.  (docs/determinism.md)
        //
        // The question the probe asks is "has the first alternation closed",
        // i.e. have two block LPs been solved.  That is a property of the
        // MODEL, not of the budget: no amount of extra allowance makes a
        // first alternation appear, and the cost of waiting for one is
        // absolute.  With the budget a fraction of the pool, the probe grew
        // with the pool and the dead runs got proportionally more expensive.
        // MEASURED on neos-5104907-jarama_0_100 (-t 300, second PADM block =
        // 672266 dual columns): iters=0 penalty_updates=0
        // improvement_rounds=0 either way -- 4.37 s from a small pool, 49.29 s
        // from a large one.  Identical verdict, 11x the price, and the new
        // soft pool would have made every large-budget run pay it.
        //
        // The ceiling only ever binds where the fraction was going to exceed
        // it, so on every instance whose old probe was under 10 s this is
        // bit-identical.  BEERS_PADM_PROBE=0 disarms the probe.
        const Real probe_frac =
          Real(::beers::util::beers_env_number("BEERS_PADM_PROBE", 0.4));
        constexpr Real probe_max = Real(10);
        const Real probe_secs = std::min(probe_frac * time_cap, probe_max);
        const double probe_ticks = probe_frac > Real(0)
          ? double(probe_secs) * det_ticks_per_sec()
          : 0.0;

        PadmSolver::Options padm_options;
        padm_options
          .time_limit(wall_cap)
          .tick_limit(budget_ticks)
          .max_iteration(IntValue(r_.heur_.padm_opts_.max_iteration))
          .initial_penalty_param(penalty0)
          .terminate_first_feasible(r_.heur_.padm_opts_.mode == 1)
          .objective_cut(r_.heur_.padm_opts_.mode == 3)
          // bounding is the B&B host's job
          .compute_hpr_bound(false)
          .probe_tick_limit(probe_ticks)
          // the fork's addIncumbent tests each pair side against the MIP
          // feasibility tolerance, so only near-exact KKT points survive
          .strong_duality_error_tol(Real(1e-8));
        return padm_options;
      }

      KktHeuristics::HeurCandidate
      KktHeuristics::padm_run_root(const HighsCallbackOutput* data_out,
                    Real& pass_best, Real min_cap,
                    const char* tag,
                    const char* row,
                    bool alt_seed)
      {
        HeuristicManager::HeurRunning live_mark(r_.heur_, "PADM");
        HeurCandidate cand;
        cand.tag = tag;
        cand.producer = HeurCandidate::Producer::kPadm;
        if (Dimension(data_out->mip_solution.size()) != ::beers::util::hgs_num_vars(r_.model_))
          return cand;  // no root point available

        RealVector root_primals(r_.data_.num_primal_vars);
        for (Index v = 0; v < r_.data_.num_primal_vars; ++v)
          root_primals[v] = data_out->mip_solution[v];

        // One paced run at a time: a second root pass (end of the root
        // without an incumbent) or the root of a restarted search continues
        // the paused run instead of starting another one on the same
        // instance.  A new run would drop the paused one's alternations,
        // and its stall rescue would replace the instance the paused run
        // still refers to.  The restart's reductions do not reach the run:
        // its blocks are built in the original space, so its iterate stays
        // a point of the model it searches.
        if (r_.heur_.paced_padm_)
          {
            PadmRunResult res = advance_paced_padm(data_out);
            cand.secs = res.secs;
            cand.effort = res.effort;
            r_.heur_.record_heur_result(
              {row, res.found, res.found ? res.obj : Real(0), res.secs});
            if (!res.found)
              return cand;
            pass_best = std::min(pass_best, res.obj);
            cand.found = true;
            cand.obj   = res.obj;
            cand.xy    = std::move(res.xy);
            cand.duals = std::move(res.duals);
            return cand;
          }

        // Penalty policy: the root run OPENS LOW (standalone value 1, better
        // basins) and keeps the scale-aware value as the stall fallback; a
        // user -Q value pins both.  The scale-aware value buys fast
        // feasibility at the cost of freezing the first basin.
        // (2026-08-09 measurements: docs/heuristics.md)
        const bool user_penalty = r_.heur_.padm_opts_.initial_penalty > Real(0);
        const Real penalty_auto = user_penalty ? Real(0) : padm_penalty_auto();
        const Real penalty0 = user_penalty ? r_.heur_.padm_opts_.initial_penalty : Real(1);
        // Node runs keep the scale-aware start: node LP re-seeds are
        // genuinely near-complementary, where the low-penalty ramp would
        // only stall.
        r_.heur_.padm_penalty0_ = user_penalty ? penalty0 : penalty_auto;

        Real time_cap = r_.heur_.padm_opts_.time_limit;
        // the budget of this run without the no-point override (below)
        Real point_cap = Real(-1);
        if (time_cap <= Real(0))
          {
            time_cap = r_.heur_.heur_pool_ > Real(0)
              ? r_.heur_.heur_pool_left()
              : Real(0.1) * r_.heur_.padm_opts_.bnb_time_limit;
            if (min_cap > time_cap)
              point_cap = r_.heur_.heur_budget(time_cap, Real(1), data_out);
            // `min_cap` is the caller's "no point exists yet" override: the
            // completions may have spent the whole soft pool without
            // producing anything, and a PADM run floored at 1 s is not an
            // attempt.  heur_budget still clamps it to the effort and the
            // wall clock actually left.
            time_cap = std::max(time_cap, min_cap);
          }
        time_cap = r_.heur_.heur_budget(time_cap, Real(1), data_out);

        PadmRunSpec spec;
        spec.time_cap = time_cap;
        // LIVE wall, not the callback-entry snapshot: PADM is engine #2 or
        // later, so a cap built from d->running_time would be counted from a
        // clock that stopped before the engines ahead of it ran.
        spec.wall_anchor = std::chrono::steady_clock::now();
        spec.wall_left = r_.heur_.wall_left(data_out);
        spec.wall_cap = det_effort() ? std::max(Real(0), spec.wall_left)
                                     : time_cap;
        spec.effort_left = r_.heur_.bnb_time_left(data_out);
        spec.penalty0 = penalty0;
        spec.penalty_auto = penalty_auto;
        spec.rescue = !user_penalty;
        spec.threads = IntValue(r_.heur_.padm_opts_.threads);
        // Deterministic mode: the budget binds INSIDE a block solve, as on
        // the lanes and node PADM.  The terminator judges the tick budget
        // only between solves, and the wall limit here is the -t deadline,
        // so one block solve could run to the deadline.  neos-1337307_0_100
        // seeds 1 and 2: after four penalty updates the 1st block (a primal
        // re-solve on costs up to 2e10) stalled 451715 iterations, 298 s of
        // the 300 s, charged 178 s against a 15 s pool.  Clamped at 1x the
        // remaining budget it stops at 15.0 s of work (26 s of wall).  A
        // solve that finishes inside the budget finishes exactly as before;
        // only a solve that crosses it is cut, where the run was over
        // budget anyway.  (docs/determinism.md, "Root-PADM work budget")
        spec.clamp_every = det_effort();
        // With MIP blocks the no-point override buys a first point, not the
        // improvement rounds after it (docs/heuristics.md, "PADM with MIP
        // blocks"): once the run holds a point its budget falls to what a
        // run with a point in hand gets.
        spec.point_cap = point_cap;

        const auto padm_t0 = std::chrono::steady_clock::now();

        // persistent: the value-function cut loop may have built the
        // instance already, and node runs re-invoke PADM on it, so all
        // later solves warm-start off the existing bases
        ensure_padm_problem();
        // A MIP 1st block reaches whatever budget it is given, and its
        // solves cost the same whether the tree is cheap or not: root PADM
        // runs on it are paced by the solve's own work so far (the
        // synthetic ticks of presolve, root LP and everything the solve did
        // before it), so that a tree that is cheap ends before they cost
        // much, and a hard one lets them run to their budget a little later
        // (advance_paced_padm; docs/heuristics.md, "Paced root runs").
        // Ticks are counted in both modes, so wall-clock mode is paced the
        // same way; there the run's budget stays its wall cap.
        const bool paced = r_.heur_.padm_problem_->first_block_is_mip();
        if (paced)
          spec.pace_ticks = std::max(
            0.0, double(data_out->synthetic_ticks) - r_.heur_.root_padm_ticks_);
        // greedy-first: a bilevel feasible point already exists, so PADM
        // starts in improvement mode -- seeded at that point and with the
        // 1st model cut below its value.  Folding it into the pass best
        // makes later improvement rounds cut against it too.
        const bool seeded = r_.heur_.have_greedy_seed_;
        const Real greedy_cut_rhs = r_.heur_.greedy_seed_obj_
          - Real(1e-4) * std::max(Real(1), std::fabs(r_.heur_.greedy_seed_obj_));
        if (seeded)
          {
            r_.heur_.padm_problem_->add_or_update_objective_cut(greedy_cut_rhs);
            pass_best = std::min(pass_best, r_.heur_.greedy_seed_obj_);
          }
        // PADM (alt) runs on the same persistent instance, which carries both
        // blocks' bases.  Inheriting the main run's END state coupled the
        // alternate seed to however the main run finished (changing
        // the main run's stall tail moved OR30x250-0.25_9's alt point on 3
        // of 5 seeds).  The main run records its state after its first ADM
        // iteration, and the alternate seed starts from that record: a fixed,
        // deterministic point that nothing later in the main run reads into.
        // Without a record (the main run did not complete an iteration) the
        // instance keeps its own bases, as before.  The objective cut row
        // and its rhs stay as the main run left them: the rhs moves only
        // when a point is found.  (docs/heuristics.md, "PADM (alt) warm
        // start")
        if (alt_seed)
          {
            const bool installed =
              r_.heur_.padm_problem_->restore_warm_state();
            if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
              std::cerr << "[padm-alt-warm] installed=" << installed << "\n";
          }
        else
          {
            r_.heur_.padm_problem_->drop_warm_state();
            spec.record_warm = true;
          }
        // Primal seed: the root (x, y), opening with the 2nd problem, as the
        // standalone PADM does.
        spec.seed = seeded ? &r_.heur_.greedy_seed_xy_ : &root_primals;
        spec.seed_first = true;
        spec.cut = seeded;
        spec.cut_rhs = greedy_cut_rhs;

        PadmRunResult res =
          padm_run_core(r_.heur_.padm_problem_, spec, pass_best, padm_t0);
        cand.secs = res.secs;   // also without a point: the no-point cap charges it
        cand.effort = res.effort;
        if (paced)
          r_.heur_.root_padm_ticks_ += res.ticks;
        r_.heur_.charge_heur_spent(det_effort() ? res.effort : res.secs);
        if (res.gave_up)
          {
            r_.heur_.record_heur_result({row, false, Real(0), res.secs});
            return cand;
          }

        r_.heur_.record_heur_result(
          {row, res.found, res.found ? res.obj : Real(0), res.secs});
        if (!res.found)
          return cand;
        cand.found = true;
        cand.obj   = res.obj;
        cand.xy    = std::move(res.xy);
        cand.duals = std::move(res.duals);
        return cand;
      }

      KktHeuristics::PadmRunResult
      KktHeuristics::padm_run_core(std::unique_ptr<PadmProblem>& slot,
                                   PadmRunSpec spec, Real& pass_best,
                                   std::chrono::steady_clock::time_point t0)
      {
        PadmRunResult res;
        const Index n_duals = r_.data_.num_ll_duals();
        const auto since = [](std::chrono::steady_clock::time_point a) {
          return std::chrono::duration<Real>(
            std::chrono::steady_clock::now() - a).count();
        };
        // the retry constructs a fresh solver (PadmHeuristic::reset runs
        // only in the constructor -- a second solve() on the same object
        // would inherit the stall counters that caused the give-up)
        std::unique_ptr<PadmSolver> padm_up(new PadmSolver(*slot));
        // Deterministic work of this call for the effort: the PADM
        // instance's cumulative simplex ticks, carried across the stall
        // rescue's rebuild of the instance.
        double padm_ticks = 0.0;
        double padm_ticks0 = slot->synthetic_ticks();
        const auto padm_ticks_now = [&]() {
          return padm_ticks + (slot->synthetic_ticks() - padm_ticks0);
        };
        const auto padm_effort = [&](Real wall_secs) {
          return det_effort() ? Real(padm_ticks_now() / det_ticks_per_sec())
                              : wall_secs;
        };
        PadmSolver::Options padm_options =
          padm_root_options(spec.time_cap, spec.wall_cap, spec.penalty0);
        padm_options.quiet(spec.quiet).clamp_every_solve(spec.clamp_every)
          .record_warm_state(spec.record_warm);
        if (det_effort() && spec.point_cap >= Real(0)
            && slot->first_block_is_mip())
          padm_options.point_tick_limit(
            std::max(1.0, double(spec.point_cap) * det_ticks_per_sec()));
        // A paced run pauses once it has spent its allowance (at least one
        // alternation in): pause_tick_limit counts from the attempt's start.
        const double pace_ticks =
          spec.pace_ticks >= 0.0 ? std::max(1.0, spec.pace_ticks) : 0.0;
        padm_options.pause_tick_limit(pace_ticks);
        const auto padm_attempt = [&](PadmSolver& p) {
          p.set_external_incumbent(pass_best);
          if (spec.seed_first)
            p.warmstart_1st(*spec.seed);
          else
            p.warmstart_2nd(*spec.seed);
          p.solve(padm_options);
        };
        // Fold this run's best into the pass best -- also on the give-up
        // path: a run that found a point and then threw has still found it.
        const auto note_pass_best = [&] {
          if (padm_up->best_upper_bound() < Real(1e40))
            pass_best = std::min(pass_best, padm_up->best_upper_bound());
        };
        const auto padm_giveup = [&] {
          note_pass_best();
          res.gave_up = true;
          res.secs = since(t0);
          res.effort = padm_effort(res.secs);
          res.ticks = padm_ticks_now();
          return res;
        };
        try
          {
            padm_attempt(*padm_up);
            // Low-open stall fallback: rerun once from the scale-aware start
            // when the low open gave up in the MAX_PENALTY_PARAM_REACHED
            // stall -- the case this rescue exists for.  A TIME-OUT is
            // excluded: `best_upper_bound() >= 1e40` alone cannot tell the two
            // apart, and on a model too large to complete a single ADM
            // iteration inside the cap the rescue rebuilds the whole PADM
            // instance and burns a second full cap for nothing.
            // (measurements: docs/heuristics.md)
            if (spec.rescue && padm_up->best_upper_bound() >= Real(1e40) &&
                padm_up->status_code() ==
                  ::beers::padm_heuristic::StatusCode::
                    MAX_PENALTY_PARAM_REACHED)
              {
                // The failed attempt poisoned the instance (re-solving on it
                // reproduces the stall or hits numerical trouble), so rebuild
                // the problem outright; the rescue gets the FULL original
                // cap, clamped against the remaining B&B budget.  On the
                // persistent instance the rebuild also hands node-level PADM
                // a clean instance.  (measured dead ends: docs/heuristics.md)
                const Real elapsed = since(t0);
                // A lane (clamp_every) has ONE tick budget: the rescue gets
                // what the first attempt left of it, in ticks, so whether
                // and how long it runs never depends on the wall.
                const Real rescue_cap = (spec.clamp_every || det_effort())
                  ? spec.time_cap - padm_effort(elapsed)
                  : std::min(spec.time_cap, spec.effort_left - elapsed);
                if (::beers::util::beers_env_on("BEERS_PADM_DEBUG",
                                                       false))
                  std::cerr << "[" << spec.dbg << "] stall give-up detected after "
                            << elapsed << "s, rescue at penalty="
                            << spec.penalty_auto << " cap=" << rescue_cap << "s\n";
                // The gate is in effort (ticks under BEERS_DETERMINISTIC),
                // never in wall: a lane's wall safety net covers the rescue
                // too, and a rescue it cuts is dropped with the lane.
                if (rescue_cap >= Real(1))
                  {
                    // Build the replacement instance locally and only adopt
                    // it once fully built: if the rebuild throws, the old
                    // instance must stay valid rather than end up null
                    // (else node-level PADM is silently disabled).
                    std::unique_ptr<PadmProblem> fresh =
                      build_padm_instance(spec.threads, spec.build,
                                          spec.quiet);
                    fresh->set_stop_flag(spec.stop);
                    // The rebuild counts against the lane's wall cap (+inf
                    // on the serial path, where the min is a no-op): take
                    // what is left AFTER it, so the rescue cannot overrun
                    // the cap by the build time.
                    const Real run_wall_left =
                      std::max(Real(0), spec.run_wall_cap - since(t0));
                    // same denomination as the first attempt: budget in
                    // ticks (det mode), wall stays the outer deadline
                    const Real wall_left_now =
                      spec.wall_left - since(spec.wall_anchor);
                    padm_options
                      .initial_penalty_param(spec.penalty_auto)
                      .time_limit(std::min(run_wall_left, det_effort()
                        ? std::max(Real(0), wall_left_now)
                        : rescue_cap))
                      .tick_limit(det_effort()
                        ? double(rescue_cap) * det_ticks_per_sec()
                        : 0.0);
                    // the rebuild drops the greedy-first cut with the old
                    // instance; re-arm it or the rescue searches the uncut
                    // HPR and can only re-find the seeded point
                    if (spec.cut)
                      fresh->add_or_update_objective_cut(spec.cut_rhs);
                    padm_ticks += slot->synthetic_ticks() - padm_ticks0;
                    padm_ticks0 = fresh->synthetic_ticks();
                    if (pace_ticks > 0.0)
                      padm_options.pause_tick_limit(
                        std::max(1.0, pace_ticks - padm_ticks));
                    slot = std::move(fresh);
                    padm_up.reset(new PadmSolver(*slot));
                    padm_attempt(*padm_up);
                  }
              }
          }
        catch (const beers::util::DefaultException&)
          {
            return padm_giveup();
          }
        catch (const std::exception&)
          {
            return padm_giveup();
          }
        note_pass_best();
        PadmSolver& padm = *padm_up;
        if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
          std::cerr << "[" << spec.dbg << "] iters=" << padm.iteration()
                    << " penalty_updates=" << padm.penalty_updates()
                    << " improvement_rounds=" << padm.improvement_rounds()
                    << " exit=" << PadmSolver::exit_msg(padm.status_code())
                    << " limit=" << PadmSolver::stop_limit_name(padm.stop_limit())
                    << " ticks_used=" << padm.ticks_used()
                    << " tick_limit=" << padm_options.tick_limit()
                    << " clamp=" << (padm_options.clamp_every_solve()
                                     ? padm_options.clamp_factor() : 0.0)
                    << "x wall=" << since(t0)
                    << "\n";

        res.secs = since(t0);
        res.effort = padm_effort(res.secs);
        res.ticks = padm_ticks_now();
        RealVector xy = padm.primal_solution();
        RealVector duals = padm.incumbent_solution_2nd();
        res.wall_cut =
          padm.stop_limit() == PadmSolver::StopLimit::WALL;
        res.found = padm.best_upper_bound() < Real(1e40)
          && Index(xy.size()) >= r_.data_.num_primal_vars
          && Index(duals.size()) == n_duals;
        if (res.found)
          {
            res.obj   = padm.best_upper_bound();
            res.xy    = std::move(xy);
            res.duals = std::move(duals);
          }
        res.paused = padm.stop_limit() == PadmSolver::StopLimit::PAUSE;
        if (res.paused)
          {
            // The run waits for the solve to catch up; the budgets it has
            // left are the ones it was given, less what this call spent.
            HeuristicManager& H = r_.heur_;
            const double used = padm.ticks_used();
            H.paced_padm_options_ = padm_options;
            H.paced_padm_ticks_left_ = padm_options.tick_limit() > 0.0
              ? std::max(1.0, padm_options.tick_limit() - used) : 0.0;
            H.paced_padm_point_left_ = padm_options.point_tick_limit() > 0.0
              ? std::max(1.0, padm_options.point_tick_limit() - used) : 0.0;
            // wall-clock mode: the run's budget is its wall cap
            H.paced_padm_wall_left_ = det_effort() ? 0.0
              : std::max(0.0, double(spec.time_cap) - double(res.secs));
            H.paced_padm_best_ = res.found ? double(res.obj) : 1e300;
            H.paced_padm_dbg_ = spec.dbg;
            H.paced_padm_ = std::move(padm_up);
          }
        return res;
      }

      KktHeuristics::PadmLaneSpec
      KktHeuristics::padm_lane_spec(const HighsCallbackOutput* data_out,
                                    bool seed_duals, bool scale_aware,
                                    const char* tag,
                                    const std::atomic<bool>* stop,
                                    const RealVector& root_point,
                                    const PadmBuildInputs& build) const
      {
        PadmLaneSpec L;
        L.seed_duals = seed_duals;
        L.scale_aware = scale_aware;
        L.tag = tag;
        L.root_point = &root_point;
        // The pass-entry soft pool -- not its leftovers, and never charged
        // back -- clamped like every engine to the effort and wall left.
        Real cap = r_.heur_.padm_opts_.time_limit;
        if (cap <= Real(0))
          cap = r_.heur_.heur_pool_ > Real(0)
            ? r_.heur_.heur_pool_
            : Real(0.1) * r_.heur_.padm_opts_.bnb_time_limit;
        L.time_cap = r_.heur_.heur_budget(cap, Real(1), data_out);
        L.effort_left = r_.heur_.bnb_time_left(data_out);
        L.wall_anchor = std::chrono::steady_clock::now();
        L.wall_left = r_.heur_.wall_left(data_out);
        L.build = &build;
        L.stop = stop;
        return L;
      }

      KktHeuristics::HeurCandidate
      KktHeuristics::padm_run_lane(const PadmLaneSpec& L)
      {
        HeuristicManager::HeurRunning live_mark(r_.heur_, "PADM");
        HeurCandidate cand;
        cand.tag = L.tag;
        cand.producer = HeurCandidate::Producer::kPadm;
        const auto t0 = std::chrono::steady_clock::now();
        const auto since_t0 = [&] {
          return std::chrono::duration<Real>(
            std::chrono::steady_clock::now() - t0).count();
        };
        // Everything below may throw -- a bad_alloc building the instance
        // on a large model included.  A lane that fails yields no
        // candidate; it never unwinds into the pass that joins it.
        try
          {
            // fresh thread: threads = 1 is this thread's own scheduler
            std::unique_ptr<PadmProblem> problem =
              build_padm_instance(IntValue(1), L.build, true);
            problem->set_stop_flag(L.stop);
            if (!problem->stop_requested())
              {
                const Index n_duals = r_.data_.num_ll_duals();
                const bool seed_first = !L.seed_duals;
                const RealVector& root = *L.root_point;
                RealVector seed;
                if (seed_first)
                  seed.assign(root.begin(),
                              root.begin() + r_.data_.num_primal_vars);
                else
                  seed.assign(root.begin() + r_.first_dual_var_idx_,
                              root.begin() + r_.first_dual_var_idx_ + n_duals);

                const bool user_penalty =
                  r_.heur_.padm_opts_.initial_penalty > Real(0);
                const bool scale_aware = L.scale_aware;
                PadmRunSpec spec;
                spec.seed = &seed;
                spec.seed_first = seed_first;
                spec.penalty_auto =
                  user_penalty ? Real(0) : padm_penalty_auto();
                spec.penalty0 = user_penalty
                  ? r_.heur_.padm_opts_.initial_penalty
                  : (scale_aware ? spec.penalty_auto : Real(1));
                // A rescue shares this run's work account and global
                // deadline, including replacement model construction.
                spec.rescue = !user_penalty && !scale_aware;
                spec.time_cap = L.time_cap;
                spec.wall_anchor = L.wall_anchor;
                spec.wall_left = L.wall_left;
                // Under work budgets a lane has no wall cap of its own,
                // whether it runs beside the chain at -j >= 2 or as the
                // opt-in sequential lane at -j 1: only the global deadline
                // can truncate it.  Wall mode keeps the historical relative
                // wall guard.
                const Real lane_cap = det_effort()
                  ? std::numeric_limits<Real>::infinity()
                  : std::max(Real(1), kLaneWallFactor * L.time_cap);
                spec.run_wall_cap = lane_cap;
                const Real wall_left_now = L.wall_left
                  - std::chrono::duration<Real>(
                      std::chrono::steady_clock::now()
                      - L.wall_anchor).count();
                spec.wall_cap = std::max(Real(0),
                  std::min(det_effort() ? wall_left_now
                                        : L.time_cap,
                           lane_cap - since_t0()));
                spec.effort_left = L.effort_left;
                spec.threads = IntValue(1);
                spec.build = L.build;
                spec.stop = L.stop;
                spec.quiet = true;
                spec.clamp_every = true;
                // "[padm-dual-first]" -> "padm-dual-first-dbg"
                const std::string tag(L.tag);
                spec.dbg = tag.substr(1, tag.size() - 2) + "-dbg";
                if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
                  std::cerr << "[" << spec.dbg << "] mip_1st="
                            << (problem->first_block_is_mip() ? 1 : 0)
                            << " budget=" << L.time_cap
                            << "s wall_cap=" << spec.run_wall_cap << "s\n";
                Real lane_best = std::numeric_limits<Real>::infinity();
                PadmRunResult res =
                  padm_run_core(problem, spec, lane_best, t0);
                cand.effort = res.effort;
                cand.wall_cut = res.wall_cut;
                if (res.found)
                  {
                    cand.found = true;
                    cand.obj   = res.obj;
                    cand.xy    = std::move(res.xy);
                    cand.duals = std::move(res.duals);
                  }
              }
          }
        catch (...)
          {
            cand.found = false;
            cand.obj = Real(1e300);
            cand.xy.clear();
            cand.duals.clear();
          }
        // the instance is gone by here: its teardown is lane time too
        cand.secs = since_t0();
        return cand;
      }

      bool
      KktHeuristics::greedy_compute_root(const HighsCallbackOutput* data_out)
      {
        HeuristicManager::HeurRunning live_mark(r_.heur_, "Completion");
        // Runs on the async lane.  greedy_secs_ is lane-local until the
        // join (the caller reads it only through greedy_candidate, after
        // .get()); reset it here so an early bail-out cannot leave a STALE
        // time from a previous run for the join-side charge to re-bill.
        r_.heur_.greedy_secs_ = Real(0);
        if (!r_.heur_.greedy_)
          return false;
        if (Index(data_out->mip_solution.size()) < r_.data_.num_primal_vars)
          return false;

        const Real ub = data_out->mip_primal_bound;
        const Real incumbent =
          (std::fabs(ub) < Real(1e30)) ? ub : Real(1e300);

        std::vector<Real> leader(r_.data_.ul_num_primal_vars, Real(0));
        for (Index v = 0; v < r_.data_.ul_num_primal_vars; ++v)
          leader[v] = data_out->mip_solution[v];
        // BUDGET.  The COMPLETION is UNCAPPED: bounded by the wall deadline
        // (and the effort left) and by nothing else.  It is one follower LP
        // at one seed, so it cannot expand to fill a budget -- and a follower
        // LP cut off mid-solve yields NOTHING, which is the entire mechanism
        // behind the no-primal instances (`follower status 8`, then
        // `greedy-root --`).  Truncating it does not save work, it destroys
        // the work already done.  Its cost still ACCRUES to heur_spent_ --
        // on the MAIN thread at the join (greedy_candidate), not here: this
        // function runs on the async lane, and heur_spent_ is main-writer
        // only (see the field's note in heuristic_manager.h).
        const Real cap = r_.heur_.heur_budget(
          r_.heur_.padm_opts_.bnb_time_limit, Real(1), data_out);
        // Stop greedy the moment its point attains the root bound: the rule
        // the pass applies between heuristics, applied inside the one
        // heuristic that would otherwise keep sweeping to fill its budget.
        //
        // at_root_bound is a predicate on a candidate's objective and greedy
        // wants a THRESHOLD, which is why this is a separate expression --
        // but it is built from the same two constants, and deliberately NOT
        // from `rel * max(1, |lb|)`: that form grants an absolute 1e-4 below
        // |lb| = 1 which the solver does not, and it is the mistake
        // at_root_bound's own comment exists to warn about.
        //
        // NOT monotone in the old form's direction, despite an earlier claim
        // here that it "can only make greedy sweep longer".  At the defaults
        // it is identical for |lb| >= 1 and tighter below, but with
        // mip_rel_gap = 0 (prove exact optimality) the old threshold was lb
        // itself while this one is lb + mip_abs_gap, and whenever
        // mip_abs_gap > rel * |lb| this one is looser -- greedy then stops
        // EARLIER.  Sound either way, and that is the point of using the
        // solver's own two constants: a point inside them is one
        // computeNewUpperLimit would accept, so the sweep that stops is work
        // the solver was going to call finished.
        const Real target =
          (std::fabs(r_.heur_.root_dual_bound_) < Real(1e30))
            ? r_.heur_.root_dual_bound_
                + Real(std::max(opt_gap_tol()
                                  * std::fabs(double(r_.heur_.root_dual_bound_)),
                                abs_gap_tol()))
            : -std::numeric_limits<Real>::infinity();
        const auto t0 = std::chrono::steady_clock::now();
        // A throw out of run() used to unwind across the std::async and get
        // discarded by the caller's `catch (...) {}`, leaving greedy_secs_ at
        // its initial 0 -- so a hard exception printed EXACTLY like an honest
        // "ran, found nothing": `greedy-root -- 0.0000`.  That is what hid
        // the -inf seed bug on satellites2-40_0_100.  Catch it where the
        // timing lives, and say so on stderr (CoutSilencer only redirects
        // cout).
        // Hard wall deadline for greedy's LPs: whatever the solver itself has
        // left.  `cap` is tick-denominated and HiGHS enforces against a wall
        // clock, so without this the LPs are never bounded by the real
        // remaining time (see BilevelGreedy::set_wall_deadline).
        r_.heur_.greedy_->set_wall_deadline(r_.heur_.wall_left(data_out));
        r_.heur_.greedy_->set_tick_budget(det_effort()
          ? double(cap) * det_ticks_per_sec() : 0.0);
        bool found = false;
        try
          {
            found = r_.heur_.greedy_->run(leader, incumbent, cap, target);
          }
        catch (const std::exception& e)
          {
            std::cerr << "[greedy-root] aborted by exception: " << e.what()
                      << "\n";
            found = false;
          }
        r_.heur_.greedy_secs_ = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
          {
            // The completion's budget line: what it was given, what it
            // booked, and where the work went (follower / HPR / dual LP).
            const auto& g = *r_.heur_.greedy_;
            std::cerr << "[greedy-budget] cap=" << cap
                      << "s pool_left=" << r_.heur_.heur_pool_left()
                      << "s tick_limit=" << (det_effort()
                           ? double(cap) * det_ticks_per_sec() : 0.0)
                      << " ticks_used=" << g.ticks_used()
                      << " work=" << g.ticks_used() / det_ticks_per_sec()
                      << "s wall=" << r_.heur_.greedy_secs_ << "s found="
                      << (found ? 1 : 0);
            static const char* const kName[3] = {"foll", "hpr", "dual"};
            for (int k = 0; k < 3; ++k)
              {
                const auto& t = g.tally(k);
                std::cerr << " " << kName[k] << "=" << t.solves << "/"
                          << t.iters << "it/" << t.ticks << "t/" << t.secs
                          << "s/ws" << t.work_stops << "/sp" << t.specialised;
              }
            std::cerr << "\n";
          }
        return found;
      }

      KktHeuristics::HeurCandidate
      KktHeuristics::greedy_candidate(bool found, const char* tag,
                        const char* row)
      {
        HeurCandidate c;
        c.tag = tag;
        c.producer = HeurCandidate::Producer::kGreedy;
        c.secs = r_.heur_.greedy_secs_;
        // The lane's pool charge lands HERE: every lane join is followed by
        // exactly one greedy_candidate call on the main thread, so this is
        // once per run, after the future's synchronization, and it cannot
        // race the seed-pass rewind (greedy_compute_root resets greedy_secs_
        // on entry, so a bailed-out lane charges 0).
        c.effort = r_.heur_.greedy_ && r_.heur_.greedy_secs_ > Real(0)
          ? Real(r_.heur_.greedy_->ticks_used() / det_ticks_per_sec()) : Real(0);
        r_.heur_.charge_heur_spent(det_effort() ? c.effort : c.secs);
        if (!r_.heur_.greedy_)
          return c;
        const Real obj = found ? r_.heur_.greedy_->best_obj() : Real(0);
        r_.heur_.record_heur_result({row, found, obj, r_.heur_.greedy_secs_});
        // The completion's own accounting, on stderr: CoutSilencer swallows
        // cout on this path.
        if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false) ||
            ::beers::util::beers_verbose())
          std::cerr << "[greedy-sel] totals: checked "
                    << r_.heur_.greedy_->sel_checked() << ", violated "
                    << r_.heur_.greedy_->sel_violated() << ", selected "
                    << r_.heur_.greedy_->sel_ok() << ", fallback "
                    << r_.heur_.greedy_->sel_fallback() << "\n";
        if (::beers::util::beers_env_on("BEERS_FC_DEBUG", false))
          std::cerr << "[greedy-root] seed=" << r_.heur_.greedy_->completion_seed()
                    << " coupling_rows=" << r_.heur_.greedy_->fc_num_elastic()
                    << " hpr=" << r_.heur_.greedy_->hpr_secs()
                    << "s total=" << r_.heur_.greedy_secs_ << "s\n";
        if (!found)
          return c;

        RealVector xy(r_.heur_.greedy_->best_primal().begin(),
                       r_.heur_.greedy_->best_primal().end());
        RealVector duals(r_.heur_.greedy_->best_duals().begin(),
                          r_.heur_.greedy_->best_duals().end());
        // NO SIGN GUESS.  This used to negate the whole dual vector and keep
        // whichever sign gave the smaller |strong-duality residual|.  That is
        // self-defeating three times over:
        //
        //  - it can only fire when the duals are NOT SD-consistent, i.e. on
        //    exactly the candidate the repair LP exists to rescue;
        //  - BilevelGreedy::extract_duals builds lambda >= 0 by construction
        //    (bound duals through max(0, +-rc), row duals as -y_H for the
        //    <=-normalised follower rows), so negating a vector with any
        //    strictly positive entry produces one that violates the KKT
        //    model's lambda >= 0 columns and is rejected at the
        //    user-solution gate;
        //  - the negation also undoes the C1.d aggregation extract_duals
        //    deliberately applied.
        //
        // Measured over 62 curated instances at TL 60 (50 greedy candidates):
        // the flip fired 0 times, and every one of the 50 dual vectors had a
        // strictly positive entry -- so the flipped vector would have been
        // inadmissible in all 50.  The guess was dead code carrying a live
        // hazard.  (backlog 4.3)
        c.found = true;
        c.obj   = obj;
        c.xy    = std::move(xy);
        c.duals = std::move(duals);
        return c;
      }

      KktHeuristics::PadmRunResult
      KktHeuristics::advance_paced_padm(const HighsCallbackOutput* data_out)
      {
        PadmRunResult res;
        HeuristicManager& H = r_.heur_;
        if (!H.paced_padm_)
          return res;
        // The mark: the solve's work so far, in synthetic ticks.  Up to it
        // the paused run continues; the pause test runs between
        // alternations, so a part of the run ends at most one alternation
        // past it.
        const double allowance =
          double(data_out->synthetic_ticks) - H.root_padm_ticks_;
        if (!(allowance > 0.0))
          return res;
        const auto t0 = std::chrono::steady_clock::now();
        PadmSolver& p = *H.paced_padm_;
        PadmSolver::Options opts = H.paced_padm_options_;
        opts.tick_limit(H.paced_padm_ticks_left_)
          .point_tick_limit(H.paced_padm_point_left_)
          .pause_tick_limit(std::max(1.0, allowance))
          .time_limit(std::max(Real(0), det_effort()
            ? H.wall_left(data_out)
            : std::min(H.wall_left(data_out), Real(H.paced_padm_wall_left_))));
        const Real ub = data_out->mip_primal_bound;
        if (std::fabs(ub) < Real(1e30))
          p.set_external_incumbent(ub);
        bool failed = false;
        try
          {
            p.continue_run(opts);
          }
        catch (const std::exception&)
          {
            failed = true;
          }
        const double used = p.ticks_used();
        res.secs = std::chrono::duration<Real>(
          std::chrono::steady_clock::now() - t0).count();
        res.ticks = used;
        res.effort = det_effort() ? Real(used / det_ticks_per_sec()) : res.secs;
        // charged like the run's first part: root PADM ticks, the run's own
        // budgets and the heuristic pool
        H.root_padm_ticks_ += used;
        if (H.paced_padm_ticks_left_ > 0.0)
          H.paced_padm_ticks_left_ = std::max(1.0, H.paced_padm_ticks_left_ - used);
        if (H.paced_padm_point_left_ > 0.0)
          H.paced_padm_point_left_ = std::max(1.0, H.paced_padm_point_left_ - used);
        if (!det_effort())
          H.paced_padm_wall_left_ =
            std::max(0.0, H.paced_padm_wall_left_ - double(res.secs));
        H.charge_heur_spent(res.effort);
        res.paused = !failed && p.stop_limit() == PadmSolver::StopLimit::PAUSE;
        res.gave_up = failed;
        if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
          std::cerr << "[" << H.paced_padm_dbg_ << "] continued at work "
                    << double(data_out->synthetic_ticks) / det_ticks_per_sec()
                    << "s: iters=" << p.iteration() << " exit="
                    << PadmSolver::exit_msg(p.status_code()) << " limit="
                    << PadmSolver::stop_limit_name(p.stop_limit())
                    << " ticks_used=" << used << " spent="
                    << H.root_padm_ticks_ / det_ticks_per_sec() << "s best="
                    << p.best_upper_bound() << "\n";
        const Real best = p.best_upper_bound();
        if (!failed && best < Real(1e40) && best < Real(H.paced_padm_best_))
          {
            RealVector xy = p.primal_solution();
            const RealVector& duals = p.incumbent_solution_2nd();
            if (Index(xy.size()) >= r_.data_.num_primal_vars
                && Index(duals.size()) == r_.data_.num_ll_duals())
              {
                H.paced_padm_best_ = double(best);
                res.found = true;
                res.obj = best;
                res.xy = std::move(xy);
                res.duals = duals;
              }
          }
        if (!res.paused)
          H.paced_padm_.reset();
        return res;
      }

      void
      KktHeuristics::continue_paced_padm(const HighsCallbackOutput* data_out,
                                         HighsCallbackInput* data_in)
      {
        HeuristicManager& H = r_.heur_;
        PadmRunResult res = advance_paced_padm(data_out);
        if (res.found)
          {
            H.paced_padm_xy_ = std::move(res.xy);
            H.paced_padm_duals_ = std::move(res.duals);
          }
        // Its newest point goes to the tree when the callback's injection
        // is still free and the tree does not hold a better one; otherwise
        // it waits for the next callback.
        const Real ub = data_out->mip_primal_bound;
        const bool have_ub = std::fabs(ub) < Real(1e30);
        if (H.paced_padm_xy_.empty())
          return;
        if (have_ub && !(Real(H.paced_padm_best_) < ub))
          {
            H.paced_padm_xy_.clear();
            H.paced_padm_duals_.clear();
            return;
          }
        if (data_in->user_has_solution)
          return;
        inject_padm_point(H.paced_padm_xy_, H.paced_padm_duals_, data_in,
                          "[padm-root]");
        H.paced_padm_xy_.clear();
        H.paced_padm_duals_.clear();
      }

      void
      KktHeuristics::padm_run_node(const HighsCallbackOutput* data_out,
                      HighsCallbackInput* data_in)
      {
        // With the built-in ROOT heuristics or root PADM off no root PADM run
        // built the persistent instance; node PADM is not a root heuristic,
        // so it builds the instance at its first run instead (prepare below).
        const bool lazy_build =
          (!r_.heur_.builtin_root_ || !r_.heur_.padm_opts_.root)
          && !r_.heur_.padm_problem_
          && !r_.heur_.padm_lazy_failed_;
        // A paused root run holds the shared instance: node PADM waits.
        node_heur_scaffold(
          r_.heur_.padm_opts_.node_freq > 0 && !r_.heur_.paced_padm_
            && (bool(r_.heur_.padm_problem_) || lazy_build), data_out,
          "[padm-node]", r_.heur_.padm_node_secs_, r_.heur_.padm_node_runs_,
          r_.heur_.padm_node_seen_, r_.heur_.padm_node_backoff_, r_.heur_.padm_node_nonimp_,
          [&] {
            // no dedup: PADM re-seeds from every point
            if (!r_.heur_.padm_problem_)
              {
                // latched: a build that fails is not retried every fire
                try { ensure_padm_problem(); }
                catch (const std::exception&) {}
                if (!r_.heur_.padm_problem_)
                  {
                    r_.heur_.padm_lazy_failed_ = true;
                    return false;
                  }
                // the opening penalty padm_run_root would have left behind
                const bool user_penalty =
                  r_.heur_.padm_opts_.initial_penalty > Real(0);
                r_.heur_.padm_penalty0_ = user_penalty
                  ? r_.heur_.padm_opts_.initial_penalty
                  : padm_penalty_auto();
              }
            return bool(r_.heur_.padm_problem_);
          },
          [&](Real pool, Real& injected_obj) -> int {
            RealVector node_primals(r_.data_.num_primal_vars);
            for (Index v = 0; v < r_.data_.num_primal_vars; ++v)
              node_primals[v] = data_out->mip_solution[v];

            // pin the objective cut to the incumbent: any point PADM finds
            // below it is an improvement by construction
            const Real ub = data_out->mip_primal_bound;
            const bool have_ub = std::fabs(ub) < Real(1e30);
            if (have_ub)
              r_.heur_.padm_problem_->add_or_update_objective_cut(
                ub - Real(1e-4) * std::max(Real(1), std::fabs(ub)));

            // BEERS_PADM_NODE_TRACE: per-run start-point census and outcome
            // (complementarity of the published node point, PADM result).
            static const bool trace_on =
              ::beers::util::beers_env_on("BEERS_PADM_NODE_TRACE", false);
            double tr_obj = 0, tr_maxprod = 0, tr_lmass = 0;
            long tr_both = 0, tr_lnz = 0, tr_snz = 0;
            if (trace_on)
              {
                const auto& lp = r_.model_.getLp();
                for (Index v = 0; v < Index(lp.num_col_) &&
                       v < Index(data_out->mip_solution.size()); ++v)
                  tr_obj += lp.col_cost_[v] * data_out->mip_solution[v];
                for (size_t k = 0; k < r_.compl_pairs_.size(); ++k)
                  {
                    const auto& p = r_.compl_pairs_[k];
                    const double x = data_out->mip_solution[p.first];
                    const double s = r_.compl_at_upper_[k]
                      ? double(r_.compl_bound_val_[k]) - x
                      : x - double(r_.compl_bound_val_[k]);
                    const double l = std::fabs(data_out->mip_solution[p.second]);
                    tr_lmass += l;
                    if (l > 1e-6) ++tr_lnz;
                    if (std::fabs(s) > 1e-6) ++tr_snz;
                    if (l > 1e-6 && std::fabs(s) > 1e-6) ++tr_both;
                    tr_maxprod = std::max(tr_maxprod, std::fabs(s) * l);
                  }
              }
            const auto padm_t0 = std::chrono::steady_clock::now();
            const long long clamp_hits0 = r_.heur_.padm_problem_->clamp_hits();
            PadmNodeSolver padm(*r_.heur_.padm_problem_);
            typename PadmNodeSolver::Options padm_options;
            // The wall-clock budget this run would have got.  The time limit
            // is frequently the binding stop, so deterministic mode must
            // REPLACE it with an equivalent budget (same seconds converted
            // to synthetic ticks) rather than drop it.
            // (measurement: docs/determinism.md)
            const Real padm_budget_secs =
              r_.heur_.heur_budget(pool - r_.heur_.padm_node_secs_, Real(1), data_out);
            // Deterministic mode has no relative wall cap: the global
            // deadline is the only wall stop, so the work budget must bind
            // inside a block solve too.  Judged only between solves, one
            // block solve ran to the deadline (neos-1337307_0_100: 288 s of
            // node heuristics in 2 runs).  How hard it binds depends on
            // whether the search already holds an incumbent (the MIP's
            // primal bound at this callback, deterministic in serial det
            // mode):
            //  - with one, PADM's point is only an improvement candidate:
            //    clamp at the remaining budget (factor 1);
            //  - without one, the point is worth finishing, and a PADM block
            //    LP is a penalty subproblem, not the node relaxation, so its
            //    being hard says nothing about the tree: only the safety
            //    clamp kNodePadmSafetyClampFactor x the remaining budget,
            //    which normal LP block solves never reach.  A MIP 1st block
            //    reaches any budget it is given (one solve took 37 s without
            //    a point on neos-950242_0_100 under -r mip-lp), so it gets
            //    factor 1 too (docs/heuristics.md, "PADM with MIP blocks").
            // (docs/determinism.md, "Node-PADM work budget")
            const double padm_budget_ticks = det_effort()
              ? double(padm_budget_secs) * det_ticks_per_sec() : 0.0;
            const double padm_clamp_factor =
              have_ub || r_.heur_.padm_problem_->first_block_is_mip()
                ? 1.0 : kNodePadmSafetyClampFactor;
            padm_options
              .time_limit(det_effort()
                ? std::max(Real(0), r_.heur_.wall_left(data_out))
                : padm_budget_secs)
              .tick_limit(padm_budget_ticks)
              .clamp_every_solve(det_effort())
              .clamp_factor(padm_clamp_factor)
              .max_iteration(IntValue(20))
              .initial_penalty_param(r_.heur_.padm_penalty0_)
              .terminate_first_feasible(false)
              .objective_cut(false)
              .compute_hpr_bound(false)
              .strong_duality_error_tol(Real(1e-8));
            padm.warmstart_1st(node_primals);
            try
              {
                CoutSilencer silence;   // hide native PADM solver output
                padm.solve(padm_options);
              }
            catch (const std::exception&)
              {
                // Charge the pool anyway: returning without charging would
                // let a persistently-throwing node PADM burn wall time at
                // every cadence fire while never draining the pool meant to
                // stop it.  Capped at this run's budget: a throw before
                // resume() leaves ticks_used() covering the PERSISTENT
                // problem's whole tick history, and the cap keeps the charge
                // to this run's cost.
                const Real failed_raw =
                  Real(effort_secs(padm.ticks_used(), padm_t0));
                const Real failed_secs =
                  std::max(Real(0), std::min(failed_raw, padm_budget_secs));
                r_.heur_.padm_node_secs_ += failed_secs;
                ++r_.heur_.padm_node_runs_;
                return -1;  // aborted: no cadence bookkeeping
              }

            // Charge the pool the work this run actually did, converted to
            // the seconds the pool is denominated in.  ticks_used() is
            // measured, proportional to real cost, and reproducible.
            // (flat-nominal-charge dead end: docs/determinism.md)
            const Real padm_secs = Real(effort_secs(padm.ticks_used(),
                                                    padm_t0));
            r_.heur_.padm_node_secs_ += padm_secs;
            ++r_.heur_.padm_node_runs_;
            if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
              std::cout << "[padm-node-dbg] run=" << r_.heur_.padm_node_runs_
                        << " incumbent=" << (have_ub ? 1 : 0)
                        << " clamp=" << (det_effort() ? padm_clamp_factor : 0.0)
                        << "x clamp_hits="
                        << (r_.heur_.padm_problem_->clamp_hits() - clamp_hits0)
                        << " budget_ticks=" << padm_budget_ticks
                        << " ticks_used=" << padm.ticks_used()
                        << " iters=" << padm.iteration()
                        << " limit="
                        << PadmNodeSolver::stop_limit_name(padm.stop_limit())
                        << " charged=" << padm_secs << "s wall="
                        << std::chrono::duration<double>(
                             std::chrono::steady_clock::now() - padm_t0).count()
                        << "s\n";

            if (trace_on)
              std::fprintf(stderr,
                "[padm-node-trace] run=%lld nodes=%lld depth=%lld ub=%.10g "
                "ptobj=%.10g pairs=%zu both=%ld lnz=%ld snz=%ld lmass=%.6g "
                "maxprod=%.3g budget=%.4g penalty0=%.4g | it=%lld status=%d "
                "stop=%s pupd=%lld best=%.10g ticks=%.4g effort=%.4g wall=%.4g\n",
                (long long)r_.heur_.padm_node_runs_,
                (long long)data_out->mip_node_count,
                (long long)data_out->mip_node_depth, double(ub), tr_obj,
                r_.compl_pairs_.size(), tr_both, tr_lnz, tr_snz, tr_lmass,
                tr_maxprod, double(padm_budget_secs),
                double(r_.heur_.padm_penalty0_), (long long)padm.iteration(),
                int(padm.status_code()),
                PadmNodeSolver::stop_limit_name(padm.stop_limit()),
                (long long)padm.penalty_updates(),
                double(padm.best_upper_bound()), padm.ticks_used(),
                double(padm_secs),
                std::chrono::duration<double>(
                  std::chrono::steady_clock::now() - padm_t0).count());
            const RealVector xy = padm.primal_solution();
            const RealVector& duals = padm.incumbent_solution_2nd();
            const bool improved = padm.best_upper_bound() < Real(1e40)
              && (!have_ub || padm.best_upper_bound() < ub)
              && Index(xy.size()) >= r_.data_.num_primal_vars
              && Index(duals.size()) == r_.data_.num_ll_duals();
            bool injected = false;
            if (improved)
              injected = inject_padm_point(xy, duals, data_in, "[padm-node]");
            injected_obj = padm.best_upper_bound();
            return injected ? 1 : 0;
          });
      }


      bool
      KktHeuristics::inject_padm_point(const RealVector& xy, const RealVector& duals,
                          HighsCallbackInput* data_in, const char* tag)
      {
        // Integer columns: a fractional point would pass setSolution (kOk
        // means "recorded", not "feasible") and be rejected later by
        // solutionFeasible.  It is a PRIMAL fault, out of the dual repair's
        // reach, so refusing it here can never discard a rescuable point --
        // and it saves the certification.
        data_in->user_solution_source = source_for_tag(tag ? tag : "");
        if (!point_integral(xy))
          {
            if (::beers::util::beers_verbose())
              std::cout << tag << " point fractional on the model's integer "
                        << "columns; skipping injection\n";
            return false;
          }

        RealVector sol = assemble_kkt_solution(xy, duals);

        // Diagnostic (BEERS_PADM_DEBUG): how far the candidate's DUAL block
        // falls outside the KKT model's dual column bounds.  A nonzero count
        // here is the user-solution gate's "bound = ..." violation before it
        // happens, attributed to PADM -- the measurement that says whether
        // apply_padm_dual_bounds is doing anything on this instance.
        if (::beers::util::beers_env_on("BEERS_PADM_DEBUG", false))
          {
            const Index n_duals = r_.data_.num_ll_duals();
            // split the misses by cause: a column LL presolve PINNED to 0 vs
            // any other dual-block tightening (the closed form,
            // the SD-exact M_v).  Both are adopted by
            // apply_padm_dual_bounds; the split says which source was biting.
            std::vector<char> is_pin(n_duals, 0);
            for (Index k : r_.ll_presolve_.pinned_dual_ids())
              if (k >= 0 && k < n_duals) is_pin[k] = 1;
            Index n_viol = Index(0), n_viol_pin = Index(0);
            Real  max_viol = Real(0);
            for (Index k = 0; k < n_duals; ++k)
              {
                const Index col = r_.first_dual_var_idx_ + k;
                const Real v = std::max(
                  ::beers::util::hgs_lb(r_.model_, col) - sol[col],
                  sol[col] - ::beers::util::hgs_ub(r_.model_, col));
                if (v > Real(1e-9))
                  {
                    ++n_viol;
                    if (is_pin[k]) ++n_viol_pin;
                    max_viol = std::max(max_viol, v);
                  }
              }
            std::cout << tag << " dual-bound check: " << n_viol
                      << " column(s) out of bounds (" << n_viol_pin
                      << " LL-presolve pins), max " << max_viol << "\n";
          }

        // No report on a negative verdict.  trySolution now runs the full
        // certification gate, and that gate already emits the ONLY useful
        // description of the failure -- the "User-supplied solution has ...
        // violations: bound / integrality / row / complementarity (dual
        // re-derivation: ...)" warning, with the actual numbers, from
        // HighsMipSolverData.  A second line here says less than that one and
        // describes a condition that no longer exists: it read "HiGHS rejected
        // the solution vector" back when this call was setSolution, which
        // merely RECORDED the point and could only fail on a malformed vector.
        return data_in->trySolution(HighsInt(sol.size()), sol.data());
      }

      void
      KktHeuristics::split_kkt_solution(const RealVector& full,
                         RealVector& xy, RealVector& duals) const
      {
        const Index n_primal = r_.data_.num_primal_vars;
        const Index n_duals = r_.data_.ll_num_primal_constraints
          + r_.data_.ll_num_var_with_lb + r_.data_.ll_num_var_with_ub;
        if (Index(full.size()) < r_.first_dual_var_idx_ + n_duals)
          { xy.clear(); duals.clear(); return; }
        xy.assign(full.begin(), full.begin() + n_primal);
        duals.assign(full.begin() + r_.first_dual_var_idx_,
                     full.begin() + r_.first_dual_var_idx_ + n_duals);
      }

      KktHeuristics::RealVector
      KktHeuristics::assemble_kkt_solution(const RealVector& xy, const RealVector& duals)
      {
        RealVector sol(::beers::util::hgs_num_vars(r_.model_), Real(0));
        for (Index v = 0; v < r_.data_.num_primal_vars; ++v)
          sol[v] = xy[v];
        const Index n_duals = r_.data_.num_ll_duals();
        for (Index k = 0; k < n_duals; ++k)
          sol[r_.first_dual_var_idx_ + k] = duals[k];

        // bilevel_sd_exact_row fired: fill the product columns of the exact
        // rows directly from the incoming xy/duals -- no LP solve, no side
        // model.  The list is empty otherwise.
        for (const auto& pr : r_.sd_exact_products_)
          sol[pr.col] = (duals[pr.row] - pr.lo)
                        * (pr.complemented ? Real(1) - xy[pr.x_col]
                                           : xy[pr.x_col]);
        // No other auxiliary column exists: bound pairs sit on y directly
        // and the model carries no z auxiliaries (the static lin_sd block is
        // deleted), so the primal and dual copies above and the products are
        // the whole point.

        return sol;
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
        for (size_t i = from; i < r_.heur_.heur_results_.size(); ++i)
          {
            const auto& h = r_.heur_.heur_results_[i];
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
        if (r_.heur_.heur_results_.empty())
          return;
        const std::ios_base::fmtflags f = std::cout.flags();
        const std::streamsize p = std::cout.precision();
        // A row of the Root block whose value is a small table (shape:
        // beers/data/log_layout.hpp): the label sits in the block's label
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
        for (const auto& h : r_.heur_.heur_results_)
          {
            const bool injected = h.name == r_.heur_.injected_heur_;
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
      KktHeuristics::print_heuristics_summary() const
      {
        if (!::beers::util::beers_verbose()) return;
        std::vector<std::pair<std::string, long long>> rows;
        for (const auto& h : r_.heur_.heur_results_)
          rows.push_back({h.name, 1});
        if (r_.heur_.padm_node_runs_)
          rows.push_back({"padm-node", (long long)r_.heur_.padm_node_runs_});
        for (const HeuristicManager::UserHeuristic& u : r_.heur_.user_heuristics_)
          if (u.node_runs)
            rows.push_back({u.name + " (nodes)", (long long)u.node_runs});
        if (rows.empty()) return;
        long long total = 0;
        for (const auto& r : rows) total += r.second;
        namespace lg = ::beers::util;
        std::cout << lg::log_row("Heuristics", std::to_string(total));
        // Name first, count second.  "1 (Completion (alt))" nested the pass
        // inside the count's own parentheses and read as one garbled label.
        // Same names as the root table -- one vocabulary per log.
        for (const auto& r : rows)
          {
            const std::string nm = display_heur_name(r.first);
            std::cout << "    " << std::left << std::setw(lg::kLogLabel - 2)
                      << nm
                      << ((int)nm.size() >= lg::kLogLabel - 2 ? " " : "")
                      << r.second << "\n";
          }
      }

      // ---- user-defined heuristics (bilevel_heuristic.h) -------------------
      //
      // The context and the sink are plain objects built per CALL by
      // run_user_heuristic (which, as a KktHeuristics member, reads the
      // reformulation through the friendship and hands them pointers): they
      // die with the call, which is the "do not retain" contract of the
      // public header.

      namespace
      {
        using UserPair = BilevelHeuristicContext::Pair;

        class UserHeurContext final : public BilevelHeuristicContext
        {
        public:
          const InstanceData* data = nullptr;
          const Highs* model = nullptr;
          int n_kkt = 0;
          int first_dual = 0;
          const std::vector<UserPair>* col_pairs = nullptr;
          const std::vector<UserPair>* row_pairs_v = nullptr;
          const std::vector<double>* eff_lb = nullptr;   // null: model bounds
          const std::vector<double>* eff_ub = nullptr;
          const HighsCallbackOutput* d = nullptr;        // null: no call data
          HeuristicCallPoint cp = HeuristicCallPoint::kRoot;
          int depth = 0;
          double cap = 0.0;          // own wall cap, seconds from t0
          double wall_left = 0.0;    // -t deadline, seconds from t0
          double effort = 0.0;
          bool det = false;
          std::chrono::steady_clock::time_point t0;
          // (leader, budget, tick mode, out: effort used)
          std::function<FollowerResponse(const std::vector<double>&, double,
                                         bool, double*)>
            fr;
          // BEERS_DETERMINISTIC: the call's DETERMINISTIC account, in effort
          // seconds -- the cap, drawn down by the solver's own work for this
          // call (follower_response LPs, certification LPs), never by the
          // user's wall time.  Mutable: the services charge it.
          mutable double effort_left = 0.0;

          HeuristicCallPoint call_point() const override { return cp; }
          int node_depth() const override { return depth; }
          const InstanceData& instance() const override { return *data; }
          int num_kkt_cols() const override { return n_kkt; }
          int first_dual_col() const override { return first_dual; }
          const std::vector<UserPair>& column_pairs() const override
          { return *col_pairs; }
          const std::vector<UserPair>& row_pairs() const override
          { return *row_pairs_v; }
          const std::vector<double>& lp_point() const override
          {
            static const std::vector<double> none;
            return d && int(d->mip_solution.size()) == n_kkt
              ? d->mip_solution : none;
          }
          const std::vector<double>& alt_lp_point() const override
          {
            static const std::vector<double> none;
            return d && int(d->mip_solution_alt.size()) == n_kkt
              ? d->mip_solution_alt : none;
          }
          double incumbent_objective() const override
          {
            return d && std::fabs(d->mip_primal_bound) < 1e30
              ? d->mip_primal_bound
              : std::numeric_limits<double>::infinity();
          }
          double dual_bound() const override
          {
            return d && std::fabs(d->mip_dual_bound) < 1e30
              ? d->mip_dual_bound
              : -std::numeric_limits<double>::infinity();
          }
          bool has_valid_bounds() const override { return eff_lb != nullptr; }
          double col_lower(int j) const override
          {
            if (j < 0 || j >= n_kkt) return -kHighsInf;
            return eff_lb ? (*eff_lb)[j] : model->getLp().col_lower_[j];
          }
          double col_upper(int j) const override
          {
            if (j < 0 || j >= n_kkt) return kHighsInf;
            return eff_ub ? (*eff_ub)[j] : model->getLp().col_upper_[j];
          }
          bool is_integer(int j) const override
          {
            const HighsLp& lp = model->getLp();
            return j >= 0 && j < int(lp.integrality_.size())
              && lp.integrality_[j] != HighsVarType::kContinuous;
          }
          double elapsed() const
          {
            return std::chrono::duration<double>(
              std::chrono::steady_clock::now() - t0).count();
          }
          double time_left() const override
          {
            if (det) return std::max(0.0, effort_left);
            return std::max(0.0, std::min(cap, wall_left) - elapsed());
          }
          bool should_stop() const override
          { return time_left() <= 0.0 || deadline_left() <= 0.0; }
          // Wall seconds left before the -t deadline, whatever the cap.
          double deadline_left() const
          {
            return std::max(0.0, wall_left - elapsed());
          }
          double effort_budget() const override { return effort; }
          bool deterministic() const override { return det; }
          FollowerResponse
          follower_response(const std::vector<double>& x) const override
          {
            if (!fr) return FollowerResponse();
            if (det)
              {
                // ticks, against the call's deterministic account
                double used = 0.0;
                FollowerResponse r = fr(x, effort_left, true, &used);
                effort_left -= used;
                return r;
              }
            return fr(x, time_left(), false, nullptr);
          }
        };

        bool all_finite(const std::vector<double>& v)
        {
          for (const double a : v)
            if (!std::isfinite(a)) return false;
          return true;
        }

        // ROOT mode (buffer != nullptr): every submission is queued as a
        // kUser candidate for the round's inject_best.  NODE mode: every
        // submission is certified at once; the best accepted point is kept
        // ARMED (the callback buffer holds one point, and a rejected offer
        // disarms whatever was armed -- see HighsCallbackInput::trySolution)
        // by re-offering it after a rejection.
        class UserHeurSink final : public BilevelCandidateSink
        {
        public:
          using HeurCandidate = KktHeuristics::HeurCandidate;

          UserHeurSink(KktHeuristics& h, const HeuristicManager::UserHeuristic& u,
                       const UserHeurContext& ctx, HighsCallbackInput* in,
                       std::vector<HeurCandidate>* buffer)
            : h_(h), u_(u), ctx_(ctx), in_(in), buffer_(buffer)
          {
            if (!buffer_ && in_ && in_->user_has_solution
                && int(in_->user_solution.size()) == ctx_.n_kkt
                && all_finite(in_->user_solution))
              {
                // A point an earlier node engine armed in this callback:
                // the bar to beat, and the point to restore after a
                // rejection.
                armed_ = in_->user_solution;
                armed_src_ = in_->user_solution_source;
                armed_letter_ = in_->user_solution_letter;
                armed_obj_ = h_.kkt_objective(armed_);
              }
          }

          SubmitStatus submit_kkt(const std::vector<double>& full) override
          {
            if (int(full.size()) != ctx_.n_kkt)
              return invalid("submit_kkt: expected " +
                             std::to_string(ctx_.n_kkt) + " entries, got " +
                             std::to_string(full.size()));
            if (!values_ok(full))
              return invalid("submit_kkt: " + bad_value_text());
            return offer(full);
          }

          SubmitStatus submit_primal(const std::vector<double>& x,
                                     const std::vector<double>& y) override
          {
            const BilevelHeuristicContext::InstanceData& d = *ctx_.data;
            if (int(x.size()) != d.ul_num_primal_vars
                || int(y.size()) != d.ll_num_primal_vars)
              return invalid("submit_primal: expected |x| = " +
                             std::to_string(d.ul_num_primal_vars) +
                             " and |y| = " +
                             std::to_string(d.ll_num_primal_vars));
            if (!values_ok(x) || !values_ok(y))
              return invalid("submit_primal: " + bad_value_text());
            std::vector<double> xy(x);
            xy.insert(xy.end(), y.begin(), y.end());
            // The duals are COMPLETED here, by an LP at the fixed primal
            // point (user_complete_duals), not left to the certifier's dual
            // repair, so a primal-only submission does not depend on that
            // repair finding duals from zeros.  The completed vector still
            // goes through the full certification.
            // The -t deadline binds in both modes: in det mode the tick
            // account alone would let the completion start (or run) past it.
            const double deadline = ctx_.deadline_left();
            if (deadline <= 0.0)
              return reject("submit_primal: no wall time left before the "
                            "time limit");
            if (ctx_.det ? ctx_.effort_left <= 0.0 : ctx_.time_left() <= 0.0)
              return reject("submit_primal: no time left for the dual "
                            "completion");
            std::vector<double> full;
            KktHeuristics::Real used = KktHeuristics::Real(0);
            const bool ok = h_.user_complete_duals(
              xy, full, KktHeuristics::Real(ctx_.det ? ctx_.effort_left : ctx_.time_left()),
              ctx_.det, &used, KktHeuristics::Real(deadline));
            if (ctx_.det) ctx_.effort_left -= double(used);
            if (!ok)
              return reject("submit_primal: no KKT completion at this (x, y) "
                            "-- y is not a follower optimum at x, or the point "
                            "violates a row or bound (or the budget ran out)");
            return offer(std::move(full));
          }

          SubmitStatus submit_leader(const std::vector<double>& x) override
          {
            const BilevelHeuristicContext::InstanceData& d = *ctx_.data;
            if (int(x.size()) != d.ul_num_primal_vars)
              return invalid("submit_leader: expected |x| = " +
                             std::to_string(d.ul_num_primal_vars));
            if (!values_ok(x))
              return invalid("submit_leader: " + bad_value_text());
            if (ctx_.det ? ctx_.effort_left <= 0.0 : ctx_.time_left() <= 0.0)
              return reject("submit_leader: no time left for the follower "
                            "response");
            const FollowerResponse fr = ctx_.follower_response(x);
            if (fr.status != FollowerResponse::Status::kOk)
              return reject("submit_leader: no bilevel-feasible follower "
                            "response at this leader");
            // the response's leader: x rounded / clamped to its box
            std::vector<double> xy(fr.leader);
            xy.insert(xy.end(), fr.y.begin(), fr.y.end());
            return offer(h_.assemble_kkt_solution(xy, fr.duals));
          }

          const std::string& last_reason() const override { return reason_; }

          bool found() const { return found_; }
          double best_obj() const { return best_; }
          int accepted() const { return accepted_; }
          double accepted_obj() const { return accepted_obj_; }

        private:
          // Finite AND below the model's infinite_bound: HiGHS reads a value
          // at or beyond it as an infinite bound, so it is never a point.
          bool values_ok(const std::vector<double>& v) const
          {
            const double lim = h_.user_value_limit();
            for (const double a : v)
              if (!std::isfinite(a) || std::fabs(a) >= lim) return false;
            return true;
          }
          std::string bad_value_text() const
          {
            std::ostringstream o;
            o << "non-finite entry or |value| >= infinite_bound ("
              << h_.user_value_limit() << ")";
            return o.str();
          }

          SubmitStatus invalid(const std::string& why)
          {
            reason_ = why;
            return SubmitStatus::kInvalid;
          }
          SubmitStatus reject(const std::string& why)
          {
            reason_ = why;
            return SubmitStatus::kRejected;
          }

          SubmitStatus offer(std::vector<double> full)
          {
            HeurCandidate c;
            c.producer = HeurCandidate::Producer::kUser;
            c.tag = u_.tag.c_str();
            c.letter = u_.letter;
            c.found = true;
            c.obj = h_.kkt_objective(full);
            c.full = std::move(full);
            found_ = true;
            best_ = std::min(best_, double(c.obj));
            // The integrality pre-gate every candidate passes: a fractional
            // integer column is a PRIMAL fault no repair can reach.
            if (!h_.point_integral(c.full))
              return reject("fractional on the model's integer columns");
            if (buffer_)
              {
                buffer_->push_back(std::move(c));
                reason_.clear();
                return SubmitStatus::kQueued;
              }
            // NODE: only a point better than everything in hand can become
            // the incumbent (addIncumbent declines the rest anyway).
            double bar = ctx_.incumbent_objective();
            if (!armed_.empty()) bar = std::min(bar, armed_obj_);
            if (std::isfinite(bar)
                && !(c.obj < bar - 1e-9 * std::max(1.0, std::fabs(bar))))
              return reject("does not improve the incumbent");
            // The same limits as the root's slot-end certification: the
            // per-call count, and the call's budget -- under
            // BEERS_DETERMINISTIC its effort account, charged below with the
            // certification's work (repair LP ticks + the per-certification
            // floor, re-arming included).
            if (certified_ >= KktHeuristics::kUserMaxCertifications)
              return reject("certification limit reached ("
                            + std::to_string(KktHeuristics::kUserMaxCertifications)
                            + " per call)");
            if (ctx_.det ? ctx_.effort_left <= 0.0 : ctx_.time_left() <= 0.0)
              return reject("no budget left for the certification");
            ++certified_;
            const double cert0 = in_->user_solution_cert_ticks;
            int tries = 1;
            const bool accepted_now = h_.try_candidate(c, in_);
            if (!accepted_now && !armed_.empty())
              {
                // the rejection disarmed the buffer: restore the best point
                in_->user_solution_source = armed_src_;
                in_->user_solution_letter = armed_letter_;
                in_->trySolution(HighsInt(armed_.size()), armed_.data());
                ++tries;
              }
            if (ctx_.det)
              ctx_.effort_left -=
                (in_->user_solution_cert_ticks - cert0
                 + tries * h_.user_cert_floor()) / det_ticks_per_sec();
            if (accepted_now)
              {
                armed_ = c.full;
                armed_obj_ = c.obj;
                armed_src_ = in_->user_solution_source;
                armed_letter_ = in_->user_solution_letter;
                ++accepted_;
                accepted_obj_ = c.obj;
                reason_.clear();
                return SubmitStatus::kAccepted;
              }
            return reject("refused by the certification gate "
                          "(bounds, rows, integrality or complementarity)");
          }

          KktHeuristics& h_;
          const HeuristicManager::UserHeuristic& u_;
          const UserHeurContext& ctx_;
          HighsCallbackInput* in_;
          std::vector<HeurCandidate>* buffer_;
          std::string reason_;
          bool found_ = false;
          double best_ = 1e300;
          int accepted_ = 0;
          int certified_ = 0;   // node certifications this call
          double accepted_obj_ = 1e300;
          std::vector<double> armed_;
          double armed_obj_ = 1e300;
          int armed_src_ = -1;
          char armed_letter_ = 0;
        };
      }  // namespace

      double
      KktHeuristics::user_cert_floor() const
      {
        const HighsLp& klp = r_.model_.getLp();
        return kUserCertFixedTicks
          + double(klp.a_matrix_.numNz() + klp.num_col_ + klp.num_row_);
      }

      double
      KktHeuristics::user_value_limit() const
      {
        double inf = kHighsInf;
        if (r_.model_.getOptionValue("infinite_bound", inf)
            != HighsStatus::kOk || !(inf > 0.0))
          inf = kHighsInf;
        return inf;
      }

      bool
      KktHeuristics::user_complete_duals(const RealVector& xy, RealVector& full,
                                         Real budget, bool tick_mode,
                                         Real* effort_used, Real wall_limit)
      {
        if (effort_used) *effort_used = tick_mode
          ? Real(kUserCertFixedTicks / det_ticks_per_sec()) : Real(0);
        // never start at or past the -t deadline
        if (!(wall_limit > Real(0)))
          return false;
        HeuristicManager& m = r_.heur_;
        const InstanceData& d = r_.data_;
        const Index n_primal = d.num_primal_vars;
        if (Index(xy.size()) != n_primal || !(budget > Real(0)))
          return false;
        if (!m.user_dual_lp_)
          {
            HighsLp lp = r_.model_.getLp();
            lp.integrality_.clear();
            lp.bilevel_.pairs.clear();
            lp.bilevel_.row_pairs.clear();
            // any completion: the primal block is fixed, so the objective
            // is a constant
            lp.col_cost_.assign(lp.num_col_, 0.0);
            lp.offset_ = 0.0;
            m.user_dual_lb0_ = lp.col_lower_;
            m.user_dual_ub0_ = lp.col_upper_;
            // silent, one thread (it is solved on its own thread below),
            // presolve off; with the node-LP engine and its control on in
            // the model's options, the engine answers it
            m.user_dual_lp_ = ::beers::util::make_aux_lp(
                ::beers::util::aux_lp_settings(1, /*presolve_off=*/true),
                r_.model_, ::beers::util::AuxLpOwner::kUserDuals);
            if (!m.user_dual_lp_ ||
                ::beers::util::aux_lp_load(*m.user_dual_lp_,
                                                    std::move(lp))
                  == LpReturn::kError)
              {
                m.user_dual_lp_.reset();
                return false;
              }
          }
        BeersObjectLp& lp = *m.user_dual_lp_;
        std::vector<double> lb(m.user_dual_lb0_), ub(m.user_dual_ub0_);
        for (Index j = 0; j < n_primal; ++j)
          lb[j] = ub[j] = xy[j];
        // Complementarity: a dual whose primal side is slack must be 0.
        // Slacks off the instance AS STORED (follower rows <=, its boxes).
        const double tol = 1e-6;
        const Index d0 = r_.first_dual_var_idx_;
        const Index ul_rows = d.ul_num_primal_constraints;
        std::vector<double> act(d.ll_num_primal_constraints, 0.0),
          rhs(d.ll_num_primal_constraints, 0.0);
        for (const auto* M : {&d.C, &d.D})
          for (Count p = 0; p < M->num_nonzeros(); ++p)
            {
              const Index r = M->row(p) - ul_rows;
              if (r >= 0 && r < Index(act.size()))
                act[r] += M->value(p) * xy[M->col(p)];
            }
        for (Count p = 0; p < d.b.num_nonzeros(); ++p)
          {
            const Index r = d.b.index(p) - ul_rows;
            if (r >= 0 && r < Index(rhs.size())) rhs[r] = d.b.value(p);
          }
        auto pin = [&](Index col) {
          if (col >= 0 && col < Index(lb.size()))
            lb[col] = ub[col] = 0.0;
        };
        for (Index r = 0; r < Index(act.size()); ++r)
          if (d.constraint_sense[ul_rows + r] != '='
              && rhs[r] - act[r] > tol * std::max(1.0, std::fabs(rhs[r])))
            pin(d0 + r);
        for (Index p = 0; p < Index(d.ll_var_with_lb_idxs.size()); ++p)
          {
            const Index v = d.ll_var_with_lb_idxs[p];
            const double bnd = d.primal_vars.lb(v);
            if (xy[v] - bnd > tol * std::max(1.0, std::fabs(bnd)))
              pin(d0 + d.lb_dual_pos(p));
          }
        for (Index p = 0; p < Index(d.ll_var_with_ub_idxs.size()); ++p)
          {
            const Index v = d.ll_var_with_ub_idxs[p];
            const double bnd = d.primal_vars.ub(v);
            if (bnd - xy[v] > tol * std::max(1.0, std::fabs(bnd)))
              pin(d0 + d.ub_dual_pos(p));
          }
        for (Index j = 0; j < Index(lb.size()); ++j)
          if (lb[j] > ub[j]) return false;   // fixed primal outside its box
        // A refused update leaves the LP at the PREVIOUS request's bounds:
        // solving it would hand back that earlier point as this one.
        if (lp.highs().changeColsBounds(0, HighsInt(lb.size()) - 1, lb.data(),
                                        ub.data()) != HighsStatus::kOk)
          return false;
        // budget: work units (det) with the built-ins' wall safety net, or
        // wall; both per solve
        LpSolveRequest request;
        request.hints = ::beers::util::aux_lp_hints(lp);
        double wall = double(budget);
        const double t0 = lp.effort();
        if (tick_mode)
          {
            request.work_limit =
              std::max(1.0, double(budget) * det_ticks_per_sec());
            wall = double(wall_limit);
          }
        request.time_limit = std::min(wall, double(wall_limit));
        LpSolveResult result;
        result.status = LpStatus::kError;
        BeersObjectLp* lpp = &lp;
        // the service thread: never an aux solve on the engine thread
        try { m.user_service_thread_.run([lpp, &request, &result] {
                lpp->solve(request, result); }); }
        catch (const std::exception&) { result.status = LpStatus::kError; }
        if (tick_mode && effort_used)
          *effort_used = Real((lp.effort() - t0 + kUserCertFixedTicks)
                             / det_ticks_per_sec());
        if (result.status != LpStatus::kOptimal)
          return false;
        full = lp.colValues();
        return Index(full.size()) == num_kkt_cols();
      }

      KktHeuristics::Index
      KktHeuristics::num_kkt_cols() const
      {
        return ::beers::util::hgs_num_vars(r_.model_);
      }

      KktHeuristics::Real
      KktHeuristics::kkt_objective(const RealVector& full) const
      {
        const HighsLp& lp = r_.model_.getLp();
        Real v = Real(lp.offset_);
        const Index n = std::min(Index(full.size()), Index(lp.col_cost_.size()));
        for (Index j = 0; j < n; ++j)
          v += Real(lp.col_cost_[j]) * full[j];
        return v;
      }

      FollowerResponse
      KktHeuristics::user_follower_response(const RealVector& x,
                                            const HighsCallbackOutput* data_out,
                                            Real wall_cap, bool tick_mode,
                                            Real* effort_used)
      {
        if (effort_used) *effort_used = tick_mode
          ? Real(kUserCertFixedTicks / det_ticks_per_sec()) : Real(0);
        FollowerResponse fr;
        if (Index(x.size()) != r_.data_.ul_num_primal_vars)
          return fr;
        for (const Real v : x)
          if (!std::isfinite(v)) return fr;
        if (!(wall_cap > Real(0)))
          {
            // the call's time is up: no LP is started at all
            fr.status = FollowerResponse::Status::kFailed;
            return fr;
          }
        HeuristicManager& m = r_.heur_;
        if (!m.user_greedy_)
          {
            // Built on the first request only: a solve whose heuristics
            // never ask pays nothing.
            m.user_greedy_.reset(
              new GreedyHeuristic(r_.model_, r_.data_, r_.greedy_dom_shift()));
            m.user_greedy_->set_hpr_fallback(false);
            // and never the EFFECTIVE bounds (adopt_effective_bounds): they
            // are consequences of the whole KKT model, leader rows included,
            // valid only where a bilevel-feasible point exists.  At another
            // leader they can cut off the follower's optimum, and this
            // service answers "the follower's optimum at x", certified by
            // nothing downstream -- a built-in candidate is re-certified,
            // a response is handed straight to user code.  The model's own
            // bounds stay: bilevel presolve pins follow the regime rule
            // (follower rows and boxes only).
            double gate_tol = 1e-6;
            r_.model_.getOptionValue("mip_feasibility_tolerance", gate_tol);
            m.user_greedy_->set_gate_tolerance(Real(gate_tol));
          }
        if (!m.user_greedy_->ok())
          return fr;
        // the time actually left -- no floor: below a usable minimum the
        // LP is not started at all.  TICK mode (BEERS_DETERMINISTIC):
        // `wall_cap` is the call's remaining EFFORT budget, enforced in
        // simplex ticks on every LP the response solves; the wall limit is
        // only the safety net the built-ins use (the -t deadline, and
        // kHeurWallFactor x the budget, floored at 1 s).
        Real cap = wall_cap;
        double tick_budget = 0.0;
        if (tick_mode)
          {
            tick_budget = double(wall_cap) * det_ticks_per_sec();
            if (!(tick_budget >= 1.0))
              {
                fr.status = FollowerResponse::Status::kFailed;
                return fr;
              }
            cap = std::numeric_limits<Real>::infinity();
          }
        if (data_out)
          cap = std::min(cap, m.wall_left(data_out));
        if (!(cap >= Real(1e-3)))
          {
            fr.status = FollowerResponse::Status::kFailed;
            return fr;
          }
        m.user_greedy_->set_wall_deadline(cap);
        m.user_greedy_->set_tick_budget(tick_budget);
        // the service thread: an aux solve on the engine thread hits the
        // thread-local scheduler mismatch (see polish_candidate)
        GreedyHeuristic* g = m.user_greedy_.get();
        const Real nominal_cap = tick_mode ? wall_cap : cap;
        bool ok = false;
        try { m.user_service_thread_.run([g, &x, nominal_cap, &ok] {
                ok = g->run(x, Real(1e300), nominal_cap); }); }
        catch (const std::exception&) { ok = false; }
        if (tick_mode && effort_used)
          // A policy admission charge also bounds repeated zero-pivot services.
          // It is not a calibration of wall time or a cross-solver unit.
          *effort_used = Real((g->ticks_used() + kUserCertFixedTicks)
                             / det_ticks_per_sec());
        m.user_greedy_->set_tick_budget(0.0);
        fr.status = FollowerResponse::Status::kFailed;
        if (!ok)
          return fr;
        const RealVector& xy = g->best_primal();
        const Index ul = r_.data_.ul_num_primal_vars;
        const Index n = r_.data_.num_primal_vars;
        if (Index(xy.size()) < n)
          return fr;
        fr.status = FollowerResponse::Status::kOk;
        fr.leader.assign(xy.begin(), xy.begin() + ul);
        fr.y.assign(xy.begin() + ul, xy.begin() + n);
        fr.duals = g->best_duals();
        // greedy's objective is the linear part only: add the leader
        // objective CONSTANT, as leader_objective_value, the KKT objective
        // and the incumbent do
        fr.leader_objective = double(g->best_obj()) + double(r_.data_.ul_obj_const);
        return fr;
      }

      void
      KktHeuristics::user_solve_start(const HighsCallbackOutput* data_out)
      {
        r_.heur_.user_solve_started_ = true;
        for (UserHeuristic& u : r_.heur_.user_heuristics_)
          {
            if (u.disabled)
              continue;
            UserHeurContext ctx;
            ctx.data = &r_.data_;
            ctx.model = &r_.model_;
            ctx.n_kkt = num_kkt_cols();
            ctx.first_dual = r_.first_dual_var_idx_;
            ctx.col_pairs = &r_.compl_pairs_;
            ctx.row_pairs_v = &r_.compl_row_pairs_;
            if (!r_.heur_.eff_lb_.empty())
              {
                ctx.eff_lb = &r_.heur_.eff_lb_;
                ctx.eff_ub = &r_.heur_.eff_ub_;
              }
            ctx.d = data_out;
            ctx.cp = HeuristicCallPoint::kRoot;
            ctx.t0 = std::chrono::steady_clock::now();
            ctx.det = det_effort();
            try
              {
                u.h->on_solve_start(ctx);
              }
            catch (const std::exception& e)
              {
                std::cerr << "[user-heur] " << u.name
                          << ": on_solve_start threw: " << e.what() << "\n";
                if (++u.throws_in_row >= HeuristicManager::kUserMaxThrows)
                  u.disabled = true;
              }
            catch (...)
              {
                std::cerr << "[user-heur] " << u.name
                          << ": on_solve_start threw an unknown exception\n";
                if (++u.throws_in_row >= HeuristicManager::kUserMaxThrows)
                  u.disabled = true;
              }
          }
      }

      KktHeuristics::Real
      KktHeuristics::user_call_cap(const UserHeuristic& u) const
      {
        return u.sched.time_cap > 0.0
          ? Real(u.sched.time_cap)
          : Real(0.05) * r_.heur_.padm_opts_.bnb_time_limit;
      }

      KktHeuristics::UserRunResult
      KktHeuristics::run_user_heuristic(UserHeuristic& u,
                                        HeuristicCallPoint call_point,
                                        const HighsCallbackOutput* data_out,
                                        HighsCallbackInput* data_in,
                                        std::vector<HeurCandidate>* buffer,
                                        Real cap_limit)
      {
        UserRunResult res;
        HeuristicManager& m = r_.heur_;
        // OWN cap only: schedule time_cap, default 5 % of the B&B budget
        // (the -t limit less preparation), clamped to the wall deadline.
        const Real cap = std::min(user_call_cap(u), cap_limit);
        const std::size_t n0 = buffer ? buffer->size() : 0;
        const Real wall = std::max(Real(0), m.wall_left(data_out));

        UserHeurContext ctx;
        ctx.data = &r_.data_;
        ctx.model = &r_.model_;
        ctx.n_kkt = num_kkt_cols();
        ctx.first_dual = r_.first_dual_var_idx_;
        ctx.col_pairs = &r_.compl_pairs_;
        ctx.row_pairs_v = &r_.compl_row_pairs_;
        if (!m.eff_lb_.empty())
          {
            ctx.eff_lb = &m.eff_lb_;
            ctx.eff_ub = &m.eff_ub_;
          }
        ctx.d = data_out;
        ctx.cp = call_point;
        ctx.depth = call_point == HeuristicCallPoint::kNode && data_out
          ? int(data_out->mip_node_depth) : 0;
        ctx.cap = double(std::max(Real(0), cap));
        ctx.wall_left = double(wall);
        ctx.det = det_effort();
        // The remaining per-heuristic pool is already in the active
        // denomination; do not renew it or clamp work by measured wall time.
        ctx.effort = data_out
          ? double(std::max(Real(0), std::min(cap, m.bnb_time_left(data_out))))
          : double(cap);
        ctx.fr = [this, data_out](const std::vector<double>& x, double left,
                                  bool tick_mode, double* used) {
          Real u = Real(0);
          FollowerResponse r =
            user_follower_response(x, data_out, Real(left), tick_mode, &u);
          if (used) *used = double(u);
          return r;
        };
        ctx.effort_left = ctx.det ? ctx.effort : ctx.cap;
        ctx.t0 = std::chrono::steady_clock::now();
        UserHeurSink sink(*this, u, ctx, data_in, buffer);

        HeuristicManager::HeurRunning live_mark(m, u.name);
        res.ran = true;
        try
          {
            u.h->run(ctx, sink);
            u.throws_in_row = 0;
          }
        catch (const std::exception& e)
          {
            res.threw = true;
            std::cerr << "[user-heur] " << u.name << " threw: " << e.what();
          }
        catch (...)
          {
            res.threw = true;
            std::cerr << "[user-heur] " << u.name
                      << " threw an unknown exception";
          }
        if (res.threw)
          {
            // Per heuristic, never per call point: the rest of the
            // portfolio carries on.  Points it submitted before throwing
            // stay in (the gate judges them like any other).
            if (++u.throws_in_row >= HeuristicManager::kUserMaxThrows)
              {
                u.disabled = true;
                std::cerr << " -- " << u.throws_in_row
                          << " consecutive throws: disabled for the rest of "
                             "the solve\n";
              }
            else
              std::cerr << " -- search continues without it\n";
          }
        res.found = sink.found();
        res.best_obj = Real(sink.best_obj());
        res.accepted = sink.accepted();
        res.accepted_obj = Real(sink.accepted_obj());
        if (buffer)
          {
            // ROOT mode: certify the call's queued points NOW, so the
            // round's decisions (have_point, the at-bound stop, the
            // pass-found flag) see only points the gate ACCEPTED -- an
            // uncertified or rejected user point must never starve a
            // built-in engine.  Verdicts are memoised in c.cert.
            //
            // BOUNDED: best objective first, and STOP at the first
            // acceptance -- only the best accepted point matters to those
            // decisions, and it is the point left ARMED (the worse ones
            // stay kUnknown; inject_best sorts best-first, so it re-offers
            // this one before it could ever reach them).  Also stop once
            // the call's own cap or the -t deadline has passed (the best
            // point is always certified, unless the deadline is gone); the
            // points not reached are DROPPED (kRejected) -- one repair LP
            // each is exactly the cost a flood of submissions must not
            // impose.  The time is the heuristic's own (row time, sepa
            // pool), never the shared pool.
            std::vector<std::size_t> idx;
            for (std::size_t k = n0; k < buffer->size(); ++k)
              idx.push_back(k);
            std::stable_sort(idx.begin(), idx.end(),
                             [buffer](std::size_t a, std::size_t b)
                             { return (*buffer)[a].obj < (*buffer)[b].obj; });
            // BEERS_DETERMINISTIC: the stop is the certification's own WORK
            // (the repair LP's ticks, HighsCallbackInput::
            // user_solution_cert_ticks) against the call's deterministic
            // account, so which points get certified does not depend on
            // machine load; the -t deadline still stops it.  Otherwise the
            // call's wall cap, as before.
            res.found = false;
            res.best_obj = Real(1e300);
            bool stop = false;
            std::size_t dropped = 0;
            const double cert_floor = user_cert_floor();
            // wall mode: the certification's OWN allowance -- one call cap
            // measured from here, so a heuristic that ran to its cap still
            // gets its points judged (total <= ~2x cap)
            const auto cert_t0 = std::chrono::steady_clock::now();
            for (std::size_t q = 0; q < idx.size(); ++q)
              {
                HeurCandidate& c = (*buffer)[idx[q]];
                if (!stop)
                  stop = m.wall_left(data_out) <= Real(0)
                         || q >= std::size_t(kUserMaxCertifications)
                         || (q > 0
                             && (ctx.det
                                   ? ctx.effort_left <= 0.0
                                   : std::chrono::duration<double>(
                                       std::chrono::steady_clock::now()
                                       - cert_t0).count() >= ctx.cap));
                if (stop)
                  {
                    c.cert = HeurCandidate::Cert::kRejected;
                    ++dropped;
                    continue;
                  }
                const double cert0 = data_in->user_solution_cert_ticks;
                const bool accepted = try_candidate(c, data_in);
                // charged: the repair LP's ticks, plus one tick per KKT
                // nonzero for the work that is not simplex work (the
                // postsolve and the feasibility check, O(nnz) passes; a
                // certification that never reaches a repair LP still
                // costs that).  Calibrated: bmilplib_410_8, 306k nonzeros,
                // ~1.8 ms per repair-free certification = ~1.2 ticks/nnz at
                // the reference rate.  The fixed term covers the per-call
                // overhead that does not scale with the model (measured
                // ~22 us per certification on hp1.dat-100, = ~4.6e3 ticks).
                if (ctx.det)
                  ctx.effort_left -=
                    (data_in->user_solution_cert_ticks - cert0 + cert_floor)
                    / det_ticks_per_sec();
                if (accepted)
                  {
                    res.found = true;
                    res.best_obj = c.obj;
                    break;   // the best accepted point; the rest: kUnknown
                  }
              }
            if (dropped && ::beers::util::beers_verbose())
              std::cerr << "[user-heur] " << u.name << ": " << dropped
                        << " queued point(s) dropped uncertified (cap or "
                           "deadline passed)\n";
            ++u.root_runs;
          }
        res.effort = Real(std::max(0.0, ctx.effort - ctx.effort_left));
        // Account for a callback admission even if it invokes no LP service.
        if (ctx.det) res.effort += Real(kUserCertFixedTicks / det_ticks_per_sec());
        res.secs = Real(ctx.elapsed());
        if (buffer)
          // the row reports the best ACCEPTED point (certification included
          // in the time)
          m.record_heur_result(
            {u.name, res.found, res.found ? res.best_obj : Real(0), res.secs});
        if (::beers::util::beers_verbose() && ctx.time_left() <= 0.0
            && res.secs > ctx.cap + 1.0)
          std::cerr << "[user-heur] " << u.name << " overran its cap ("
                    << res.secs << "s against " << ctx.cap
                    << "s): poll should_stop()\n";
        return res;
      }

      bool
      KktHeuristics::sepa_round_user(const HighsCallbackOutput* data_out,
                                     HighsCallbackInput* data_in,
                                     std::vector<HeurCandidate>& cands)
      {
        HeuristicManager& m = r_.heur_;
        if (!m.has_user(unsigned(HeuristicCallPoint::kRootSepaRound)))
          return false;
        if (Dimension(data_out->mip_solution.size()) != num_kkt_cols())
          return false;   // no point published
        // The lane's own gate (plan 2.3): skipped once the shared root pool
        // is spent.  Read, never charged.
        if (m.heur_pool_ > Real(0) && m.heur_pool_left() <= Real(0))
          return false;
        bool ran = false;
        {
          CoutSilencer silence;
          for (UserHeuristic& u : m.user_heuristics_)
            {
              if (u.disabled
                  || (u.sched.call_points
                      & unsigned(HeuristicCallPoint::kRootSepaRound)) == 0)
                continue;
              if (m.wall_left(data_out) <= Real(0))
                break;
              // Its own CUMULATIVE sepa-round pool: one call's cap
              // (time_cap, default 5 % of the B&B budget) over ALL rounds.
              const Real pool = user_call_cap(u);
              if (u.sepa_secs >= pool)
                continue;
              const UserRunResult res =
                run_user_heuristic(u, HeuristicCallPoint::kRootSepaRound,
                                   data_out, data_in, &cands,
                                   pool - u.sepa_secs);
              u.sepa_secs += det_effort() ? res.effort : res.secs;
              ran = true;
            }
        }
        return ran;
      }

      void
      KktHeuristics::user_run_node(const HighsCallbackOutput* data_out,
                                   HighsCallbackInput* data_in)
      {
        // Its OWN scaffold, deliberately not node_heur_scaffold: that one
        // reads the shared node pool and feeds the dry streak, and a user
        // heuristic has only its own budget.  Same shape otherwise: a
        // cumulative per-heuristic pool (5 % of the B&B budget, as padm
        // node), skip cadence with exponential backoff, one log line per
        // improvement.
        HeuristicManager& m = r_.heur_;
        if (Dimension(data_out->mip_solution.size()) != num_kkt_cols())
          return;   // no point published
        const Real builtin_start =
          Real(::beers::util::beers_env_number("BEERS_NODE_HEUR_START", 5));
        const Real clock = m.heur_clock(data_out);
        const Real pool = Real(0.05) * m.padm_opts_.bnb_time_limit;
        for (UserHeuristic& u : m.user_heuristics_)
          {
            if (u.disabled
                || (u.sched.call_points & unsigned(HeuristicCallPoint::kNode))
                     == 0)
              continue;
            const Real start = u.sched.node_start >= 0.0
              ? Real(u.sched.node_start) : builtin_start;
            if (clock < start)
              continue;   // warm-up
            // shallower nodes neither fire nor count
            if (data_out->mip_node_depth < u.sched.node_min_depth)
              continue;
            const long long freq = std::max(1, u.sched.node_freq);
            if (m.user_node_pub_freq_ > 0)
              {
                // the user heuristics own the publication cadence: node_freq
                // counts evaluated open nodes
                u.node_nodes += m.user_node_pub_freq_;
                if (u.node_nodes < freq)
                  continue;
                u.node_nodes = 0;
              }
            else if (++u.node_dispatch % freq != 0)
              continue;   // built-in cadence: node_freq counts dispatches
            if (u.node_secs >= pool)
              continue;   // own cumulative node pool spent
            if (u.sched.backoff && (++u.node_seen % u.node_backoff) != 0)
              continue;
            const UserRunResult res = run_user_heuristic(
              u, HeuristicCallPoint::kNode, data_out, data_in, nullptr,
              std::max(Real(0.05), pool - u.node_secs));
            u.node_secs += det_effort() ? res.effort : res.secs;
            ++u.node_runs;
            if (res.accepted > 0)
              {
                u.node_backoff = Count(1);
                u.node_nonimp = Count(0);
                std::cout << u.tag << " run " << u.node_runs
                          << ": improved incumbent to " << res.accepted_obj
                          << " (" << res.secs << "s, pool " << u.node_secs
                          << "/" << pool << "s)\n";
              }
            else if (u.sched.backoff && ++u.node_nonimp >= Count(2))
              {
                u.node_backoff = std::min(Count(64), u.node_backoff * Count(2));
                u.node_nonimp = Count(0);
              }
          }
      }

      // ---- KktReformulation forwarders that construct KktHeuristics -------
      // These two member bodies moved out of kkt_reformulation.hpp: that
      // header now only forward-declares KktHeuristics (for the friend
      // declaration), so its inline bodies could no longer construct the
      // complete type.  Here both types are complete.

      void
      KktReformulation::HeurHookAdapter::runHeuristics(
          MipHeuristicCallPoint call_point,
          const HighsCallbackOutput& data_out,
          HighsCallbackInput& data_in)
      {
        // A heuristic failing must never propagate into the MIP search.
        // This is the ONLY frame between the handlers and
        // HighsMipSolverData::queryExternalSolution: run_heuristics is a
        // bare switch and the four handlers all do throwing work
        // (build_models, ensure_padm_problem, build_polish, allocations),
        // so without this an out-of-memory in a heuristic unwinds through
        // the middle of the search with the certifier armed and the node
        // stack live.  Swallowed LOUDLY -- a silent catch would turn a
        // reproducible failure into "the heuristics just never fire".
        //
        // Deliberately NOT cleared here: data_in.user_has_solution.
        // Clearing it would throw away a point an EARLIER producer armed
        // just because a later one failed.  Safe to leave armed because
        // the CONSUMER certifies -- queryExternalSolution's tail runs
        // `if (!certifyUserSolution(data_in.user_solution)) return;` before
        // addIncumbent -- so even a half-written vector from a producer
        // that threw mid-setSolution is rejected there, not trusted.
        // NB the arming itself carries no verdict: HighsCallbackInput::
        // setSolution sets user_has_solution unconditionally.  Do not add a
        // fast path that skips certification on the strength of this flag.
        try
          {
            KktHeuristics(*owner).run_heuristics(call_point, &data_out,
                                                 &data_in);
          }
        catch (const std::exception& e)
          {
            std::cerr << "[heur] call point " << int(call_point)
                      << " aborted: " << e.what()
                      << " -- search continues without it\n";
          }
        catch (...)
          {
            std::cerr << "[heur] call point " << int(call_point)
                      << " aborted: unknown exception"
                      << " -- search continues without it\n";
          }
      }

      void
      KktReformulation::print_heuristics_summary() const
      {
        KktHeuristics(const_cast<KktReformulation&>(*this))
          .print_heuristics_summary();
      }

  } // namespace core
} // namespace beers
