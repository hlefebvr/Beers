// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for HeuristicManager's budget helpers (see
///         heuristic_manager.h): the root-heuristic wall/tick pool sizing and
///         draw-down (heur_pool_size/heur_budget/wall_left/heur_clock, ...).
///         All heuristic STATE and the one-line accessors stay in the header.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <set>

#include <bilevel/core/heuristic_manager.h>

namespace highs::bilevel::core
{
HeuristicManager::Real
HeuristicManager::heur_pool_left() const
      {
        return heur_all_ ? heur_pool_
                         : std::max(Real(0), heur_pool_ - heur_spent_);
      }

HeuristicManager::Real
HeuristicManager::heur_pool_size(const HighsCallbackOutput* d) const
      {
        Real frac = Real(0.05);
        if (const char* f = std::getenv("HBS_HEUR_POOL_FRAC"))
          frac = Real(std::atof(f));
        if (frac > Real(0))
          return std::max(Real(2), frac * padm_opts_.bnb_time_limit);
        // --- legacy: pool sized from the root work already spent ---------
        Real pool_k = Real(1.5);
        if (const char* k = std::getenv("HBS_HEUR_POOL_K"))
          pool_k = Real(std::atof(k));
        if (pool_k <= Real(0))
          return Real(0);   // per-heuristic fractions, no pool at all
        const Real root_work = heur_clock(d);
        const bool pool_full =
          ::highs::bilevel::util::hbs_env_on("HBS_HEUR_POOL_FULL", false);
        const Real ceiling = pool_full
          ? padm_opts_.bnb_time_limit - root_work
          : std::min(pool_k * root_work,
                     padm_opts_.bnb_time_limit - root_work);
        return std::max(Real(2), ceiling);
      }

HeuristicManager::Real
HeuristicManager::heur_clock(const HighsCallbackOutput* d)
      {
        return det_effort()
          ? Real(d->synthetic_ticks) / det_ticks_per_sec()
          : Real(d->running_time);
      }

void
HeuristicManager::note_callback_entry(const HighsCallbackOutput* d)
      {
        heur_wall_at_entry_ = Real(d->running_time);
        heur_wall_anchor_   = std::chrono::steady_clock::now();
        heur_wall_valid_    = true;
      }

HeuristicManager::Real
HeuristicManager::wall_left(const HighsCallbackOutput* d) const
      {
        if (!heur_wall_valid_)              // no entry recorded: fall back to
          return padm_opts_.bnb_time_limit  // the snapshot, never worse than
                 - Real(d->running_time);   // the old behaviour
        return padm_opts_.bnb_time_limit - heur_wall_at_entry_
          - std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - heur_wall_anchor_).count();
      }

HeuristicManager::Real
HeuristicManager::heur_budget(Real cap, Real floor,
                       const HighsCallbackOutput* d) const
      {
        // TWO clamps, and they are not the same clamp.
        //
        // bnb_time_left is TICK-denominated under HBS_DETERMINISTIC (default
        // on): that is the EFFORT budget, and it is what keeps the search
        // reproducible across machines.  Keep it.
        //
        // But ticks are not seconds.  determinism.md puts the calibration
        // tolerance at roughly 3x, so a phase that respects its tick budget
        // can still run far past the wall deadline the user asked for -- and
        // several phases each doing that COMPOUND.  Measured on
        // neos-5104907-jarama_0_100 at -t 300: root LP 3.89 + separation 0.47
        // + root heuristics 116.93 + compl. probe 69.09 + B&B ~156 = 346s of
        // Solve, every phase inside its own allowance and the total 15% over.
        //
        // So also clamp by the WALL time actually remaining.  When the time is
        // up it is up; that is a contract with the caller, not a modelling
        // choice, and it has nothing to do with determinism -- this clamp only
        // ever binds where we were going to break the stated limit anyway.
        // HBS_HEUR_WALL_CLAMP=0 restores the tick-only budget.
        const Real tick_left = bnb_time_left(d);
        Real left = tick_left;
        if (::highs::bilevel::util::hbs_env_on("HBS_HEUR_WALL_CLAMP", true))
          {
            left = std::min(left, std::max(Real(0), wall_left(d)));
          }
        return std::max(floor, std::min(cap, left));
      }

HeuristicManager::UserHeuristic&
HeuristicManager::add_user_heuristic(std::shared_ptr<BilevelHeuristic> h)
      {
        UserHeuristic u;
        u.h = std::move(h);
        u.name = u.h->name();
        if (u.name.empty())
          u.name = "user";
        // Names key the table's injection star and the attribution lines,
        // so two entries must never share one.
        {
          const std::string base = u.name;
          int k = 2;
          auto taken = [&](const std::string& n) {
            for (const UserHeuristic& o : user_heuristics_)
              if (o.name == n) return true;
            return false;
          };
          while (taken(u.name))
            u.name = base + "#" + std::to_string(k++);
        }
        u.tag = "[" + u.name + "]";
        u.sched = u.h->schedule();
        u.letter = validate_source_letter(u.sched.source_letter, u.name);
        user_heuristics_.push_back(std::move(u));
        return user_heuristics_.back();
      }

bool
HeuristicManager::has_user(unsigned call_point_bits) const
      {
        for (const UserHeuristic& u : user_heuristics_)
          if (!u.disabled && (u.sched.call_points & call_point_bits) != 0)
            return true;
        return false;
      }

char
HeuristicManager::validate_source_letter(char c, const std::string& name)
      {
        // Every letter a built-in MipSolutionSource prints (HighsMipSolverData::
        // solutionSourceToString), upstream's and the fork's, both cases --
        // 'U' included ("Unbounded").  A user letter must not be mistaken
        // for any of them, so the default is 'E' (external).
        static const std::string kBuiltin = "ABCDFGHIJLNOPRSTUWXYZlpuz";
        const bool alnum = (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z')
                           || (c >= '0' && c <= '9');
        if (alnum && kBuiltin.find(c) == std::string::npos)
          return c;
        std::cerr << "[user-heur] " << name << ": source letter '"
                  << (c ? std::string(1, c) : std::string("\\0"))
                  << "' is not available (used by a built-in source, or not "
                     "alphanumeric); using 'E'\n";
        return 'E';
      }

bool
HeuristicManager::node_heur_pool_exhausted() const
      {
        return node_heur_pool_frac_ > Real(0) &&
               node_heur_wall() >=
                   node_heur_pool_frac_ * padm_opts_.bnb_time_limit;
      }


// Decide which root engines run, and under what gates, from the instance's
// own shape (the leader/follower coupling fraction) and the PADM options.
// Lives here rather than on the reformulation because every value it writes
// is this object's state; the reformulation only supplies the instance.
void
HeuristicManager::configure_root_engines(const InstanceData& data,
                                         const PadmRootOptions& opts)
      {
        // Greedy follower-response heuristic, peer of PADM, at every thread
        // count.  It runs FIRST, ahead of PADM: it targets large
        // pure-continuous LP-LP models where PADM does not complete a single
        // ADM alternation inside its cap (measured iters=0 on 28 of 31 such
        // instances, unchanged at 4x the cap) while greedy needs one
        // follower LP, and its point opens PADM warm-started with its
        // objective already cut off.
        //
        // Running it CONCURRENTLY with PADM instead was measured and is
        // gone: PADM then starts with no point in hand, so padm_run_root's
        // "no point exists yet" override hands it the whole remaining -t
        // budget (min_cap = bnb_time_left) without the greedy seed cut.  On
        // air04-0.1 at -j 4 that was 396 s of a 400 s limit in root PADM,
        // 31 tree nodes, time limit -- against 11.5 s with greedy first.
        // HBS_GREEDY=0 opts out.
        greedy_enabled_ =
          ::highs::bilevel::util::hbs_env_on("HBS_GREEDY", true);

        // ---- Coupling gate -------------------------------------------------
        // Greedy completes a fixed leader to the follower's response.  What
        // decides whether that completion can be UL feasible is not the
        // NUMBER of upper-level rows but how many of them contain LOWER-level
        // variables: a leader-only UL row is decided before the follower
        // responds and the bound-move sweep can steer it, while a coupling
        // row is only determined by the response, so the completion cannot
        // aim at it.  B is exactly the UL-rows x LL-vars block.
        //
        // Measured over 46 instances spanning 0..21340 UL rows, hits vs the
        // coupling fraction:
        //     frac == 0        25 hits / 28
        //     frac <= 0.091     2 hits / 2   (mushroom-best_50_50 0.046 ->
        //                                     Time limit -> Optimal;
        //                                     exp-1-500-5-5_50_50 0.091)
        //     frac >= 0.148     0 hits / 16
        // so the threshold sits in the gap between 0.091 and 0.148.  This is
        // NOT a count gate: mushroom-best_50_50 has 4290 UL rows and passes,
        // general30-20-10-20-20-10 has 20 and does not.  The whole
        // interdiction/OR family is coupling-free (the budget row is
        // leader-only), so greedy's design case is kept.
        //
        // SCOPE, 2026-09-18: ONE gate off this fraction.
        // HBS_GREEDY_COUPLING_MAX (0.10) disables greedy-root ENTIRELY above
        // the threshold.  Two other users of the fraction have been deleted:
        // the bound-move SWEEP it used to gate (measured worthless on 434),
        // and a second ORDER threshold at 0.15 that put the completion after
        // PADM.  The ordering was unreachable once this gate disabled greedy
        // at 0.10 -- greedy cannot be ordered after PADM above 0.15 if it is
        // off above 0.10 -- so the chain now has exactly one order:
        // completion, then PADM.  (Historical note, still worth knowing: the
        // two thresholds were briefly ONE number at 0.15, which silently
        // re-enabled the sweep on everything in (0.10, 0.15] -- two
        // behaviour changes on one knob, and a regression in that band
        // attributable to neither.)
        //
        // Why ordering and not disabling.  A high coupling fraction is
        // exactly the signal that an ARBITRARY follower completion cannot
        // satisfy the upper-level rows, so greedy's point is likely WEAK
        // there.  A weak point is not merely useless, it is expensive: it
        // takes the chain's opening slot, it draws down the soft pool, and
        // it flips the "no point exists yet" cap override that hands PADM
        // the whole remaining effort (kkt_heuristics.hpp, padm_run_root's
        // min_cap).  So greedy must not PRE-EMPT PADM here -- but it should
        // still get its shot afterwards, because when PADM comes back empty
        // greedy's point is the only one there is.
        //
        // MEASURED, 19 instances, both signs present:
        //   neos-933966_50_50 (coupling 0.2594, minimisation) greedy-first
        //     shipped 484405 against PADM's 12320 -- a 39x loss, mechanism
        //     confirmed: greedy's point collapsed padm-alt from 25.45 s
        //     (finding 12320) to 3.37 s (finding nothing).
        //   neos-934278_50_50 (coupling 0.2986) PADM finds nothing either
        //     way and greedy's 468435 is still accepted -- the first primal
        //     ever produced on that instance.
        // Reverting to "disable the completion above the threshold" would
        // recover the first and throw the second away.
        //
        // Ordering alone recovers 934278 but NOT 933966, and the reason
        // matters: greedy's PRIMARY pass still produces its point before
        // padm-alt is reached, so have_point() is already true there and
        // padm-alt's cap still collapses to 0.  The budget comes back from
        // the QUALITY gate (HBS_HEUR_SKIP_GAP, kkt_heuristics.hpp), which
        // stops a 99.93%-gap point from counting as a point.  The two are
        // one change in two commits.
        //
        // The SWEEP keeps the gate as a DISABLE: its evidence is a COST
        // argument (2*|cand_| follower LPs per committed move against 0 hits
        // in 16 gated instances) and nothing about the completion's
        // tie-break makes a hill climb over rejected leaders cheaper.
        //
        // CAVEAT to revisit: in that sample every coupling-heavy model is a
        // _50_50 split, so predicate and split are confounded.
        {
          std::set<Index> coupling_rows;
          for (Count p = 0; p < data.B.num_nonzeros(); ++p)
            if (data.B.row(p) < Index(data.ul_num_primal_constraints))
              coupling_rows.insert(data.B.row(p));
          const Index ul_rows = Index(data.ul_num_primal_constraints);
          const Index ll_rows = Index(data.ll_num_primal_constraints);
          const Index total_rows = ul_rows + ll_rows;
          coupling_frac_ = total_rows > 0
            ? Real(coupling_rows.size()) / Real(total_rows) : Real(0);
          if (::highs::bilevel::util::hbs_env_on("HBS_COUPLING_DIAG", false))
            std::cout << "[coupling] ul_rows=" << ul_rows
                      << " ul_rows_with_ll_vars=" << coupling_rows.size()
                      << " ll_rows=" << ll_rows
                      << " total=" << total_rows
                      << " coupling_frac=" << coupling_frac_ << "\n";
          // The SWEEP threshold: unchanged at 0.10, where the hit table put
          // it.  Raising it would hand the sweep back to instances whose
          // fraction lies in (0.10, 0.15], which no measurement asked for.
          const Real coupling_max = Real(::highs::bilevel::util::hbs_env_double(
            "HBS_GREEDY_COUPLING_MAX", 0.10));
          // The threshold above is where the bound-move SWEEP's hit table put
          // it.  The sweep itself is GONE -- measured on the full curated set
          // at 33 fires and 248.9 s, 95% of it on fires that improved
          // nothing, and its four improvements did not survive a re-run with
          // it disabled -- so `coupling_gated` now decides only whether
          // greedy runs AT ALL (see the completion gate below).
          const bool coupling_gated = coupling_frac_ > coupling_max;
          // The gate now stops the COMPLETION too, not just the sweep, and
          // that is a REVERT: before the follower-completion merge
          // `coupling > coupling_max` disabled greedy-root entirely.  The
          // merge quietly narrowed it to the sweep alone, and the 434
          // attribution sweep priced what that widening bought.  Above the
          // threshold, across 103 instances:
          //
          //     engine        tot_s   found   SURVIVED   surv&opt
          //     greedy-root  1007.2      81          1          0
          //     padm-root     284.6      87         75         35
          //     padm-alt       42.0      61         11          5
          //
          // greedy-root is the most expensive engine in the chain there and
          // its point survives ONCE, with no proven optimum -- PADM has
          // already produced something better by the time it runs.  1007.2 s
          // of the 1271.2 s greedy-root spends over the whole curated set is
          // in this bucket, concentrated in four instances that each burn
          // 170-254 s and find NOTHING (cuanza_50_50, jarama_50_50, ex9, ex10)
          // and in sing44/sing326 at 78.4 s and 66.8 s, likewise nothing.
          //
          // The one survival is `neos-934278_50_50` (coupling 0.2986), the
          // instance the merge was kept for.  Measured before deciding, at
          // -t 300: with greedy it reports 468435 against a dual of 259.5 --
          // a 99.94% gap on a TIME LIMIT solve -- and the incumbent then arms
          // a 15.1 s complementarity probe that moves the bound by zero.
          // With HBS_GREEDY=0, PADM gets the freed budget, runs four passes,
          // and finds nothing: primal inf, SAME dual 259.5, 138 vs 136 nodes.
          // So what the gate costs is one worthless-but-feasible point on an
          // instance that times out either way.
          //
          // This gate made the old ORDER threshold (0.15, which put the
          // completion after PADM) unreachable -- greedy cannot be ordered
          // after PADM above 0.15 if it is off above 0.10 -- and that path
          // has since been DELETED.  The chain has one order: completion,
          // then PADM.
          // HBS_GREEDY_COUPLING_GATES_COMPLETION=0 makes the coupling gate
          // inert: with the sweep deleted the completion is all greedy has,
          // so a gate that does not stop it stops nothing.
          const bool gate_completion =
            ::highs::bilevel::util::hbs_env_on(
              "HBS_GREEDY_COUPLING_GATES_COMPLETION", true);
          const bool completion_gated =
            gate_completion && coupling_gated && greedy_enabled_;
          if (completion_gated)
            {
              if (opts.mode != 0 && ::highs::bilevel::util::hbs_verbose())
                std::cout << "[greedy-root] disabled: " << coupling_frac_
                          << " of all rows are upper-level rows containing "
                             "lower-level variables (> " << coupling_max
                          << ")\n";
              greedy_enabled_ = false;
            }
        }

        // LP-point rounding (side-fix + polish), the cheapest peer: one
        // warm LP per root point.  HBS_ROUND=0 opts out; HBS_ROUND_NODES=0
        // keeps the root run but disables the node re-fires.
        rounding_enabled_ = ::highs::bilevel::util::hbs_env_on("HBS_ROUND", true);
        // The two rounding lanes did OPPOSITE jobs and the 434 attribution
        // sweep separated them cleanly.  Only ONE is left:
        //
        //   round-relax  PRODUCER: rounded the relaxation point.  326 runs,
        //                324.3 s, 239 of them found nothing, 48 produced a
        //                point WORSE than what was in hand, and it was the
        //                best heuristic point exactly TWICE.  Both survivals
        //                were re-run with rounding off and neither changed an
        //                outcome.  DELETED.
        //
        //   round-cand   IMPROVER: re-optimises the leader objective over
        //                each found candidate's own complementarity pattern.
        //                45.4 s, and it STAYS ON -- see the polish asymmetry
        //                at its call site.
        // Node re-fires default OFF.  HBS_ROUND_NODES=1 restores them.
        round_nodes_enabled_ =
          rounding_enabled_ &&
          ::highs::bilevel::util::hbs_env_on("HBS_ROUND_NODES", false);

        if (opts.mode != 0 && !round_nodes_enabled_ &&
            rounding_enabled_ && ::highs::bilevel::util::hbs_verbose())
          std::cout << "[round-node] off by default (HBS_ROUND_NODES=1 "
                       "enables)\n";
      }

} // namespace highs::bilevel::core
