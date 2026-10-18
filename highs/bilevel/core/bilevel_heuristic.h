// -----------------------------------------------------------------------------
/// @file
/// @brief  User-defined bilevel primal heuristics: the public C++ interface.
///
///         A user heuristic is an object derived from BilevelHeuristic,
///         registered on the solver BEFORE solve():
///
///             auto h = std::make_shared<MyHeuristic>();
///             solver.add_heuristic(h);
///             solver.solve(options);
///
///         The solver calls it at the call points its schedule() names --
///         inside the root heuristic pass (RootHeuristicPass), optionally
///         after a root separation round and at the end-of-root re-run, and
///         at B&B nodes -- hands it a read-only CONTEXT (the instance, the
///         KKT column layout, the published LP point, the search state, its
///         budget) and a SINK through which it offers candidate points.
///         Every candidate goes through the solver's own acceptance gate
///         (HighsCallbackInput::trySolution -> certifyUserSolution: bounds,
///         rows, integrality AND complementarity on the full KKT vector,
///         with dual re-derivation at fixed primal), so a heuristic can
///         never make the solver accept a point that is not bilevel
///         feasible.  Design record: docs/user_heuristics_plan.md.
///
///         CONVENTIONS (the ones that bite; see highs/bilevel/README.md):
///           * Variables: the instance's primal vector is [x | y], leader
///             columns first (instance().ul_num_primal_vars of them), then
///             the follower's (instance().ll_num_primal_vars).  These are
///             also the first columns of the KKT vector.
///           * Follower rows are stored as `<=` (the loader negates `>=`
///             rows): C x + D y <= b over the lower-level rows.
///           * The follower objective instance().dl is stored in MAXIMIZE
///             convention.  Use the context's *_min helpers to get the
///             minimize-convention view and never touch dl's sign yourself.
///           * The KKT model -- and every objective the solver reports to
///             you (incumbent, dual bound, candidate objectives) -- is the
///             LEADER objective, minimised.
///
///         BUDGET.  A user heuristic has ONLY its own budget: the per-call
///         cap (HeuristicSchedule::time_cap), at the separation rounds a
///         cumulative pool of one cap over all rounds, and at nodes its own
///         cumulative node pool (5 % of the B&B budget) and backoff.  It is
///         never charged to, gated by or switched off with the built-ins'
///         shared accounting (the root pool, the shared node pool, the node
///         dry-streak latch).
///
///         CONCURRENCY WITH THE PADM LANES.  At -j >= 2 the root pass starts
///         its cold PADM lanes on their own threads BEFORE the kFirst slot;
///         they run concurrently with every root user heuristic, so a user
///         heuristic's wall time competes with the lane threads for cores.
///
///         LIFETIME AND THREADS.  The context and the sink are valid for ONE
///         call of run() / on_solve_start() only: do not retain references
///         or pointers to them, or to anything they return by reference.
///         run() is always invoked serially on the MIP main thread; a
///         heuristic may start threads of its own but must join them before
///         returning.  No two calls on one instance overlap.  The context
///         and the sink are NOT thread-safe: call them -- follower_response
///         and every submit_* included -- only from the thread run() was
///         called on, never from a thread the heuristic started.
///
///         DETERMINISM.  In deterministic mode (HBS_DETERMINISTIC, the
///         default) the solver's own work for your heuristic --
///         follower_response and the certification of your submissions --
///         is tick-budgeted, against an account of the call's cap in effort
///         seconds -- always the full call cap, also at the separation rounds
///         and nodes, whose wall pools only decide whether the heuristic
///         fires.  Your run() is measured in wall time: a run is
///         reproducible as long as no wall cap (per-call cap, node / sepa
///         pool, -t) binds.  For reproducible runs, bound your own work by
///         iteration counts and treat the cap as a safety net.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_BILEVEL_HEURISTIC_H
#define HIGHS_BILEVEL_BILEVEL_HEURISTIC_H 1

#include <limits>
#include <string>
#include <utility>
#include <vector>

#include <bilevel/data/instance_data.h>

namespace highs::bilevel
{
  /// Where a user heuristic runs (a bitmask: combine with |).
  enum class HeuristicCallPoint : unsigned
  {
    /// Inside the root heuristic pass on the first root LP point, at the
    /// slot HeuristicSchedule::root_slot names.  Once per solve.
    kRoot = 1,
    /// After a root separation round's LP re-solve, while no incumbent
    /// exists (opt-in; skipped once the shared root pool is spent).
    kRootSepaRound = 2,
    /// Inside the end-of-root SECOND root pass, which runs only when root
    /// separation moved the root point and no incumbent exists.
    kRootDone = 4,
    /// At B&B nodes, on the published node LP points (see
    /// HeuristicSchedule::node_freq for the cadence).
    kNode = 8,
  };

  inline unsigned
  operator|(HeuristicCallPoint a, HeuristicCallPoint b)
  {
    return unsigned(a) | unsigned(b);
  }
  inline unsigned
  operator|(unsigned a, HeuristicCallPoint b)
  {
    return a | unsigned(b);
  }

  /// Position of a user heuristic inside the root heuristic pass.
  enum class RootSlot
  {
    kFirst,  ///< before every built-in engine (ahead of the completion)
    kLast,   ///< after the alternate-seed pass, before the PADM lanes join
  };

  /// When and how often a heuristic runs.  Read once, at registration.
  struct HeuristicSchedule
  {
    unsigned call_points = unsigned(HeuristicCallPoint::kRoot);  ///< bitmask
    RootSlot root_slot = RootSlot::kLast;
    /// Wall seconds per call; 0 => 5 % of the B&B budget (the -t limit less
    /// the preparation time).  Always clamped to the -t wall deadline.  NOT
    /// charged to the built-ins' shared pool.  At kRootSepaRound the same
    /// value is also the heuristic's cumulative budget over all rounds.
    double time_cap = 0.0;
    /// Tree-table "Src" letter of the incumbents this heuristic produces
    /// (default 'E', external).  Must be an ASCII letter or digit that no
    /// built-in source prints (A B C D F G H I J L N O P R S T U W X Y Z
    /// l p u z are taken); otherwise 'E' is used, with a warning.
    char source_letter = 'E';
    /// Node cadence.  The solver publishes node LP points every K-th
    /// evaluated open node.  When the built-in node engines are on
    /// (padm_node_freq > 0 with PADM or node rounding on), K is theirs and
    /// node_freq counts those publications: the heuristic fires on every
    /// node_freq-th one.  Otherwise the user heuristics own the cadence: K
    /// is the smallest node_freq over the registered kNode heuristics, and
    /// node_freq counts evaluated open nodes -- each heuristic fires once at
    /// least node_freq nodes have passed since its last fire.  Either way
    /// the publisher also applies HIGHS_USERSOL_MIN_DEPTH (set by
    /// padm_node_min_depth) and, under the parallel tree, publishes only
    /// from the main thread's dives (worker dives never publish), so there
    /// node_freq effectively counts publications.
    int node_freq = 1;
    int node_min_depth = 0;  ///< nodes shallower than this neither fire nor count
    /// Exponential backoff (doubling the skip cadence, up to 64) after two
    /// dry node runs in a row; an accepted point resets it.
    bool backoff = true;
    /// Seconds of search (the solver's budget clock: effort seconds under
    /// HBS_DETERMINISTIC) before the first node fire; < 0 => the built-in
    /// warm-up, HBS_NODE_HEUR_START (default 5 s).
    double node_start = -1.0;
  };

  /// Verdict on one submitted candidate.
  enum class SubmitStatus
  {
    kQueued,    ///< root call points: buffered; certified when run() returns
                ///< (best first, stopping at the first acceptance; at most 64
                ///< certifications per call, within an allowance of one cap
                ///< -- wall seconds measured from the end of run(), or the
                ///< call's effort account under HBS_DETERMINISTIC); only
                ///< accepted points count in the round's decisions
    kAccepted,  ///< node: certified AND better than the incumbent; armed
    kRejected,  ///< certification refused it (or it did not improve)
    kInvalid,   ///< malformed: wrong size, NaN/inf, or a value at or beyond
                ///< the model's infinite_bound -- never reached the MIP
  };

  /// Result of BilevelHeuristicContext::follower_response.
  struct FollowerResponse
  {
    enum class Status
    {
      kOk,           ///< y is an optimal follower response at x
      kFailed,       ///< no response: follower LP infeasible/unbounded/timed out
      kUnavailable,  ///< the service cannot run here (bad input, no lower level)
    };
    Status status = Status::kUnavailable;
    std::vector<double> leader; ///< the leader responded to: x, integer
                                ///< columns rounded, clamped to its box
    std::vector<double> y;      ///< follower values (length ll_num_primal_vars)
    std::vector<double> duals;  ///< KKT dual block (length num_duals())
    double leader_objective = std::numeric_limits<double>::infinity();
  };

  /// Read-only, CALL-SCOPED view of the solve.  Never retain it.
  class BilevelHeuristicContext
  {
  public:
    using InstanceData = ::highs::bilevel::util::InstanceData;
    using Pair = std::pair<int, int>;

    virtual ~BilevelHeuristicContext() = default;

    // ---- where -----------------------------------------------------------
    virtual HeuristicCallPoint call_point() const = 0;
    /// Depth of the node whose LP point is published (kNode); 0 at the root.
    virtual int node_depth() const = 0;

    // ---- the original instance -------------------------------------------
    /// The bilevel instance AS STORED (follower rows `<=`, dl MAXIMIZE).
    virtual const InstanceData& instance() const = 0;
    int num_leader() const { return instance().ul_num_primal_vars; }
    int num_follower() const { return instance().ll_num_primal_vars; }
    int num_primal() const { return instance().num_primal_vars; }

    /// Follower objective coefficients over y (length num_follower()) in
    /// MINIMIZE convention: the follower minimises follower_objective_min()
    /// . y, whatever sense the instance file states.
    std::vector<double> follower_objective_min() const;
    /// The follower objective value at the primal point xy = [x | y], in
    /// minimize convention (follower_objective_min() . y).
    double follower_objective_value_min(const std::vector<double>& xy) const;
    /// The leader objective at xy = [x | y] (linear part plus constant):
    /// the value the solver minimises and reports.
    double leader_objective_value(const std::vector<double>& xy) const;
    /// Activities C x + D y of the follower rows at xy, in the stored `<=`
    /// form: row r is satisfied iff activity[r] <= follower_rhs()[r]
    /// (equality rows: ==).  Length ll_num_primal_constraints.
    std::vector<double> follower_row_activity(const std::vector<double>& xy) const;
    std::vector<double> follower_rhs() const;
    /// Stored sense of follower row r: '<' (C x + D y <= b) or '=' after the
    /// loader's normalisation.
    char follower_row_sense(int r) const;

    // ---- the KKT column layout (ORIGINAL indices, never presolved) --------
    virtual int num_kkt_cols() const = 0;
    /// First column of the dual block [ row duals | lb duals | ub duals ].
    virtual int first_dual_col() const = 0;
    int num_duals() const { return instance().num_ll_duals(); }
    /// Complementarity pairs on columns: (primal column, dual column).
    virtual const std::vector<Pair>& column_pairs() const = 0;
    /// Complementarity pairs on rows: (KKT row, dual column).
    virtual const std::vector<Pair>& row_pairs() const = 0;

    // ---- seeds -------------------------------------------------------------
    /// The published LP point (full KKT vector), empty when none.
    virtual const std::vector<double>& lp_point() const = 0;
    /// The alternate (SD-free) root LP point, empty when none.
    virtual const std::vector<double>& alt_lp_point() const = 0;
    std::vector<double> lp_leader() const;    ///< x of lp_point()
    std::vector<double> lp_follower() const;  ///< y of lp_point()
    std::vector<double> lp_duals() const;     ///< dual block of lp_point()

    // ---- search state --------------------------------------------------------
    /// Incumbent objective; +inf when there is none.
    virtual double incumbent_objective() const = 0;
    /// The MIP's dual bound at this call (the root bound at the root call
    /// points); -inf when there is none.
    virtual double dual_bound() const = 0;
    /// True when the solver published presolve-derived EFFECTIVE column
    /// bounds; col_lower/col_upper then return them, else the model bounds.
    virtual bool has_valid_bounds() const = 0;
    virtual double col_lower(int kkt_col) const = 0;
    virtual double col_upper(int kkt_col) const = 0;
    /// Whether KKT column kkt_col must take an integer value.
    virtual bool is_integer(int kkt_col) const = 0;

    // ---- budget (cooperative: the solver cannot preempt run()) --------------
    /// Remaining call allowance: backend work seconds in deterministic mode,
    /// wall seconds otherwise. The global wall deadline is also checked by
    /// should_stop(). Services debit this account, including zero-pivot calls.
    virtual double time_left() const = 0;
    /// True once the cap or the wall deadline is reached (poll it).
    virtual bool should_stop() const = 0;
    /// The DETERMINISTIC effort budget of this call, in the solver's budget
    /// seconds (effort seconds when deterministic(), wall otherwise).  For
    /// heuristics that size their own work (iterations) reproducibly; the
    /// solver services enforce the work account and global wall deadline.
    /// Arbitrary callback computation must use deterministic own loop limits.
    virtual double effort_budget() const = 0;
    virtual bool deterministic() const = 0;

    // ---- services ----------------------------------------------------------------
    /// The follower's optimal response y(x) at leader x (length num_leader()),
    /// with the KKT duals that complete it -- the greedy completion's
    /// follower LP, over the follower's own rows and bounds (never the
    /// presolve-derived effective bounds, which can follow from leader rows).
    /// Integer leader columns are rounded and x is clamped to its box.
    /// Counts against this call's budget: under
    /// HBS_DETERMINISTIC its LPs are limited in simplex ticks by the call's
    /// remaining effort account (the cap in effort seconds, drawn down by
    /// earlier responses and certifications), otherwise by time_left();
    /// kFailed at once when that is spent.  Not thread-safe (see the file
    /// header).
    virtual FollowerResponse follower_response(const std::vector<double>& x) const = 0;
  };

  /// Submission channel, CALL-SCOPED.  Every format ends in the solver's
  /// certification; nothing bypasses it.
  class BilevelCandidateSink
  {
  public:
    virtual ~BilevelCandidateSink() = default;
    /// A full KKT vector (length num_kkt_cols()).
    virtual SubmitStatus submit_kkt(const std::vector<double>& full) = 0;
    /// Leader x and follower y; the solver completes the duals (an LP over
    /// the dual block at the fixed primal point, pairs or not) and certifies
    /// the completed vector.  A point that is linearly feasible but whose y
    /// is not a follower optimum has no KKT completion and is rejected
    /// (kRejected at once, also at the root).  Charged to the call's budget.
    virtual SubmitStatus submit_primal(const std::vector<double>& x,
                                       const std::vector<double>& y) = 0;
    /// Leader x only: the follower's response is computed
    /// (BilevelHeuristicContext::follower_response) and the assembled point
    /// is submitted; kRejected when there is no response.
    virtual SubmitStatus submit_leader(const std::vector<double>& x) = 0;
    /// Reason for the last kRejected/kInvalid, when one is known.
    virtual const std::string& last_reason() const = 0;
  };

  /// The interface a user heuristic implements.
  class BilevelHeuristic
  {
  public:
    virtual ~BilevelHeuristic() = default;
    /// Table row and attribution name.
    virtual std::string name() const = 0;
    virtual HeuristicSchedule schedule() const { return {}; }
    /// Reset hook, called once per solve at the solver's first heuristic
    /// call point, before any run() (call_point() reports kRoot; the seeds
    /// may be empty).
    virtual void on_solve_start(const BilevelHeuristicContext&) {}
    virtual void run(const BilevelHeuristicContext& ctx,
                     BilevelCandidateSink& sink) = 0;
  };

  namespace core
  {
    using ::highs::bilevel::BilevelCandidateSink;
    using ::highs::bilevel::BilevelHeuristic;
    using ::highs::bilevel::BilevelHeuristicContext;
    using ::highs::bilevel::FollowerResponse;
    using ::highs::bilevel::HeuristicCallPoint;
    using ::highs::bilevel::HeuristicSchedule;
    using ::highs::bilevel::RootSlot;
    using ::highs::bilevel::SubmitStatus;
  }  // namespace core
}  // namespace highs::bilevel

#endif  // HIGHS_BILEVEL_BILEVEL_HEURISTIC_H
