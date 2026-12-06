/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef HIGHS_LP_RELAXATION_H_
#define HIGHS_LP_RELAXATION_H_

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "Highs.h"
#include "beers/lp_iface/BeersObjectLp.h"
#include "mip/HighsConflictPool.h"
#include "mip/HighsMipSolver.h"

class HighsDomain;
struct HighsCutSet;
class HighsPseudocost;
class HighsMipWorker;

// An incumbent candidate an LP found while its shared writes are deferred
// (parallel root probe, see HighsLpRelaxation::setDeferredSharedWrites).
// `checked`: the rounding path's point, handed to addIncumbent with its
// objective; otherwise a point for trySolution (unbounded-LP path).
struct HighsDeferredSolution {
  std::vector<double> x;
  double objective;
  int source;
  bool checked;
};

class HighsLpRelaxation {
 public:
  enum class Status {
    kNotSet,
    kOptimal,
    kInfeasible,
    kUnscaledDualFeasible,
    kUnscaledPrimalFeasible,
    kUnscaledInfeasible,
    kUnbounded,
    kError,
  };

 private:
  struct LpRow {
    enum Origin {
      kModel,
      kCutPool,
    };

    Origin origin;
    HighsInt index;
    HighsInt age;
    HighsInt cutpoolindex;

    void get(const HighsMipSolver& mipsolver, HighsInt& len,
             const HighsInt*& inds, const double*& vals) const;

    HighsInt getRowLen(const HighsMipSolver& mipsolver) const;

    bool isIntegral(const HighsMipSolver& mipsolver) const;

    double getMaxAbsVal(const HighsMipSolver& mipsolver) const;

    static LpRow cut(HighsInt index, HighsInt cutpoolindex) {
      return LpRow{kCutPool, index, 0, cutpoolindex};
    }
    static LpRow model(HighsInt index) { return LpRow{kModel, index, 0, -1}; }
  };

  const HighsMipSolver& mipsolver;
  // The LP's solver object.  Its simplex solver is the one the MIP's
  // bilevel_simplex_solver selects; with the engine, the LP's class takes
  // the engine's routes (setUpSolver).
  Highs lpsolver;
  // Its per-solve recipe (request set-up and restore, status mapping, the
  // copy recipe, the basis in the tree's form).
  BeersObjectLp lp_object_;
  // Sticky LP configuration the relaxation owns, written into the solver
  // object's options (applySettings); the members below are the per-solve
  // request fields run() passes to every solve (see makeRequest()).
  LpSettings lp_settings_;
  // The simplex variant of every simplex solve (setSimplexMethod).
  LpMethod simplex_method_ = LpMethod::kDualSimplex;
  // Objective cutoff of every solve (setObjectiveLimit), in the LP's
  // (minimisation) sense.
  double objective_cutoff_ = kHighsInf;
  // Absolute stop on effort() for simplex solves (setWorkDeadline).  Not
  // copied: a copy starts without one, as a copied Highs started without
  // the owner's interrupt callback.
  double work_deadline_ = kHighsInf;

  std::vector<LpRow> lprows;

  std::vector<std::pair<HighsInt, double>> fractionalints;
  std::vector<double> dualproofvals;
  std::vector<HighsInt> dualproofinds;
  // computeBasicDegenerateDuals: candidate columns (~col for the upper side)
  std::vector<HighsInt> degenerateCands_;
  // resolveLp's objective sum: the columns with a nonzero cost and
  // the costs they were taken from (rebuilt when the costs change).
  std::vector<HighsInt> objNonzeroCols_;
  std::vector<double> objCostCopy_;
  HighsCDouble lpObjectiveSum(const std::vector<double>& col_value);
  std::vector<double> dualproofbuffer;
  std::vector<double> colLbBuffer;
  std::vector<double> colUbBuffer;
  // Role of each model column in the complementarity pairs, for
  // keepModelFreeSides: a pair dual (the second member of a column or row
  // pair), a pair primal (the first member of a column pair) or neither.
  // Rebuilt whenever the model's column or pair counts differ from the ones
  // it was built for.
  enum PairRole : uint8_t { kNotInPair = 0, kPairPrimal = 1, kPairDual = 2 };
  std::vector<uint8_t> pairRole_;
  // keepModelFreeSides is off on this relaxation (passDomainBoundsExactly)
  // until the next model load.
  bool domainBoundsExact_ = false;
  // Columns whose LP bounds keepModelFreeSides left looser than the
  // domain's at the last model load.
  HighsInt numFreeSideCols_ = 0;
  HighsInt pairRoleNumCol_ = -1;
  size_t pairRoleNumPairs_ = 0;
  size_t pairRoleNumRowPairs_ = 0;
  // The bounds changeColBounds / changeColBoundsRange pass to the LP.
  std::vector<double> boundEditLower_;
  std::vector<double> boundEditUpper_;
  // B^{-1} row / Farkas ray scratch.
  LpSparseVector row_ep;
  HighsSparseVectorSum row_ap;
  double dualproofrhs;
  bool hasdualproof;
  double objective;
  std::shared_ptr<const LpBasis> basischeckpoint;
  bool currentbasisstored;
  int64_t numlpiters;
  int64_t lastAgeCall;
  double avgSolveIters;
  int64_t numSolved;
  size_t epochs;
  HighsInt maxNumFractional;
  Status status;
  bool adjustSymBranchingCol;
  bool solved_first_lp;
  HighsInt root_seed_later_rows_ = -1;
  HighsMipWorker* worker_;
  // Side-thread copy (a parallel root-probe worker): run/resolveLp must never touch
  // shared MIP state -- no addIncumbent/trySolution, no clique extraction,
  // no live global-domain reads, no shared-profiling calls.  Set
  // explicitly on the worker's copy of the main probe LP, and carried by the
  // copy constructor together with the proof context below: a copy of a
  // side-thread LP is made and solved on that same thread (the pre-sniff
  // copy in probePass), so it must keep the same rules.  The copy of a
  // main-thread LP stays a main-thread LP.  (issue #125)
  bool side_thread_mode_ = false;
  // Non-null while shared writes are deferred (the parallel root probe, on
  // every LP its workers solve, worker 0 included): incumbent candidates go
  // here instead of addIncumbent/trySolution, and proofs skip the clique
  // extraction.  Never copied; the owner sets it per LP.
  std::vector<HighsDeferredSolution>* deferred_solutions_ = nullptr;
  std::string root_lp_method_ = "dual simplex";
  HighsInt root_lp_method_iters_ = -1;
  double root_lp_ipm_time_ = 0.0;
  double root_lp_crossover_time_ = 0.0;
  HighsInt root_lp_crossover_iters_ = -1;
  // Simplex work spent on the next solve outside lpsolver's own run: the race
  // dual's discarded iterations and the winner's crossover pivots, or the SD
  // probe's cold solve behind a vacuous-gate seed.  run() adds it to that
  // solve's iteration count once, so numlpiters / avgSolveIters -- and the
  // root-derived limits built on them (firstrootlpiters, avgrootlpiters:
  // node LP, RENS/RINS, feasibility pump, root re-solve caps) -- see the
  // cold solve's cost rather than a ~0-iteration warm finish.
  HighsInt root_work_credit_iters_ = 0;
  std::function<void()> root_lp_done_hook_;
  // Race-free dual-proof context for side-thread copies: a PRISTINE baseline
  // domain (the worker's pass-start snapshot -- thread-private, without
  // pass-local decisions or the forced side, so computeDualProof folds those
  // into the rhs and the proof globalizes) and the cutoff the LP solves
  // under. When unset, side-thread copies build no proofs at all (the
  // default storeDual*Proof baseline is the LIVE global domain -- a race).
  const HighsDomain* side_thread_proof_domain_ = nullptr;
  double side_thread_proof_cutoff_ = -kHighsInf;
  // Dual proofs this LP built whose clique extraction was skipped because
  // shared writes are deferred (issue #125).  Mutable: computeDualProof is
  // const.  Read by the parallel probe's trace.
  mutable int64_t deferred_proofs_ = 0;
  // When false, iteration-limit/error exits in run() return kError instead
  // of the IPM / from-scratch-presolve recovery re-solves. Probe LPs set
  // this: a recovery solve costs orders of magnitude more than the probe LP
  // itself and replaces the warm basis wholesale; "no valid bound" is the
  // correct probe semantics for a limit-out.
  bool allow_recovery_resolve_ = true;
  bool tree_lp_trace_context_ = false;
  bool beers_lp_sepa_context_ = false;  // follow-up: node separation / aging re-solves
  // A tree node's solve at any MIP level (main and sub-MIP trees), and
  // a strong-branching trial session on the node's LP (the integer-tree
  // route).
  bool beers_lp_mip_tree_context_ = false;
  bool beers_lp_trial_context_ = false;
  // A node's solve of a heuristic search on this LP copy (the dive route).
  bool beers_lp_dive_context_ = false;
  // This LP is a primal heuristic's own LP (setBeersLpHeuristicLp): every
  // solve is an auxiliary request.  Not copied by the copy constructor.
  bool beers_lp_heuristic_lp_ = false;
  // This is the complementarity probe's private LP copy (complprobelp;
  // not copied by the copy constructor: the pre-sniff copy and the parallel
  // pass's worker copies get it explicitly).
  bool beers_lp_probe_context_ = false;
  // This is the main MIP's root LP during the root evaluation (not copied
  // by the copy constructor).
  bool beers_lp_root_context_ = false;
  // The last solve's engine outcome under kLpHintComplProbe: 0 not
  // routed, 1 engine accepted, -1 declined to native, 2 routed but not
  // engine-shaped (native).
  int last_probe_engine_ = 0;
  bool probe_ckpt_ = false;  // beersLpProbeCheckpoint holds an engine checkpoint
  // kProbeChainCappedRows: the last probe side was an engine solve
  // stopped by its iteration cap; the point and the basic columns of the
  // checkpoint (taken after an Optimal solve on a large enough LP).
  bool probe_last_capped_ = false;
  bool probe_base_x_ = false;
  std::vector<double> probe_base_col_, probe_base_row_;
  std::vector<uint8_t> probe_base_basic_;
  bool probe_last_chained_ = false;
  // solveRequest.  Nothing records the solve here: the node-LP trace
  // that did was removed with the fork's simplex tuning.
  LpReturn solveTraced(const LpSolveRequest& request, LpSolveResult& result);
  // The solver object's set-up of the main constructor.
  void setUpSolver();
  // getMatrixView's column-wise copy of a row-wise matrix.
  mutable HighsSparseMatrix matrix_scratch_;
  // computeLPDegneracy's basis statuses.
  mutable std::vector<LpBasisStatus> degeneracy_cstat_, degeneracy_rstat_;
  // HighsProfiling::solveCall on the MIP's shared profiler; a no-op on a
  // side-thread LP (the profiler's per-thread slots are indexed by the
  // scheduler's thread number, 0 on every side thread).
  void sharedProfilingSolveCall(const char* model);

  bool node_resolve_active_ = false;  // true only inside resolveLp's run() call

  // The per-solve request of every solve of this LP: time limit, cutoff and,
  // for a simplex method, the work deadline.
  LpSolveRequest makeRequest(LpMethod method) const;
  // configure(lp_settings_).
  void applySettings();
  // One solve of the LP with makeRequest(method) and `hints`; `trace`
  // routes it through solveTraced; `interrupt`, when given, is the
  // request's interrupt flag.
  const LpSolveResult& solveLpWith(
      LpMethod method, uint32_t hints = 0, bool trace = false,
      const std::atomic<bool>* interrupt = nullptr);

  double dualFeasibilityTolerance() const {
    return lpsolver.getOptions().dual_feasibility_tolerance;
  }
  LpReturn solveState(LpSolveResult& state) const {
    return lp_object_.solveState(state);
  }

  void storeDualInfProof();

  void storeDualUBProof();

  bool checkDualProof() const;

 public:
  HighsLpRelaxation(const HighsMipSolver& mip);

  HighsLpRelaxation(const HighsLpRelaxation& other);
  ~HighsLpRelaxation();

  // Called only around HighsSearch::evaluateNode's main solve. Root, probing,
  // and heuristic calls cannot become tree records through resolveLp alone.
  void setTreeLpTraceContext(bool tree) { tree_lp_trace_context_ = tree; }
  // The separation route: the re-solves of a tree node's separation
  // rounds (resolveLp after addCuts, the re-solve inside
  // performAging / removeCuts) under the tree route of the model, so the
  // engine absorbs the row events instead of being evicted by a
  // native solve.  Set by the tree search around node separation and the
  // conflict-path aging; roots, probes and heuristics stay native.
  void setBeersLpSepaContext(bool on) { beers_lp_sepa_context_ = on; }
  // The integer-tree route: the node LPs of
  // trees the pair-tree route does not cover (a model with integer
  // columns or without complementarity pairs, any sub-MIP's tree), their
  // separation, aging and conflict re-solves and, inside a trial context,
  // their strong-branching trials and the re-solve that restores the node
  // (kLpHintMipTree, kLpHintTrial).  Set by the tree search around a
  // node's evaluation and around its strong branching; roots, probes and
  // heuristic searches stay off the route.
  void setBeersLpMipTreeContext(bool on) { beers_lp_mip_tree_context_ = on; }
  void setBeersLpTrialContext(bool on) { beers_lp_trial_context_ = on; }
  // The dive route: the node LPs of a heuristic
  // search on this LP, a private copy of a relaxation's LP (the dives of
  // the root and node heuristics, the complementarity neighbourhood
  // search), and those nodes' conflict re-solves.  Under this context
  // solveLpWith sets kLpHintDive with the hint the model's tree nodes
  // carry; the request keeps its work deadline (setWorkDeadline).  Set by
  // the heuristic search around a node evaluation.
  void setBeersLpDiveContext(bool on) { beers_lp_dive_context_ = on; }
  // The LP of a stock rounding heuristic (randomized rounding, the
  // line-search rounding's rounded point): an LP of its own over the
  // continuous columns once the integer columns are fixed.  Its solves
  // carry kLpHintAuxiliary (tally row `rounding`): the first one the cold route, behind the LP presolve when
  // the LP runs with it, or a warm solve from the root basis it was given.
  void setBeersLpHeuristicLp();
  // The root route: the warm solves of a root LP that holds a basis
  // (separation rounds, cut aging, re-solves after propagated or
  // reduced-cost-fixed bounds, and a first solve after loadModel from a
  // basis), so the engine absorbs the cut rows in place.  The main MIP's root
  // of a pure-pair model runs under the pair-tree route's settings
  // (kLpHintBilevelRoot with kLpHintBilevelPairTree); the root of a model with
  // integer columns or without pairs and every sub-MIP's root under the
  // integer-tree route's (kLpHintBilevelRoot with kLpHintMipTree).  Set by
  // evaluateRootNode on the root LP.
  void setBeersLpRootContext(bool on) { beers_lp_root_context_ = on; }
  // The probe route: the complementarity probe's warm re-solves
  // (complprobelp past its first solve, main thread) on the engine,
  // kLpHintComplProbe.
  // The pre-sniff copy and the parallel side workers route too.  Asks
  // this LP's LP (routesHints): an LP that routes no probe solves
  // (bilevel_simplex_solver=highs) keeps the route and its mechanics (pre-sniff warm
  // solve, cap-out miss run) off.
  bool beersLpProbeEnabled() const;
  void setBeersLpProbeContext(bool on) { beers_lp_probe_context_ = on; }
  bool beersLpProbeContext() const { return beers_lp_probe_context_; }
  // Every forced side starts from the engine checkpoint of the pass base
  // (taken by beersLpProbeCheckpoint after the warm solve, seeding the engine
  // from that native optimum if none is loaded); beersLpProbeRestore reinstalls
  // it before the next probe solve, which then replays the bound edits
  // since the checkpoint (rebase policy, see beersLpProbeEnabled).
  bool beersLpProbeCheckpoint();
  // dom (a forced side's domain before its solve, rebase mode): see
  // kProbeChainCappedRows.  The base re-solve passes none and always
  // restores.
  void beersLpProbeRestore(const HighsDomain* dom = nullptr);
  bool lastProbeChained() const { return probe_last_chained_; }
  // After a probe solve: records whether an engine side stopped at its
  // iteration cap (kProbeChainCappedRows).
  void beersLpProbeAfterSolve(Status st);
  bool beersLpProbeHasCheckpoint() const { return probe_ckpt_; }
  // A new pass: forget the previous pass's checkpoint.
  void beersLpProbeResetCheckpoint() {
    probe_ckpt_ = false;
    probe_last_capped_ = false;
    probe_base_x_ = false;
  }
  int lastProbeEngineOutcome() const { return last_probe_engine_; }

  void setProfiling(HighsProfiling* profiling);
  // A private profiling target for a copy solved off the MIP's solve thread
  // (parallel root-probe workers).
  void setSingleThreadedProfiling(HighsProfiling* profiling);

  void getCutPool(HighsInt& num_col, HighsInt& num_cut,
                  std::vector<double>& cut_lower,
                  std::vector<double>& cut_upper,
                  HighsSparseMatrix& cut_matrix) const;

  class Playground {
    friend class HighsLpRelaxation;
    HighsLpRelaxation* lp;
    bool iterateStored;

    Playground(HighsLpRelaxation* lp) : lp(lp), iterateStored(false) {}

   public:
    Playground(Playground&& other)
        : lp(other.lp), iterateStored(other.iterateStored) {
      other.iterateStored = false;
    }

    Playground& operator=(Playground&& other) {
      std::swap(lp, other.lp);
      std::swap(iterateStored, other.iterateStored);
      return *this;
    }

    HighsLpRelaxation::Status solveLp(HighsDomain& localdom) {
      if (iterateStored) {
        lp->flushDomain(localdom);
        lp->lpsolver.getIterate();
      } else {
        assert(lp->solveInfoCurrent());
        lp->lpsolver.putIterate();
        lp->flushDomain(localdom);
        iterateStored = true;
      }

      return lp->run(false);
    }

    Playground(const Playground& other) = delete;
    Playground& operator=(const Playground& other) = delete;

    ~Playground() {
      if (iterateStored) {
        lp->lpsolver.getIterate();
        lp->run();
        // If desired, here is the place to clear the stored iterate
      }
    }
  };

  Playground playground() { return Playground(this); }

  void loadModel();

  // Bilevel diagnostic (BEERS_COUPLING_STATS): after each solved node LP, count
  // the cut rows whose support spans BOTH a dual-block column (lambda) and a
  // non-lambda column -- i.e. rows that break the primal/dual block-diagonal
  // structure of the KKT relaxation.  Aggregated into a per-process histogram
  // dumped at exit.  No-op unless the env var is set.
  void recordCouplingStats() const;

  // True if any CUT row currently in the LP has support on both a dual-block
  // (lambda) column and a non-lambda column -- i.e. a cut that re-couples the
  // primal/dual blocks.  Used by the probe dual-skip gate: when the probe LP
  // is coupling-free, forcing lambda=0 cannot move the objective through a cut.
  bool hasCouplingCut(const std::vector<char>& isLambda) const;

  void getRow(HighsInt row, HighsInt& len, const HighsInt*& inds,
              const double*& vals) const {
    if (row < mipsolver.numRow())
      assert(lprows[row].origin == LpRow::Origin::kModel);
    else
      assert(lprows[row].origin == LpRow::Origin::kCutPool);
    lprows[row].get(mipsolver, len, inds, vals);
  }

  bool isRowIntegral(HighsInt row) const {
    assert(row < (HighsInt)lprows.size());
    return lprows[row].isIntegral(mipsolver);
  }

  HighsInt getRowLen(HighsInt row) const {
    return lprows[row].getRowLen(mipsolver);
  }

  double getMaxAbsRowVal(HighsInt row) const {
    return lprows[row].getMaxAbsVal(mipsolver);
  }

  void setAdjustSymmetricBranchingCol(bool adjustSymBranchingCol) {
    this->adjustSymBranchingCol = adjustSymBranchingCol;
  }

  void resetToGlobalDomain(const HighsDomain& globaldom);

  void computeBasicDegenerateDuals(double threshold, HighsDomain& localdom,
                                   HighsDomain& globaldom,
                                   HighsConflictPool& conflictpol,
                                   HighsPseudocost& pseudocost,
                                   bool getdualproof);

  double getAvgSolveIters() { return avgSolveIters; }

  // ---- Model reads ---------------------------------------------------------
  // Zero-copy views of the LP's current costs and bounds (the interface's
  // *Data() views).  Valid until the next change to the LP; re-read after
  // any edit, solve or basis change.
  struct ModelView {
    HighsInt num_col;
    HighsInt num_row;
    const double* col_cost;
    const double* col_lower;
    const double* col_upper;
    const double* row_lower;
    const double* row_upper;
  };
  ModelView getModelView() const;
  // Face canonicalisation (branching-point strategy "face" / "auto"): the
  // optimum of `cost` over the node LP's optimal face, warm from the current
  // basis.  The face is
  // {z in P : z_j at its bound where |d_j| > dtol, row r active where
  // |y_r| > dtol} -- complementary slackness with ANY optimal dual, so the
  // face (and, for a generic cost, its unique optimum) does not depend on
  // which optimal vertex the node solve returned.  Integer columns stay
  // fixed at their node values.  Never touches the node LP or its basis.
  // Returns false (out untouched) unless the face LP solves Optimal and its
  // point keeps the node objective within tolerance (1e-6 relative).
  // BEERS_FACE_CANON_ITERS (default 20000) caps its simplex iterations.
  struct FaceCanonStats {
    long long calls = 0, ok = 0, iters = 0, fail_status = 0, fail_obj = 0;
    long long rebuilds = 0, dd_nonbasic = 0;
    double seconds = 0.0, setup_seconds = 0.0;
    double ticks = 0.0;
    // Lane anatomy (filled only with BEERS_FACE_CANON_STATS): iterations
    // per solve in buckets 0, 1, 2, 3-5, 6-10, 11-20, 21-50, > 50; edits
    // sent; node-bound changes since the previous call (the path delta) and
    // fix-status flips; returned point equal to the node point; seconds
    // split into face bounds / edit send / solve / extraction.
    long long hist[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    long long edit_cols = 0, edit_rows = 0, path_cols = 0, fix_flips = 0,
              row_fix_flips = 0, same_point = 0, warm_solves = 0;
    double t_bounds = 0.0, t_edits = 0.0, t_solve = 0.0, t_extract = 0.0;
    // Start rule: solves started from the node basis with primal simplex,
    // their iterations, and the relaxations where a node start failed.
    long long node_starts = 0, node_start_iters = 0, node_start_offs = 0;
    void add(const FaceCanonStats& o) {
      calls += o.calls;
      ok += o.ok;
      iters += o.iters;
      fail_status += o.fail_status;
      fail_obj += o.fail_obj;
      rebuilds += o.rebuilds;
      dd_nonbasic += o.dd_nonbasic;
      seconds += o.seconds;
      setup_seconds += o.setup_seconds;
      ticks += o.ticks;
      for (int k = 0; k < 8; ++k) hist[k] += o.hist[k];
      edit_cols += o.edit_cols;
      edit_rows += o.edit_rows;
      path_cols += o.path_cols;
      fix_flips += o.fix_flips;
      row_fix_flips += o.row_fix_flips;
      same_point += o.same_point;
      warm_solves += o.warm_solves;
      t_bounds += o.t_bounds;
      t_edits += o.t_edits;
      t_solve += o.t_solve;
      t_extract += o.t_extract;
      node_starts += o.node_starts;
      node_start_iters += o.node_start_iters;
      node_start_offs += o.node_start_offs;
    }
  };
  // depth: the node's depth in the tree (-1 unknown); a solve whose node is
  // not one level below the previous face solve's is a jump (start rule).
  bool faceCanonicalPoint(const std::vector<double>& cost, double dtol,
                          std::vector<double>& out, FaceCanonStats& stats,
                          HighsInt depth);

 private:
  // The face lane's environment knobs, read once per process:
  // BEERS_FACE_CANON_STATS (lane anatomy counters), BEERS_FACE_CANON_ITERS
  // (iteration cap, default 20000; a test hook that makes every face LP
  // fail).
  struct FaceLaneEnv {
    bool stats = false;
    LpCount iteration_limit = 20000;
  };
  static const FaceLaneEnv& faceLaneEnv();
  bool faceJump(HighsInt depth) const;
  static bool faceMoved(HighsInt num_edits, HighsInt ncol, HighsInt nrow);
  bool faceCanonicalLane(const std::vector<double>& cost, double obj0,
                         const double* model_cost, std::vector<double>& out,
                         FaceCanonStats& stats,
                         std::chrono::steady_clock::time_point t0,
                         HighsInt depth);
  // faceCanonicalPoint's own LP (a copy of the node LP with face bounds) and
  // its warm-start state: an LP on its own solver object (with the MIP's
  // node-LP engine options, BeersObjectLp::setUpRouted), created on first
  // use and kept across nodes.  Solved under kLpHintBilevelCleanup, so the
  // solver object's resident Beers LP cleanup lane answers it
  // (bilevel_simplex_solver=beers-lp); the built-in simplex solves it
  // otherwise.  No raw solver is involved.
  std::unique_ptr<BeersObjectLp> face_lp_;
  std::vector<LpIndex> face_edit_index_, face_redit_index_;
  std::vector<double> face_edit_lower_, face_edit_upper_;
  std::vector<double> face_redit_lower_, face_redit_upper_;
  // Rebuild signature of the face LP: each row's origin and cut-pool slot,
  // the slot's occupancy generation (a recycled slot holds another cut), the
  // restart count (model rows change) and the total nonzero count.
  std::vector<std::pair<HighsInt, HighsInt>> face_sig_rows_;
  std::vector<uint32_t> face_sig_gen_;
  HighsInt face_sig_restarts_ = -1;
  int64_t face_sig_nnz_ = -1;
  std::vector<double> face_col_lower_, face_col_upper_, face_row_lower_,
      face_row_upper_;
  // Anatomy only (BEERS_FACE_CANON_STATS): the previous call's node
  // bounds and fix marks.
  std::vector<double> face_prev_lo_, face_prev_up_;
  std::vector<uint8_t> face_prev_fix_, face_prev_rfix_;
  // Depth of the previous face solve (-1 none) and the node-basis scratch
  // of the start rule.
  HighsInt face_prev_depth_ = -1;
  bool face_start_off_ = false;  // a node start failed: rule off (sticky)
  LpBasis face_node_basis_;
  LpBasis face_prev_basis_;  // the face optimum before a node start

 public:
  // Zero-copy view of A, column-wise (model rows, then cut rows, in each
  // column), with the same validity as ModelView.
  struct MatrixView {
    const HighsInt* start;  // num_col + 1 entries
    const HighsInt* index;
    const double* value;
  };
  MatrixView getMatrixView() const;
  // The LP as a HighsLp: structure from the interface, the metadata the
  // LP does not carry (names, model name, the bilevel_ residue of
  // loadModel's clear) from the model the LP was loaded from -- the copy
  // getLp() used to return.
  void exportLp(HighsLp& lp) const;

  // ---- Solution reads ------------------------------------------------------
  // References to the last solve's vectors (live: valid until the next
  // change to the LP); the flags are read when the view is made.
  struct Solution {
    const std::vector<double>& col_value;
    const std::vector<double>& col_dual;
    const std::vector<double>& row_value;
    const std::vector<double>& row_dual;
    bool value_valid;
    bool dual_valid;
  };
  Solution getSolution() const {
    return Solution{colValues(), colDuals(), rowValues(), rowDuals(),
                    lpsolver.primalValuesValid(), lpsolver.dualValuesValid()};
  }
  // One vector at a time, without a copy while the simplex solver holds
  // the answer (Highs::getSolutionVector).
  const std::vector<double>& colValues() const {
    return lpsolver.getSolutionVector(BeersSimplexVector::kColValue);
  }
  const std::vector<double>& colDuals() const {
    return lpsolver.getSolutionVector(BeersSimplexVector::kColDual);
  }
  const std::vector<double>& rowValues() const {
    return lpsolver.getSolutionVector(BeersSimplexVector::kRowValue);
  }
  const std::vector<double>& rowDuals() const {
    return lpsolver.getSolutionVector(BeersSimplexVector::kRowDual);
  }

  // ---- Solve state ---------------------------------------------------------
  // The last solve's outcome as the LP reports it now (an edit or basis
  // change may have invalidated it: status kNotSolved).  False once
  // invalidated (BeersObjectLp::solveState).
  bool currentSolveState(LpSolveResult& state) const {
    return solveState(state) == LpReturn::kOk;
  }
  // The status alone (currentSolveState's status, without the record).
  LpStatus currentLpStatus() const { return lp_object_.currentStatus(); }
  // The solve information is still current (no invalidating change since).
  bool solveInfoCurrent() const { return lp_object_.solveInfoCurrent(); }
  // The last solve was stopped by its work deadline or an interrupt.
  bool lastSolveInterrupted() const {
    const LpStatus status = currentLpStatus();
    return status == LpStatus::kWorkLimit || status == LpStatus::kInterrupted;
  }
  // Cumulative work of this LP in LP work units (one HEkk synthetic tick on
  // the solver object); never reset.
  double effort() const { return lp_object_.effort(); }
  // Which solver of the LP answered the last solve.
  LpSolveRoute lastSolveRoute() const { return lp_object_.lastResult().route; }

  double slackUpper(HighsInt row, const HighsDomain& globaldom) const;

  double slackLower(HighsInt row, const HighsDomain& globaldom) const;

  double rowLower(HighsInt row) const {
    return lpsolver.getLp().row_lower_[row];
  }

  double rowUpper(HighsInt row) const {
    return lpsolver.getLp().row_upper_[row];
  }

  double colLower(HighsInt col, const HighsDomain& globaldom) const {
    const HighsInt num_col = lpsolver.getNumCol();
    return col < num_col ? lpsolver.getLp().col_lower_[col]
                         : slackLower(col - num_col, globaldom);
  }

  double colUpper(HighsInt col, const HighsDomain& globaldom) const {
    const HighsInt num_col = lpsolver.getNumCol();
    return col < num_col ? lpsolver.getLp().col_upper_[col]
                         : slackUpper(col - num_col, globaldom);
  }

  bool isColIntegral(HighsInt col) const {
    const HighsInt num_col = lpsolver.getNumCol();
    return col < num_col ? mipsolver.isColIntegral(col)
                         : isRowIntegral(col - num_col);
  }

  double solutionValue(HighsInt col) const {
    const HighsInt num_col = lpsolver.getNumCol();
    return col < num_col ? colValues()[col] : rowValues()[col - num_col];
  }

  Status getStatus() const { return status; }

  int64_t getNumLpIterations() const { return numlpiters; }
  // See root_work_credit_iters_.
  void creditRootWork(HighsInt iters) {
    if (iters > 0) root_work_credit_iters_ += iters;
  }

  bool integerFeasible() const {
    if ((status == Status::kOptimal ||
         status == Status::kUnscaledPrimalFeasible) &&
        fractionalints.empty())
      return true;

    return false;
  }

  void setMipWorker(HighsMipWorker& worker) { worker_ = &worker; };

  // Mark this relaxation as a detached side-thread copy (parallel root-probe
  // worker).
  void setSideThreadMode() { side_thread_mode_ = true; }
  bool sideThreadMode() const { return side_thread_mode_; }

  // Defer shared writes (parallel root probe): incumbent candidates are
  // appended to `sink` (nullptr ends the deferral) and dual proofs skip the
  // clique extraction.  A side-thread LP without a sink keeps its historic
  // rule (no fractionality scan, so no candidates); with one, and with a
  // proof context, it scans against the pristine baseline domain.
  void setDeferredSharedWrites(std::vector<HighsDeferredSolution>* sink) {
    deferred_solutions_ = sink;
  }
  bool sharedWritesDeferred() const {
    return side_thread_mode_ || deferred_solutions_ != nullptr;
  }
  int64_t deferredProofs() const { return deferred_proofs_; }
  // Fold a short-lived copy's count into this LP's (the pre-sniff copy).
  void absorbDeferredProofs(const HighsLpRelaxation& copy) {
    deferred_proofs_ += copy.deferred_proofs_;
  }

  // Enable dual-proof harvest on a side-thread copy: `baseline` must be a
  // thread-private pristine domain (see side_thread_proof_domain_) that
  // outlives the copy; `cutoff` the objective limit of the coming solves.
  void setSideThreadProofContext(const HighsDomain* baseline, double cutoff) {
    side_thread_proof_domain_ = baseline;
    side_thread_proof_cutoff_ = cutoff;
  }

  // Disable the IPM / presolve recovery re-solves on limit/error exits
  // (probe LPs: treat a limit-out as "no valid bound").
  void setNoRecoveryResolve() { allow_recovery_resolve_ = false; }

  double computeBestEstimate(const HighsPseudocost& ps) const;

  // The best estimate of a node from its relaxation objective and the
  // fractional integers of its point (computeBestEstimate of this LP's).
  static double bestEstimate(
      const HighsMipSolver& mipsolver, const HighsPseudocost& ps,
      double objective,
      const std::vector<std::pair<HighsInt, double>>& fractional);

  double computeLPDegneracy(const HighsDomain& localdomain) const;

  static bool scaledOptimal(Status status) {
    switch (status) {
      case Status::kOptimal:
      case Status::kUnscaledDualFeasible:
      case Status::kUnscaledPrimalFeasible:
      case Status::kUnscaledInfeasible:
        return true;
      default:
        return false;
    }
  }

  static bool unscaledPrimalFeasible(Status status) {
    switch (status) {
      case Status::kOptimal:
      case Status::kUnscaledPrimalFeasible:
        return true;
      default:
        return false;
    }
  }

  static bool unscaledDualFeasible(Status status) {
    switch (status) {
      case Status::kOptimal:
      case Status::kUnscaledDualFeasible:
        return true;
      default:
        return false;
    }
  }

  void recoverBasis();

  void setObjectiveLimit(double objlim = kHighsInf);

  // ---- Basis -----------------------------------------------------------------
  void storeBasis() {
    if (!currentbasisstored && lpsolver.basisValid()) {
      std::shared_ptr<LpBasis> basis = std::make_shared<LpBasis>();
      getBasis(*basis);
      basischeckpoint = std::move(basis);
      currentbasisstored = true;
    }
  }

  std::shared_ptr<const LpBasis> getStoredBasis() const {
    return basischeckpoint;
  }

  void setStoredBasis(std::shared_ptr<const LpBasis> basis) {
    basischeckpoint = std::move(basis);
    currentbasisstored = false;
  }

  // Starts of queued nodes, kept by the solver object's simplex solver
  // (Highs::keepSimplexStart and the calls beside it).
  void keepStart(LpStartTag& tag) { lp_object_.keepStart(tag); }
  void releaseStart(const LpStartTag& tag) { lp_object_.releaseStart(tag); }
  void preferStart(const LpStartTag& tag) { lp_object_.preferStart(tag); }
  // Solver state the simplex solver retains (Highs::simplexRetainedBytes;
  // safe to read from another thread).
  size_t retainedBytes() const { return lpsolver.simplexRetainedBytes(); }

  bool basisValid() const { return lpsolver.basisValid(); }
  // Statuses of the current basis, without copying it (precondition: a
  // basis of the LP's dimensions is held).
  LpBasisStatus colBasisStatus(HighsInt col) const {
    return lp_object_.colBasisStatus(col);
  }
  LpBasisStatus rowBasisStatus(HighsInt row) const {
    return lp_object_.rowBasisStatus(row);
  }
  // Just the statuses of the current basis (no payload), into reused
  // vectors.
  void getBasisStatuses(std::vector<LpBasisStatus>& col_status,
                        std::vector<LpBasisStatus>& row_status) const {
    lp_object_.getBasisStatuses(col_status, row_status);
  }
  // The current basis in either form, with the tag the simplex solver
  // knows it by (LpBasis payload).  The HighsBasis forms serve the MIP data
  // that keeps HighsBasis (firstrootbasis, the SD probe basis).
  void getBasis(LpBasis& basis) const { lp_object_.getBasis(basis); }
  void getBasis(HighsBasis& basis) const { lp_object_.getBasis(basis); }
  LpReturn setBasis(const LpBasis& basis) { return lp_object_.setBasis(basis); }
  LpReturn setBasis(const HighsBasis& basis);
  static void toLpBasis(const HighsBasis& from, LpBasis& to);
  // The HiGHS isBasisConsistent test: right dimensions, num_row basics.
  bool basisConsistent(const LpBasis& basis) const;
  // Drop basis, factorization and solution: the next solve is cold.
  void clearSolverState() { lpsolver.clearSolver(); }

  // ---- Tableau -------------------------------------------------------------
  bool hasFactorization() const { return lpsolver.hasInvert(); }
  const HighsInt* basicHeader() const {
    return lpsolver.hasInvert() ? lpsolver.getBasicVariablesArray() : nullptr;
  }
  LpReturn basisInverseRow(HighsInt position, LpSparseVector& row) {
    return lp_object_.basisInverseRow(position, row);
  }
  LpReturn basisInverseRowDense(HighsInt position, double* row) {
    return lp_object_.basisInverseRowDense(position, row);
  }
  LpReturn tableauRow(HighsInt position, LpSparseVector& row,
                      const LpSparseVector* binv_row = nullptr) {
    return lp_object_.tableauRow(position, row, binv_row);
  }
  LpReturn tableauRowDense(HighsInt position, double* row,
                           const double* binv_row = nullptr) {
    return lp_object_.tableauRowDense(position, row, binv_row);
  }
  const double* dualEdgeWeights() const {
    return lpsolver.getDualEdgeWeights();
  }

  // ---- Edits -------------------------------------------------------------------
  // Column bounds from a domain: both apply keepModelFreeSides.
  void changeColBounds(HighsInt num, const HighsInt* cols, const double* lower,
                       const double* upper);
  void changeColBoundsRange(HighsInt from, HighsInt to, const double* lower,
                            const double* upper);
  // On a model with complementarity pairs, the LP bounds of a continuous
  // column keep the model's infinite sides.  The model is the presolved
  // model: a bound the MIP presolve derives is a model bound and enters the
  // LP; only sides that stay infinite in the presolved model are kept
  // infinite here.  For each listed column
  // (cols[k], or from + k without a list) that is continuous and not fixed
  // (lower < upper):
  //  - a pair dual gets every model-infinite side as infinite;
  //  - a pair primal keeps the domain's bounds: the complementarity probe's
  //    forced-side LPs and the node LPs of pair trees need its derived
  //    bounds (knapsack interdiction closes its root in the probe with
  //    them, and its node LPs cost about 30 % more without them);
  //  - any other column that the model leaves one-sided gets its free side
  //    as infinite;
  //  - any other column free in the model keeps a derived bound only while
  //    it has one: with both sides derived the LP gets the upper one and
  //    the lower side infinite.  The choice of the upper side is measured,
  //    not structural: on the satellites models, the far bounds that the
  //    infinite bound range derives on free columns are mostly lower sides
  //    (236 of 257 on satellites1-25), and the tighter ones are mostly
  //    upper sides.  The rule is not monotone: a
  //    column with only a derived lower bound has it in the LP and loses
  //    it once an upper bound is derived.  That only loosens the LP; the
  //    simplex re-places a nonbasic column whose side becomes infinite
  //    (TestBeersObjectLpCalls, LpIfaceConformanceEdits).
  // Bounds that propagation derives on such sides stay in the domain, which
  // propagates, prunes and analyses conflicts with them.  In the LP they
  // are mostly far from the LP point and box the column: the dual simplex
  // then starts far from feasibility (the satellites root LP) and needs
  // more iterations per node LP (the clique-interdiction trees).  A fixed
  // column, e.g. a pair branching decision, is passed as it is.
  void keepModelFreeSides(HighsInt num, const HighsInt* cols, HighsInt from,
                          double* lower, double* upper);
  // Columns whose LP bounds keepModelFreeSides left looser than the
  // domain's at the last model load.
  HighsInt numFreeSideCols() const { return numFreeSideCols_; }
  // Pass the domain's column bounds to the LP as they are, and stop
  // applying keepModelFreeSides on this relaxation until the next model
  // load.  Returns true iff some
  // column's LP bound was looser than the domain's.  For an unbounded
  // answer: a bound that the LP leaves out (from complementarity
  // propagation, probing, a conflict or the cutoff) can be all that blocks
  // an improving direction, so the answer is checked against the domain's
  // bounds before any status is claimed.
  bool passDomainBoundsExactly(const HighsDomain& domain);
  void changeRowBoundsRange(HighsInt from, HighsInt to, const double* lower,
                            const double* upper) {
    lpsolver.changeRowsBounds(from, to, lower, upper);
  }
  void changeColCostsRange(HighsInt from, HighsInt to, const double* cost) {
    lpsolver.changeColsCost(from, to, cost);
  }
  // Writable views of the last solution (Highs::mutableSolutionVector).
  std::vector<double>& mutableColValues() {
    return lpsolver.mutableSolutionVector(BeersSimplexVector::kColValue);
  }
  std::vector<double>& mutableColDuals() {
    return lpsolver.mutableSolutionVector(BeersSimplexVector::kColDual);
  }

  // ---- Configuration -------------------------------------------------------
  // LP presolve of the following solves (sticky).
  void setPresolve(bool on);
  // Solver log output of the following solves (sticky).
  void setOutput(bool on);
  // Primal feasibility tolerance of the following solves (sticky), and the
  // configured value (relaxationSettings: mip_feasibility_tolerance).
  void setPrimalFeasibilityTolerance(double tol);
  double primalFeasibilityTolerance() const {
    return lp_settings_.primal_feasibility_tolerance;
  }
  // The simplex variant of the following simplex solves (sticky):
  // kDualSimplex or kPrimalSimplex.
  void setSimplexMethod(LpMethod method);
  // The method the LP falls back on when a solve names none.  run() always
  // names one, so this only records a caller's intent (the fresh LP of
  // HighsSearch's last-resort re-evaluation asks for barrier).
  void setDefaultMethod(LpMethod method);
  // No intra-solve parallelism for the node LPs after the root LP
  // (LpSettings::parallel off, sticky).
  void setSerialNodeLps();
  // HiGHS-only, path and performance only: no bound perturbation in primal
  // simplex (the feasibility pump's LP).  A no-op on other LPs.
  void disablePrimalBoundPerturbation();
  // Absolute stop on effort() for the following simplex solves (sticky);
  // kHighsInf = none.  A stopped solve has status kWorkLimit (run() returns
  // kError).
  void setWorkDeadline(double deadline) { work_deadline_ = deadline; }

  const HighsMipSolver& getMipSolver() const { return mipsolver; }

  HighsInt getNumModelRows() const { return mipsolver.numRow(); }

  HighsInt numRows() const { return lpsolver.getNumRow(); }

  HighsInt numCols() const { return lpsolver.getNumCol(); }

  HighsInt numNonzeros() const { return lpsolver.getNumNz(); }

  void addCuts(HighsCutSet& cutset);

  void performAging(bool deleteRows = false);

  void resetAges();

  void notifyCutPoolsLpCopied(HighsInt n);

  void removeObsoleteRows(bool notifyPool = true);

  // Remove specific cut-pool rows from the LP (used by retraction: a
  // separator withdrawing bound-neutral cuts it added earlier).  poolIdx
  // holds pool cut indices of `pool`; rows of other pools are untouched.
  // Notifies lpCutRemoved and re-optimizes if anything was removed.
  // Returns the number of rows removed.
  HighsInt removePoolCuts(const HighsCutPool& pool,
                          const std::vector<HighsInt>& poolIdx);

  void removeWorkerSpecificRows();

  void removeCuts(HighsInt ndelcuts, std::vector<HighsInt>& deletemask);

  void removeCuts();

  void flushDomain(HighsDomain& domain, bool continuous = false);

  bool hasDualProof() const { return hasdualproof; }

  void getDualProof(const HighsInt*& inds, const double*& vals, double& rhs,
                    HighsInt& len) {
    inds = dualproofinds.data();
    vals = dualproofvals.data();
    rhs = dualproofrhs;
    len = dualproofinds.size();
  }

  bool computeDualProof(const HighsDomain& globaldomain, double upperbound,
                        std::vector<HighsInt>& inds, std::vector<double>& vals,
                        double& rhs, bool extractCliques = true) const;

  // True if a complementarity row pair's bounds are node-locally pinned in
  // the current LP; dual proofs are then only subtree-valid and must not be
  // stored/used globally.
  bool rowBoundsLocallyModified() const;
  bool rowBoundsLocallyModified(const HighsDomain& baseline) const;

  bool computeDualInfProof(const HighsDomain& globaldomain,
                           std::vector<HighsInt>& inds,
                           std::vector<double>& vals, double& rhs) const;

  Status resolveLp(HighsDomain* domain = nullptr);

  // The option block every relaxation instance gets, in two parts.  Shared
  // with the SD root aggregate's plain-LP probe so that LP is solved the way
  // the root LP is (docs/root_lp_racing.md: opm2-z10-s4 probe 62 s vs root
  // LP 19 s on the same LP under a default Highs).
  // The neutral part (output off, seed, feasibility tolerances), for any
  // LP.
  static LpSettings relaxationSettings(const HighsOptions& mip_options);
  // The HiGHS-only part, on the LP's solver object: it forwards the MIP's
  // simplex_dual_edge_weight_strategy,
  // dual_simplex_cost_perturbation_multiplier, simplex_price_strategy,
  // simplex_update_limit and simplex_scale_strategy to the LP, each after
  // dropping the simplex solver's retained states.
  static void applyRelaxationTuning(Highs& lp, const HighsOptions& mip_options);

  Status run(bool resolve_on_error = true);

  // Root LP racing (bilevel-only; docs/root_lp_racing.md).  At the main
  // MIP's first root solve (with or without a basis), dual simplex runs
  // alone for a static grace period; if it has not finished, IPX / HiPO
  // lanes start cold on private copies of the LP and the first optimal
  // finisher wins.  runRootRace returns the call status of the solve that
  // left its result in lpsolver (an IPM winner's basis has been installed
  // and re-solved warm); `warm_start`: the dual starts from the basis the
  // LP holds.
  bool rootRaceEligible(bool valid_basis, bool use_simplex,
                        bool log_reason = true) const;
  const LpSolveResult& runRootRace(const LpSolveRequest& request,
                                   bool warm_start);

  // The race on any LP object (the main root LP and the strong-duality
  // block's first root LP).  `lp` is copied for the lanes before
  // `dual_solve` runs the simplex on the caller's LP object; the flag it
  // receives stops that solve when a lane wins.  `what` names the LP in
  // the -V trace (empty for the main root LP); `dual_label` names the
  // simplex method.
  struct RaceOutcome {
    LpSolveResult dual_result;
    double dual_wall = 0.0;
    bool raced = false;          // lanes were set up
    bool lanes_started = false;  // the grace passed with the dual running
    int winner = -1;             // 0: the dual, k: lane k, -1: none
    std::string lane_name;
    LpMethod lane_method = LpMethod::kBarrier;
    LpSolveResult lane_result;
    LpCount lane_finish_iterations = 0;
    double lane_ipm_wall = 0.0;
    double lane_crossover_wall = 0.0;
    LpBasis lane_basis;  // the winning lane's basis, statuses only
  };
  // Grace period: the dual runs alone this long before the lanes start
  // (wall clock).  `lane_finish_hints`: the hints under which the node-LP
  // engine finishes a barrier lane's crossover basis
  // (rootRaceFinishHints for the MIP's root LPs).  The race reads only the
  // options and the clock it is given.
  static constexpr double kRootRaceGraceSecs = 1.0;
  static RaceOutcome raceLp(
      const HighsOptions& options, const HighsTimer& timer,
      uint32_t lane_finish_hints, const HighsLp& lp,
      const LpSettings& lane_settings, double objective_cutoff,
      const std::function<LpSolveResult(const std::atomic<bool>*)>& dual_solve,
      const std::string& what, const std::string& dual_label,
      double grace = kRootRaceGraceSecs);
  static uint32_t rootRaceFinishHints(const HighsMipSolver& mipsolver);
  // The reason shared by both races to stay out (nullptr: none): the
  // switch, an IPM request (mip_lp_solver), a sub-MIP, a restart, a model
  // without pairs, fewer than two threads, the size limit.
  static const char* raceGateReason(const HighsMipSolver& mipsolver,
                                    double num_nz);
  // Rows appended to the model after the strong-duality block's first LP
  // when its basis seeds the root (-1: the root was not seeded from it).
  void setRootSeedLaterRows(HighsInt n) { root_seed_later_rows_ = n; }
  // The gate of the strong-duality block's own LPs (the first LP, the
  // extended formulation), named `what` in the -V trace: raceGateReason.
  static bool blockLpRaceEligible(const HighsMipSolver& mipsolver,
                                  const HighsLp& lp, const char* what);
  // Whether the next run() would race: the same gate, evaluated on the
  // current basis and mip_lp_solver, without the -V "not racing" line.
  bool rootRaceWillArm() const;
  // Root LP methods at `threads`, in display order, "Dual simplex" first;
  // one entry means no race.  HiPO is listed only when it is available.
  static std::vector<std::string> rootLpMethods(const HighsOptions& options,
                                                HighsInt threads);
  // What solved the root LP, for the Root block's Relaxation row: the race
  // winner, else dual simplex (or the IPM mip_lp_solver asks for).
  // rootLpMethodIters() < 0 means the caller's own LP-iteration count is
  // the right figure (the method ran on lpsolver itself).
  void resetRootLpMethod();
  const std::string& rootLpMethod() const { return root_lp_method_; }
  HighsInt rootLpMethodIters() const { return root_lp_method_iters_; }
  // For an IPM winner: its IPM and crossover wall time, and crossover
  // iterations; rootLpCrossoverIters() < 0 when the winner was a simplex.
  double rootLpIpmTime() const { return root_lp_ipm_time_; }
  double rootLpCrossoverTime() const { return root_lp_crossover_time_; }
  HighsInt rootLpCrossoverIters() const { return root_lp_crossover_iters_; }
  // Called once, right after the next simplex solve returns (before run()
  // logs anything about its status); the live Root row stops here.
  void setRootLpDoneHook(std::function<void()> f) {
    root_lp_done_hook_ = std::move(f);
  }

  const std::vector<std::pair<HighsInt, double>>& getFractionalIntegers()
      const {
    return fractionalints;
  }

  std::vector<std::pair<HighsInt, double>>& getFractionalIntegers() {
    return fractionalints;
  }

  double getObjective() const { return objective; }
  // The LP solver's objective of its last solve (diagnostics).
  double lastLpObjective() const { return lp_object_.objectiveValue(); }

  HighsInt iterationLimit() const {
    return lp_settings_.iteration_limit >= kLpCountInf
               ? kHighsIInf
               : static_cast<HighsInt>(lp_settings_.iteration_limit);
  }
  void setIterationLimit(HighsInt limit = kHighsIInf) {
    lp_settings_.iteration_limit =
        limit >= kHighsIInf ? kLpCountInf : static_cast<LpCount>(limit);
    applySettings();
  }
  void setSolvedFirstLp(const bool solved_first_lp_) {
    this->solved_first_lp = solved_first_lp_;
  }
};

#endif
