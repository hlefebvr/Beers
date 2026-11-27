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
#include <cmath>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "Highs.h"
#include "beers/lp_iface/LpSolverInterface.h"
#include "mip/HighsConflictPool.h"
#include "mip/HighsMipSolver.h"

class HighsDomain;
class HighsLpBackend;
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
  // The LP, reached only through the solver-neutral interface
  // (docs/lp_solver_interface.md).  Built by the factory; HiGHS-only set-up
  // goes through HighsLpBackend::from() at construction.
  std::unique_ptr<LpSolverInterface> lpsolver;
  // Sticky LP configuration the relaxation owns.  The backend holds what
  // configure() applied; these members are the per-solve request fields
  // run() passes to every solve (see makeRequest()).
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
  // resolveLp's objective sum: the columns with a nonzero cost and
  // the costs they were taken from (rebuilt when the costs change).
  std::vector<HighsInt> objNonzeroCols_;
  std::vector<double> objCostCopy_;
  HighsCDouble lpObjectiveSum(const std::vector<double>& col_value);
  std::vector<double> dualproofbuffer;
  std::vector<double> colLbBuffer;
  std::vector<double> colUbBuffer;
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
  // lpsolver->solve.  Nothing records the solve here: the node-LP trace
  // that did was removed with the fork's simplex tuning.
  LpReturn solveTraced(const LpSolveRequest& request, LpSolveResult& result);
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
  // routes it through solveTraced.
  const LpSolveResult& solveLpWith(LpMethod method, uint32_t hints = 0,
                                   bool trace = false);

  double dualFeasibilityTolerance() const {
    return lpsolver->dualFeasibilityTolerance();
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
        lp->lpsolver->restoreIterate();
      } else {
        assert(lp->solveInfoCurrent());
        lp->lpsolver->saveIterate();
        lp->flushDomain(localdom);
        iterateStored = true;
      }

      return lp->run(false);
    }

    Playground(const Playground& other) = delete;
    Playground& operator=(const Playground& other) = delete;

    ~Playground() {
      if (iterateStored) {
        lp->lpsolver->restoreIterate();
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
  // point keeps the node objective within tolerance.
  struct FaceCanonStats {
    long long calls = 0, ok = 0, iters = 0, fail_status = 0, fail_obj = 0;
    long long rebuilds = 0;
    double seconds = 0.0, setup_seconds = 0.0;
    void add(const FaceCanonStats& o) {
      calls += o.calls;
      ok += o.ok;
      iters += o.iters;
      fail_status += o.fail_status;
      fail_obj += o.fail_obj;
      rebuilds += o.rebuilds;
      seconds += o.seconds;
      setup_seconds += o.setup_seconds;
    }
  };
  bool faceCanonicalPoint(const std::vector<double>& cost, double dtol,
                          std::vector<double>& out, FaceCanonStats& stats,
                           HighsInt depth);

 private:
  // faceCanonicalPoint's own LP (a copy of the node LP with face bounds) and
  // its warm-start state.
  HighsInt face_prev_depth_ = -1;
  bool face_start_off_ = false;
  std::unique_ptr<LpSolverInterface> face_lp_;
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
  // backend does not carry (names, model name, the bilevel_ residue of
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
    return Solution{lpsolver->colValues(),         lpsolver->colDuals(),
                    lpsolver->rowValues(),         lpsolver->rowDuals(),
                    lpsolver->primalValuesValid(), lpsolver->dualValuesValid()};
  }
  const std::vector<double>& colValues() const { return lpsolver->colValues(); }
  const std::vector<double>& colDuals() const { return lpsolver->colDuals(); }
  const std::vector<double>& rowValues() const { return lpsolver->rowValues(); }
  const std::vector<double>& rowDuals() const { return lpsolver->rowDuals(); }

  // ---- Solve state ---------------------------------------------------------
  // The last solve's outcome as the LP reports it now (an edit or basis
  // change may have invalidated it: status kNotSolved).  False once
  // invalidated (LpSolverInterface::currentSolveState).
  bool currentSolveState(LpSolveResult& state) const {
    return lpsolver->currentSolveState(state) == LpReturn::kOk;
  }
  LpStatus currentLpStatus() const {
    LpSolveResult state;
    lpsolver->currentSolveState(state);
    return state.status;
  }
  // The solve information is still current (no invalidating change since).
  bool solveInfoCurrent() const {
    LpSolveResult state;
    return currentSolveState(state);
  }
  // The last solve was stopped by its work deadline or an interrupt.
  bool lastSolveInterrupted() const {
    const LpStatus status = currentLpStatus();
    return status == LpStatus::kWorkLimit || status == LpStatus::kInterrupted;
  }
  // Cumulative work of this LP in LP work units (one HEkk synthetic tick on
  // the HiGHS backend); never reset.
  double effort() const { return lpsolver->effort(); }

  double slackUpper(HighsInt row, const HighsDomain& globaldom) const;

  double slackLower(HighsInt row, const HighsDomain& globaldom) const;

  double rowLower(HighsInt row) const {
    return lpsolver->rowLowerData()[row];
  }

  double rowUpper(HighsInt row) const {
    return lpsolver->rowUpperData()[row];
  }

  double colLower(HighsInt col, const HighsDomain& globaldom) const {
    const HighsInt num_col = lpsolver->numCols();
    return col < num_col ? lpsolver->colLowerData()[col]
                         : slackLower(col - num_col, globaldom);
  }

  double colUpper(HighsInt col, const HighsDomain& globaldom) const {
    const HighsInt num_col = lpsolver->numCols();
    return col < num_col ? lpsolver->colUpperData()[col]
                         : slackUpper(col - num_col, globaldom);
  }

  bool isColIntegral(HighsInt col) const {
    const HighsInt num_col = lpsolver->numCols();
    return col < num_col ? mipsolver.isColIntegral(col)
                         : isRowIntegral(col - num_col);
  }

  double solutionValue(HighsInt col) const {
    const HighsInt num_col = lpsolver->numCols();
    return col < num_col ? lpsolver->colValues()[col]
                         : lpsolver->rowValues()[col - num_col];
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
    if (!currentbasisstored && lpsolver->basisValid()) {
      std::shared_ptr<LpBasis> basis = std::make_shared<LpBasis>();
      lpsolver->getBasis(*basis);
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

  bool basisValid() const { return lpsolver->basisValid(); }
  // Statuses of the current basis, without copying it (precondition: a
  // basis of the LP's dimensions is held).
  LpBasisStatus colBasisStatus(HighsInt col) const {
    return lpsolver->colBasisStatus(col);
  }
  LpBasisStatus rowBasisStatus(HighsInt row) const {
    return lpsolver->rowBasisStatus(row);
  }
  // Just the statuses of the current basis (no payload), into reused
  // vectors.
  void getBasisStatuses(std::vector<LpBasisStatus>& col_status,
                        std::vector<LpBasisStatus>& row_status) const;
  // The current basis in either form.  The HighsBasis forms convert through
  // the HiGHS adapter's (static, backend-independent) conversion, for the
  // MIP data that keeps HighsBasis (firstrootbasis, the SD probe basis).
  void getBasis(LpBasis& basis) const { lpsolver->getBasis(basis); }
  void getBasis(HighsBasis& basis) const;
  LpReturn setBasis(const LpBasis& basis) { return lpsolver->setBasis(basis); }
  LpReturn setBasis(const HighsBasis& basis);
  static void toLpBasis(const HighsBasis& from, LpBasis& to);
  // The HiGHS isBasisConsistent test: right dimensions, num_row basics.
  bool basisConsistent(const LpBasis& basis) const;
  // Drop basis, factorization and solution: the next solve is cold.
  void clearSolverState() { lpsolver->clearSolverState(); }

  // ---- Tableau (LpSolverInterface optional capability) ---------------------
  bool hasFactorization() const { return lpsolver->hasFactorization(); }
  const HighsInt* basicHeader() const { return lpsolver->basicHeader(); }
  LpReturn basisInverseRow(HighsInt position, LpSparseVector& row) {
    return lpsolver->basisInverseRow(position, row);
  }
  LpReturn basisInverseRowDense(HighsInt position, double* row) {
    return lpsolver->basisInverseRowDense(position, row);
  }
  LpReturn tableauRow(HighsInt position, LpSparseVector& row,
                      const LpSparseVector* binv_row = nullptr) {
    return lpsolver->tableauRow(position, row, binv_row);
  }
  LpReturn tableauRowDense(HighsInt position, double* row,
                           const double* binv_row = nullptr) {
    return lpsolver->tableauRowDense(position, row, binv_row);
  }
  const double* dualEdgeWeights() const { return lpsolver->dualEdgeWeights(); }

  // ---- Edits -------------------------------------------------------------------
  void changeColBounds(HighsInt num, const HighsInt* cols, const double* lower,
                       const double* upper) {
    lpsolver->changeColBounds(num, cols, lower, upper);
  }
  void changeColBoundsRange(HighsInt from, HighsInt to, const double* lower,
                            const double* upper) {
    lpsolver->changeColBoundsRange(from, to, lower, upper);
  }
  void changeRowBoundsRange(HighsInt from, HighsInt to, const double* lower,
                            const double* upper) {
    lpsolver->changeRowBoundsRange(from, to, lower, upper);
  }
  void changeColCostsRange(HighsInt from, HighsInt to, const double* cost) {
    lpsolver->changeColCostsRange(from, to, cost);
  }
  // Writable views of the last solution (LpSolverInterface::mutable*).
  std::vector<double>& mutableColValues() {
    return lpsolver->mutableColValues();
  }
  std::vector<double>& mutableColDuals() { return lpsolver->mutableColDuals(); }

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
  // simplex (the feasibility pump's LP).  A no-op on other backends.
  void disablePrimalBoundPerturbation();
  // Absolute stop on effort() for the following simplex solves (sticky);
  // kHighsInf = none.  A stopped solve has status kWorkLimit (run() returns
  // kError).
  void setWorkDeadline(double deadline) { work_deadline_ = deadline; }

  const HighsMipSolver& getMipSolver() const { return mipsolver; }

  HighsInt getNumModelRows() const { return mipsolver.numRow(); }

  HighsInt numRows() const { return lpsolver->numRows(); }

  HighsInt numCols() const { return lpsolver->numCols(); }

  HighsInt numNonzeros() const {
    return static_cast<HighsInt>(lpsolver->numNonzeros());
  }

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
  // backend.
  static LpSettings relaxationSettings(const HighsOptions& mip_options);
  // The HiGHS-only part, through the backend's set-up: it forwards the
  // MIP's simplex_dual_edge_weight_strategy,
  // dual_simplex_cost_perturbation_multiplier, simplex_price_strategy,
  // simplex_update_limit and simplex_scale_strategy to the LP.
  static void applyRelaxationTuning(HighsLpBackend& backend,
                                    const HighsOptions& mip_options);

  Status run(bool resolve_on_error = true);

  // Root LP racing (bilevel-only; docs/root_lp_racing.md).  At the main
  // MIP's first basis-less root solve, dual simplex runs alone for a static
  // grace period; if it has not finished, IPX / HiPO (and optionally primal
  // simplex) lanes start on private copies of the LP and the first optimal
  // finisher wins.  runRootRace returns the call status of the solve that
  // left its result in lpsolver (an IPM winner's basis has been installed
  // and re-solved warm).
  bool rootRaceEligible(bool valid_basis, bool use_simplex,
                        bool log_reason = true) const;
  const LpSolveResult& runRootRace(const LpSolveRequest& request);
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
