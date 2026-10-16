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
#include "lp_iface/LpSolverInterface.h"
#include "mip/HighsConflictPool.h"
#include "mip/HighsMipSolver.h"

class HighsDomain;
class HighsLpBackend;
struct HighsCutSet;
class HighsPseudocost;
class HighsMipWorker;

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
  std::vector<double> dualproofbuffer;
  std::vector<double> colLbBuffer;
  std::vector<double> colUbBuffer;
  // B^{-1} row / Farkas ray scratch.
  LpSparseVector row_ep;
  HighsSparseVectorSum row_ap;
  // Column scratch for getColumn.
  mutable std::vector<LpIndex> col_index_buf_;
  mutable std::vector<double> col_value_buf_;
  // CSC copy for getMatrixView() when the backend has no column-wise view.
  mutable LpModel matrix_fallback_;
  double dualproofrhs;
  bool hasdualproof;
  double objective;
  std::shared_ptr<const HighsBasis> basischeckpoint;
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
  // shared MIP state -- no addIncumbent/trySolution, no cliquetable or live
  // global-domain reads, no shared-profiling calls. Not copied (in-class
  // default); set explicitly on the handed-over copy.
  bool side_thread_mode_ = false;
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
  // When false, iteration-limit/error exits in run() return kError instead
  // of the IPM / from-scratch-presolve recovery re-solves. Probe LPs set
  // this: a recovery solve costs orders of magnitude more than the probe LP
  // itself and replaces the warm basis wholesale; "no valid bound" is the
  // correct probe semantics for a limit-out.
  bool allow_recovery_resolve_ = true;
  bool node_resolve_active_ = false;  // true only inside resolveLp's run() call

  // Adaptive frozen-randvec guard (see HighsLpRelaxation::run).  Freezing the
  // simplex tie-break vectors across warm node re-solves saves per-call
  // regeneration but is not bit-identical; on some instances the frozen sequence
  // makes warm node re-solves degenerate (iteration count blows up ~100x).  We
  // watch the per-call node-LP simplex iteration count here -- the layer that
  // drives the warm-fast resolve lane -- and once a window of warm re-solves
  // shows a high mean we tell the resident solver to stop freezing (latch off
  // for the rest of the solve == safe regenerate-every-call baseline).  A false
  // trip only costs regeneration overhead; a missed blow-up costs ~13x, so the
  // trip is deliberately biased aggressive.
  static constexpr HighsInt kFreezeGuardWindow = 32;
  static constexpr HighsInt kFreezeGuardMinSamples = 16;
  static constexpr HighsInt kFreezeGuardIterMean = 24;
  bool freeze_guard_latched_ = false;
  HighsInt freeze_guard_iters_[kFreezeGuardWindow] = {0};
  HighsInt freeze_guard_pos_ = 0;
  HighsInt freeze_guard_count_ = 0;
  int64_t freeze_guard_sum_ = 0;

  // The per-solve request of every solve of this LP: time limit, cutoff and,
  // for a simplex method, the work deadline.
  LpSolveRequest makeRequest(LpMethod method) const;
  // configure(lp_settings_).
  void applySettings();
  // One solve of the LP with makeRequest(method) and `hints`.
  const LpSolveResult& solveLpWith(LpMethod method, uint32_t hints = 0);

  double dualFeasibilityTolerance() const {
    return lpsolver->dualFeasibilityTolerance();
  }

  void storeDualInfProof();

  void storeDualUBProof();

  bool checkDualProof() const;

 public:
  HighsLpRelaxation(const HighsMipSolver& mip);

  HighsLpRelaxation(const HighsLpRelaxation& other);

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

  // Bilevel diagnostic (HBS_COUPLING_STATS): after each solved node LP, count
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
  // Zero-copy view of A, column-wise (model rows, then cut rows, in each
  // column), with the same validity as ModelView.
  struct MatrixView {
    const HighsInt* start;  // num_col + 1 entries
    const HighsInt* index;
    const double* value;
  };
  MatrixView getMatrixView() const;
  // Nonzeros of LP column `col` (model rows, then cut rows, in the
  // backend's order) in reused scratch; valid until the next call.
  void getColumn(HighsInt col, HighsInt& len, const HighsInt*& inds,
                 const double*& vals) const;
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
      std::shared_ptr<HighsBasis> basis = std::make_shared<HighsBasis>();
      getBasis(*basis);
      basischeckpoint = std::move(basis);
      currentbasisstored = true;
    }
  }

  std::shared_ptr<const HighsBasis> getStoredBasis() const {
    return basischeckpoint;
  }

  void setStoredBasis(std::shared_ptr<const HighsBasis> basis) {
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
  bool basisConsistent(const HighsBasis& basis) const {
    LpBasis lp_basis;
    toLpBasis(basis, lp_basis);
    return basisConsistent(lp_basis);
  }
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
  // The simplex variant of the following simplex solves (sticky):
  // kDualSimplex or kPrimalSimplex.
  void setSimplexMethod(LpMethod method);
  // The method the LP falls back on when a solve names none.  run() always
  // names one, so this only records a caller's intent (the fresh LP of
  // HighsSearch's last-resort re-evaluation asks for barrier).
  void setDefaultMethod(LpMethod method);
  // HiGHS-only node-LP tuning after the root LP: intra-solve parallelism
  // off.  A no-op on other backends.
  void setSerialNodeLps();
  // HiGHS-only: no bound perturbation in primal simplex (the feasibility
  // pump's LP).  A no-op on other backends.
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

  // The simplex option block every relaxation instance gets (scaling, DSE
  // carry, price / update settings, seed, tolerances).  Shared with the SD
  // root aggregate's plain-LP probe so that LP is solved the way the root
  // LP is (docs/root_lp_racing.md: opm2-z10-s4 probe 62 s vs root LP 19 s
  // on the same LP under a default Highs).
  static void applyRelaxationSolverOptions(Highs& h,
                                           const HighsOptions& mip_options);
  static void applyRelaxationSolverOptions(HighsLpBackend& backend,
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
  static std::vector<std::string> rootLpMethods(HighsInt threads);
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
