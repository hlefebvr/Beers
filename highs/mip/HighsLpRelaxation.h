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
#include "mip/HighsConflictPool.h"
#include "mip/HighsMipSolver.h"

class HighsDomain;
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
  Highs lpsolver;

  std::vector<LpRow> lprows;

  std::vector<std::pair<HighsInt, double>> fractionalints;
  std::vector<double> dualproofvals;
  std::vector<HighsInt> dualproofinds;
  std::vector<double> dualproofbuffer;
  std::vector<double> colLbBuffer;
  std::vector<double> colUbBuffer;
  HVector row_ep;
  HighsSparseVectorSum row_ap;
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

  void storeDualInfProof();

  void storeDualUBProof();

  bool checkDualProof() const;

 public:
  HighsLpRelaxation(const HighsMipSolver& mip);

  HighsLpRelaxation(const HighsLpRelaxation& other);

  void setProfiling(HighsProfiling* profiling);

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
        lp->getLpSolver().getIterate();
      } else {
        assert(lp->getLpSolver().getInfo().valid);
        lp->getLpSolver().putIterate();
        lp->flushDomain(localdom);
        iterateStored = true;
      }

      return lp->run(false);
    }

    Playground(const Playground& other) = delete;
    Playground& operator=(const Playground& other) = delete;

    ~Playground() {
      if (iterateStored) {
        lp->getLpSolver().getIterate();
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

  const HighsLp& getLp() const { return lpsolver.getLp(); }

  const HighsSolution& getSolution() const { return lpsolver.getSolution(); }

  double slackUpper(HighsInt row, const HighsDomain& globaldom) const;

  double slackLower(HighsInt row, const HighsDomain& globaldom) const;

  double rowLower(HighsInt row) const {
    return lpsolver.getLp().row_lower_[row];
  }

  double rowUpper(HighsInt row) const {
    return lpsolver.getLp().row_upper_[row];
  }

  double colLower(HighsInt col, const HighsDomain& globaldom) const {
    return col < lpsolver.getLp().num_col_
               ? lpsolver.getLp().col_lower_[col]
               : slackLower(col - lpsolver.getLp().num_col_, globaldom);
  }

  double colUpper(HighsInt col, const HighsDomain& globaldom) const {
    return col < lpsolver.getLp().num_col_
               ? lpsolver.getLp().col_upper_[col]
               : slackUpper(col - lpsolver.getLp().num_col_, globaldom);
  }

  bool isColIntegral(HighsInt col) const {
    return col < lpsolver.getLp().num_col_
               ? mipsolver.isColIntegral(col)
               : isRowIntegral(col - lpsolver.getLp().num_col_);
  }

  double solutionValue(HighsInt col) const {
    return col < lpsolver.getLp().num_col_
               ? getSolution().col_value[col]
               : getSolution().row_value[col - lpsolver.getLp().num_col_];
  }

  Status getStatus() const { return status; }

  const HighsInfo& getSolverInfo() const { return lpsolver.getInfo(); }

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

  void storeBasis() {
    if (!currentbasisstored && lpsolver.getBasis().valid) {
      basischeckpoint = std::make_shared<HighsBasis>(lpsolver.getBasis());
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

  // The simplex option block every relaxation instance gets (scaling, DSE
  // carry, price / update settings, seed, tolerances).  Shared with the SD
  // root aggregate's plain-LP probe so that LP is solved the way the root
  // LP is (docs/root_lp_racing.md: opm2-z10-s4 probe 62 s vs root LP 19 s
  // on the same LP under a default Highs).
  static void applyRelaxationSolverOptions(Highs& h,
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
  HighsStatus runRootRace(double this_time_limit);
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

  Highs& getLpSolver() { return lpsolver; }
  const Highs& getLpSolver() const { return lpsolver; }

  const std::vector<std::pair<HighsInt, double>>& getFractionalIntegers()
      const {
    return fractionalints;
  }

  std::vector<std::pair<HighsInt, double>>& getFractionalIntegers() {
    return fractionalints;
  }

  double getObjective() const { return objective; }

  void setIterationLimit(HighsInt limit = kHighsIInf) {
    lpsolver.setOptionValue("simplex_iteration_limit", limit);
  }
  void setSolvedFirstLp(const bool solved_first_lp_) {
    this->solved_first_lp = solved_first_lp_;
  }
};

#endif
