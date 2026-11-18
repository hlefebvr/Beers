/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file simplex/HEkk.h
 * @brief Primal simplex solver for HiGHS
 */
#ifndef SIMPLEX_HEKK_H_
#define SIMPLEX_HEKK_H_

#include "lp_data/HighsCallback.h"
#include "simplex/HSimplexNla.h"
#include "simplex/HighsSimplexAnalysis.h"
#include "util/HSet.h"
#include "util/HighsHash.h"
#include "util/HighsRandom.h"

class HighsLpSolverObject;
class HEkk;

// Complete original-column products from a confirmed cutoff, owned by the
// current HEkkDual::solve. Only its immediate ObjectiveBound return may offer
// them to computeDual: this is not a resident cache across solves or LP edits.
// Normal BTRAN still runs and its full pi array must match bit for bit.
struct HighsSimplexCutoffPrice {
  bool capture(const HEkk& ekk, HVector& pi, HVector& products);
  bool matchesState(const HEkk& ekk) const;
  bool matchesPi(const std::vector<double>& pi) const;
  bool valid() const { return owner != nullptr; }
  void clear() { owner = nullptr; }

  const HEkk* owner = nullptr;
  HighsInt num_col = 0;
  HighsInt num_row = 0;
  HighsInt iteration = 0;
  bool lp_is_scaled = false;
  bool simplex_in_scaled_space = false;
  ObjSense sense = ObjSense::kMinimize;
  MatrixFormat matrix_format = MatrixFormat::kColwise;
  const double* matrix_values = nullptr;
  const HighsInt* matrix_indices = nullptr;
  const HighsInt* matrix_starts = nullptr;
  size_t matrix_nnz = 0;
  std::vector<HighsInt> basic_index;
  std::vector<int8_t> nonbasic_flag;
  std::vector<double> effective_cost;
  std::vector<double> pi;
  std::vector<double> products;
};

// Finite-aware persistence oracle result. Reuse is exact, so it compares
// representation, including signed zero.
struct HighsSimplexPersistComparison {
  bool failed = false;
  double error = 0;
  static HighsSimplexPersistComparison compare(
      const std::vector<double>& predicted,
      const std::vector<double>& reference, bool corrupt = false);
};

class HEkk {
 public:
  // Latch off frozen-randvec reuse for the rest of this instance's life (the
  // adaptive guard, driven from the node-LP layer, calls this once a run of
  // warm re-solves shows the frozen tie-break sequence is pathological).
  void disableFrozenRandvec() { freeze_randvec_latched_off_ = true; }
  bool frozenRandvecLatchedOff() const { return freeze_randvec_latched_off_; }

  HEkk()
      : callback_(nullptr),
        options_(nullptr),
        timer_(nullptr),
        lp_name_(""),
        model_status_(HighsModelStatus::kNotset),
        simplex_in_scaled_space_(false),
        cost_scale_(1.0),
        cost_perturbation_base_(0.0),
        cost_perturbation_max_abs_cost_(0.0),
        iteration_count_(0),
        dual_simplex_cleanup_level_(0),
        dual_simplex_phase1_cleanup_level_(0),
        previous_iteration_cycling_detected(-kHighsIInf),
        solve_bailout_(false),
        called_return_from_solve_(false),
        exit_algorithm_(SimplexAlgorithm::kNone),
        return_primal_solution_status_(0),
        return_dual_solution_status_(0),
        original_num_col_(0),
        original_num_row_(0),
        original_num_nz_(0),
        original_offset_(0.0),
        edge_weight_error_(0.0),
        build_synthetic_tick_(0.0),
        total_synthetic_tick_(0.0),
        debug_solve_call_num_(0),
        debug_basis_id_(0),
        time_report_(false),
        debug_initial_build_synthetic_tick_(0),
        debug_solve_report_(false),
        debug_iteration_report_(false),
        debug_basis_report_(false),
        debug_dual_feasible(false),
        debug_max_relative_dual_steepest_edge_weight_error(0) {}
  /**
   * @brief Interface to simplex solvers
   */
  void clear();
  void clearEkkLp();
  void clearEkkData();
  void clearEkkDualize();
  void clearEkkDualEdgeWeightData();
  void clearEkkPointers();
  void clearEkkDataInfo();
  void clearEkkControlInfo();
  void clearEkkNlaInfo();
  void clearEkkAllStatus();
  void clearEkkDataStatus();
  void clearNlaStatus();
  void clearNlaInvertStatus();
  void clearRayRecords();

  void invalidate();
  void invalidateBasisMatrix();
  void invalidateBasis();
  void invalidateBasisArtifacts();
  void invalidateBasisArtifactsKeepingMatrix();

  void updateStatus(LpAction action);
  void setNlaPointersForLpAndScale(const HighsLp& lp);
  void setNlaPointersForTrans(const HighsLp& lp);
  void setNlaRefactorInfo();
  void btran(HVector& rhs, const double expected_density);
  void ftran(HVector& rhs, const double expected_density);

  void moveLp(HighsLpSolverObject& solver_object);
  void setPointers(HighsCallback* callback, HighsOptions* options,
                   HighsTimer* timer);
  HighsSparseMatrix* getScaledAMatrixPointer();
  HighsScale* getScalePointer();

  void initialiseEkk();
  HighsStatus dualize();
  HighsStatus undualize();
  HighsStatus permute();
  HighsStatus unpermute();
  HighsStatus solve(const bool force_phase2 = false);
  HighsStatus setBasis();
  HighsStatus setBasis(const HighsBasis& highs_basis);
  void restoreDualEdgeWeights(const HighsBasis& highs_basis);
  bool consumeCarriedDualEdgeWeights();

  void putIterate();
  HighsStatus getIterate();

  void addCols(const HighsLp& lp, const HighsSparseMatrix& scaled_a_matrix);
  void addRows(const HighsLp& lp, const HighsSparseMatrix& scaled_ar_matrix);
  void deleteCols(const HighsIndexCollection& index_collection);
  void deleteRows(const HighsIndexCollection& index_collection);
  void unscaleSimplex(const HighsLp& incumbent_lp);
  double factorSolveError(bool use_scratch = false);

  bool proofOfPrimalInfeasibility();
  bool proofOfPrimalInfeasibility(HVector& row_ep, const HighsInt move_out,
                                  const HighsInt row_out);

  double getValueScale(const HighsInt count, const vector<double>& value) const;
  double getMaxAbsRowValue(HighsInt row);

  void unitBtranIterativeRefinement(const HighsInt row_out, HVector& row_ep);
  void unitBtranResidual(const HighsInt row_out, const HVector& row_ep,
                         HVector& residual, double& residual_norm);

  HighsSolution getSolution();
  HighsBasis getHighsBasis(HighsLp& use_lp) const;

  const SimplexBasis& getSimplexBasis() { return basis_; }
  double computeBasisCondition(const HighsLp& lp, const bool exact = false,
                               const bool report = false) const;
  double computeBasisCondition() const {
    return computeBasisCondition(this->lp_, false, false);
  }

  HighsStatus initialiseSimplexLpBasisAndFactor(
      const bool only_from_known_basis = false);
  void handleRankDeficiency();
  void initialisePartitionedRowwiseMatrix();
  bool lpFactorRowCompatible() const;
  bool lpFactorRowCompatible(const HighsInt expectedNumRow) const;
  std::string simplexStrategyToString(const HighsInt simplex_strategy) const;

  void zeroBasicDuals();

  // Interface methods
  void appendColsToVectors(const HighsInt num_new_col,
                           const vector<double>& colCost,
                           const vector<double>& colLower,
                           const vector<double>& colUpper);
  void appendRowsToVectors(const HighsInt num_new_row,
                           const vector<double>& rowLower,
                           const vector<double>& rowUpper);

  const HighsSimplexStats& getSimplexStats() const { return simplex_stats_; }
  double cumulativeSyntheticTick() const { return cumulative_synthetic_tick_; }
  double cumulativeBuildSyntheticTick() const {
    return cumulative_build_synthetic_tick_;
  }
  double cumulativeScanWork() const { return cumulative_scan_work_; }
  // Charge PRICE/CHUZC/CHUZR work (entries visited) to cumulative_scan_work_.
  void addScanWork(const double entries) { cumulative_scan_work_ += entries; }
  // Entries a PRICE of column into result visits: column-wise, every entry
  // of matrix plus the passes over its columns; row-wise, the (partition
  // prefix of the) rows in column's support plus the result.  O(count of
  // column) for a row-wise PRICE, O(1) for a column-wise one.
  static double priceScanWork(const bool col_price,
                              const HighsSparseMatrix& matrix,
                              const HVector& column, const HVector& result);
  void initialiseSimplexStats() { simplex_stats_.initialise(iteration_count_); }
  void reportSimplexStats(FILE* file, const std::string message = "") const {
    simplex_stats_.report(file, message);
  }

  // Make this private later
  void chooseSimplexStrategyThreads(const HighsOptions& options,
                                    HighsSimplexInfo& info);
  // Debug methods
  void debugInitialise();
  void debugReportInitialBasis();
  void debugReporting(
      const HighsInt save_mod_recover,
      const HighsInt log_dev_level_ = kHighsLogDevLevelDetailed);
  void timeReporting(const HighsInt save_mod_recover);
  HighsDebugStatus debugRetainedDataOk(const HighsLp& lp) const;
  HighsDebugStatus debugNlaCheckInvert(
      const std::string message, const HighsInt alt_debug_level = -1) const;
  bool debugNlaScalingOk(const HighsLp& lp) const;

  // Data members
  HighsCallback* callback_;
  HighsOptions* options_;
  HighsTimer* timer_;
  HighsSimplexAnalysis analysis_;

  HighsLp lp_;
  std::string lp_name_;
  HighsSimplexStatus status_;
  HighsSimplexInfo info_;
  HighsModelStatus model_status_;
  SimplexBasis basis_;
  HighsHashTable<uint64_t> visited_basis_;
  HighsRandom random_;
  std::vector<double> dual_edge_weight_;
  std::vector<double> scattered_dual_edge_weight_;

  bool simplex_in_scaled_space_;
  HighsSparseMatrix ar_matrix_;
  // Computed only with ar_matrix_, from original column order and finite
  // values. It is usable only while status_.has_ar_matrix remains true.
  bool ar_matrix_cutoff_eligible_ = false;

  // Row-wise dual PRICE (see bilevel/docs/node_lp_dual_row_price.md):
  // computeDual's nonbasic PRICE through the ordered nonbasic prefix of the
  // partitioned row-wise matrix when pi is sparse. The products are bitwise
  // those of priceByColumnSelect(nonbasicFlag_); every guard failure keeps
  // the column scan.
  enum class DualRowPriceChoice { kRow, kGate, kGuard, kDense };
  // Guards and density switch. row_nnz is the row kernel's coefficient
  // visits; column_nnz the column scan's (the nonbasic columns' entries).
  // Both are zero when the choice is made without the pi scan.
  DualRowPriceChoice dualRowPriceChoice(const HVector& pi, uint64_t& row_nnz,
                                        uint64_t& column_nnz) const;
  // The nonbasic products of computeDual: dual_row is set up by the caller
  // for num_col_ entries and zero; dual_col is the BTRAN result pi.
  void computeDualPrice(const HVector& dual_col, HVector& dual_row);
  // False only in finite-math builds, which keep the column scan.
  static bool dualRowPriceEnabled();
  // One-time check that this build's row and column kernels give bitwise
  // equal products on inputs where FMA contraction or tiny clipping differs.
  static bool orderedRowPriceArithmeticAgrees();
  HighsSparseMatrix scaled_a_matrix_;
  HSimplexNla simplex_nla_;

  // Snapshot of the inputs workDual_ was last computed from by
  // computeDual(): the basic variables and the effective costs
  // (workCost_ + workShift_).  While these match the current state --
  // the bound-only warm re-solve pattern -- initialiseForSolve can
  // reuse workDual_ and skip computeDual()'s O(nnz) full PRICE.
  // Cleared on pivoting and with the rest of the EKK data; matching
  // is by value, so any missed invalidation fails safe to a
  // recompute.
  std::vector<HighsInt> fresh_dual_basic_index_;
  std::vector<double> fresh_dual_effective_cost_;

  // True iff workDual_ is still exactly what computeDual() would produce:
  // the basis and the effective costs (workCost_ + workShift_) match the
  // snapshot above. Shared by initialiseForSolve, HEkkDual::solve's
  // unperturbed-dual probe and HEkkDual::rebuild -- a warm bounds-only
  // re-solve otherwise pays up to three redundant O(nnz) BTRAN+PRICE
  // passes per call.
  bool freshDualValuesReusable() const {
    const HighsInt num_tot = lp_.num_col_ + lp_.num_row_;
    if (fresh_dual_basic_index_ != basis_.basicIndex_) return false;
    if (fresh_dual_effective_cost_.size() != static_cast<size_t>(num_tot))
      return false;
    for (HighsInt i = 0; i < num_tot; i++)
      if (fresh_dual_effective_cost_[i] !=
          info_.workCost_[i] + info_.workShift_[i])
        return false;
    return true;
  }

  // Per-row max |a_ij| of ar_matrix_, computed lazily in
  // getMaxAbsRowValue and cleared with the row-wise matrix
  std::vector<double> ar_matrix_max_abs_value_;

  // Buffers below are retained across calls rather than built locally, because
  // the functions using them run on (almost) every rebuild and allocating
  // their workspace afresh each time is pure fixed overhead --
  // HVectorBase::setup() alone assigns size*4 ints plus a size+6400 char
  // array.  On B&B node LPs, where a solve is only a handful of simplex
  // iterations, that dominated the cost of the work it served.  Sizes are
  // re-established only when num_row changes and the values are fully
  // overwritten on every call, so reuse is exact.
  //
  // NB: guard the size check on array.size(), NOT HVectorBase::size, which
  // has no default member initialiser and is indeterminate until setup().

  // HEkkDual's per-solve working vectors.  HEkkDual is a stack local in
  // HEkk::solve(), so its constructor used to setup() seven HVectors on every
  // single node LP -- roughly 10 KB of malloc+memset each at node-LP sizes,
  // since HVectorBase::setup() assigns size*4 ints and a size+6400 char array.
  // Owning them here lets a fresh HEkkDual (which still gets clean scalar
  // state) bind to already-allocated storage; initialiseInstance() clear()s
  // them, which reproduces the post-setup() state exactly.
  HVector dual_row_ep_;
  HVector dual_row_ap_;
  HVector dual_col_aq_;
  HVector dual_col_BFRT_;
  HVector dual_col_DSE_;
  HVector dual_dev_row_ep_;
  HVector dual_dev_col_DSE_;

  // Monotone counter bumped by every LpAction that changes the constraint
  // matrix.  A set of dual steepest-edge weights is only meaningful while this
  // is unchanged, so HighsBasis stamps it alongside the weights it carries.
  // Deliberately NOT reset by clear(): it must never repeat a value.
  HighsInt matrix_generation_ = 0;

  // Identity of the basis-matrix factorization and the basic index set it
  // represents. Bumped by every INVERT, factor update, pivot, iterate restore
  // and NLA (re)setup; never reset, so a stored value names exactly one
  // factor state. Per-solve work that is a deterministic function of the
  // factor (see PersistentWorkKey) can be reused only while it is unchanged.
  uint64_t factor_generation_ = 0;
  void bumpFactorGeneration() { ++factor_generation_; }

  // Everything other than explicit inputs that a factor-based computation
  // depends on: the factor, the constraint-matrix values and the space
  // (scaled or unscaled) the LP currently occupies. The unscaled cleanup
  // solve keeps the scaled factor but moves the unscaled LP in, so the
  // space is part of the key.
  struct PersistentWorkKey {
    uint64_t factor_generation = ~uint64_t(0);
    HighsInt matrix_generation = -1;
    HighsInt num_col = -1;
    HighsInt num_row = -1;
    size_t num_nz = 0;
    bool scaled = false;
    bool operator==(const PersistentWorkKey& o) const {
      return factor_generation == o.factor_generation &&
             matrix_generation == o.matrix_generation &&
             num_col == o.num_col && num_row == o.num_row &&
             num_nz == o.num_nz && scaled == o.scaled;
    }
  };
  PersistentWorkKey persistentWorkKey() const {
    PersistentWorkKey key;
    key.factor_generation = factor_generation_;
    key.matrix_generation = matrix_generation_;
    key.num_col = lp_.num_col_;
    key.num_row = lp_.num_row_;
    key.num_nz = lp_.a_matrix_.value_.size();
    key.scaled = lp_.is_scaled_;
    return key;
  }

  // Solve-error cache: the last factorSolveError() result and the
  // state it was computed from. The check is deterministic (fixed seed), so
  // an identical state reproduces the identical value.
  bool has_solve_error_cache_ = false;
  PersistentWorkKey solve_error_key_;
  std::vector<HighsInt> solve_error_basic_index_;
  double solve_error_density_ = 0;
  double solve_error_value_ = 0;
  double cachedFactorSolveError();

  // Primal reuse: the inputs and result of the last computePrimal().
  // baseValue_ = -B^{-1} sum_{j nonbasic} a_j x_j depends only on the factor
  // (key), the basic index and the nonbasic values, so an unchanged state
  // reproduces the stored result.
  bool has_primal_cache_ = false;
  PersistentWorkKey primal_cache_key_;
  std::vector<HighsInt> primal_cache_basic_index_;
  std::vector<double> primal_cache_work_value_;
  std::vector<double> primal_cache_base_value_;
  // Result density fed to the primal_col_density estimate (< 0: no FTRAN).
  double primal_cache_local_density_ = -1;
  // Input expected density of the full FTRAN. Reuse must retain both the
  // lower (>0.15) and upper (>0.10) hyper/sparse selection predicates.
  double primal_cache_input_density_ = 0;
  bool reuseComputedPrimal();
  void storeComputedPrimal(double input_density, double local_density);
  void computePrimalFull();
  std::vector<double> primalValuesForCheck(double expected_density) const;

  void markDualsFresh();

  // Bumped by every event that can replace constraint-matrix values without
  // a matrix_generation_ bump: clear(), clearEkkData(), (un)dualization and
  // any matrix-changing LpAction. Never reset.
  uint64_t lp_matrix_epoch_ = 0;

  // Row-wise repartition: the row-wise matrix data are retained when only
  // the partition (nonbasicFlag_) is invalidated -- by a basis install, an
  // iterate restore or a move of the LP into the other scaling space -- and
  // its rows are restored to exactly what createRowwisePartitioned() would
  // build. ar_full_index_/ar_full_value_ hold each row in ascending column
  // order (the canonical build order); a row needs rewriting only if a
  // pivot reordered it or a column in it changed partition.
  bool ar_retained_ = false;
  uint64_t ar_retained_epoch_ = 0;
  HighsInt ar_retained_matrix_generation_ = -1;
  bool ar_retained_scaled_ = false;
  size_t ar_retained_num_nz_ = 0;
  std::vector<HighsInt> ar_full_index_;
  std::vector<double> ar_full_value_;
  std::vector<int8_t> ar_partition_flag_;
  std::vector<int8_t> ar_row_dirty_;
  std::vector<HighsInt> ar_dirty_rows_;
  bool arRetainedMatches() const;
  void retainRowwiseMatrix();
  void markArColumnDirty(HighsInt iCol);
  bool repartitionRetainedRowwiseMatrix();

  // Positioned partition update (see bilevel/docs/node_lp_ar_position_update.md):
  // the per-pivot partition update of ar_matrix_ finds each entry of the
  // entering and leaving columns by a linear scan of its row. With unique
  // (row, column) entries each has one slot, even if CSC row order is arbitrary, so
  // a map from column-wise entry to row-wise slot locates the same slot and
  // the update performs exactly the original swaps. The maps belong to the
  // retained matrix (built in retainRowwiseMatrix, maintained by every pivot
  // and repartition) and are trusted only while arPositionsUsable().
  // Ids are CSC entries for short rows, canonical full-row slots for long
  // rows. The mode is fixed when the matrix is retained. Canonical ids keep
  // restore writes row-local, at the cost of one extra lookup per pivot entry.
  //   ar_slot_of_id_[id]: current row-wise slot of id
  //   ar_id_of_slot_[k]: id held by current row-wise slot k
  //   ar_position_static_map_: CSC -> canonical in row-id mode; the reverse
  //                            in CSC-id mode (for repartition).
  // Independent of PRICE eligibility: maps require uniqueness, not row order.
  bool ar_position_eligible_ = false;
  bool ar_position_valid_ = false;
  bool ar_position_row_ids_ = false;
  std::vector<HighsInt> ar_slot_of_id_;
  std::vector<HighsInt> ar_id_of_slot_;
  std::vector<HighsInt> ar_position_static_map_;
  // Local replay heuristic; it only selects equivalent map representations.
  static constexpr double kArPositionRowIdMinRowLength = 128;
  // Scan history of the retained matrix while the maps are not built.
  uint64_t ar_scan_steps_ = 0;
  uint64_t ar_scan_entries_ = 0;
  // Build policy (ski-rental): building the maps costs about as much as
  // kArPositionBuildScanFactor scan steps per nonzero (locally ~5 ns per
  // nonzero against ~0.5 ns per scan step on xuLarge1000). A positioned
  // entry costs a few random accesses: locally it lost to the sequential
  // scan at 11-16 slots per entry (drayage) and won at 50-74 (OR30x250) and
  // 100-400 (xuLarge1000), so the maps are built only where the scan visits
  // at least kArPositionMinScanPerEntry slots per entry on average. The
  // policy only chooses between kernels that produce the same layout.
  static constexpr double kArPositionBuildScanFactor = 12;
  static constexpr double kArPositionMinScanPerEntry = 32;
  bool arPositionsUsable() const;
  // The retained matrix can carry maps (eligible, matching, sized).
  bool arPositionsBuildable() const;
  // HighsSparseMatrix::update on ar_matrix_, counting the scanned slots
  // (steps) and the entries moved.
  void countingArUpdate(HighsInt variable_in, HighsInt variable_out,
                        uint64_t& steps, uint64_t& entries);
  // Builds the three maps from the freshly retained canonical rows and the
  // partitioned layout; leaves ar_position_valid_ false on any inconsistency.
  void buildArPositions();
  // HighsSparseMatrix::update with map lookups instead of row scans.
  void positionedArUpdate(HighsInt variable_in, HighsInt variable_out);
  // The per-pivot partition update of ar_matrix_ (public for the unit tests
  // that drive it against the scanning update).
  void updateMatrix(const HighsInt variable_in, const HighsInt variable_out);
  // HBS_EKK_PERSIST_CHECK: recompute every reused value and compare. A
  // diagnostic: failures are counted, reported on stderr and summarised at
  // exit, never acted upon.
  static bool persistCheckEnabled();
  // HBS_EKK_PERSIST_CHECK_CORRUPT (tests only): offset added to each reused
  // value before the check compares it, proving the comparison is live.
  static double persistCheckCorruption();
  static void recordPersistCheck(const char* what, double error, bool failed);

  // Dual steepest-edge weights salvaged from a re-installed basis, held
  // SCATTERED by variable index until HEkkDual asks for them.
  //
  // They are deliberately NOT installed at setBasis time.  Doing that sets
  // status_.has_dual_steepest_edge_weights, which makes HEkkDual::solve skip
  // the branch where it decides the edge weight mode -- including its rule
  // that a near-optimal basis (i.e. every warm node re-solve after a bound
  // change) should use Devex rather than steepest edge.  Forcing steepest
  // edge there costs an extra FTRAN per iteration (updateFtranDSE) and, with
  // carried rather than freshly computed weights, prices worse than the Devex
  // framework it displaced.  Handing the weights over only at the point where
  // HEkkDual would otherwise call computeDualSteepestEdgeWeights() keeps every
  // one of its decisions intact and just makes obtaining the weights cheap.
  //
  // Keeping the scattered form (rather than gathering at install time) also
  // makes this robust to any basicIndex_ permutation between the install and
  // the solve: the gather happens against whatever basicIndex_ is current.
  std::vector<double> carried_scattered_dse_;
  HighsInt carried_dse_length_ = 0;
  bool has_carried_dse_ = false;
  // Matrix generation the carried weights were taken at.  Stash and consume
  // are separated in time (setBasis -> HEkkDual::solve), so the generation
  // must be re-checked at consume: cuts added or deleted in between change B
  // and invalidate every weight.
  HighsInt carried_dse_generation_ = -1;

  // Whether this instance both stores DSE weights into a copied-out basis and
  // gathers them back when one is installed.  Both sides must agree, hence one
  // accessor.  Driven by the `simplex_carry_dse_weights` option, default OFF
  // so a plain Highs pays neither the O(num_col+num_row) scatter nor the
  // matching growth of every HighsBasis it hands out; the MIP node LP (the
  // only re-installer) turns it on.
  bool dseCarryEnabled() const { return options_->simplex_carry_dse_weights; }

  // Drop any carried weights.  Called from every path that installs a
  // different basis or tears down edge-weight state, so a stash can never
  // outlive the basis it was taken for.
  void clearCarriedDualEdgeWeights()
  {
    has_carried_dse_ = false;
    carried_dse_length_ = 0;
    carried_dse_generation_ = -1;
  }

  // computeDualSteepestEdgeWeights()
  HVector dse_weight_row_ep_;

  // computePrimal() / computeDual()
  HVector compute_primal_col_;
  HVector compute_dual_col_;

  // factorSolveError()
  HVector factor_solve_error_btran_rhs_;
  HVector factor_solve_error_ftran_rhs_;
  std::vector<double> factor_solve_error_solution_value_;
  std::vector<HighsInt> factor_solve_error_solution_index_;
  std::vector<int8_t> factor_solve_error_solution_nonzero_;
  std::vector<double> factor_solve_error_scattered_rhs_;

  // Unused, but retained since there is a const reference to this in
  // a deprecated method
  HotStart hot_start_;

  double cost_scale_;
  double cost_perturbation_base_;
  double cost_perturbation_max_abs_cost_;
  HighsInt iteration_count_;
  HighsInt dual_simplex_cleanup_level_;
  HighsInt dual_simplex_phase1_cleanup_level_;

  HighsInt previous_iteration_cycling_detected;

  // Adaptive frozen-randvec guard (see initialiseSimplexLpRandomVectors and
  // returnFromSolve).  Freezing the simplex tie-break vectors across warm node
  // re-solves saves per-call regeneration but is not bit-identical, and on some
  // instances the frozen sequence induces degenerate warm re-solves (iteration
  // count blows up ~100x).  We watch the simplex iteration count on exactly the
  // solves that reused the frozen vectors; if the windowed mean crosses a
  // threshold we latch freezing off for the rest of this HEkk's life
  // (regenerate every call == safe baseline).  A false trip only costs
  // regeneration overhead, a missed blow-up costs ~13x, so the trip is biased
  // aggressive on purpose.
  static constexpr HighsInt kFreezeGuardWindow = 32;
  static constexpr HighsInt kFreezeGuardMinSamples = 16;
  static constexpr HighsInt kFreezeGuardIterMean = 24;
  bool froze_randvec_this_solve_ = false;
  bool freeze_randvec_latched_off_ = false;
  HighsInt freeze_guard_iter_at_entry_ = 0;
  HighsInt freeze_guard_iters_[kFreezeGuardWindow] = {0};
  HighsInt freeze_guard_pos_ = 0;
  HighsInt freeze_guard_count_ = 0;
  int64_t freeze_guard_sum_ = 0;

  bool solve_bailout_;
  bool called_return_from_solve_;
  SimplexAlgorithm exit_algorithm_;
  HighsInt return_primal_solution_status_;
  HighsInt return_dual_solution_status_;

  // Data to be retained after proving primal infeasibility
  vector<HighsInt> proof_index_;
  vector<double> proof_value_;
  // Basic-column noise rule (proofOfPrimalInfeasibility): proofs refuted by the reference criterion
  // only through noise on basic columns, then re-assessed from a refined
  // ray: accepted (the refined ray passes the reference criterion) or
  // refused.  Lifetime counters of this instance (diagnostics and tests).
  HighsInt proof_noise_verified_ = 0;
  HighsInt proof_noise_refused_ = 0;
  // Same-state skip (HEkkDual::reachedExactObjectiveBound): exact
  // objective-bound checks skipped because
  // the dual simplex had not moved since the last refuted one (lifetime
  // counter of this instance; diagnostics and tests).
  HighsInt objbound_samestate_skips_ = 0;

  // Data to be retained after computing primal or dual ray
  HighsRayRecord dual_ray_record_;
  HighsRayRecord primal_ray_record_;

  // Data to be retained when dualizing
  HighsInt original_num_col_;
  HighsInt original_num_row_;
  HighsInt original_num_nz_;
  double original_offset_;
  vector<double> original_col_cost_;
  vector<double> original_col_lower_;
  vector<double> original_col_upper_;
  vector<double> original_row_lower_;
  vector<double> original_row_upper_;
  //
  // The upper_bound_col vector accumulates the indices of boxed
  // variables, whose upper bounds are treated as additional
  // constraints.
  //
  // The upper_bound_row vector accumulates the indices of boxed
  // constraints, whose upper bounds are treated as additional
  // constraints.
  vector<HighsInt> upper_bound_col_;
  vector<HighsInt> upper_bound_row_;

  double edge_weight_error_;

  double build_synthetic_tick_;
  double total_synthetic_tick_;
  // Monotone sibling of total_synthetic_tick_, never rewound.
  //
  // total_synthetic_tick_ is reset by resetSyntheticClock() on every
  // refactorisation because it drives the reinvert decision, so it cannot be
  // read as a measure of cumulative work.  This one is only ever added to.
  //
  // The unit (HFactor: count_pivot*20 + count_entry*10) is WORK, not events:
  // a small LP's iterations are individually cheap and a large LP's are dear,
  // so ticks accrue at roughly the machine's op throughput regardless of model
  // size.  That makes "N ticks" a deterministic stand-in for "T seconds" --
  // which is what the node-heuristic warm-up gate and effort pools want, and
  // what a raw simplex-iteration count could NOT provide (a small model burns
  // iterations far faster in wall-clock than a large one).
  double cumulative_synthetic_tick_ = 0.0;
  // INVERT work: the sum of HFactor::build_synthetic_tick over every
  // factorization.  Kept apart from cumulative_synthetic_tick_, which counts
  // only FTRAN/BTRAN/DSE updates, so adding it changes no existing budget;
  // callers that must bound refactorization-heavy solves add it themselves.
  double cumulative_build_synthetic_tick_ = 0.0;
  // PRICE, CHUZC and CHUZR work: the matrix and vector entries those
  // kernels visit, which the synthetic ticks above do not see (they count
  // FTRAN/BTRAN/update and INVERT only).  On a short, wide LP that is
  // nearly all the work: nw04's first PADM block (37 x 87482, 724k
  // nonzeros) does 2950 update ticks of factor work per primal iteration
  // against ~8e5 entries priced and scanned.  Charged once per kernel call
  // with a count the call knows (never per entry, never a timer), only
  // ever added to, and kept apart from both tick counters so that no
  // reinversion decision and no existing tick budget changes; callers that
  // must bound pricing-heavy solves add it themselves (the bilevel PADM
  // clamp, bilevel/padm/padm_reformulation.cpp).
  double cumulative_scan_work_ = 0.0;
  HighsInt debug_solve_call_num_;
  HighsInt debug_basis_id_;
  bool time_report_;
  HighsInt debug_initial_build_synthetic_tick_;
  bool debug_solve_report_;
  bool debug_iteration_report_;
  bool debug_basis_report_;
  bool debug_dual_feasible;
  double debug_max_relative_dual_steepest_edge_weight_error;

  std::vector<HighsSimplexBadBasisChangeRecord> bad_basis_change_;
  std::vector<double> primal_phase1_dual_;

  HighsSimplexStats simplex_stats_;

 private:
  bool isUnconstrainedLp() const;
  void initialiseForSolve();
  void setSimplexOptions();
  void updateSimplexOptions();
  void initialiseSimplexLpRandomVectors();
  void setNonbasicMove();
  bool getNonsingularInverse(const HighsInt solve_phase = 0);
  bool getBacktrackingBasis();
  void putBacktrackingBasis();
  void putBacktrackingBasis(
      const vector<HighsInt>& basicIndex_before_compute_factor);
  void computePrimalObjectiveValue();
  void computeDualObjectiveValue(const HighsInt phase = 2);
  bool rebuildRefactor(HighsInt rebuild_reason);
  HighsInt computeFactor();
  void computeDualSteepestEdgeWeights(const bool initial = false);
  double computeDualSteepestEdgeWeight(const HighsInt iRow, HVector& row_ep);
  void updateDualSteepestEdgeWeights(const HighsInt row_out,
                                     const HighsInt variable_in,
                                     const HVector* column,
                                     const double new_pivotal_edge_weight,
                                     const double Kai,
                                     const double* dual_steepest_edge_array);
  void updateDualDevexWeights(const HVector* column,
                              const double new_pivotal_edge_weight);
  void resetSyntheticClock();
  void allocateWorkAndBaseArrays();
  void initialiseCost(const SimplexAlgorithm algorithm,
                      const HighsInt solve_phase, const bool perturb = false);
  void initialiseBound(const SimplexAlgorithm algorithm,
                       const HighsInt solve_phase, const bool perturb = false);
  void initialiseLpColCost();
  void initialiseLpRowCost();
  void initialiseLpColBound();
  void initialiseLpRowBound();
  void initialiseNonbasicValueAndMove();
  void pivotColumnFtran(const HighsInt iCol, HVector& col_aq);
  void unitBtran(const HighsInt iRow, HVector& row_ep);
  void fullBtran(HVector& buffer);
  void choosePriceTechnique(const HighsInt price_strategy,
                            const double row_ep_density, bool& use_col_price,
                            bool& use_row_price_w_switch) const;
  void tableauRowPrice(const bool quad_precision, const HVector& row_ep,
                       HVector& row_ap,
                       const HighsInt debug_report = kDebugReportOff);
  void fullPrice(const HVector& full_col, HVector& full_row);
  void computePrimal();
  void computeDual(const HighsSimplexCutoffPrice* cutoff_price = nullptr);
  double computeDualForTableauColumn(const HighsInt iVar,
                                     const HVector& tableau_column) const;
  bool reinvertOnNumericalTrouble(const std::string method_name,
                                  double& numerical_trouble_measure,
                                  const double alpha_from_col,
                                  const double alpha_from_row,
                                  const double numerical_trouble_tolerance);

  void flipBound(const HighsInt iCol);
  void updateFactor(HVector* column, HVector* row_ep, HighsInt* iRow,
                    HighsInt* hint);

  void transformForUpdate(HVector* column, HVector* row_ep,
                          const HighsInt variable_in, HighsInt* row_out);

  void updatePivots(const HighsInt variable_in, const HighsInt row_out,
                    const HighsInt move_out);
  bool isBadBasisChange(const SimplexAlgorithm algorithm,
                        const HighsInt variable_in, const HighsInt row_out,
                        const HighsInt rebuild_reason);

  void computeInfeasibilitiesForReporting(
      const SimplexAlgorithm algorithm,
      const HighsInt solve_phase = kSolvePhase2);
  void computeSimplexInfeasible();
  void computeSimplexPrimalInfeasible();
  void computeSimplexDualInfeasible();
  void computeSimplexLpDualInfeasible();

  void invalidatePrimalInfeasibilityRecord();
  void invalidatePrimalMaxSumInfeasibilityRecord();
  void invalidateDualInfeasibilityRecord();
  void invalidateDualMaxSumInfeasibilityRecord();
  bool bailout();
  HighsStatus returnFromEkkSolve(const HighsStatus return_status);
  HighsStatus returnFromSolve(
      const HighsStatus return_status,
      const HighsSimplexCutoffPrice* cutoff_price = nullptr);

  void initialiseAnalysis();
  std::string rebuildReason(const HighsInt rebuild_reason) const;

  void clearBadBasisChange(
      const BadBasisChangeReason reason = BadBasisChangeReason::kAll);
  void updateBadBasisChange(const HVector& col_aq, double theta_primal);

  HighsInt addBadBasisChange(const HighsInt row_out,
                             const HighsInt variable_out,
                             const HighsInt variable_in,
                             const BadBasisChangeReason reason,
                             const bool taboo = false);
  void clearBadBasisChangeTabooFlag();
  bool tabooBadBasisChange() const;
  void applyTabooRowOut(vector<double>& values, const double overwrite_with);
  void unapplyTabooRowOut(vector<double>& values);
  void applyTabooVariableIn(vector<double>& values,
                            const double overwrite_with);
  void unapplyTabooVariableIn(vector<double>& values);
  bool logicalBasis() const;
  // Methods in HEkkControl
  void initialiseControl();
  void assessDSEWeightError(const double computed_edge_weight,
                            const double updated_edge_weight);
  void updateOperationResultDensity(const double local_density,
                                    double& density) const;
  bool switchToDevex();

  // private debug methods
  HighsDebugStatus debugSimplex(const std::string message,
                                const SimplexAlgorithm algorithm,
                                const HighsInt phase,
                                const bool initialise = false) const;
  void debugReportReinvertOnNumericalTrouble(
      const std::string method_name, const double numerical_trouble_measure,
      const double alpha_from_col, const double alpha_from_row,
      const double numerical_trouble_tolerance, const bool reinvert) const;

  HighsDebugStatus debugUpdatedDual(const double updated_dual,
                                    const double computed_dual) const;

  HighsDebugStatus debugBasisCorrect(const HighsLp* lp = NULL) const;
  HighsDebugStatus debugBasisConsistent() const;
  HighsDebugStatus debugNonbasicFlagConsistent() const;
  HighsDebugStatus debugNonbasicMove(const HighsLp* lp = NULL) const;
  HighsDebugStatus debugOkForSolve(const SimplexAlgorithm algorithm,
                                   const HighsInt phase) const;
  bool debugWorkArraysOk(const SimplexAlgorithm algorithm,
                         const HighsInt phase) const;
  bool debugOneNonbasicMoveVsWorkArraysOk(const HighsInt var) const;

  HighsDebugStatus debugNonbasicFreeColumnSet(
      const HighsInt num_free_col, const HSet nonbasic_free_col_set) const;
  HighsDebugStatus debugRowMatrix() const;
  HighsDebugStatus devDebugDualSteepestEdgeWeights(const std::string message);
  HighsDebugStatus debugDualSteepestEdgeWeights(
      const HighsInt alt_debug_level = -1);
  HighsDebugStatus debugSimplexDualInfeasible(const std::string message,
                                              const bool force_report = false);
  HighsDebugStatus debugComputeDual(const bool initialise = false) const;
  bool debugNoShiftsOrPerturbations() const;
  friend class HEkkPrimal;
  friend class HEkkDual;
  friend class HEkkDualRow;
  friend class HEkkDualRHS;  // For  HEkkDualRHS::assessOptimality
};

#endif /* SIMPLEX_HEKK_H_ */
