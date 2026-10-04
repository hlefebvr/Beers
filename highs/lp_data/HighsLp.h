/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/HighsLp.h
 * @brief
 */
#ifndef LP_DATA_HIGHS_LP_H_
#define LP_DATA_HIGHS_LP_H_

#include <memory>
#include <string>

#include "lp_data/HStruct.h"
#include "util/HighsSparseMatrix.h"

class HighsLp {
 public:
  HighsLp() { clear(); }
  // Model data
  HighsInt num_col_;
  HighsInt num_row_;

  std::vector<double> col_cost_;
  std::vector<double> col_lower_;
  std::vector<double> col_upper_;
  std::vector<double> row_lower_;
  std::vector<double> row_upper_;

  HighsSparseMatrix a_matrix_;

  ObjSense sense_;
  double offset_;

  std::string model_name_;
  std::string origin_name_;
  std::string objective_name_;

  std::string col_name_prefix_ = "";
  std::string row_name_prefix_ = "";
  HighsInt col_name_suffix_ = 0;
  HighsInt row_name_suffix_ = 0;
  std::vector<std::string> col_names_;
  std::vector<std::string> row_names_;

  std::vector<HighsVarType> integrality_;

  // Bilevel annotations attached to this model: `pairs`, `row_pairs`,
  // `sd_capbound` and `sd_template`.  This struct is the home for ALL bilevel
  // side-data the MIP core consumes; a new annotation goes HERE, never as a
  // loose HighsLp field.  One struct means one clear(), one copy, one place
  // to audit.  (migration history + the silent bugs the old loose fields
  // caused: docs/presolve_raw_index_contract.md)
  //
  // INDEX-SPACE CONTRACT.  Everything in here is expressed in THIS model's
  // column/row space, not the original instance space (that is InstanceData's
  // job, and it is a different space).  Every member must carry an explicit
  // presolve remap, run from HighsMipSolverData::runMipPresolve, plus a
  // published_num_col stamp its consumers check before reading an index --
  // sd_capbound has remapCapBoundLinks(),
  // sd_template has remapSdTemplate() (mapped form) or is rewritten in place
  // by HPresolve's protected carrier rows (row-carried form).
  // Anything added here WITHOUT a remap would have to force presolve and
  // restarts off for the whole solve, which is what this struct exists to
  // stop: an index published against the original model addresses a
  // different column in the presolved one, and the failure is silent (a
  // plausible row, a wrong "proven optimal"), not a crash.
  // Per-McCormick-link data for LAZY capacity-bound tightening. The static
  // McCormick row `u - h + M*y >= 0` is installed once with a globally
  // valid M (the reachability bound). The capacity bound
  //     M'(Z) = min(M_reach, 1 + Z * max(outdeg/Lambda, 1))
  // is sharper but only OPTIMALITY-valid: it holds at every y with
  // phi(y) <= Z. Since a real incumbent Z satisfies phi(y*) = OPT <= Z, at
  // least one optimum survives, and everything it removes is worse than the
  // incumbent. Because Z only improves, the separator can re-derive a
  // smaller M' and emit a STRONGER row each time -- never mutating the
  // installed one, whose validity is tied to the M it was built with.
  // See HighsSdCapBoundCuts and core/dual_bound_provider.hpp.
  struct HighsSdCapBoundLink {
    HighsInt u_col = -1;
    HighsInt h_col = -1;
    HighsInt y_col = -1;
    double m_installed = 0.0;  // the M actually in the static McCormick row
    double outdeg = 0.0;       // out-degree of this link's node
    // Follower objective weight w_v of this link's node. The bound's
    // constant term is w_v, NOT 1: a_v's stationarity row reads
    // h_v + in - out + mu_ub = w_v, so h_v <= w_v + out_v. Hardcoding 1
    // under-estimates M_v on any instance with a weight above 1, and an
    // under-estimated M_v cuts off bilevel-feasible points.
    double node_w = 1.0;
  };

  struct HighsSdCapBoundData {
    std::vector<HighsSdCapBoundLink> links;
    double lambda = 1.0;  // follower budget row rhs
    // leader objective = obj_ratio * phi(y) on the follower columns, from
    // the zero-sum certificate. A consumer holding a LEADER objective value
    // must divide by this to get the phi the bound is stated in.
    double obj_ratio = 1.0;
    // Column count of the model these indices were published against.
    // A consumer whose model has a different width is looking at a
    // presolved/derived copy in a DIFFERENT column space, where an
    // in-range index silently addresses an unrelated column -- refuse.
    // This is THE column-space guard, checked on both the raw and the
    // remapped path: remapCapBoundLinks() overwrites it with the presolved
    // width, so a consumer whose model width differs is looking at a
    // foreign column space and must refuse.
    HighsInt published_num_col = -1;
    // numRestarts+1 of the presolve round that produced the mapping. A
    // separator seeing a stale generation refuses to fire, since restarts
    // re-derive the mapping from scratch.
    HighsInt mapped_generation = -1;

    bool empty() const { return links.empty(); }
    void clear() {
      links.clear();
      lambda = 1.0;
      obj_ratio = 1.0;
      published_num_col = -1;
      mapped_generation = -1;
    }
  };

  // Strong-duality template (z-free), consumed by the root aggregation.
  // The valid inequality  base'v + sum_i u_i*(expr_i . x) >= 0  is
  // linearized WITHOUT auxiliary z columns: a separator picks, per link and
  // per LP point, the pointwise-tighter McCormick overestimator of the
  // bilinear term u_i*(expr_i . x) and assembles a single linear cut
  // base + sum_i OE_i >= 0 (valid for any selection since each OE
  // dominates its term).  Only the base linear form and the per-link data
  // are stored -- no z columns, no lin_sd row, no product links -- so the
  // model and presolve are untouched.  Consumed by HighsSdRootAggregate
  // and the exact-SD build; the on-demand McCormick separator that also
  // read it is deleted.
  struct HighsSdLink {
    HighsInt u_col;                 // the multiplier column (lambda_i)
    // Carrier row holding expr_i = C_i x (see HighsSdTemplate: the linear
    // form is carried as a protected wide-bounded model row so presolve
    // transforms it correctly; the separator expands the presolved row's
    // coefficients when assembling a cut).  -1 in legacy column-list mode.
    HighsInt expr_row = -1;
    std::vector<HighsInt> expr_index;
    std::vector<double> expr_value; // expr_i = a'x (legacy column-list mode)
    double expr_lb = -kHighsInf;    // valid bounds on ORIGINAL expr_i
    double expr_ub = kHighsInf;
    // Valid bounds on u_i from the dual-feasibility relaxation (e.g. root
    // LP min/max of lambda_i), used as the tightest-with-domain McCormick
    // u-box.  These matter as much as the expr bounds: with the loose
    // domain box [0, +inf] the overestimator collapses to Cix_max*u, which
    // weak duality dominates -- the LP-optimized u_lb (often > 0 from
    // stationarity) and u_ub are what make the cut bite.
    double u_lb = -kHighsInf;
    double u_ub = kHighsInf;
    // Constant shift accumulated by presolve on the carrier row (column
    // substitutions move constants into the row bounds):
    //   original expr value = presolved row form value + expr_shift.
    double expr_shift = 0.0;
    // Mapped templates: the original multiplier recovers as
    // lambda = u_scale * z[u_col] + u_shift.  Keeping the affine constant
    // ON the link (instead of folding c*expr into the base) means u IS the
    // original multiplier, so the lambda-space bounds (u_lb/u_ub) merge into
    // the McCormick box without any offset; the consumer adds
    // u_coeff*u_shift to the row constant at assembly.
    // 1.0 / 0.0 for all other modes.
    double u_scale = 1.0;
    double u_shift = 0.0;
    // Multi-column affine lambda recovery (aggregate_root templates only):
    // when non-empty,  lambda = sum_k u_form_value[k]*w[u_form_index[k]]
    // + u_shift  and u_col/u_scale are the sentinels -1/0.0 (any single-
    // column consumer that would misread such a link bails on them: the
    // separator returns without a cut, which is sound).  Empty means the
    // existing single-column path; full backward compatibility.  u remains
    // the ORIGINAL lambda either way, so the lambda-space bounds
    // (u_lb/u_ub) merge into the McCormick box without offset.
    std::vector<HighsInt> u_form_index;
    std::vector<double> u_form_value;
    // Complementarity-substituted estimator data (row-slicing links only):
    // from row i (C_i x + D_i y +- s_i = b_i) and lambda_i*s_i = 0 at every
    // bilevel-feasible point,  z_i = lambda_i*(C_i x) = b_i*lambda_i -
    // lambda_i*(D_i y)  THERE -- which is where cut validity is claimed.
    // Overestimating z_i then means UNDERestimating lambda_i*(D_i y), giving
    // two extra McCormick candidates per link that chooseEst mixes freely
    // with the classic facets (candidate-dropping is always sound; only
    // TERM-dropping is not).  expr2 = D_i y; empty expr2 with
    // has_compl_form=true is the D_i=0 case, where z_i = b_i*lambda_i
    // exactly (zero overestimation error).
    bool has_compl_form = false;
    double compl_b = 0.0;
    std::vector<HighsInt> expr2_index;
    std::vector<double> expr2_value;
    double expr2_lb = -kHighsInf;
    double expr2_ub = kHighsInf;
    double expr2_shift = 0.0;
  };
  struct HighsSdTemplate {
    std::vector<HighsInt> base_index;  // base linear form (legacy col mode)
    std::vector<double> base_value;
    double base_const = 0.0;
    // Row-carried mode: the base form and each link expr are FREE model
    // rows (bounds -inf/+inf, so they never constrain).  Presolve keeps
    // them (rowComplMember protection, like complementarity rows, which
    // also blocks their deletion as redundant free rows), rewrites them
    // correctly under column substitutions, and remaps their indices at
    // every shrink -- so the template survives presolve and restarts, and
    // the separator works natively in the presolved space at the root AND
    // at tree nodes.  Constant terms that reductions move out of the row
    // forms are accumulated in base_shift/expr_shift by the sdCarrierShift
    // hooks in HPresolve:  original form value = current form value + shift
    // (at feasible points).
    // UNREACHABLE since 2026-09: the row-carried mode was produced ONLY by
    // KktReformulation::setup_lazy_sd_projected(3), which is deleted, so
    // base_row is now always -1 and every `base_row >= 0` branch in
    // HPresolve / HighsMipSolverData is statically dead.  Left in place
    // deliberately: the carrier-row protection shares expr_row / u_col /
    // expr_shift with the LIVE aggregate_root path, so unpicking it is a
    // separate refactor, not a mechanical deletion.
    HighsInt base_row = -1;   // -1: column-list mode (the only mode)
    double base_shift = 0.0;  // original base value = row form + shift
    // Column-slicing links (second channel): the SAME bilinear block
    // lambda'Cx re-sliced per LEADER column,  sum_j (C_.j' lambda) * x_j,
    // with u = x_j (tightly boxed, e.g. [0,1]) and expr = C_.j' lambda over
    // the dual columns.  A different PARTITION of the same sum, so it
    // cannot be mixed per-term with `links`; it yields its own aggregated
    // cut, separated in parallel.  Empty when the channel is unavailable
    // (e.g. a leader column's recovery broke under presolve -- dropping a
    // column TERM would be unsound, so the whole channel is dropped).
    // STATICALLY DEAD since 2026-09: the only writers of col_links/pair_links
    // on the ORIGIN template were in setup_lazy_sd_projected, deleted with the
    // lazy separator.  setup_sd_aggregate_root_template writes `links` only, so
    // both stay empty and mapColChannel/mapPairChannel are no-op loops over
    // empty input.  Kept for the same reason as base_row: the remapper shares
    // its machinery with the live row channel.  Same for HighsSdLink::expr_row,
    // whose only writer is guarded by base_row >= 0.
    std::vector<HighsSdLink> col_links;
    // Pair-slicing links (third channel): the FINEST partition of the same
    // bilinear block -- one link per C nonzero,  C_ij * lambda_i * x_j,
    // with u = lambda_i and expr = C_ij * x_j (a single column).  No
    // aggregate expressions, so no bound LPs: the boxes are the live
    // column boxes.  Inert while lambda_i has no finite upper bound (the
    // only affordable facet collapses to the weak-duality-dominated
    // Cx_max*u), so it bites at NODES (branching fixes lambda_i = 0
    // locally, an exact zero-width box).  Like the column channel it is a
    // partition: term-dropping is unsound, so an unmappable piece disables
    // the whole channel.  (The dynamic bound refiner that used to supply the
    // uUb corner at the root, and the refiner_key that addressed its slots,
    // were deleted in 2026-09 with the projected-cut separator.)
    std::vector<HighsSdLink> pair_links;
    // Column-list mode with presolve ON: remapSdTemplate pushes the
    // original-space forms through the affine postsolve map
    // (HighsPostsolveStack::buildAffinePrimalMap) into presolved-space
    // column lists, with the affine constants folded into base_const /
    // expr_shift.  No carrier rows, no presolve interference -- links
    // supported on non-affine recoveries (ForcingColumn/DuplicateColumn)
    // are dropped conservatively.
    bool presolve_transform = false;
    // Root-aggregation carrier (the -R default): the template is
    // installed purely as post-presolve bookkeeping for the one-shot root
    // EF-LP aggregation (HighsSdRootAggregate; EF = the extended
    // formulation of the strong-duality condition) -- the z-block and its
    // overestimators are rebuilt in PRESOLVED space at the root, solved
    // once warm from the root basis, and replaced by their dual-aggregated
    // cut.  This is the only consumer of the template left (root
    // separation on top of the EF row measured harmful:
    // docs/sd_aggregation.md, and the separator is deleted).
    bool aggregate_root = false;
    // CONTRACT (restarts): remapSdTemplate rebuilds the solving model's
    // template from the immutable ORIGINAL template on every (re)presolve
    // and may DROP links (failed affine recovery, folded fully-fixed
    // lambda) or clear the template outright -- the link COUNT is not
    // stable across a restart (measured orig=320 -> solving=59, and
    // 40 -> 0 on K5040W06.KNP under -r mip-lp restarts).  Never cache
    // links.size() or any per-link index across performRestart; re-read
    // the solving model's template after every remap.  The one deliberate
    // divergence is the root-loop hasSdTemplate gate, which reads
    // orig_model_ and whose failure mode is cost-only (review backlog 6.3).
    std::vector<HighsSdLink> links;
  };

  // A column-based complementarity pair. Members are named first/second so
  // the historic std::pair access pattern keeps compiling; `at_upper` and
  // `bound_val` widen the semantic from "first's VALUE is the residual"
  // (i.e. complementarity against a zero lower bound) to "first's distance
  // from a REFERENCE BOUND of its own is the residual":
  //   at_upper == false:  s_i = value(first) - bound_val
  //                       (bound_val == 0 for every pre-existing caller, so
  //                        this is the historic residual = value semantic)
  //   at_upper == true :  s_i = bound_val - value(first)
  // The primal-tight branching child pins `first` AT bound_val instead of
  // at zero; the dual side (second) is unchanged: its residual is its value.
  //
  // bound_val is CAPTURED AT REGISTRATION (the column's model bound at that
  // moment) rather than read from the live model, because presolve may
  // tighten the column's bound afterwards and the pair's meaning must not
  // drift with it: "y at its ORIGINAL upper bound, or lambda == 0".  A
  // member bound tightened STRICTLY INSIDE bound_val therefore proves the
  // primal side can never be tight, forcing lambda == 0 -- the reduction the
  // slack-based encoding got from its defining row (slack provably positive
  // => dual zero).  See complementarityBoundTighten and
  // remapComplementarityPairs for where that is exploited.
  //
  // CAUTION for rebuilders (remap/filter code): `{col, lam}` default-
  // constructs at_upper/bound_val to false/0.0 -- carry both explicitly.
  // (Explicit constructors, not default member initialisers: the build is
  // pre-C++17, where the latter would make the struct a non-aggregate that
  // `{...}` cannot initialise.)
  struct HighsComplementarityPair {
    HighsInt first;
    HighsInt second;
    bool at_upper;
    double bound_val;
    HighsComplementarityPair(HighsInt first_, HighsInt second_,
                             bool at_upper_ = false, double bound_val_ = 0.0)
        : first(first_),
          second(second_),
          at_upper(at_upper_),
          bound_val(bound_val_) {}
    HighsComplementarityPair()
        : first(-1), second(-1), at_upper(false), bound_val(0.0) {}
  };

  // A row-based complementarity pair: the residual of row `first` from one
  // of its OWN bounds is complementary to dual column `second`.  Mirrors
  // HighsComplementarityPair's explicit bound-side metadata, replacing the
  // historic convention where every consumer re-derived the side from the
  // row's bound structure (<= row -> upper, >= row -> lower) -- which made
  // RANGED rows unrepresentable (three inconsistent per-site conventions:
  // skip, nearest-side, either-side):
  //   at_upper == true :  s_i = bound_val - activity(first)   (<= row side)
  //   at_upper == false:  s_i = activity(first) - bound_val   (>= row side)
  // The primal-tight branching child pins the row TO bound_val on the
  // opposite side (row_lower := bound_val for at_upper, row_upper :=
  // bound_val otherwise); the dual side (second) is unchanged: its residual
  // is its value.  A ranged row carries TWO pairs, one per side, exactly
  // like a bounded column's lb-pair + ub-pair.
  //
  // bound_val is the row's model bound ON THE at_upper SIDE, valid whenever
  // this HighsLp is AT REST (registration time; the presolved model after
  // HighsMipSolverData::remapComplementarityPairs; the original model
  // always).  Unlike a column pair's bound_val it is NOT frozen across
  // presolve: member columns are protected from every linear transform, but
  // member ROWS are legitimately REWRITTEN by presolve (substitution shifts,
  // fixed-column removal, scaleMIP row scaling -- including sense flips from
  // negative scales), all of which move the reference bound and the activity
  // consistently.  HPresolve therefore reads the reference bound LIVE from
  // the at_upper side of the row (maintaining at_upper across sign flips in
  // scaleStoredRow) and re-syncs bound_val on exit; the MIP-side remap
  // re-derives both from the presolved row.  MIP consumers (domain
  // propagation, cuts, search, probing) run against a static model_, where
  // bound_val is authoritative.
  //
  // Constructors are deliberately explicit-and-complete (no default
  // arguments): a rebuild site writing `{row, lam}` must not silently get
  // at_upper=false/bound_val=0 -- the same trap the column pair documents.
  struct HighsComplementarityRowPair {
    HighsInt first;    // row index
    HighsInt second;   // dual (lambda) column index
    bool at_upper;     // residual measured from row_upper (true) / row_lower
    double bound_val;  // that bound's value (see above for validity domain)
    HighsComplementarityRowPair(HighsInt first_, HighsInt second_,
                                bool at_upper_, double bound_val_)
        : first(first_),
          second(second_),
          at_upper(at_upper_),
          bound_val(bound_val_) {}
    HighsComplementarityRowPair()
        : first(-1), second(-1), at_upper(false), bound_val(0.0) {}
  };

  struct HighsBilevelAnnotations {
    // Populated only under HBS_SD_CAPBOUND_LAZY; empty otherwise.
    HighsSdCapBoundData sd_capbound;
    // Complementarity pairs (s_i, lambda_i) requiring s_i * lambda_i = 0,
    // where s_i is `first`'s residual from one of its own bounds (see
    // HighsComplementarityPair).  Triggers MIP solver routing and native
    // complementarity branching.
    // Remapped by HighsMipSolverData::remapComplementarityPairs().
    std::vector<HighsComplementarityPair> pairs;
    // Row-based pairs (row_i, lambda_i): the residual of inequality row_i
    // from the pair's reference bound (see HighsComplementarityRowPair) is
    // complementary to dual column lambda_i.  Branching forces the row
    // active at that bound (row-active) or fixes lambda_i to zero; no slack
    // column is introduced.  See HighsDomain row-active branching.  These
    // hold a ROW index as well as a column index -- the only member here
    // that does -- so a remap must push both spaces, and a column-width
    // stamp alone would not describe them.
    std::vector<HighsComplementarityRowPair> row_pairs;
    // z-free strong-duality template, installed by the bilevel wrapper's
    // setup_sd_aggregate_root_template and consumed ONLY by
    // HighsSdRootAggregate at the MIP root.  Survives presolve as a mapped
    // column list, via HighsMipSolverData::remapSdTemplate's affine
    // transform.  Unlike the two members above it has no published_num_col
    // stamp: the row-carried form (base_row >= 0) was rewritten in place by
    // HPresolve rather than re-derived, so a width comparison would not
    // describe it.  That form is now unreachable -- the lazy/projected
    // separator that produced it is deleted (docs/sd_lazy_modes.md).
    HighsSdTemplate sd_template;

    // Wall time the bilevel wrapper spent BEFORE Highs::run() started the
    // MIP clock (instance load, KKT reformulation + UL/LL presolve, cut and
    // heuristic setup).  Consumed by HighsMipSolver::cleanupSolve, which
    // folds `total` into the solving report's headline Timing figure and
    // prints one sub-line per (label, seconds) phase.  Reporting-only
    // metadata: it carries no model indices, so it is deliberately NOT part
    // of empty() -- publishing timing alone must not trigger any bilevel
    // routing.
    struct HighsBilevelPrepTime {
      double total = 0.0;
      std::vector<std::pair<std::string, double>> phases;
      void clear() {
        total = 0.0;
        phases.clear();
      }
    };
    HighsBilevelPrepTime prep_time;
    // The follower's objective over the ORIGINAL model's columns, for the
    // log only (the tree view shows it per incumbent): a solution's value is
    // scale * sum_k val[k] * x[idx[k]], in the instance file's own sense.
    // Reporting-only, like prep_time, and therefore NOT part of empty().
    // Left empty when the follower objective is not linear.
    struct HighsBilevelFollowerObjective {
      std::vector<HighsInt> idx;
      std::vector<double> val;
      double scale = 1.0;
      // The follower's value is a fixed multiple of the leader's (zero-sum
      // interdiction): a separate follower plot line would only mirror it.
      bool mirrors_leader = false;
      bool empty() const { return idx.empty(); }
      double value(const std::vector<double>& x) const {
        double v = 0.0;
        for (size_t k = 0; k < idx.size(); ++k)
          if (idx[k] < (HighsInt)x.size()) v += val[k] * x[idx[k]];
        return scale * v;
      }
    };
    HighsBilevelFollowerObjective follower_obj;

    // The follower's FREE duals: the lambda_r of the follower's '=' rows
    // (dual box lb = -inf after the bilevel presolve's facts), as ORIGINAL
    // KKT column indices.  A scope selector only: it tells
    // HPresolve::complFreeDualUbPass which columns' scratch-FBBT upper
    // bounds to commit; every committed bound is valid at every feasible
    // point of the model whatever this list says.
    //
    // EXCEPTION to the remap rule above, by design: nothing remaps it and
    // nothing reads it off a presolved model.  Its one consumer reads it
    // from orig_model_ and maps each LIVE presolved column back through the
    // cumulative postsolve stack (getOrigColIndex), which is correct in
    // every presolve round, at every restart (performRestart does not, and
    // need not, carry it), and mid-presolve after a shrink.  The copy that
    // rides onto presolvedModel is cleared by runMipPresolve; loadModel's
    // wholesale clear keeps it out of sub-MIPs.  published_num_col is the
    // guard: a consumer whose orig model has a different width refuses.
    struct HighsFollowerFreeDuals {
      std::vector<HighsInt> cols;
      HighsInt published_num_col = -1;
      bool empty() const { return cols.empty(); }
      void clear() {
        cols.clear();
        published_num_col = -1;
      }
    };
    HighsFollowerFreeDuals follower_free_duals;

    // Did the bilevel driver produce this model?  Set once, by the driver
    // itself (Highs::setBilevelDriverModel from KktReformulation::configure),
    // because the question cannot be answered from the model's contents: the
    // KKT reformulation carries complementarity pairs, the exact-SD form
    // binarizes the leader and DROPS every pair, and a lower level that
    // ll_presolve resolves completely leaves a plain LP with neither.  All
    // three are bilevel runs and are reported alike (blocks, sentence-style
    // root phase, the bilevel Timing breakdown); a vanilla MIP keeps stock
    // HiGHS logging.
    //
    // Inferring this from `pairs` -- which is what the first version did --
    // gets the last two cases wrong, and gets them wrong MID-RUN: a restart
    // rebuilds the model from the LP relaxation, so anything not explicitly
    // restored is silently lost.
    //
    // REPORTING ONLY.  Anything that manipulates pairs must keep asking for
    // pairs.  It carries no indices, so like prep_time it is deliberately NOT
    // part of empty(): marking a model must not trigger routing that expects
    // pairs to exist.
    bool from_driver = false;

    bool from_bilevel_driver() const {
      return from_driver || !pairs.empty() || !row_pairs.empty();
    }

    bool empty() const {
      // Every channel of the template counts, not just `links`: col_links and
      // pair_links are populated independently (column slicing and pair
      // slicing), so testing a subset would let this accessor report "empty"
      // for a struct that still carries index-bearing data. Reaching that
      // state needs a C matrix with a nonzero in some column but no row, which
      // is not constructible today -- but an accessor whose answer depends on
      // an invariant elsewhere is exactly the divergence this struct exists to
      // end, and it would mislead the first caller that appears.
      return sd_capbound.empty() && pairs.empty() &&
             row_pairs.empty() && sd_template.links.empty() &&
             sd_template.col_links.empty() && sd_template.pair_links.empty() &&
             sd_template.base_row < 0 && follower_free_duals.empty();
    }
    void clear() {
      sd_capbound.clear();
      pairs.clear();
      row_pairs.clear();
      sd_template = HighsSdTemplate();
      follower_free_duals.clear();
      prep_time.clear();
      from_driver = false;
    }
  };

  HighsBilevelAnnotations bilevel_;

  HighsNameHash col_hash_;
  HighsNameHash row_hash_;

  HighsScale scale_;
  bool is_scaled_;
  bool is_moved_;
  // Cache of a_matrix_.value_ in the opposite scale space (scaled if
  // !is_scaled_, unscaled if is_scaled_), so that repeated
  // applyScale/unapplyScale round-trips -- one per warm re-solve --
  // swap the arrays in O(1) instead of multiplying O(nnz) values.
  // Valid only while the matrix values and scale factors are
  // unchanged: reset by clear(), clearScale()/scaleLp, and the
  // matrix-modifying Highs interface methods.
  std::vector<double> scale_space_value_cache_;
  bool scale_space_value_cache_valid_ = false;
  HighsInt cost_row_location_;
  bool has_infinite_cost_;
  HighsLpMods mods_;

  bool operator==(const HighsLp& lp) const;
  bool equalButForNames(const HighsLp& lp) const;
  bool equalButForScalingAndNames(const HighsLp& lp) const;
  bool equalVectors(const HighsLp& lp) const;
  bool equalNames(const HighsLp& lp) const;
  bool equalScaling(const HighsLp& lp) const;
  bool isMip() const;
  bool hasSemiVariables() const;
  bool hasInfiniteCost(const double infinite_cost) const;
  bool hasMods() const;
  bool needsMods(const double infinite_cost) const;
  double objectiveValue(const std::vector<double>& solution) const;
  HighsCDouble objectiveCDoubleValue(const std::vector<double>& solution) const;
  void setMatrixDimensions();
  void setFormat(const MatrixFormat format);
  void ensureColwise() { this->a_matrix_.ensureColwise(); };
  void ensureRowwise() { this->a_matrix_.ensureRowwise(); };
  void clearScaling();
  void resetScale();
  void clearScale();
  void applyScale();
  void unapplyScale();
  void moveBackLpAndUnapplyScaling(HighsLp& lp);
  void exactResize();
  bool okNames() const;
  void addColNames(const std::string name, const HighsInt num_new_col = 1);
  void addRowNames(const std::string name, const HighsInt num_new_row = 1);
  void deleteColsFromVectors(HighsInt& new_num_col,
                             const HighsIndexCollection& index_collection);
  void deleteRowsFromVectors(HighsInt& new_num_row,
                             const HighsIndexCollection& index_collection);
  void deleteCols(const HighsIndexCollection& index_collection);
  void deleteRows(const HighsIndexCollection& index_collection);
  void unapplyMods();
  void clear();
};

#endif
