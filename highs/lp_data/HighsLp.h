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

  // Product links z = u * (a'x): column z is DEFINED as the product of
  // column u and the linear expression a'x, so its bounds are node-locally
  // tightenable from the interval product of u's bounds and the expression's
  // activity bounds (HighsDomain::propagateProductTriples).  The triples
  // live in bilevel_.product below; HighsMipSolverData::remapProductTriples()
  // pushes them through the postsolve map each presolve round, so presolve
  // and restarts may stay ON.
  struct HighsProductTriple {
    HighsInt z_col;
    HighsInt u_col;
    std::vector<HighsInt> expr_index;
    std::vector<double> expr_value;
    // Optional externally-supplied bounds on the expression a'x, e.g. from
    // maximizing/minimizing it over the root relaxation (much tighter than
    // interval arithmetic over the column box).  Valid at every node (the
    // node relaxation is a subset), so a consumer takes the tightest of
    // these and the live interval bounds.  +/-inf = not supplied.
    double expr_lb = -kHighsInf;
    double expr_ub = kHighsInf;
  };

  // Bilevel annotations attached to this model.
  //
  // This struct is the home for ALL bilevel side-data that the MIP core
  // consumes, and THE MIGRATION INTO IT IS COMPLETE.  complementarity_pairs_,
  // complementarity_row_pairs_, product_triples_ and sd_template_ all used to
  // sit loose on HighsLp, accreted one field per feature -- each with its own
  // index-space contract, its own (or missing) presolve-remap story, and its
  // own set of places needing to be kept in sync.  That divergence is exactly
  // what produced the silent bugs this struct exists to prevent: a scalar a
  // remap forgot to copy, and annotations riding into a sub-MIP because one
  // clear site listed three names out of four.  They are now `pairs`,
  // `row_pairs`, `product` and `sd_template` below.
  //
  // Keep it that way: a new annotation goes HERE, never as a loose HighsLp
  // field.  One struct means one clear(), one copy, one place to audit.
  //
  // INDEX-SPACE CONTRACT.  Everything in here is expressed in THIS model's
  // column/row space, not the original instance space (that is InstanceData's
  // job, and it is a different space).  Every member must carry an explicit
  // presolve remap, run from HighsMipSolverData::runMipPresolve, plus a
  // published_num_col stamp its consumers check before reading an index --
  // sd_capbound has remapCapBoundLinks(), product has remapProductTriples(),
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

  // Product links z = u * (a'x), with the same column-space stamp the
  // capacity-bound links carry.  Both consumers (HighsDomain::
  // propagateProductTriples and HighsProductMcCormickCuts) only ever tighten
  // or cut against a definition that already holds in the model, so DROPPING
  // a triple is unconditionally sound -- it just leaves z with its weaker
  // static bounds.  That is why remapProductTriples() can afford to be
  // identity-only and discard anything presolve transformed.
  struct HighsProductTripleData {
    std::vector<HighsProductTriple> triples;
    // Column count of the model these indices were published against, i.e.
    // THE column-space guard, checked on both the raw and the remapped path.
    // remapProductTriples() overwrites it with the presolved width, so a
    // consumer whose model width differs is looking at a foreign column
    // space and must refuse.  Comparing model_ against orig_model_ instead
    // does NOT work: HPresolve::okSetInput repoints model_ at presolvedModel
    // unconditionally, even for a no-op presolve.
    HighsInt published_num_col = -1;
    // numRestarts+1 of the presolve round that produced the mapping.
    // DIAGNOSTIC ONLY -- unlike sd_capbound's identically-named field, no
    // consumer gates on it, because neither product-link consumer caches
    // anything across rounds that a stale generation could misalign. It earns
    // its place by making restart behaviour observable in the debug log (a
    // second round reports gen 2), which is how the restart path was verified
    // at all. Do not mistake it for a guard: published_num_col is the guard.
    HighsInt mapped_generation = -1;

    bool empty() const { return triples.empty(); }
    void clear() {
      triples.clear();
      published_num_col = -1;
      mapped_generation = -1;
    }
  };

  // Strong-duality projected-cut template (z-free lazy SD separation).
  // The valid inequality  base'v + sum_i u_i*(expr_i . x) >= 0  is
  // linearized WITHOUT auxiliary z columns: a separator picks, per link and
  // per LP point, the pointwise-tighter McCormick overestimator of the
  // bilinear term u_i*(expr_i . x) and assembles a single linear cut
  // base + sum_i OE_i >= 0 (valid for any selection since each OE
  // dominates its term).  Only the base linear form and the per-link data
  // are stored -- no z columns, no lin_sd row, no product links -- so the
  // model and presolve are untouched and the separator self-gates by
  // violation.  See HighsSdProjectedCuts.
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
    // original multiplier, so the lambda-space bounds (u_lb/u_ub, refiner
    // uLb/uUb) merge into the McCormick box without any offset; the
    // separator adds u_coeff*u_shift to the cut constant at assembly.
    // 1.0 / 0.0 for all other modes.
    double u_scale = 1.0;
    double u_shift = 0.0;
    // Key into the HighsSdBoundRefiner's per-link arrays, assigned at
    // install time as the link's position in the ORIGINAL link list (row
    // and column channels each have their own key space).  remapSdTemplate
    // may DROP links (lambda fixed by presolve), so positions in the
    // remapped list do not identify refiner slots -- this key does.  -1
    // means "no refiner slot": the refiner returns its no-information
    // values for it, so such a link is simply never refined.
    HighsInt refiner_key = -1;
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
  // Dynamic bound refiner for the SD projected cuts: implemented by the
  // bilevel wrapper, which owns the warm-basis separation LP.  The separator
  // merges exprUb() into the per-link McCormick box and calls refineExprUb()
  // to request a budgeted tightening of max C_i x when the true bilinear SD
  // gap at the LP point is violated but the box-bound cut is still slack.
  // Implementations must be thread-safe (node separation runs in workers).
  class HighsSdBoundRefiner {
   public:
    virtual ~HighsSdBoundRefiner() {}
    // Best expr upper bound known so far for link k (+inf if none).
    virtual double exprUb(HighsInt k) const = 0;
    // True once link k's bound LP has been attempted (successful, capped or
    // unbounded); callers skip done links instead of re-requesting.
    virtual bool exprUbDone(HighsInt k) const = 0;
    // Attempt to tighten expr_ub for link k with one budgeted LP; returns
    // the (possibly unchanged) best bound.  A capped-out or unbounded LP
    // leaves +inf and marks the link done so the budget is not re-spent.
    virtual double refineExprUb(HighsInt k) = 0;
    // Lambda lower bound over the dual-feasibility relaxation (row-channel
    // link k): raising lambda_lb above 0 strengthens the OE2 facet by the
    // -lambda_lb*(C_i x) term (the paper's (8b)-over-(9) tightening, now
    // gap-triggered instead of paid upfront).
    virtual double uLb(HighsInt k) const = 0;
    virtual bool uLbDone(HighsInt k) const = 0;
    virtual double refineULb(HighsInt k) = 0;
    // Column-channel dual-form bounds:  lo/hi of  C_.j' lambda  over the
    // dual-feasibility relaxation (col-link k).  These are what give the
    // column slicing its teeth: the live lambda domain box is [0, inf), so
    // mixed-sign columns have no finite facet without them.
    virtual double colLo(HighsInt k) const = 0;
    virtual double colHi(HighsInt k) const = 0;
    virtual bool colDone(HighsInt k) const = 0;
    virtual void refineCol(HighsInt k) = 0;
    // The remaining two corners of the row-channel box: lambda upper bound
    // (max lambda_k over the dual-feasibility relaxation) and expr lower
    // bound (min C_k x).  Together they enable the OE1 facet
    // (uhi*w + wlo*u - uhi*wlo), which needs BOTH to be finite -- without
    // them only OE2 is refinable.  Non-pure with no-information defaults so
    // implementations opt in per corner.
    virtual double uUb(HighsInt) const { return kHighsInf; }
    virtual bool uUbDone(HighsInt) const { return true; }
    virtual double refineUUb(HighsInt) { return kHighsInf; }
    virtual double exprLb(HighsInt) const { return -kHighsInf; }
    virtual bool exprLbDone(HighsInt) const { return true; }
    virtual double refineExprLb(HighsInt) { return -kHighsInf; }
    // Background prefetch (default no-op): request that link k's remaining
    // not-done bound LPs be solved off the engine thread; results land in
    // the same persistence arrays for a LATER call.  kind: 0 = row-channel
    // corner chain, 1 = column-channel pair.
    virtual void requestAsync(int /*kind*/, HighsInt /*k*/) {}
    // Local OBBT (opt-in, HIGHS_SD_LOCAL_OBBT): min lambda_k over the
    // dual-feasibility block with the NODE's lambda boxes imposed
    // (ORIGINAL lambda space, indexed by refiner key; short vectors mean
    // "no box" for the tail).  Captures cross-lambda coupling -- a
    // branching-fixed lambda_i = 0 tightens others via stationarity --
    // that the plain node box cannot.  The result is valid only under
    // those boxes (the node's subtree): callers may use it for LOCAL cuts
    // only, and implementations must not persist it.  Default: no
    // information.
    virtual double refineULbLocal(HighsInt /*k*/,
                                  const std::vector<double>& /*lam_lo*/,
                                  const std::vector<double>& /*lam_hi*/) {
      return -kHighsInf;
    }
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
    HighsInt base_row = -1;   // -1: column-list mode
    double base_shift = 0.0;  // original base value = row form + shift
    // Column-slicing links (second channel): the SAME bilinear block
    // lambda'Cx re-sliced per LEADER column,  sum_j (C_.j' lambda) * x_j,
    // with u = x_j (tightly boxed, e.g. [0,1]) and expr = C_.j' lambda over
    // the dual columns.  A different PARTITION of the same sum, so it
    // cannot be mixed per-term with `links`; it yields its own aggregated
    // cut, separated in parallel.  Empty when the channel is unavailable
    // (e.g. a leader column's recovery broke under presolve -- dropping a
    // column TERM would be unsound, so the whole channel is dropped).
    std::vector<HighsSdLink> col_links;
    // Pair-slicing links (third channel): the FINEST partition of the same
    // bilinear block -- one link per C nonzero,  C_ij * lambda_i * x_j,
    // with u = lambda_i and expr = C_ij * x_j (a single column).  No
    // aggregate expressions, so no bound LPs: the boxes are the live
    // column boxes.  Inert while lambda_i has no finite upper bound (the
    // only affordable facet collapses to the weak-duality-dominated
    // Cx_max*u), so it bites at NODES (branching fixes lambda_i = 0
    // locally, an exact zero-width box) and at the root once the refiner's
    // uUb corner lands.  refiner_key points at the ROW link of the same
    // constraint so the u-corner OBBT results are shared (u bounds only;
    // expr bounds are per-aggregate and do not transfer).  Like the column
    // channel it is a partition: term-dropping is unsound, so an
    // unmappable piece disables the whole channel.
    std::vector<HighsSdLink> pair_links;
    // Column-list mode with presolve ON: remapSdTemplate pushes the
    // original-space forms through the affine postsolve map
    // (HighsPostsolveStack::buildAffinePrimalMap) into presolved-space
    // column lists, with the affine constants folded into base_const /
    // expr_shift.  No carrier rows, no presolve interference -- links
    // supported on non-affine recoveries (ForcingColumn/DuplicateColumn)
    // are dropped conservatively.
    bool presolve_transform = false;
    std::vector<HighsSdLink> links;
    // Shared: copies of the template (presolvedModel etc.) see the same
    // refined bounds.  Refiner bounds are scalars on the ORIGINAL expr
    // values, so they stay valid across the row remap.
    std::shared_ptr<HighsSdBoundRefiner> refiner;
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
    // no_branch == true excludes the pair from BRANCHING CANDIDATE selection
    // only (HighsSearch); propagation, presolve tightening, probing, cut
    // separation and the leaf feasibility test all still see it -- that is
    // where such a pair earns its keep.  Intended for DERIVED pairs (e.g.
    // the bilevel layer's lambda_lb perp lambda_ub) whose branching children
    // both merely zero a dual and are therefore weak.
    // CALLER CONTRACT: a no_branch pair must be IMPLIED by the branchable
    // pairs strongly enough that any point violating it (per-part test,
    // min(|s|,|lam|) > feastol) also violates some BRANCHABLE pair.  The
    // leaf test treats every pair -- no_branch included -- as a requirement,
    // and a node whose only violated pairs were unbranchable would fall
    // through to the all-columns-fixed pruning path and lose a feasible
    // subtree.  (For the derived dual-dual pair the registrar guarantees
    // this by requiring ub - lb > 2 * feastol at registration; see
    // kkt_reformulation.hpp.)
    bool no_branch;
    HighsComplementarityPair(HighsInt first_, HighsInt second_,
                             bool at_upper_ = false, double bound_val_ = 0.0,
                             bool no_branch_ = false)
        : first(first_),
          second(second_),
          at_upper(at_upper_),
          bound_val(bound_val_),
          no_branch(no_branch_) {}
    HighsComplementarityPair()
        : first(-1), second(-1), at_upper(false), bound_val(0.0),
          no_branch(false) {}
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
    // Populated under HBS_PRODUCT_PROP / auto-SD mode 3; empty otherwise.
    HighsProductTripleData product;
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
    // z-free strong-duality projected-cut template (HBS_LAZY_SD, default on).
    // Two forms, both surviving presolve by different means: the mapped
    // column-list one via HighsMipSolverData::remapSdTemplate's affine
    // transform, the row-carried one (base_row >= 0) maintained INSIDE
    // presolve via protected carrier rows. Unlike the two members above it
    // therefore has no published_num_col stamp -- the row-carried form is
    // rewritten in place by HPresolve rather than re-derived, so a width
    // comparison would not describe it.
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

    bool empty() const {
      // Every channel of the template counts, not just `links`: col_links and
      // pair_links are populated independently (column slicing and pair
      // slicing), so testing a subset would let this accessor report "empty"
      // for a struct that still carries index-bearing data. Reaching that
      // state needs a C matrix with a nonzero in some column but no row, which
      // is not constructible today -- but an accessor whose answer depends on
      // an invariant elsewhere is exactly the divergence this struct exists to
      // end, and it would mislead the first caller that appears.
      return sd_capbound.empty() && product.empty() && pairs.empty() &&
             row_pairs.empty() && sd_template.links.empty() &&
             sd_template.col_links.empty() && sd_template.pair_links.empty() &&
             sd_template.base_row < 0;
    }
    void clear() {
      sd_capbound.clear();
      product.clear();
      pairs.clear();
      row_pairs.clear();
      sd_template = HighsSdTemplate();
      prep_time.clear();
    }
  };

  HighsBilevelAnnotations bilevel_;


  // Seeded cuts a'x <= rhs, FEASIBILITY-valid in THIS model's column space.
  // They are remapped into the presolved space after each presolve round
  // (from the MIP solver's orig_model_, like the complementarity pairs) and
  // added to the global cut pool, where efficacy selection and aging decide
  // their use.  A cut is dropped -- conservatively, never mapped wrongly --
  // if any support column was removed by presolve or touched by a
  // linear transform (HighsPostsolveStack::origColTransformed).
  struct HighsSeededCut {
    std::vector<HighsInt> index;
    std::vector<double> value;
    double rhs;
  };
  std::vector<HighsSeededCut> seeded_cuts_;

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
