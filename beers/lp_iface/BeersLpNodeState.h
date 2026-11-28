// Private to BeersLpRoutes: one node-engine (Beers LP) state.
// It names the engine and the interface conventions it is mapped to.
// Included by the routes' own translation units and by tests of the
// route only.  MIT License.
#ifndef LP_IFACE_BEERS_LP_NODE_STATE_H_
#define LP_IFACE_BEERS_LP_NODE_STATE_H_

#include <memory>

#include "beers/lp_iface/LpSolverTypes.h"
#include "beers/lp/Engine.h"

// FNV-1a over native basis statuses, columns then rows: the checkpoint
// cache's basis key.  The one definition for an LpBasis and for an engine
// state (BeersLpNodeState::basisHash), so both sides hash alike.
struct LpStatusHash {
  uint64_t value = 1469598103934665603ULL;
  void add(LpBasisStatus status) {
    value ^= static_cast<unsigned>(status) + 1;
    value *= 1099511628211ULL;
  }
};
inline uint64_t lpBasisStatusHash(const LpBasis& basis) {
  LpStatusHash h;
  for (LpBasisStatus status : basis.col_status) h.add(status);
  for (LpBasisStatus status : basis.row_status) h.add(status);
  return h.value;
}

// One engine state as the routes hold it (live, saved, cached, kept).
// The LP drives the engine through engine() (solve, derive, tags);
// the generic accessors below forward to it.  Its status mapping matches
// the solver object's (a fixed nonbasic reports kLower/kUpper by the sign
// of its dual, rows with the flipped row-dual sign, as a dual simplex that
// reports row duals with the interface's sign does), so bases from either
// side hash alike.  Basis-matrix exports use the native logical
// column +e_i: rows and entries of logical positions are negated relative
// to Beers LP's -e_i.
class BeersLpNodeState {
 public:
  explicit BeersLpNodeState(std::unique_ptr<beers::lp::Engine> engine)
      : engine_(std::move(engine)) {}
  BeersLpNodeState(const BeersLpNodeState&) = delete;
  BeersLpNodeState& operator=(const BeersLpNodeState&) = delete;
  beers::lp::Engine* engine() const { return engine_.get(); }
  // The basis, with this state's checkpoint tag in the payload under
  // `payload_kind` (the routes' payload kind).
  void getBasis(LpBasis& basis, BeersLpSource payload_kind) const {
    fillBasis(basis, payload_kind);
  }
  bool sameBasis(const LpBasis& basis) const {
    if (!basis.valid || basis.col_status.size() != size_t(numCols()) ||
        basis.row_status.size() != size_t(numRows()))
      return false;
    for (int j = 0; j < numCols(); ++j)
      if (basis.col_status[j] != colStatus(j)) return false;
    for (int i = 0; i < numRows(); ++i)
      if (basis.row_status[i] != rowStatus(i)) return false;
    return true;
  }
  // The status hash, cached while the engine's statusMark stays (a
  // pending engine's is not cached).
  uint64_t basisHash() const {
    if (hashKnown_ && hashMark_ == engine_->statusMark()) return hash_;
    LpStatusHash h;
    for (int j = 0; j < numCols(); ++j) h.add(colStatus(j));
    for (int i = 0; i < numRows(); ++i) h.add(rowStatus(i));
    const uint64_t hash = h.value;
    if (engine_->kind() != beers::lp::Engine::kPending) {
      hash_ = hash;
      hashMark_ = engine_->statusMark();
      hashKnown_ = true;
    }
    return hash;
  }
  // The edit-log epoch whose start the engine's bounds match (the route's edit
  // log; 0: none), valid while the engine's boundsMark stays; a pending engine
  // has none.  setLogEpoch after a solve, or on a derived state (the
  // source's logEpoch read before the derivation detaches the source).
  uint64_t logEpoch() const {
    return engine_->kind() != beers::lp::Engine::kPending &&
                   logMark_ == engine_->boundsMark()
               ? logEpoch_
               : 0;
  }
  void setLogEpoch(uint64_t epoch) {
    logEpoch_ = epoch;
    logMark_ = engine_->boundsMark();
  }
  // The route's cost epoch whose costs this state holds (the route counts
  // the cost edits on its workspace; 0: the loaded model's costs).  Set
  // after every solve, and on a derived state from its source: a state's
  // costs change only by a solve.
  uint64_t costEpoch() const { return costEpoch_; }
  void setCostEpoch(uint64_t epoch) { costEpoch_ = epoch; }
  LpBasisStatus colStatus(int j) const { return statusOf(j); }
  LpBasisStatus rowStatus(int i) const { return statusOf(numCols() + i); }
  // colStatus / rowStatus == kBasic, without the dual sign a fixed
  // variable's status needs
  bool colIsBasic(int j) const { return isBasic(j); }
  bool rowIsBasic(int i) const { return isBasic(numCols() + i); }
  const LpIndex* header() const {
    const beers::lp::DualState* s = engine_->state();
    return s ? reinterpret_cast<const LpIndex*>(s->head.data()) : nullptr;
  }
  int numCols() const { return engine_->numCol(); }
  int numRows() const { return engine_->numRow(); }
  bool factorsUsable() const { return engine_->hasState(); }
  bool inverseRow(int i, double* out) const { return query(0, i, out); }
  bool tableauRow(int i, double* out,
                  const double* /*inverse*/ = nullptr) const {
    return query(1, i, out);
  }
  bool tableauColumn(int j, double* out) const { return query(2, j, out); }
  const std::vector<double>& colValues() const { return engine_->colValues(); }
  const std::vector<double>& rowValues() const { return engine_->rowValues(); }
  const std::vector<double>& colDuals() const { return engine_->colDuals(); }
  const std::vector<double>& rowDuals() const { return engine_->rowDuals(); }
  std::vector<double>& mutableColValues() {
    return engine_->mutableColValues();
  }
  std::vector<double>& mutableColDuals() { return engine_->mutableColDuals(); }
  double objective() const { return engine_->objective(); }

 private:
  // Whether statusOf(v) is kBasic.
  bool isBasic(int v) const {
    if (engine_->kind() == beers::lp::Engine::kPending) {
      const LpBasis& b = engine_->pendingBasis();
      const int n = numCols();
      if (v < n)
        return size_t(v) < b.col_status.size() &&
               b.col_status[v] == LpBasisStatus::kBasic;
      return size_t(v - n) >= b.row_status.size() ||
             b.row_status[v - n] == LpBasisStatus::kBasic;
    }
    return engine_->state()->status[size_t(v)] == beers::lp::kVarBasic;
  }
  // Native status of variable v (v >= numCols(): row v - numCols()).
  LpBasisStatus statusOf(int v) const {
    const int n = numCols();
    if (engine_->kind() == beers::lp::Engine::kPending) {
      const LpBasis& b = engine_->pendingBasis();
      if (v < n)
        return size_t(v) < b.col_status.size() ? b.col_status[v]
                                               : LpBasisStatus::kLower;
      return size_t(v - n) < b.row_status.size() ? b.row_status[v - n]
                                                 : LpBasisStatus::kBasic;
    }
    const beers::lp::DualState& s = *engine_->state();
    switch (s.status[size_t(v)]) {
      case beers::lp::kVarBasic:
        return LpBasisStatus::kBasic;
      case beers::lp::kVarUpper:
        return LpBasisStatus::kUpper;
      case beers::lp::kVarFree:
        return LpBasisStatus::kZero;
      case beers::lp::kVarFixed:
        // The standard convention: dual >= 0 -> kLower, with the row
        // dual reported negated for rows.
        if (v < n)
          return engine_->colDual(v) >= 0 ? LpBasisStatus::kLower
                                          : LpBasisStatus::kUpper;
        return engine_->rowDual(v - n) <= 0 ? LpBasisStatus::kLower
                                            : LpBasisStatus::kUpper;
      default:
        return LpBasisStatus::kLower;
    }
  }
  void fillBasis(LpBasis& basis, BeersLpSource payload_kind) const {
    basis.clear();
    const int n = numCols(), m = numRows();
    basis.col_status.resize(size_t(n));
    basis.row_status.resize(size_t(m));
    if (engine_->kind() == beers::lp::Engine::kPending) {
      for (int j = 0; j < n; ++j) basis.col_status[j] = statusOf(j);
      for (int i = 0; i < m; ++i) basis.row_status[i] = statusOf(n + i);
    } else {
      // statusOf with the state and dimensions read once (the
      // per-index form was ~4 ns per variable on 3400-variable LPs).
      // A table for the non-fixed statuses (the switch's branches
      // mispredicted on mixed statuses), the dual sign for fixed ones.
      static const struct StatusTable {
        LpBasisStatus t[256];
        StatusTable() {
          for (int k = 0; k < 256; ++k) t[k] = LpBasisStatus::kLower;
          t[beers::lp::kVarBasic] = LpBasisStatus::kBasic;
          t[beers::lp::kVarUpper] = LpBasisStatus::kUpper;
          t[beers::lp::kVarFree] = LpBasisStatus::kZero;
        }
      } table;
      // An owed dual export (lp::Engine::deferDualExport) is filled
      // here: a recorded state is detached later, which would fill it
      // anyway, and the fixed signs below then come from it.
      if (engine_->dualExportOwed()) engine_->colDuals();
      const uint8_t* const st = engine_->state()->status.data();
      // a fixed variable's sign from the fresh plain dual export
      // when there is one (bitwise the value colDual / rowDual recompute;
      // the column's is an O(column) reduced cost per fixed column).
      const double* const cd = engine_->plainColDuals();
      const double* const rd = engine_->plainRowDuals();
      auto map = [&](int v) -> LpBasisStatus {
        const uint8_t k = st[size_t(v)];
        if (k != beers::lp::kVarFixed) return table.t[k];
        if (v < n)
          return (cd ? cd[v] : engine_->colDual(v)) >= 0
                     ? LpBasisStatus::kLower
                     : LpBasisStatus::kUpper;
        return (rd ? rd[v - n] : engine_->rowDual(v - n)) <= 0
                   ? LpBasisStatus::kLower
                   : LpBasisStatus::kUpper;
      };
      LpBasisStatus* const cs = basis.col_status.data();
      LpBasisStatus* const rs = basis.row_status.data();
      for (int j = 0; j < n; ++j) cs[j] = map(j);
      for (int i = 0; i < m; ++i) rs[i] = map(n + i);
    }
    basis.valid = true;
    basis.exact = engine_->kind() == beers::lp::Engine::kPending
                      ? engine_->pendingBasis().exact
                      : engine_->hasState();
    // Checkpoint tag: {serial, generation}, in the payload tags under the
    // routes' payload kind.  tags[0] <= -2 never matches a standard
    // LP's own payload tag, so a solver object that is handed the
    // basis ignores it (and keeps it in its basis, through which the tree's
    // stored bases bring it back).
    basis.payload_source = payload_kind;
    basis.payload_tags[0] = -2 - static_cast<int64_t>(engine_->serial());
    basis.payload_tags[1] = static_cast<int64_t>(engine_->generation());
  }
  // kind 0 inverse row, 1 tableau row, 2 tableau column.
  bool query(int kind, int index, double* out) const {
    if (!engine_->hasState() || !engine_->claim()) return false;
    beers::lp::DualSimplex& ds = engine_->workspace()->ds;
    const int n = numCols(), m = numRows();
    bool ok = kind == 0   ? ds.basisInverseRow(index, out)
              : kind == 1 ? ds.basisTableauRow(index, out)
                          : ds.basisTableauColumn(index, out);
    if (!ok) return false;
    const std::vector<int32_t>& head = ds.basicHeader();
    if (kind < 2) {
      if (head[size_t(index)] >= n) {
        const int len = kind == 0 ? m : n;
        for (int k = 0; k < len; ++k) out[k] = -out[k];
      }
    } else {
      for (int r = 0; r < m; ++r)
        if (head[size_t(r)] >= n) out[r] = -out[r];
    }
    return true;
  }
  std::unique_ptr<beers::lp::Engine> engine_;
  // basisHash's cache and logEpoch (the engine's marks they were taken at).
  mutable uint64_t hash_ = 0;
  mutable uint32_t hashMark_ = 0;
  mutable bool hashKnown_ = false;
  uint32_t logMark_ = 0;
  uint64_t logEpoch_ = 0;
  uint64_t costEpoch_ = 0;
};
#endif
