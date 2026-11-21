// Available under the MIT License; see LICENSE.
#include "beers/lp/Engine.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>

#include "beers/lp/Bits.h"
#include "beers/lp/Timers.h"

namespace beers { namespace lp {

namespace {
double since(std::chrono::steady_clock::time_point t0) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}
}  // namespace

void EditHistory::reset(uint64_t epoch) {
  for (uint64_t e = first_; e < next_; ++e) {
    Epoch& x = ring_[size_t(e % kMaxEpochs)];
    x.cols.clear();
    x.rows.clear();
  }
  first_ = next_ = epoch;
  entries_ = 0;
}

void EditHistory::push(uint64_t epoch, const std::vector<LpIndex>& cols, const std::vector<LpIndex>& rows,
                          bool overflow, size_t cap) {
  if (overflow || epoch != next_) {
    reset(epoch + 1);
    return;
  }
  if (ring_.size() != kMaxEpochs) ring_.resize(kMaxEpochs);
  if (next_ - first_ == kMaxEpochs) {
    Epoch& old = ring_[size_t(first_ % kMaxEpochs)];
    entries_ -= old.cols.size() + old.rows.size();
    old.cols.clear();
    old.rows.clear();
    ++first_;
  }
  Epoch& x = ring_[size_t(epoch % kMaxEpochs)];
  x.epoch = epoch;
  x.cols.assign(cols.begin(), cols.end());
  x.rows.assign(rows.begin(), rows.end());
  entries_ += cols.size() + rows.size();
  next_ = epoch + 1;
  while (entries_ > cap && first_ < next_) {
    Epoch& old = ring_[size_t(first_ % kMaxEpochs)];
    entries_ -= old.cols.size() + old.rows.size();
    old.cols.clear();
    old.rows.clear();
    ++first_;
  }
}

bool EditHistory::collect(uint64_t since, uint64_t current, const std::vector<LpIndex>& curCols,
                             const std::vector<LpIndex>& curRows, int numCol, int numRow, size_t cap,
                             std::vector<LpIndex>& cols, std::vector<LpIndex>& rows) {
  cols.clear();
  rows.clear();
  // Covered: every epoch in [since, current) is recorded.
  if (current != next_ || since < first_ || since > current) {
    ++declines;
    return false;
  }
  if (markCol_.size() != size_t(numCol)) markCol_.assign(size_t(numCol), 0);
  if (markRow_.size() != size_t(numRow)) markRow_.assign(size_t(numRow), 0);
  bool ok = true;
  auto add = [&](const std::vector<LpIndex>& c, const std::vector<LpIndex>& r) {
    for (LpIndex j : c)
      if (unsigned(j) < unsigned(numCol) && !markCol_[size_t(j)]) {
        markCol_[size_t(j)] = 1;
        cols.push_back(j);
      }
    for (LpIndex i : r)
      if (unsigned(i) < unsigned(numRow) && !markRow_[size_t(i)]) {
        markRow_[size_t(i)] = 1;
        rows.push_back(i);
      }
    if (cols.size() + rows.size() > cap) ok = false;
  };
  for (uint64_t e = since; ok && e < current; ++e) {
    const Epoch& x = ring_[size_t(e % kMaxEpochs)];
    add(x.cols, x.rows);
  }
  if (ok) add(curCols, curRows);
  for (LpIndex j : cols) markCol_[size_t(j)] = 0;
  for (LpIndex i : rows) markRow_[size_t(i)] = 0;
  if (!ok) {
    cols.clear();
    rows.clear();
    ++declines;
    return false;
  }
  std::sort(cols.begin(), cols.end());
  std::sort(rows.begin(), rows.end());
  ++replays;
  return true;
}

Engine::Engine(std::shared_ptr<Workspace> ws, const LpBasis& basis)
    : ws_(std::move(ws)), kind_(kPending), pending_(basis) {
  serial_ = ++ws_->nextSerial;
}

Engine::Engine(std::shared_ptr<Workspace> ws, Engine& source) : ws_(std::move(ws)) {
  serial_ = source.serial_;
  lastStatus_ = source.lastStatus_;
  objective_ = source.objective_;
  objectiveIsBound_ = source.objectiveIsBound_;
  primalInf_ = source.primalInf_;
  dualInf_ = source.dualInf_;
  if (source.kind_ == kPending) {
    kind_ = kPending;
    pending_ = source.pending_;
    return;
  }
  if (ws_->owner == &source) {
    if (source.kind_ == kLive) {
      // The workspace state stays as it is: this engine's state is the
      // source's, whose base (if any) carries over.
      base_ = source.base_;
      baseExact_ = source.baseExact_;
      source.detach();
      if (!base_) {
        // source copied itself: its checkpoint is this state exactly.
        base_ = source.cp_;
        baseExact_ = true;
      }
    } else {
      // A snapshot that owns the workspace (activated earlier, unsolved
      // since): the workspace holds its checkpoint exactly.
      base_ = source.cp_;
      baseExact_ = true;
    }
  } else if (!source.claim()) {
    // The checkpoint no longer installs: fall back to a cold start from
    // its statuses.
    kind_ = kPending;
    // Statuses on the live rows (the checkpoint may hold another row set).
    ws_->ds.checkpointBasis(*source.cp_, pending_);
    return;
  } else {
    // Activated from source's checkpoint: exactly its state.
    base_ = source.cp_;
    baseExact_ = true;
  }
  // The workspace holds source's state now; take it over.
  kind_ = kLive;
  ws_->owner = this;
  hasRay_ = source.hasRay_;
  rayIndex_ = source.rayIndex_;
  rayValue_ = source.rayValue_;
}

Engine::~Engine() {
  if (ws_ && ws_->owner == this) ws_->owner = nullptr;
  if (ws_)
    for (std::vector<double>* v : {&colValue_, &rowValue_, &colDual_, &rowDual_}) returnBuffer(*v);
  base_.reset();
  if (ws_ && cp_ && cp_.use_count() == 1 && ws_->pool.size() < Workspace::kCheckpointPool) {
    // The next checkpoint() sets a new mark; a pooled one would pin
    // its epoch until then.
    cp_->mark = FactorMark{};
    ws_->pool.push_back(std::move(*cp_));
  }
}

bool Engine::releaseForStart() {
  if (kind_ != kSnapshot || !cp_ || !cp_->mark.epoch) return false;
  cp_->mark = FactorMark{};
  invalidateExports();
  for (std::vector<double>* v : {&colValue_, &rowValue_, &colDual_, &rowDual_}) {
    if (!v->capacity()) continue;
    returnBuffer(*v);
    std::vector<double>().swap(*v);  // a moved-from vector need not be empty
  }
  return true;
}

const DualState* Engine::state() const {
  switch (kind_) {
    case kLive:
      return &ws_->ds.state();
    case kSnapshot:
      return &cp_->state;
    default:
      return nullptr;
  }
}

const DualState* Engine::fullState() const {
  if (kind_ != kSnapshot) return state();
  if (ws_->exportStamp != cp_->stamp) {
    ws_->ds.expandCheckpoint(*cp_, ws_->exportState);
    ws_->exportStamp = cp_->stamp;
  }
  return &ws_->exportState;
}

std::shared_ptr<Checkpoint> Engine::newCheckpoint() {
  if (ws_->pool.empty()) return std::make_shared<Checkpoint>();
  std::shared_ptr<Checkpoint> cp = std::make_shared<Checkpoint>(std::move(ws_->pool.back()));
  ws_->pool.pop_back();
  return cp;
}

void Engine::detach() {
  if (kind_ != kLive) return;
  // An owed dual export is filled from the live state first.
  if (dualExportOwed()) colDuals();
  if (base_ && base_->generation == ws_->ds.generation()) {
    // Share the base instead of copying (see "Shared checkpoints").
    cp_ = std::move(base_);
    kind_ = kSnapshot;
    if (!baseExact_) ++boundsMark_;
    baseExact_ = false;
    ++ws_->sharedSnapshots;
    ws_->sharedBytes += cp_->bytes();
    return;
  }
  base_.reset();
  const auto t0 = std::chrono::steady_clock::now();
  cp_ = newCheckpoint();
  ws_->ds.checkpoint(*cp_);
  kind_ = kSnapshot;
  ++ws_->snapshots;
  ws_->snapshotBytes += cp_->bytes();
  ws_->snapshotSeconds += since(t0);
}

void Engine::evictOwner() {
  Engine* owner = ws_->owner;
  if (owner && owner != this && owner->kind_ == kLive) owner->detach();
  ws_->owner = nullptr;
}

bool Engine::claim() {
  if (ws_->owner == this) return true;
  if (kind_ == kPending) {
    evictOwner();
    ws_->owner = this;
    return true;
  }
  if (kind_ != kSnapshot) return false;
  evictOwner();
  const auto t0 = std::chrono::steady_clock::now();
  const bool ok = ws_->ds.activate(*cp_);
  ws_->activationSeconds += since(t0);
  ++ws_->activations;
  if (!ok) {
    ++ws_->activationFailures;
    return false;
  }
  ws_->owner = this;
  return true;
}

bool Workspace::exportFits(size_t capacity) const {
  return capacity == size_t(ds.numCol()) || capacity == size_t(ds.numRow());
}

void Engine::returnBuffer(std::vector<double>& v) const {
  if (!v.capacity() || !ws_->exportFits(v.capacity())) return;
  std::vector<std::vector<double>>& pool = ws_->exportPool;
  if (pool.size() < Workspace::kExportPool) {
    pool.push_back(std::move(v));
    return;
  }
  // A full pool gives up a buffer of an earlier row set for this one (the
  // caller frees what v holds afterwards).
  for (std::vector<double>& b : pool)
    if (!ws_->exportFits(b.capacity())) {
      b.swap(v);
      return;
    }
}

void Engine::reuseBuffer(std::vector<double>& v, size_t size) const {
  if (v.capacity() || !size) return;
  std::vector<std::vector<double>>& pool = ws_->exportPool;
  for (size_t k = pool.size(); k > 0; --k)
    if (pool[k - 1].capacity() == size) {
      v.swap(pool[k - 1]);
      if (k < pool.size()) pool[k - 1].swap(pool.back());
      pool.pop_back();
      return;
    }
  // Miss: buffers no export of the live row set can take go now.
  pool.erase(std::remove_if(pool.begin(), pool.end(),
                            [this](const std::vector<double>& b) { return !ws_->exportFits(b.capacity()); }),
             pool.end());
}

Result Engine::solve(const Edits& edits, const Request& request) {
  Result res;
  hasRay_ = false;
  if (kind_ == kSnapshot) {
    // Callers derive a live engine first; serve it anyway.
    if (!claim()) {
      res.status = Status::kUnreliable;
      res.reason = Decline::kNoFactor;
      return res;
    }
    kind_ = kLive;
    base_ = std::move(cp_);
    baseExact_ = true;
  }
  if (kind_ == kPending) {
    claim();  // a pending engine always takes the workspace
    Edits full;
    full.full = true;
    full.colLower = edits.colLower;
    full.colUpper = edits.colUpper;
    full.rowLower = edits.rowLower;
    full.rowUpper = edits.rowUpper;
    full.costs = edits.costs;  // Costs ride along (set raw)
    full.colCost = edits.colCost;
    res = ws_->ds.solveFromBasis(pending_, request, WeightMode::kExactIfSmall, &full);
    kind_ = kLive;
    pending_.clear();
    base_.reset();
  } else {
    // A live engine owns the workspace (another engine taking it turns
    // this one into a snapshot first); were that broken, the solve below
    // would run on another state: decline instead.
    if (ws_->owner != this && !claim()) {
      res.status = Status::kUnreliable;
      res.reason = Decline::kNoFactor;
      return res;
    }
    res = ws_->ds.solve(edits, request);
    // Only a zero-pivot Optimal keeps the state equal to the base up to
    // bounds (no pivot, refactor, shift or flip) -- and only without cost
    // edits: a checkpoint carries its costs, which the full bound
    // diff of a shared base would not re-apply.
    if (res.zeroPivot && res.status == Status::kOptimal && !edits.hasCostEdits())
      baseExact_ = false;
    else
      base_.reset();
  }
  serial_ = ++ws_->nextSerial;
  ++statusMark_;
  invalidateExports();
  lastStatus_ = res.status;
  objective_ = res.objective;
  objectiveIsBound_ = res.objectiveIsBound;
  if (ws_->ds.boundDualsExported()) {
    // Cutoff / limits: the duals of the verified bound L(y) (original
    // costs), not the basis duals of the shifted problem.
    reuseBuffer(colDual_, size_t(ws_->ds.numCol()));
    reuseBuffer(rowDual_, size_t(ws_->ds.numRow()));
    ws_->ds.getColDuals(colDual_);
    ws_->ds.getRowDuals(rowDual_);
    dualFresh_ = true;
    dualPlain_ = false;
  }
  if (res.status == Status::kInfeasible && res.hasRay) {
    // The workspace's ray entries (distinct rows, ascending) copied
    // straight, without a dense m-vector per infeasible solve.
    const std::vector<int32_t>* index = nullptr;
    const std::vector<double>* value = nullptr;
    if (ws_->ds.farkasRayEntries(index, value)) {
      rayIndex_.assign(index->begin(), index->end());
      rayValue_.resize(index->size());
      std::copy(value->begin(), value->begin() + std::ptrdiff_t(index->size()), rayValue_.begin());
      hasRay_ = true;
    }
  }
  if (res.status == Status::kOptimal)
    ws_->ds.infeasibilitiesAfter(res, primalInf_, dualInf_);
  else
    primalInf_ = dualInf_ = kLpInf;
  return res;
}

const std::vector<double>& Engine::colValues() const {
  if (!primalFresh_) {
    const DualState* s = state();
    if (s) {
      reuseBuffer(colValue_, size_t(numCol()));
      reuseBuffer(rowValue_, size_t(s->m));
      ws_->ds.exportColValues(*s, colValue_);
      ws_->ds.exportRowValues(*s, rowValue_, rowSet());
    } else {
      colValue_.assign(size_t(numCol()), 0.0);
      rowValue_.assign(size_t(numRow()), 0.0);
    }
    primalFresh_ = true;
  }
  return colValue_;
}

const std::vector<double>& Engine::rowValues() const {
  colValues();
  return rowValue_;
}

const std::vector<double>& Engine::colDuals() const {
  if (!dualFresh_) {
    const DualState* s = fullState();
    if (s) {
      reuseBuffer(colDual_, size_t(numCol()));
      reuseBuffer(rowDual_, size_t(s->m));
      ws_->ds.exportColDuals(*s, colDual_, rowSet());
      ws_->ds.exportRowDuals(*s, rowDual_, rowSet());
    } else {
      colDual_.assign(size_t(numCol()), 0.0);
      rowDual_.assign(size_t(numRow()), 0.0);
    }
    dualFresh_ = true;
    dualPlain_ = s != nullptr;
    dualOwed_ = false;
  }
  return colDual_;
}

const std::vector<double>& Engine::rowDuals() const {
  colDuals();
  return rowDual_;
}

std::vector<double>& Engine::mutableColValues() {
  colValues();
  return colValue_;
}

std::vector<double>& Engine::mutableColDuals() {
  colDuals();
  dualPlain_ = false;
  return colDual_;
}

double Engine::colDual(int j) const {
  const DualState* s = fullState();
  return s ? ws_->ds.exportColDual(*s, j, rowSet()) : 0.0;
}

double Engine::rowDual(int i) const {
  const DualState* s = fullState();
  return s ? ws_->ds.exportRowDual(*s, i, rowSet()) : 0.0;
}

bool Engine::farkasRay(LpSparseVector& ray) const {
  if (!hasRay_) return false;
  for (size_t a = 0; a < rayIndex_.size(); ++a) {
    const int32_t i = rayIndex_[a];
    if (i < 0 || i >= ray.dim) continue;
    ray.array[size_t(i)] = rayValue_[a];
    ray.index[size_t(ray.count++)] = i;
  }
  return true;
}

size_t Engine::ownBytes() const {
  size_t b =
      sizeof(*this) + 8 * (colValue_.capacity() + rowValue_.capacity() + colDual_.capacity() + rowDual_.capacity());
  b += heapBytes(rayIndex_) + heapBytes(rayValue_) + heapBytes(fixBits_);
  b += pending_.col_status.capacity() * sizeof(LpBasisStatus) + pending_.row_status.capacity() * sizeof(LpBasisStatus);
  return b;
}

void MemoryTally::clear() {
  static std::atomic<uint64_t> nextId{0};
  bytes = epochBytes = tableBytes = checkpointBytes = epochResidentBytes = 0;
  engines = checkpoints = epochs = tables = 0;
  id = ++nextId;
}

void MemoryTally::addTable(const LpData& lp) {
  if (!lp.tableId() || lp.tallyMark().exchange(id, std::memory_order_relaxed) == id) return;
  ++tables;
  const size_t b = lp.tableBytes();
  tableBytes += b;
  bytes += b;
}

void MemoryTally::addCheckpoint(const Checkpoint& cp) {
  if (!first(cp.tallyMark)) return;
  ++checkpoints;
  const size_t b = sizeof(Checkpoint) + cp.heldBytes;
  checkpointBytes += b;
  bytes += b;
  addTable(cp.lp);
  if (const FactorEpoch* e = cp.mark.epoch.get()) addEpoch(*e);
}

void MemoryTally::addEpoch(const FactorEpoch& e) {
  if (first(e.tallyMark)) {
    ++epochs;
    const size_t eb = e.bytes();
    epochBytes += eb;
    bytes += eb;
    epochResidentBytes += e.residentBytes();
  }
  addTable(e.lpv);
}

bool Engine::snapshotPart(SnapshotPart& part) const {
  if (kind_ != kSnapshot || !cp_) return false;
  part.ownBytes = ownBytes();
  part.checkpoint = cp_.get();
  part.checkpointBytes = sizeof(Checkpoint) + cp_->heldBytes;
  part.holders = cp_.use_count();
  part.epoch = cp_->mark.epoch.get();
  part.lp = &cp_->lp;
  return true;
}

void MemoryTally::addPool(const Workspace& ws) {
  for (const Checkpoint& cp : ws.pool) addCheckpoint(cp);
}

void MemoryTally::add(const Engine& engine) {
  if (!first(engine.tallyMark_)) return;
  ++engines;
  bytes += engine.ownBytes();
  if (engine.cp_) addCheckpoint(*engine.cp_);
  if (engine.base_) addCheckpoint(*engine.base_);
}

size_t Engine::entryBytes(const MemoryTally& t, size_t bytes0, size_t epochBytes0, size_t tableBytes0) {
  return (t.bytes - bytes0) - (t.epochBytes - epochBytes0) - (t.tableBytes - tableBytes0);
}

void Engine::sleepRetiredEpochs(SleepStats& stats) {
  if (cp_) stats.sleepCheckpoint(*cp_);
  if (base_) stats.sleepCheckpoint(*base_);
}

void SleepStats::sleepCheckpoint(Checkpoint& cp) {
  if (FactorEpoch* e = cp.mark.epoch.get()) sleepEpoch(*e);
}

void SleepStats::sleepEpoch(FactorEpoch& e) {
  if (!e.retired() || e.asleep()) return;
  const uint64_t c0 = readTsc();
  if (const size_t g = e.trySleep()) {
    ++sleeps;
    sleptBytes += g;
    sleepCycles += readTsc() - c0;
  }
}

void SleepStats::sleepPool(Workspace& ws) {
  for (Checkpoint& cp : ws.pool) sleepCheckpoint(cp);
}

bool Engine::wrongSignedUnfixes(const double* colLower, const double* colUpper, const double* rowLower,
                                   const double* rowUpper, int64_t& wrongUnfix) const {
  const DualSimplex& ds = ws_->ds;
  const int n = ds.numCol(), m = ds.numRow(), nm = n + m;
  const size_t words = (size_t(nm) + 63) / 64;
  const DualState* st = nullptr;
  const uint64_t* bits = nullptr;
  auto fill = [&](const double* lo, const double* up, std::vector<uint64_t>& out) {
    out.assign(words, 0);
    for (int v = 0; v < nm; ++v)
      if (lo[v] == up[v]) out[size_t(v) >> 6] |= uint64_t(1) << (v & 63);
  };
  if (kind_ == kLive) {
    st = &ds.state();
    if (st->n != n || st->m != m) return false;
    std::vector<uint64_t>& live = ws_->fixScratch;
    fill(st->lower.data(), st->upper.data(), live);
    bits = live.data();
  } else {
    if (kind_ != kSnapshot || !cp_ || cp_->generation != ds.generation() || cp_->lp.version() != ds.layoutVersion() ||
        cp_->state.n != n || cp_->state.m != m)
      return false;
    st = &cp_->state;
    if (fixBitsCp_ != cp_.get() || fixBitsStamp_ != cp_->stamp || fixBits_.size() != words) {
      // Lean: the model's bounds of the row set plus the checkpoint's
      // bound differences.
      const LpData& L = cp_->lp;
      fixBits_.assign(words, 0);
      auto set = [&](int v, bool f) {
        const uint64_t b = uint64_t(1) << (v & 63);
        if (f)
          fixBits_[size_t(v) >> 6] |= b;
        else
          fixBits_[size_t(v) >> 6] &= ~b;
      };
      for (int j = 0; j < n; ++j)
        if (L.colLower()[j] == L.colUpper()[j]) set(j, true);
      for (int i = 0; i < m; ++i)
        if (L.rowLower()[i] == L.rowUpper()[i]) set(n + i, true);
      for (size_t a = 0; a < cp_->boundIdx.size(); ++a) set(cp_->boundIdx[a], cp_->boundLower[a] == cp_->boundUpper[a]);
      fixBitsCp_ = cp_.get();
      fixBitsStamp_ = cp_->stamp;
    }
    bits = fixBits_.data();
  }
  const double lim = ds.config().phase1ShiftLimit;
  wrongUnfix = 0;
  for (size_t w = 0; w < words; ++w) {
    uint64_t u = bits[w];
    while (u) {
      const int v = int(w * 64) + lowestBit(u);
      u &= u - 1;
      const double lo = v < n ? colLower[v] : rowLower[v - n];
      const double up = v < n ? colUpper[v] : rowUpper[v - n];
      if (lo == up) continue;  // fixed in the node too
      const bool lf = lo > -kLpInfiniteBound, uf = up < kLpInfiniteBound;
      if (lf && uf) continue;  // boxed in the node: placed by its sign, no phase 1
      const double r = ds.freshReducedCostRatio(*st, v);
      if ((lf && r < -lim) || (uf && r > lim) || (!lf && !uf && std::fabs(r) > lim)) ++wrongUnfix;
    }
  }
  return true;
}

bool Engine::boundDifferences(const double* colLower, const double* colUpper, const double* rowLower,
                              const double* rowUpper, int64_t& differences) const {
  const DualSimplex& ds = ws_->ds;
  const int n = ds.numCol(), m = ds.numRow();
  if (kind_ == kLive) {
    const DualState& st = ds.state();
    if (st.n != n || st.m != m) return false;
    differences = ds.boundDifferences(st, colLower, colUpper, rowLower, rowUpper);
    return true;
  }
  if (kind_ != kSnapshot || !cp_ || cp_->generation != ds.generation() || cp_->lp.version() != ds.layoutVersion() ||
      cp_->state.n != n || cp_->state.m != m)
    return false;
  // A lean snapshot is expanded into the workspace's export buffer.
  const DualState* st = fullState();
  if (!st) return false;
  differences = ds.boundDifferences(*st, colLower, colUpper, rowLower, rowUpper);
  return true;
}

}}  // namespace beers::lp
