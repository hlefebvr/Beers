// Private to BeersLpBackend: the store of node-engine start states
// (see BeersLpStartStore.h).  MIT License.
#include "beers/lp_iface/BeersLpStartStore.h"

#include <algorithm>
#include <cassert>
#include <chrono>

size_t BeersLpStartStore::keptBudget(int64_t triggers, bool evicted) {
  const size_t cap = evicted ? kKeptBytes : kKeptClosedBytes;
  size_t budget = kKeptFloorBytes;
  for (int64_t t = triggers; t > 0 && budget < cap; t >>= 1) budget *= 2;
  return std::min(budget, cap);
}

void BeersLpStartStore::insert() {
  uint8_t tier = 0;
  {
    beers::lp::Engine* engine = live_->engine();
    if (engine->generation() != cache_generation_) {
      tier = 2;
      cache_generation_ = engine->generation();
    }
  }
  if (plunge_next_ && tier == 0) tier = 3;
  plunge_next_ = false;
  cache_.push_back(Entry{live_, tier, 0, records_++});
  trim();
}

void BeersLpStartStore::hit(size_t i) {
  Entry entry = cache_[i];
  ++entry.hits;
  cache_.erase(cache_.begin() + i);
  if (entry.tier == 0 && entry.hits >= 2) {
    // Promotion; an over-full frequent tier demotes its least recent entry
    // (it keeps its LRU position; the count is unchanged, so no eviction).
    entry.tier = 1;
    size_t frequent = 0, oldest = cache_.size();
    for (size_t k = 0; k < cache_.size(); ++k)
      if (cache_[k].tier == 1) {
        if (!frequent++) oldest = k;
      }
    if (frequent >= kFrequent) cache_[oldest].tier = 0;
  }
  cache_.push_back(entry);
}

void BeersLpStartStore::remember() {
  if (!live_ || !live_->factorsUsable()) return;
  // Keyed by serial (the basis tag); the status hash is computed only
  // when a setBasis without a matching tag needs it.  No copy here: a
  // live engine is copied only when the workspace is next overwritten.
  // An engine held by the live slot alone is in no entry (each entry holds
  // a reference); otherwise its entry (entries are distinct) is searched
  // from the most recent end, where a restored or recorded one sits.
  if (live_.use_count() > 1)
    for (size_t i = cache_.size(); i > 0; --i)
      if (cache_[i - 1].state == live_) {
        if (i < cache_.size()) {
          const auto entry = cache_[i - 1];
          cache_.erase(cache_.begin() + (i - 1));
          cache_.push_back(entry);
        }
        return;
      }
  insert();
}

bool BeersLpStartStore::restoreBySerial(uint64_t serial, State& out) {
  for (size_t i = cache_.size(); i > 0; --i) {
    if (cache_[i - 1].state->engine()->serial() == serial) {
      out = cache_[i - 1].state;
      plunge_next_ = records_ - cache_[i - 1].record > kFar;
      hit(i - 1);
      return true;
    }
  }
  return false;
}

bool BeersLpStartStore::restoreByBasis(uint64_t hash, const LpBasis& basis,
                                   State& out) {
  for (size_t i = cache_.size(); i > 0; --i) {
    const auto& state = cache_[i - 1].state;
    if (state->basisHash() == hash && state->sameBasis(basis)) {
      out = state;
      plunge_next_ = records_ - cache_[i - 1].record > kFar;
      hit(i - 1);
      return true;
    }
  }
  return false;
}

void BeersLpStartStore::switchTo(const State& state) {
  plunge_next_ = true;
  for (size_t i = cache_.size(); i > 0; --i)
    if (cache_[i - 1].state == state) {
      plunge_next_ = records_ - cache_[i - 1].record > kFar;
      hit(i - 1);
      break;
    }
}

BeersLpStartStore::State BeersLpStartStore::takeParent(uint64_t& serial) {
  serial = parent_serial_;
  parent_serial_ = 0;
  State parentState;
  if (serial) {
    // The node is taken up now: the state ends here if no other node
    // names it (its holders are gone), whether or not it is used.
    auto kept = kept_.find(serial);
    if (kept != kept_.end()) {
      // Handed out: its group is no longer reached by the store alone.
      unsealGroup(Member(serial, &kept->second));
      parentState = kept->second.state;
      if (keptDead(kept->second, nullptr)) eraseKept(kept);
    }
    for (size_t i = cache_.size(); !parentState && i > 0; --i)
      if (cache_[i - 1].serial() == serial) parentState = cache_[i - 1].state;
    if (parentState) ++stats_.parent_held;
  }
  return parentState;
}

void BeersLpStartStore::clearKept() {
  kept_.clear();
  groups_.clear();
  sealedLean_ = sealedHeavy_ = SealedSums{};
  sealedEpochs_.clear();
  sealedTables_.clear();
  unsealed_.clear();
  kept_order_.clear();
  kept_release_stamp_ = 0;
  parent_serial_ = 0;
}

bool BeersLpStartStore::keptDead(const Kept& k, const void* going) const {
  for (const auto& h : k.holders) {
    if (h.expired()) continue;
    if (!going) return false;
    // The holder of the last copy, the one about to go, is held twice
    // here: by that copy and by `held`.
    const std::shared_ptr<void> held = h.lock();
    if (held && !(held.get() == going && held.use_count() == 2)) return false;
  }
  return true;
}

void BeersLpStartStore::keep(uint64_t serial, LpStartTag& tag) {
  // The tag's copies hold the keep alive.
  if (!tag.holder) tag.holder = std::make_shared<int>(0);
  auto it = kept_.find(serial);
  if (it != kept_.end()) {
    it->second.holders.push_back(tag.holder);
    return;
  }
  // The state is the latest record (the search keeps a node's state when it
  // branches) or still in the cache.
  State state;
  if (live_ && live_->engine()->serial() == serial) state = live_;
  for (size_t i = cache_.size(); !state && i > 0; --i)
    if (cache_[i - 1].serial() == serial) state = cache_[i - 1].state;
  if (!state) return;
  Kept kept{state, ++kept_stamp_, {}, Seal{}};
  kept.holders.push_back(tag.holder);
  kept_.emplace(serial, std::move(kept));
  kept_order_.emplace_back(serial, kept_stamp_);
  unsealed_.emplace_back(serial, kept_stamp_);
  ++keeps_;
  trimKept();
  if (kept_order_.size() > 2 * kept_.size() + 64) {
    // Drop the order records of released entries.
    std::deque<std::pair<uint64_t, uint64_t>> live;
    for (const auto& rec : kept_order_) {
      auto k = kept_.find(rec.first);
      if (k != kept_.end() && k->second.stamp == rec.second)
        live.push_back(rec);
    }
    kept_order_.swap(live);
  }
  stats_.kept_peak = std::max<int64_t>(stats_.kept_peak, int64_t(kept_.size()));
}

void BeersLpStartStore::release(uint64_t serial, const void* going) {
  auto it = kept_.find(serial);
  if (it != kept_.end() && keptDead(it->second, going)) eraseKept(it);
}

void BeersLpStartStore::prefer(uint64_t serial) {
  if (parent_serial_) release(parent_serial_, nullptr);
  parent_serial_ = serial;
}

bool BeersLpStartStore::evictOldestKept() {
  while (!kept_order_.empty()) {
    const auto front = kept_order_.front();
    kept_order_.pop_front();
    auto victim = kept_.find(front.first);
    if (victim == kept_.end() || victim->second.stamp != front.second) continue;
    if (front.first == parent_serial_) {  // named for the next solve
      kept_order_.push_back(front);
      if (kept_order_.size() == 1) return false;
      continue;
    }
    if (keptDead(victim->second, nullptr)) {
      ++stats_.kept_dead;
    } else if (++stats_.kept_evicted == 1) {
      refreshKeptBudget();  // the first live eviction opens the cap
    }
    eraseKept(victim);
    return true;
  }
  return false;
}

size_t BeersLpStartStore::releaseKept() {
  // Every kept state no cache entry, live slot or saved state shares, except
  // the one named for the next solve.  The records below the stamp cursor
  // were released or are gone; the cursor stops at the first record still
  // holding something.
  size_t released = 0;
  bool advance = true;
  for (const auto& rec : kept_order_) {
    if (rec.second < kept_release_stamp_) continue;
    auto k = kept_.find(rec.first);
    bool done = k == kept_.end() || k->second.stamp != rec.second;
    if (!done && rec.first != parent_serial_ &&
        k->second.state.use_count() == 1) {
      beers::lp::Engine* e = k->second.state->engine();
      // Releasing changes the group's checkpoint: walk it again.
      if (k->second.seal.cp && !e->releasedForStart())
        unsealGroup(Member(rec.first, &k->second));
      if (e->releaseForStart()) ++released;
      done = e->releasedForStart();
    }
    if (advance && done)
      kept_release_stamp_ = rec.second + 1;
    else
      advance = false;
  }
  stats_.kept_released += int64_t(released);
  return released;
}

void BeersLpStartStore::sweepKept() {
  for (auto k = kept_.begin(); k != kept_.end();) {
    if (k->first != parent_serial_ && keptDead(k->second, nullptr)) {
      ++stats_.kept_dead;
      k = eraseKept(k);
    } else {
      ++k;
    }
  }
}

void BeersLpStartStore::trimKept() {
  // The count bound (every keep): no more states than the byte budget holds
  // released (lp::Engine::startBytes, not a full checkpoint with full export
  // buffers); then the periodic honest check.
  // The cap is read again after each eviction: the first live one opens it.
  const auto cap = [this] {
    return std::max<size_t>(1,
                            kept_budget_ / beers::lp::Engine::startBytes(*ws_));
  };
  while (kept_.size() > cap() && evictOldestKept()) {
  }
  memCheck(false);
}

void BeersLpStartStore::recount(size_t& cache_bytes, size_t& kept_bytes,
                            size_t& largest) {
  const auto t0 = std::chrono::steady_clock::now();
  ++stats_.mem_recounts;
  // The retired epochs the counted states pin go to sleep, each state's
  // just before the tally counts it (bitwise: the tally counts the awake
  // bytes either way, and an epoch's resident bytes are read when it is
  // first counted, after its sleep, as when all sleeps ran first).
  beers::lp::SleepStats sleep;
  beers::lp::MemoryTally& t = tally_;
  t.clear();
  // The cache bound scales with the largest entry: its own arrays and
  // checkpoint as the tally counts them (the factor epochs and LP tables an
  // entry shares with others are left out of the per-entry figure).
  largest = 0;
  for (const auto& item : cache_) {
    beers::lp::Engine& e = *item.state->engine();
    e.sleepRetiredEpochs(sleep);
    const size_t b0 = t.bytes, e0 = t.epochBytes, l0 = t.tableBytes;
    t.add(e);
    largest = std::max(largest, beers::lp::Engine::entryBytes(t, b0, e0, l0));
  }
  cache_bytes = t.bytes;
  const size_t cache_resident = t.resident();
  // The kept states beyond the cache: the unsealed ones walked, the sealed
  // groups from their sums, lean (released) states first.  Every figure
  // but the lean bytes is a property of the set of objects counted, not of
  // the order; the lean bytes are when no object outside the cache is
  // reached by a lean and a heavy state, which the order rule below checks.
  walkLean_.clear();
  walkHeavy_.clear();
  {
    size_t w = 0;
    for (const auto& rec : unsealed_) {
      auto k = kept_.find(rec.first);
      if (k == kept_.end() || k->second.stamp != rec.second ||
          k->second.seal.cp)
        continue;
      unsealed_[w++] = rec;
      (k->second.state->engine()->releasedForStart() ? walkLean_ : walkHeavy_)
          .emplace_back(rec.first, &k->second);
    }
    unsealed_.resize(w);
  }
  const size_t walked = unsealed_.size();
  size_t lean_bytes = 0;
  for (const auto& rec : walkLean_) {
    beers::lp::Engine& e = *rec.second->state->engine();
    e.sleepRetiredEpochs(sleep);
    const size_t before = t.bytes;
    t.add(e);
    lean_bytes += t.bytes - before;
  }
  {
    const size_t before = t.bytes;
    t.addUnique(sealedLean_.entries, sealedLean_.groups, sealedLean_.ownBytes,
                sealedLean_.checkpointBytes);
    for (const auto& tb : sealedTables_)
      if (tb.second.lean) t.addTable(tb.second.lp);
    lean_bytes += t.bytes - before;
  }
  for (const auto& rec : walkHeavy_) {
    beers::lp::Engine& e = *rec.second->state->engine();
    e.sleepRetiredEpochs(sleep);
    t.add(e);
  }
  t.addUnique(sealedHeavy_.entries, sealedHeavy_.groups,
              sealedHeavy_.ownBytes, sealedHeavy_.checkpointBytes);
  for (const auto& ep : sealedEpochs_) {
    sleep.sleepEpoch(*ep.first);
    t.addEpoch(*ep.first);
  }
  for (const auto& tb : sealedTables_)
    if (tb.second.heavy) t.addTable(tb.second.lp);
  kept_bytes = t.bytes - cache_bytes;  // what the kept states add
  kept_lean_bytes_ = lean_bytes;
  kept_lean_count_ = walkLean_.size() + size_t(sealedLean_.entries);
  kept_heavy_count_ = walkHeavy_.size() + size_t(sealedHeavy_.entries);
  for (const State* st : {&live_, &saved_})
    if (*st) {
      (*st)->engine()->sleepRetiredEpochs(sleep);
      t.add(*(*st)->engine());
    }
  if (ws_) {
    sleep.sleepPool(*ws_);
    t.addPool(*ws_);
  }
  // Order rule: the lean bytes are read only under kept pressure.  Counted
  // lean first they are the most any order gives; when the heavy-first
  // count agrees every order agrees, the map order (the walk's) included;
  // otherwise a walk in map order decides.
  if (kept_bytes > kept_budget_ && kept_lean_count_ &&
      leanBytesHeavyFirst() != kept_lean_bytes_) {
    Walk w;
    walkAll(w);
    ++stats_.tally_walks;
    kept_lean_bytes_ = w.leanBytes;
  }
  Figures& f = last_;
  f = Figures{cache_bytes, kept_bytes, t.bytes, t.resident(), t.epochs,
              t.tables};
  if (stats_.mem_recounts % kVerifyEvery == 0) {
    verifyTally();
    cache_bytes = f.cacheBytes;
    kept_bytes = f.keptBytes;
  }
  sealWalked(walked);
  stats_.tally_sealed_peak =
      std::max(stats_.tally_sealed_peak,
               sealedLean_.entries + sealedHeavy_.entries);
  const size_t retained = f.bytes, resident = f.resident;
  const int64_t epochs = f.epochs, tables = f.tables;
  Stats& s = stats_;
  s.retained_bytes = retained;
  s.resident_peak = std::max(s.resident_peak, resident);
  s.epoch_sleeps += sleep.sleeps;
  s.sleep_released_mb += double(sleep.sleptBytes) / 1048576.0;
  s.sleep_gcycles += double(sleep.sleepCycles) / 1e9;
  s.cache_resident_peak = std::max(s.cache_resident_peak, cache_resident);
  if (retained >= s.retained_peak) {
    s.retained_peak = retained;
    s.retained_epochs = epochs;
    s.retained_tables = tables;
  }
  retained_published_.store(retained, std::memory_order_relaxed);
  s.mem_seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
          .count();
}

bool BeersLpStartStore::verifyTally() {
  Walk w;
  walkAll(w);
  ++stats_.tally_walks;
  Figures& f = last_;
  const bool pressure = f.keptBytes > kept_budget_;
  if (w.cacheBytes == f.cacheBytes && w.keptBytes == f.keptBytes &&
      w.bytes == f.bytes && w.resident == f.resident && w.epochs == f.epochs &&
      w.tables == f.tables && w.leanCount == kept_lean_count_ &&
      w.heavyCount == kept_heavy_count_ &&
      (!pressure || w.leanBytes == kept_lean_bytes_))
    return true;
  ++stats_.tally_verify_mismatch;
  assert(!"BeersLpStartStore: incremental tally differs from the walk");
  f = Figures{w.cacheBytes, w.keptBytes, w.bytes, w.resident, w.epochs,
              w.tables};
  kept_lean_bytes_ = w.leanBytes;
  kept_lean_count_ = w.leanCount;
  kept_heavy_count_ = w.heavyCount;
  unsealAll();
  return false;
}

bool BeersLpStartStore::checkTally() {
  size_t cache_bytes = 0, kept_bytes = 0, largest = 0;
  recount(cache_bytes, kept_bytes, largest);
  return verifyTally();
}

size_t BeersLpStartStore::leanBytesHeavyFirst() {
  beers::lp::MemoryTally t;
  t.clear();
  for (const auto& item : cache_) t.add(*item.state->engine());
  for (const auto& rec : walkHeavy_) t.add(*rec.second->state->engine());
  for (const auto& ep : sealedEpochs_) t.addEpoch(*ep.first);
  for (const auto& tb : sealedTables_)
    if (tb.second.heavy) t.addTable(tb.second.lp);
  const size_t before = t.bytes;
  for (const auto& rec : walkLean_) t.add(*rec.second->state->engine());
  t.addUnique(sealedLean_.entries, sealedLean_.groups, sealedLean_.ownBytes,
              sealedLean_.checkpointBytes);
  for (const auto& tb : sealedTables_)
    if (tb.second.lean) t.addTable(tb.second.lp);
  return t.bytes - before;
}

void BeersLpStartStore::walkAll(Walk& w) {
  beers::lp::MemoryTally t;
  t.clear();
  for (const auto& item : cache_) t.add(*item.state->engine());
  w.cacheBytes = t.bytes;
  for (const auto& kv : kept_) {
    const beers::lp::Engine& e = *kv.second.state->engine();
    const size_t before = t.bytes;
    t.add(e);
    if (e.releasedForStart()) {
      w.leanBytes += t.bytes - before;
      ++w.leanCount;
    } else {
      ++w.heavyCount;
    }
  }
  w.keptBytes = t.bytes - w.cacheBytes;
  for (const State* st : {&live_, &saved_})
    if (*st) t.add(*(*st)->engine());
  if (ws_) t.addPool(*ws_);
  w.bytes = t.bytes;
  w.resident = t.resident();
  w.epochs = t.epochs;
  w.tables = t.tables;
}

void BeersLpStartStore::sealWalked(size_t walked) {
  // A walked state qualifies when its entry alone holds it and it is a
  // snapshot; its group seals when every engine holding its checkpoint is
  // a qualifying walked state (a checkpoint held by one engine: at once).
  // The rest stay unsealed, followed by the records unsealed since the
  // walk.
  unsealedNext_.clear();
  candidates_.clear();
  beers::lp::SnapshotPart part;
  for (const auto* list : {&walkLean_, &walkHeavy_})
    for (const Member& m : *list) {
      Kept& k = *m.second;
      if (k.state.use_count() == 1 && k.state->engine()->snapshotPart(part)) {
        if (part.holders == 1) {
          sealEntry(m, part, false);
          chargeGroup(k.seal, 1);
          continue;
        }
        candidates_.emplace_back(m, part);
        continue;
      }
      unsealedNext_.emplace_back(m.first, k.stamp);
    }
  std::sort(candidates_.begin(), candidates_.end(),
            [](const std::pair<Member, beers::lp::SnapshotPart>& a,
               const std::pair<Member, beers::lp::SnapshotPart>& b) {
              return std::less<const beers::lp::Checkpoint*>()(
                         a.second.checkpoint, b.second.checkpoint) ||
                     (a.second.checkpoint == b.second.checkpoint &&
                      a.first.first < b.first.first);
            });
  for (size_t a = 0; a < candidates_.size();) {
    size_t b = a;
    while (b < candidates_.size() &&
           candidates_[b].second.checkpoint == candidates_[a].second.checkpoint)
      ++b;
    if (long(b - a) == candidates_[a].second.holders) {
      std::vector<Member>& members = groups_[candidates_[a].second.checkpoint];
      for (size_t c = a; c < b; ++c) {
        sealEntry(candidates_[c].first, candidates_[c].second, true);
        members.push_back(candidates_[c].first);
      }
      chargeGroup(candidates_[a].first.second->seal, 1);
    } else {
      for (size_t c = a; c < b; ++c)
        unsealedNext_.emplace_back(candidates_[c].first.first,
                                   candidates_[c].first.second->stamp);
    }
    a = b;
  }
  unsealedNext_.insert(unsealedNext_.end(),
                       unsealed_.begin() + std::ptrdiff_t(walked),
                       unsealed_.end());
  unsealed_.swap(unsealedNext_);
}

void BeersLpStartStore::sealEntry(const Member& m,
                              const beers::lp::SnapshotPart& part,
                              bool shared) {
  Seal& seal = m.second->seal;
  seal.cp = part.checkpoint;
  seal.ownBytes = part.ownBytes;
  seal.checkpointBytes = part.checkpointBytes;
  seal.epoch = part.epoch;
  seal.table = part.lp->tableId();
  seal.shared = shared;
  chargeEntry(seal, 1);
  if (seal.table) {
    // The table handle the sums count (a copy, kept while a group
    // reaches the table).
    auto tb = sealedTables_.find(seal.table);
    if (tb == sealedTables_.end())
      sealedTables_.emplace(seal.table, SealedTable{*part.lp, 0, 0});
  }
}

void BeersLpStartStore::chargeEntry(const Seal& seal, int sign) {
  SealedSums& sums = seal.epoch ? sealedHeavy_ : sealedLean_;
  sums.entries += sign;
  sums.ownBytes += sign > 0 ? seal.ownBytes : size_t(0) - seal.ownBytes;
}

void BeersLpStartStore::chargeGroup(const Seal& seal, int sign) {
  SealedSums& sums = seal.epoch ? sealedHeavy_ : sealedLean_;
  sums.groups += sign;
  sums.checkpointBytes +=
      sign > 0 ? seal.checkpointBytes : size_t(0) - seal.checkpointBytes;
  if (seal.epoch) {
    int32_t& refs = sealedEpochs_[seal.epoch];
    refs += sign;
    if (!refs) sealedEpochs_.erase(seal.epoch);
  }
  if (seal.table) {
    auto tb = sealedTables_.find(seal.table);
    assert(tb != sealedTables_.end());
    (seal.epoch ? tb->second.heavy : tb->second.lean) += sign;
    if (!tb->second.lean && !tb->second.heavy) sealedTables_.erase(tb);
  }
}

void BeersLpStartStore::unsealGroup(const Member& m) {
  Kept& k = *m.second;
  if (!k.seal.cp) return;
  const Seal group = k.seal;
  if (!group.shared) {
    k.seal.cp = nullptr;
    unsealed_.emplace_back(m.first, k.stamp);
  } else {
    auto g = groups_.find(group.cp);
    assert(g != groups_.end());
    for (const Member& o : g->second) {
      chargeEntry(o.second->seal, -1);
      o.second->seal.cp = nullptr;
      unsealed_.emplace_back(o.first, o.second->stamp);
    }
    groups_.erase(g);
  }
  if (!group.shared) chargeEntry(group, -1);
  chargeGroup(group, -1);
}

void BeersLpStartStore::dropSealed(Kept& k) {
  if (!k.seal.cp) return;
  chargeEntry(k.seal, -1);
  if (!k.seal.shared) {
    chargeGroup(k.seal, -1);
    k.seal.cp = nullptr;
    return;
  }
  auto g = groups_.find(k.seal.cp);
  assert(g != groups_.end());
  std::vector<Member>& members = g->second;
  for (size_t i = 0; i < members.size(); ++i)
    if (members[i].second == &k) {
      members[i] = members.back();
      members.pop_back();
      break;
    }
  if (members.empty()) {
    chargeGroup(k.seal, -1);
    groups_.erase(g);
  }
  k.seal.cp = nullptr;
}

void BeersLpStartStore::unsealAll() {
  for (auto& kv : kept_)
    if (kv.second.seal.cp) unsealGroup(Member(kv.first, &kv.second));
}

void BeersLpStartStore::memCheck(bool force) {
  const int64_t events = records_ + keeps_;
  if (!force && events < mem_next_) return;
  mem_next_ =
      events + std::max<int64_t>(int64_t(kMemRecount),
                                 int64_t((cache_.size() + kept_.size()) / 4));
  // Keeps no node names any more go first.
  sweepKept();
  size_t cache_bytes = 0, kept_bytes = 0, largest = 0;
  recount(cache_bytes, kept_bytes, largest);
  // Cache byte bound: recent, frequent, plunge, then root entries.
  const size_t limit = cacheByteLimit(largest);
  if (cache_bytes > limit) {
    size_t count[4] = {0, 0, 0, 0};
    for (const auto& item : cache_) ++count[item.tier];
    static const int kByteOrder[4] = {0, 1, 3, 2};
    // Each round evicts the excess estimated at the mean entry size, then
    // recounts once (a recount after every eviction was O(entries^2) per
    // pressure round).
    while (cache_bytes > limit && !cache_.empty()) {
      const size_t per = std::max<size_t>(1, cache_bytes / cache_.size());
      size_t n = (cache_bytes - limit + per - 1) / per;
      bool any = false;
      while (n-- > 0) {
        size_t victim = cache_.size();
        for (int k = 0; k < 4 && victim == cache_.size(); ++k) {
          const int c = kByteOrder[k];
          if (!count[c]) continue;
          for (size_t i = 0; i < cache_.size(); ++i)
            if (cache_[i].tier == c) {
              victim = i;
              break;
            }
        }
        if (victim == cache_.size()) break;
        --count[cache_[victim].tier];
        ++stats_.cache_byte_evictions;
        cache_.erase(cache_.begin() + victim);
        any = true;
      }
      if (!any) break;
      recount(cache_bytes, kept_bytes, largest);
    }
  }
  // Kept byte bound on what the kept states add, oldest first.  Every kept
  // state that can first gives up its factor epoch and export buffers
  // (most of a kept state's bytes, lp::Engine::releaseForStart); the excess
  // left is then estimated at the released states' average size and evicted
  // in the same round, so a check under pressure costs one recount more
  // than its first.  Without released states to measure, the round evicts
  // at the average entry size.
  // The budget is read again each round, and a round stops at the first
  // live eviction (which opens the cap, refreshKeptBudget).
  while (kept_bytes > kept_budget_ && !kept_.empty()) {
    const size_t budget = kept_budget_;
    const size_t heavy = kept_heavy_count_, lean = kept_lean_count_;
    const size_t released = heavy ? releaseKept() : 0;
    size_t n = 0;
    if (lean) {
      const size_t per = std::max<size_t>(1, kept_lean_bytes_ / lean);
      const size_t heavyBytes = kept_bytes - kept_lean_bytes_;
      const size_t estimate =
          kept_lean_bytes_ +
          (heavy ? heavyBytes / heavy * (heavy - released) : 0) +
          released * per;
      if (estimate > budget) n = (estimate - budget + per - 1) / per;
    } else if (!released) {
      const size_t per = std::max<size_t>(1, kept_bytes / kept_.size());
      n = (kept_bytes - budget + per - 1) / per;
    }  // else the first releases: recount to measure a released state
    bool any = released > 0;
    while (n-- > 0 && kept_budget_ == budget && evictOldestKept()) any = true;
    if (!any) break;
    recount(cache_bytes, kept_bytes, largest);
  }
  Stats& s = stats_;
  s.cache_bytes_peak = std::max(s.cache_bytes_peak, cache_bytes);
  s.kept_bytes_peak = std::max(s.kept_bytes_peak, kept_bytes);
}

size_t BeersLpStartStore::cacheByteLimit(size_t largest) const {
  if (bytes_fixed_) return bytes_fixed_;
  // Scaled with the LP: room for kCacheScale checkpoints of the largest
  // entry's size (a live entry charges no copy yet), at least kCacheBytes,
  // at most kCacheMaxBytes.
  const size_t lo = kCacheBytes, hi = kCacheMaxBytes,
               scaled = kCacheScale * largest;
  return std::max(lo, std::min(hi, scaled));
}

void BeersLpStartStore::trim() {
  // Over-full root and plunge tiers demote their least recent entry to
  // tier 0 (it keeps its LRU position: the next tier-0 victim).
  const size_t cap[4] = {0, 0, kRoot, kPlunge};
  size_t count[4] = {0, 0, 0, 0};
  for (const auto& item : cache_) ++count[item.tier];
  for (int tier = 2; tier <= 3; ++tier)
    for (size_t i = 0; count[tier] > cap[tier] && i < cache_.size(); ++i)
      if (cache_[i].tier == tier) {
        cache_[i].tier = 0;
        --count[tier];
        ++count[cache_[i].tier];
      }
  // Count bound: tier 0 only (every insert).
  while (count[0] > kRecent) {
    size_t victim = cache_.size();
    for (size_t i = 0; i < cache_.size(); ++i)
      if (cache_[i].tier == 0) {
        victim = i;
        break;
      }
    if (victim == cache_.size()) break;
    --count[0];
    cache_.erase(cache_.begin() + victim);
  }
  // Byte bound: the honest bytes of the entries -- each checkpoint, factor
  // epoch and LP table once -- checked periodically (memCheck).
  memCheck(false);
}
