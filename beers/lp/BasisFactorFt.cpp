// Available under the MIT License; see LICENSE.
// BasisFactor: Forrest-Tomlin epochs (MinorUpdate on the minor factor), the
// mode rule between FT and PFI, the spike, updates and solves.
#include <algorithm>
#include <cmath>
#include <cstring>

#include "beers/lp/BasisFactorImpl.h"

namespace beers { namespace lp {

using factor_impl::benchStats;
using factor_impl::tsc;

// ---- Forrest-Tomlin epochs -------------------------------------

void BasisFactor::solveColumnFt(const IndexedVector& rhs, IndexedVector& out, SolveClass cls, int spikeVar) {
  const FactorEpoch& e = *current_;
  const MinorUpdate& ft = e.ftu;
  const uint64_t c0 = tsc();
  const int m = lp_->numRow(), n = lp_->numCol();
  out.clear();
  IndexedVector& z = ftWork_;
  z.setDim(e.k);
  const double* const b = rhs.values();
  const int32_t* const pivotOfRow = e.pivotOfRow.data();
  if (rhs.indexed()) {
    const int32_t* const idx = rhs.index();
    for (int a = 0, na = rhs.count(); a < na; ++a) {
      const int i = idx[a];
      BEERS_LP_ROW_CHECK(e, i);
      const int t = pivotOfRow[i];
      if (t >= 0 && b[i] != 0) z.add(t, b[i]);
    }
  } else {
    for (int i = 0; i < m; ++i) {
      const int t = pivotOfRow[i];
      if (t >= 0 && b[i] != 0) z.add(t, b[i]);
    }
  }
  PathState* const ps = paths_[int(cls)];
  const uint64_t c1 = tsc();
  if (e.k) e.minor.solveLower(z, ps[0], tol_, pathMode_, ws_);
  const uint64_t c2 = tsc();
  z.resizeKeep(ft.dim());
  int64_t w = ft.forward(z, b);
  if (spikeVar >= 0 && cls == SolveClass::kColumn) {
    ftSpike_.clear();
    ftSpike_.setDim(ft.dim());
    ftSpike_.copyFrom(z);
    ftSpikeVar_ = spikeVar;
    ftSpikeEpoch_ = etaSerial(e, 0);
    ftSpikeT_ = ft.count();
    ftSpikeSerial_ = etaSerial(e, ft.count());
  }
  const uint64_t c3 = tsc();
  // a dense U pass stores the pivots' results at their positions as
  // it goes (out is clear here).  Kept when the result is dense (the
  // expansion below then adds only the logical positions' terms); taken
  // back when it came out sparse.
  bool posWritten = false;
  const int64_t uWork =
      ft.solveU(z, ps[1], tol_, pathMode_, ftScratch_, out.values(), e.posOfPivot.data(), &posWritten);
  if (benchStats()) ftStats_.uWork += uWork;
  if (posWritten && z.indexed()) {
    double* const ov0 = out.values();
    const int32_t* const idx = z.index();
    const int k0b = ft.baseDim();
    for (int a = 0, na = z.count(); a < na; ++a) {
      const int id = idx[a];
      ov0[id < k0b ? e.posOfPivot[size_t(id)] : ft.positionOfPivot(id)] = 0;
    }
    posWritten = false;
  }
  const uint64_t c4 = tsc();
  w += ft.spikeEntries();
  lastPivots_ = z.indexed() ? z.count() : ft.dim();
  // Expansion: pivots into positions; R2 logicals x_{L,i} = a_i^T x_S - b_i
  // over the current structurals (base pivots: compact A21 copy, whose
  // targets are epoch slack positions, skipped once a minor column sits
  // there; appended structurals: CSC column over the rows whose logical
  // is still an R2 logical).
  const int k0 = ft.baseDim();
  const int32_t* const pop = ft.pivotOfPositionData();
  const int32_t* const posOfPivot = e.posOfPivot.data();
  const int32_t* const colOfPiv = e.minor.colOfPivot().data();
  const int32_t* const aStart = e.a21Col.start.data();
  const int32_t* const aTarget = e.a21Col.target.data();
  const double* const aValue = e.a21Col.value.data();
  const int32_t* const slackPos = e.slackPos.data();
  const int32_t* const cstart = lp_->colStart();
  const int32_t* const rindex = lp_->rowIndex();
  const double* const cval = lp_->colValue();
  double* const zv = z.values();
  if (benchStats() && !z.indexed()) {
    ++ftStats_.denseU;
    ftStats_.denseUOut += z.count();
  }
  bool sparse = z.indexed();
  const uint64_t e0 = tsc();
  if (sparse) {
    const int32_t* const idx = z.index();
    int64_t bound = 0;
    const int64_t limit = int64_t(tol_.indexedFill * out.dim());
    for (int a = 0, na = z.count(); a < na && bound <= limit; ++a) {
      const int id = idx[a];
      if (id < k0) {
        const int c = colOfPiv[id];
        bound += 1 + aStart[c + 1] - aStart[c];
      } else {
        const int32_t var = ft.enteringOfPivot(id);
        bound += 1 + (var < n ? cstart[var + 1] - cstart[var] : 0);
      }
    }
    sparse = bound + (rhs.indexed() ? rhs.count() : m) <= limit;
  }
  if (!sparse) out.dropIndex();
  double* const ov = out.values();
  // One expansion per mode (indexed adds when the result stays
  // sparse, raw accumulation otherwise) instead of a mode test per term;
  // same terms in the same order.
  auto expandS = [&](int id) {
    const double x = zv[id];
    if (x == 0) return;
    if (id < k0) {
      out.add(posOfPivot[id], x);
      const int c = colOfPiv[id];
      for (int32_t q = aStart[c], end = aStart[c + 1]; q < end; ++q) {
        const int32_t p = aTarget[q];
        if (pop[p] < 0) out.add(p, aValue[q] * x);
      }
    } else {
      out.add(ft.positionOfPivot(id), x);
      const int32_t var = ft.enteringOfPivot(id);
      if (var < n)
        for (int32_t q = cstart[var]; q < cstart[var + 1]; ++q) {
          const int32_t p = slackPos[rindex[q]];
          if (p >= 0 && pop[p] < 0) out.add(p, cval[q] * x);
        }
    }
  };
  auto expandD = [&](int id) {
    const double x = zv[id];
    if (x == 0) return;
    if (id < k0) {
      ov[posOfPivot[id]] += x;
      const int c = colOfPiv[id];
      for (int32_t q = aStart[c], end = aStart[c + 1]; q < end; ++q) {
        const int32_t p = aTarget[q];
        if (pop[p] < 0) ov[p] += aValue[q] * x;
      }
    } else {
      ov[ft.positionOfPivot(id)] += x;
      const int32_t var = ft.enteringOfPivot(id);
      if (var < n)
        for (int32_t q = cstart[var]; q < cstart[var + 1]; ++q) {
          const int32_t p = slackPos[rindex[q]];
          if (p >= 0 && pop[p] < 0) ov[p] += cval[q] * x;
        }
    }
  };
  const uint64_t e1 = tsc();
  // z is cleared on the way where the expansion visits every entry
  // (the listed ones, or all of them); the posWritten pass visits only
  // the pivots with A21 or appended terms and keeps the separate clear.
  bool zCleared = false;
  if (z.indexed()) {
    const int32_t* const idx = z.index();
    if (sparse) {
      for (int a = 0, na = z.count(); a < na; ++a) {
        expandS(idx[a]);
        zv[idx[a]] = 0;
      }
    } else {
      for (int a = 0, na = z.count(); a < na; ++a) {
        expandD(idx[a]);
        zv[idx[a]] = 0;
      }
    }
    zCleared = true;
  } else if (posWritten) {
    // The pivots' own positions are written (each once; a pivot position
    // is never an A21 or b target, those hold no pivot).  The logical
    // positions take the A21 and appended-column terms in ascending pivot
    // id, as the full loop below adds them.
    for (const int32_t id : e.a21Pivots) {
      const double x = zv[id];
      if (x == 0) continue;
      const int c = colOfPiv[id];
      for (int32_t q = aStart[c], end = aStart[c + 1]; q < end; ++q) {
        const int32_t p = aTarget[q];
        if (pop[p] < 0) ov[p] += aValue[q] * x;
      }
    }
    for (int id = k0, d = ft.dim(); id < d; ++id) {
      const double x = zv[id];
      if (x == 0) continue;
      const int32_t var = ft.enteringOfPivot(id);
      if (var < n)
        for (int32_t q = cstart[var]; q < cstart[var + 1]; ++q) {
          const int32_t p = slackPos[rindex[q]];
          if (p >= 0 && pop[p] < 0) ov[p] += cval[q] * x;
        }
    }
  } else {
    for (int id = 0, d = ft.dim(); id < d; ++id) {
      expandD(id);
      zv[id] = 0;
    }
    zCleared = true;
  }
  const uint64_t e2 = tsc();
  {
    auto minusB = [&](int i) {
      const double bi = b[i];
      if (bi == 0) return;
      const int32_t p = slackPos[i];
      if (p >= 0 && pop[p] < 0) {
        if (sparse)
          out.add(p, -bi);
        else
          ov[p] += -bi;
      }
    };
    if (rhs.indexed()) {
      const int32_t* const idx = rhs.index();
      for (int a = 0, na = rhs.count(); a < na; ++a) minusB(idx[a]);
    } else {
      for (int i = 0; i < m; ++i) minusB(i);
    }
  }
  const uint64_t e3 = tsc();
  if (zCleared)
    z.markCleared();
  else
    z.clear();
  const uint64_t e4 = tsc();
  out.pack(tol_.drop);
  noteEtaWork(w, cls);
  const uint64_t c5 = tsc();
  if (benchStats()) {
    ftStats_.expand[0] += e1 - e0;
    ftStats_.expand[1] += e2 - e1;
    ftStats_.expand[2] += e3 - e2;
    ftStats_.expand[3] += e4 - e3;
    ftStats_.expand[4] += c5 - e4;
    ftStats_.outCount += out.count();
    ++ftStats_.solves;
    ftStats_.cycles[1] += c5 - c0;
    ftStats_.cycles[4] += c2 - c1;
    ftStats_.cycles[5] += c3 - c2;
    ftStats_.cycles[6] += c4 - c3;
    ftStats_.cycles[8] += c5 - c4;
  }
}

void BasisFactor::solveRowFt(IndexedVector& c, IndexedVector& y, SolveClass cls) {
  const FactorEpoch& e = *current_;
  const MinorUpdate& ft = e.ftu;
  const uint64_t c0 = tsc();
  const int m = lp_->numRow(), n = lp_->numCol();
  y.clear();
  IndexedVector& z = ftWork_;
  z.setDim(ft.dim());
  const int k0 = ft.baseDim();
  const int32_t* const pop = ft.pivotOfPositionData();
  const int32_t* const head0 = e.head0.data();
  const int32_t* const aStart = e.a21RowStart.data();
  const int32_t* const aPivot = e.a21RowPivot.data();
  const double* const aValue = e.a21RowValue.data();
  const double* const cv = c.values();
  bool anyR2 = false;
  auto gather = [&](int r) {
    const double v = cv[r];
    if (v == 0) return;
    const int piv = pop[r];
    if (piv >= 0) {
      z.add(piv, v);
      return;
    }
    anyR2 = true;
    y.add(head0[r] - n, -v);
    for (int32_t q = aStart[r], end = aStart[r + 1]; q < end; ++q) z.add(aPivot[q], aValue[q] * v);
  };
  if (c.indexed()) {
    const int32_t* const idx = c.index();
    for (int a = 0, na = c.count(); a < na; ++a) gather(idx[a]);
  } else {
    for (int r = 0; r < m; ++r) gather(r);
  }
  if (anyR2) {
    // Appended structurals: their A column over the current R2 rows.
    const int32_t* const slackPos = e.slackPos.data();
    const int32_t* const cstart = lp_->colStart();
    const int32_t* const rindex = lp_->rowIndex();
    const double* const cval = lp_->colValue();
    for (int id = k0, d = ft.dim(); id < d; ++id) {
      if (!ft.alive(id)) continue;
      const int32_t var = ft.enteringOfPivot(id);
      if (var >= n) continue;
      double s = 0;
      for (int32_t q = cstart[var]; q < cstart[var + 1]; ++q) {
        const int32_t p = slackPos[rindex[q]];
        if (p >= 0 && pop[p] < 0) s += cval[q] * cv[p];
      }
      if (s != 0) z.add(id, s);
    }
  }
  c.clear();
  PathState* const ps = paths_[int(cls)];
  const uint64_t c1 = tsc();
  ft.solveUT(z, ps[2], tol_, pathMode_, ftScratch_);
  const uint64_t c2 = tsc();
  int64_t w = ft.spikeEntries() + ft.backward(z, y);
  z.resizeKeep(e.k);
  if (e.k) e.minor.solveLowerT(z, ps[3], tol_, pathMode_, ws_);
  lastPivots_ = z.indexed() ? z.count() : e.k;
  // The pivot-space vector is cleared on the way (z has dimension k
  // here: every listed entry, every entry when not indexed).
  double* const zv = z.values();
  const int32_t* const rowOfPivot = e.rowOfPivot.data();
  if (z.indexed()) {
    const int32_t* const idx = z.index();
    for (int a = 0, na = z.count(); a < na; ++a) {
      const int t = idx[a];
      const double x = zv[t];
      if (x == 0) continue;
      zv[t] = 0;
      y.add(rowOfPivot[t], x);
    }
  } else {
    for (int t = 0; t < e.k; ++t) {
      const double x = zv[t];
      if (x == 0) continue;
      zv[t] = 0;
      y.add(rowOfPivot[t], x);
    }
  }
  z.markCleared();
  y.pack(tol_.drop);
  noteEtaWork(w, cls);
  const uint64_t c3 = tsc();
  if (benchStats()) {
    ftStats_.cycles[2] += c3 - c0;
    ftStats_.cycles[9] += c1 - c0;
    ftStats_.cycles[10] += c2 - c1;
    ftStats_.cycles[11] += c3 - c2;
  }
}

void BasisFactor::ftDecide(const FactorEpoch& e) {
  EpochCounters& c = epc_;
  // Keep accumulating until enough updates and ratio samples were seen.
  if (c.updates < tol_.ftAutoMinUpdates || c.samples < tol_.ftAutoMinUpdates) return;
  const double ratio = c.rNum / std::max(1.0, c.rDen);
  // In an FT epoch the PFI eta work is estimated by scaling the measured
  // FT eta work with the storage ratio (both are passes over the stored
  // update entries); its own share would always look small.
  const double etaPfi = e.ft ? c.etaWork * ratio : c.etaWork;
  const double total = c.baseWork + c.outerWork + etaPfi;
  const double share = total > 0 ? etaPfi / total : 0.0;
  const int k = e.ft ? 1 : 0;
  // Per-mode moving averages (deterministic): one epoch's estimate is
  // noisy.
  const double al = ftAvgInit_[k] ? tol_.ftAutoAlpha : 1.0;
  ftRatioAvg_[k] = (1 - al) * ftRatioAvg_[k] + al * ratio;
  ftShareAvg_[k] = (1 - al) * ftShareAvg_[k] + al * share;
  ftAvgInit_[k] = true;
  const double rA = ftRatioAvg_[k], sA = ftShareAvg_[k];
  const bool next =
      e.ft ? !(rA < tol_.ftLeaveRatio || sA < tol_.ftLeaveShare) : (rA >= tol_.ftEnterRatio && sA >= tol_.ftEnterShare);
  if (benchStats()) {
    ++ftStats_.decisions[k];
    ftStats_.ratioSum[k] += ratio;
    ftStats_.shareSum[k] += share;
    if (next && !e.ft) ++ftStats_.switchOn;
    if (!next && e.ft) ++ftStats_.switchOff;
  }
  if (!next && !e.ft) {
    ftShadowBackoff_ = std::min(64, std::max(1, 2 * ftShadowBackoff_));
    ftShadowSkip_ = ftShadowBackoff_;
  } else {
    ftShadowBackoff_ = ftShadowSkip_ = 0;
  }
  ftAutoNext_ = next;
  c = EpochCounters();
}

bool BasisFactor::ftSpikeValid(const FactorEpoch& e, int q) const {
  const int t = e.ftu.count();
  return ftSpikeVar_ == q && ftSpikeT_ == t && ftSpikeEpoch_ == etaSerial(e, 0) && ftSpikeSerial_ == etaSerial(e, t);
}

void BasisFactor::ftComputeSpike(const FactorEpoch& e, int q) {
  const uint64_t c0 = tsc();
  const int n = lp_->numCol();
  const MinorUpdate& ft = e.ftu;
  IndexedVector& z = ftSpike_;
  z.clear();
  z.setDim(e.k);
  const int32_t* const pivotOfRow = e.pivotOfRow.data();
  if (q >= n) {
    bRow_.set(q - n, -1.0);
  } else {
    const int32_t* const cstart = lp_->colStart();
    const int32_t* const rindex = lp_->rowIndex();
    const double* const cval = lp_->colValue();
    for (int32_t k = cstart[q]; k < cstart[q + 1]; ++k) bRow_.add(rindex[k], cval[k]);
  }
  {
    // q is an epoch variable (update() translates live ones and refuses
    // block slacks), so bRow_ holds epoch rows only; bRow_ itself is sized
    // to the largest live row count (growRows), so its dense loop runs over
    // the epoch's rows, never bRow_.dim() (read past pivotOfRow).
    const double* const b = bRow_.values();
    if (bRow_.indexed()) {
      const int32_t* const idx = bRow_.index();
      for (int a = 0, na = bRow_.count(); a < na; ++a) {
        BEERS_LP_ROW_CHECK(e, idx[a]);
        const int t = pivotOfRow[idx[a]];
        if (t >= 0 && b[idx[a]] != 0) z.add(t, b[idx[a]]);
      }
    } else {
      for (int i = 0, m = e.numRow; i < m; ++i) {
        const int t = pivotOfRow[i];
        if (t >= 0 && b[i] != 0) z.add(t, b[i]);
      }
    }
  }
  if (e.k) e.minor.solveLower(z, paths_[int(SolveClass::kOther)][0], tol_, pathMode_, ws_);
  z.resizeKeep(ft.dim());
  ft.forward(z, bRow_.values());
  bRow_.clear();
  ftSpikeVar_ = -1;  // not a saved FTRAN spike
  if (benchStats()) ftStats_.cycles[3] += tsc() - c0;
}

FtAppend BasisFactor::ftAppend(FactorEpoch& e, int position, int q, double alpha, bool shadow) {
  const uint64_t c0 = tsc();
  MinorUpdate& ft = e.ftu;
  const int n = lp_->numCol();
  const int k0 = ft.baseDim();
  const int p = ft.pivotOfPosition(position);
  int32_t lv;
  int border = -1;
  double spikeBorder = 0;
  IndexedVector& z = ftEta_;
  z.clear();
  z.setDim(ft.dim());
  if (p >= 0) {
    lv = p < k0 ? e.varOfPivot[size_t(p)] : ft.enteringOfPivot(p);
    z.set(p, ft.diagonal(p));
  } else {
    lv = e.head0[size_t(position)];
    border = lv - n;
    const int32_t* const rstart = lp_->rowStart();
    const int32_t* const cindex = lp_->colIndex();
    const double* const rval = lp_->rowValue();
    const int32_t* const pov = e.pivotOfVar.data();
    for (int32_t k = rstart[border]; k < rstart[border + 1]; ++k) {
      const int c = cindex[k];
      const int piv = ft.pivotOfVariable(c, pov);
      if (piv >= 0) z.add(piv, rval[k]);
      if (c == q) spikeBorder = rval[k];
    }
    if (q >= n && q - n == border) spikeBorder = -1;  // (cannot happen: its logical is basic)
  }
  ft.solveUT(z, ftPath_[p >= 0 ? 0 : 1], tol_, pathMode_, ftScratch_);
  const int64_t sp0 = ft.spikeEntries(), re0 = ft.rowEtaEntries(), dd0 = ft.deadEntries();
  const double uOld = p >= 0 ? ft.diagonal(p) : -1.0;
  double delta = 0;
  const FtAppend st = ft.append(position, p, border, lv, q, ftSpike_, z, spikeBorder, alpha, tol_, &delta);
  z.clear();
  ftSpike_.clear();
  ftSpikeVar_ = -1;
  if (!benchStats()) return st;
  const double err = std::fabs(delta - alpha * uOld) / (1 + std::fabs(delta));
  if (std::isfinite(err)) ftStats_.maxRelErr = std::max(ftStats_.maxRelErr, err);
  if (st == FtAppend::kOk) {
    ++ftStats_.updates;
    ftStats_.spike += ft.spikeEntries() - sp0;
    ftStats_.links += ft.spikeEntries() - sp0;
    ftStats_.rho += ft.rowEtaEntries() - re0;
    ftStats_.dead += ft.deadEntries() - dd0;
    ftStats_.borders += border >= 0;
    const double mm = ft.multMax();
    ++ftStats_.multHist[mm < 1e2 ? 0 : mm < 1e4 ? 1 : mm < 1e6 ? 2 : 3];
    ftStats_.smallRatio += std::fabs(delta) < 1e-6 * std::fabs(uOld);
    const bool qs = q < n;
    ++ftStats_.kinds[border >= 0 ? (qs ? 1 : 3) : (qs ? 0 : 2)];
  } else if (st == FtAppend::kAccuracy) {
    ++ftStats_.rejectAccuracy;
  } else {
    ++ftStats_.rejectSmall;
  }
  (void)shadow;
  ftStats_.cycles[0] += tsc() - c0;
  return st;
}

void BasisFactor::ftShadowUpdate(FactorEpoch& e, int position, int q, const IndexedVector& alphaCol) {
  if (e.ftu.count() != etaCount(e) - 1) {
    e.ftShadow = false;
    if (benchStats()) ++ftStats_.shadowStops;
    return;
  }
  ftComputeSpike(e, q);
  if (ftAppend(e, position, q, alphaCol.values()[position], true) != FtAppend::kOk) {
    e.ftShadow = false;
    if (benchStats()) ++ftStats_.shadowStops;
  }
}

bool BasisFactor::updateFt(int position, int q, const IndexedVector& alphaCol) {
  FactorEpoch& e = *current_;
  sampleKappa();
  const double pv = alphaCol.values()[position];
  if (!std::isfinite(pv) || std::fabs(pv) < tol_.updatePivot) {
    updateRejected_ = true;
    return false;
  }
  if (ftSpikeValid(e, q)) {
    if (benchStats()) ++ftStats_.spikeSaved;
  } else {
    if (benchStats()) ++ftStats_.spikeRecomputed;
    ftComputeSpike(e, q);
  }
  // Mode-rule numerator: what the PFI alternative would store (compact: the
  // structural components only).  Counted in the same pass as the
  // nonzeros; the dense pass without data-dependent branches.
  int64_t nz, nzAlt;
  if (e.ftAltCompact && ftMode_ == FtMode::kAuto) {
    const MinorUpdate& f = e.ftu;
    const int k0 = f.baseDim(), n = lp_->numCol();
    const double* const av = alphaCol.values();
    nz = nzAlt = 0;
    if (alphaCol.indexed()) {
      const int32_t* const idx = alphaCol.index();
      for (int a = 0, c = alphaCol.count(); a < c; ++a) {
        const int r = idx[a];
        if (av[r] == 0) continue;
        ++nz;
        if (r == position) continue;
        const int piv = f.pivotOfPosition(r);
        if (piv >= 0 && (piv < k0 || f.enteringOfPivot(piv) < n)) ++nzAlt;
      }
    } else {
      // A structural pivot at r: a base pivot, or an appended one whose
      // entering variable is structural (the clamped id reads a valid slot
      // whose value is ignored for base and logical positions).
      const int32_t* const pop = f.pivotOfPositionData();
      for (int r = 0, m = alphaCol.dim(); r < m; ++r) {
        const int nzr = av[r] != 0;
        const int piv = pop[r];
        const int32_t ent = f.enteringOfPivot(std::max(piv, k0 - 1));
        nz += nzr;
        nzAlt += nzr & int(r != position) & int(piv >= 0) & (int(piv < k0) | int(ent < n));
      }
    }
  } else {
    nz = nzAlt = nonzeros(alphaCol);
  }
  if (benchStats()) ftStats_.alphaNnz += nz;
  const int64_t a0 = e.ftu.appendedEntries();
  if (ftAppend(e, position, q, pv, false) != FtAppend::kOk) {
    updateRejected_ = true;
    return false;
  }
  ++epc_.updates;
  ++epc_.samples;
  epc_.rNum += double(nzAlt);
  epc_.rDen += double(e.ftu.appendedEntries() - a0);
  // The compact file only carries the slot (serial, position, variables).
  CompactEtaFile& ce = e.cetas;
  ce.begin();
  ce.endLeavePattern();
  ce.commit(position, e.ftu.leavingOfSlot(e.ftu.count()), q, pv);
  return true;
}

}}  // namespace beers::lp
