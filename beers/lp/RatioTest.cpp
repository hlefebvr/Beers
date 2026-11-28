// Available under the MIT License; see LICENSE.
#include "beers/lp/RatioTest.h"

#include <algorithm>
#include <cmath>

#include "beers/lp_iface/LpSolverTypes.h"
#include "beers/lp/DualState.h"

namespace beers { namespace lp {

namespace {
inline uint64_t mixHash(uint64_t a) {
  a ^= a >> 33;
  a *= 0xff51afd7ed558ccdull;
  a ^= a >> 33;
  a *= 0xc4ceb9fe1a85ec53ull;
  a ^= a >> 33;
  return a;
}
}  // namespace

RatioTest::Result RatioTest::run(const Input& in) {
  flips_.clear();
  group_.clear();
  passed_.clear();
  entering_ = -1;
  step_ = ratio_ = pivot_ = 0;
  passes_ = 0;
  const IndexedVector& row = *in.alphaRow;
  const double* const av = row.values();
  const int32_t* const idx = row.index();
  const int cnt = row.count();
  // Candidate arrays written in place (no push_back per candidate).
  if (qIdx_.size() < size_t(cnt)) {
    const size_t cap = size_t(cnt) + size_t(cnt) / 2 + 16;
    qIdx_.resize(cap);
    qAhat_.resize(cap);
    qRatio_.resize(cap);
    qRelaxed_.resize(cap);
    qRange_.resize(cap);
  }
  int32_t* const qIdx = qIdx_.data();
  double* const qAhat = qAhat_.data();
  double* const qRatio = qRatio_.data();
  double* const qRelaxed = qRelaxed_.data();
  double* const qRange = qRange_.data();
  size_t nq = 0;
  double maxAbs = 0, sumAbs = 0;
  for (int a = 0; a < cnt; ++a) {
    const int j = idx[a];
    const double ahat = in.sign * av[j];
    sumAbs += std::fabs(ahat);
    const uint8_t s = in.status[j];
    double sgn;
    if (s == kVarLower) {
      if (ahat <= in.candidateTol) continue;
      sgn = 1;
    } else if (s == kVarUpper) {
      if (ahat >= -in.candidateTol) continue;
      sgn = -1;
    } else if (s == kVarFree) {
      if (std::fabs(ahat) <= in.candidateTol) continue;
      // A free column's relaxed ratio is exact (no Harris slack): a d_j = 0
      // free column pins tMax at 0 (degenerate step, Harris group of exact
      // ties only).
      sgn = 0;
    } else {
      continue;
    }
    const double dj = in.d[j];
    const double r = dj / ahat;
    const double tolH = sgn == 0 ? 0.0 : in.harrisFactor * in.dualTol[j];
    const double rr = (dj + sgn * tolH) / ahat;
    const double range = in.upper[j] - in.lower[j];
    qIdx[nq] = j;
    qAhat[nq] = ahat;
    qRatio[nq] = r;
    qRelaxed[nq] = rr;
    qRange[nq] = range;
    ++nq;
    maxAbs = std::max(maxAbs, std::fabs(ahat));
  }
  numCandidates_ = int(nq);
  const double pivotMin = std::max(in.pivotAbs, in.pivotRel * maxAbs);
  double slope = in.slope;
  const double slopeTol = in.primalTol * (1 + sumAbs);
  size_t qn = nq;
  for (;;) {
    if (qn == 0) return kNoCandidate;
    ++passes_;
    double tMax = kLpInf;
    for (size_t a = 0; a < qn; ++a) tMax = std::min(tMax, qRelaxed_[a]);
    // Group G = {r_j <= tMax}: moved to the front [0, gn).
    size_t gn = 0;
    double cap = 0;
    for (size_t a = 0; a < qn; ++a) {
      if (qRatio_[a] <= tMax) {
        if (a != gn) {
          std::swap(qIdx_[a], qIdx_[gn]);
          std::swap(qAhat_[a], qAhat_[gn]);
          std::swap(qRatio_[a], qRatio_[gn]);
          std::swap(qRelaxed_[a], qRelaxed_[gn]);
          std::swap(qRange_[a], qRange_[gn]);
        }
        cap += std::fabs(qAhat_[gn]) * qRange_[gn];
        ++gn;
      }
    }
    if (gn == 0) {
      // Only possible with NaN data; treat as the minimum relaxed ratio.
      return kRejected;
    }
    if (slope - cap > slopeTol && passes_ < in.maxPasses) {
      slope -= cap;
      for (size_t a = 0; a < gn; ++a) {
        flips_.push_back(qIdx_[a]);
      }
      // Remove G: move the tail [gn, qn) to the front.
      size_t k = 0;
      for (size_t a = gn; a < qn; ++a, ++k) {
        qIdx_[k] = qIdx_[a];
        qAhat_[k] = qAhat_[a];
        qRatio_[k] = qRatio_[a];
        qRelaxed_[k] = qRelaxed_[a];
        qRange_[k] = qRange_[a];
      }
      qn = k;
      continue;
    }
    // Entering: largest |ahat| in G; seeded tie-break within 10%.
    double best = 0;
    for (size_t a = 0; a < gn; ++a) best = std::max(best, std::fabs(qAhat_[a]));
    if (best < pivotMin) {
      if (!in.passSmall) return kRejected;
      // Every member of G is below the threshold: all of them leave Q.
      for (size_t a = 0; a < gn; ++a) passed_.push_back(qIdx_[a]);
      size_t k = 0;
      for (size_t a = gn; a < qn; ++a, ++k) {
        qIdx_[k] = qIdx_[a];
        qAhat_[k] = qAhat_[a];
        qRatio_[k] = qRatio_[a];
        qRelaxed_[k] = qRelaxed_[a];
        qRange_[k] = qRange_[a];
      }
      qn = k;
      if (qn == 0) {
        passed_.clear();
        return kRejected;
      }
      continue;
    }
    size_t pick = gn;
    if (in.tieBreak) {
      uint64_t bestKey = 0;
      int32_t bestNnz = 0;
      for (size_t a = 0; a < gn; ++a) {
        if (std::fabs(qAhat_[a]) < 0.9 * best || std::fabs(qAhat_[a]) < pivotMin) continue;
        const uint64_t key = mixHash(in.seed ^ (uint64_t(qIdx_[a]) * 0x9e3779b97f4a7c15ull));
        const int32_t nz = in.colNnz ? in.colNnz[qIdx_[a]] : 0;
        if (pick == gn || nz < bestNnz || (nz == bestNnz && key < bestKey)) {
          pick = a;
          bestKey = key;
          bestNnz = nz;
        }
      }
    } else {
      for (size_t a = 0; a < gn; ++a)
        if (std::fabs(qAhat_[a]) == best && (pick == gn || qIdx_[a] < qIdx_[pick])) pick = a;
    }
    entering_ = qIdx_[pick];
    pivot_ = qAhat_[pick];
    ratio_ = qRatio_[pick];
    step_ = std::max(ratio_, 0.0);
    // Members with r_j < t turn wrong-signed by the step (d_j - t ahat_j
    // changes sign; r_j < 0 already is): those are the ones the wrong-sign
    // cleanup must see.
    for (size_t a = 0; a < gn; ++a)
      if (a != pick && qRatio_[a] < step_) group_.push_back(qIdx_[a]);
    return kEntering;
  }
}

}}  // namespace beers::lp
