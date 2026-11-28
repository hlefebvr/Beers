// Per-state (checkpointable) data of the Beers LP dual simplex.
// Available under the MIT License; see LICENSE.
//
// See beers_lp_design.md, section 11.  Values and duals are stored
// per VARIABLE (index v < n structural, v = n + i logical of row i), not per
// basis position, so exports are one indirection away and a checkpoint is a
// plain copy of this struct plus a FactorMark.  Everything is in the SCALED
// space of LpData: x'_j = x_j / C_j, s'_i = R_i s_i,
// d'_j = C_j d_j, d'_{n+i} = y_i / R_i.
//
// Basic variables have d = 0 exactly, so the row dual of row i is always
// d[n + i] (logical reduced cost = y_i).
//
// Infeasibility set: infeasVal[r] = squared primal infeasibility
// of position r (0 when feasible), infeasList the positions that may be
// infeasible (lazily compacted at CHUZR), inList the membership flags.
//
// Costs: cost[] holds the CURRENT scaled costs including cost shifts
// and stall perturbations; shifted lists the variables whose cost differs
// from the LP's.  objective = sum_v cost[v] * x[v] (scaled, offset not
// included), maintained incrementally and recomputed at every refactor.
// With a dual-feasible basis it equals the dual objective of the shifted
// problem.
#ifndef BEERS_LP_DUAL_STATE_H_
#define BEERS_LP_DUAL_STATE_H_

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <vector>

#include "beers/lp/BasisFactor.h"
#include "beers/lp/IndexedVector.h"

namespace beers { namespace lp {

enum VarStatus : uint8_t {
  kVarBasic = 0,
  kVarLower,  // nonbasic at a finite lower bound (l < u)
  kVarUpper,  // nonbasic at a finite upper bound (l < u)
  kVarFree,   // nonbasic free (both bounds infinite), value 0
  kVarFixed,  // nonbasic with l == u (ineligible, never a ratio candidate)
};

inline bool varEligible(uint8_t s) { return s != kVarBasic && s != kVarFixed; }

struct DualState {
  int n = 0;
  int m = 0;
  std::vector<int32_t> head;    // m: variable at basis position r
  std::vector<int32_t> pos;     // n + m: position or -1
  std::vector<uint8_t> status;  // n + m: VarStatus
  DoubleArray x;                // n + m: values (basic and nonbasic)
  DoubleArray d;                // n + m: reduced costs (0 for basic)
  DoubleArray lower, upper;     // n + m: current bounds
  DoubleArray cost;             // n + m: current costs (with shifts)
  DoubleArray w;                // m: dual steepest-edge weights by position
  DoubleArray infeasVal;        // m
  std::vector<int32_t> infeasList;
  std::vector<uint8_t> inList;  // m
  std::vector<int32_t> shifted;
  // Nonbasic variables whose reduced cost may be wrong-signed within the
  // Harris tolerance (cleaned at optimality: boxed ones are flipped).
  std::vector<int32_t> wrongSign;
  double objective = 0;
  bool valid = false;  // a factored basis with x, d is installed

  void resize(int numCol, int numRow);
  // Heap bytes of the arrays, by capacity.
  size_t bytes() const;
  // Marks position r infeasible/feasible from x[head[r]] and the bounds.
  // tolP is the scaled primal tolerance of head[r].
  // Violation of x_v beyond tolP: lower - x below lower - tolP, x - upper
  // above upper + tolP, else 0 (NaN: 0).  Selected by bit masks: on dense
  // update columns the outcome is random per position and a branchy form
  // mispredicts.
  static double violation(double xv, double lo, double up, double tolP) {
    const uint64_t mb = uint64_t(0) - uint64_t(xv < lo - tolP);
    const uint64_t ma = (uint64_t(0) - uint64_t(xv > up + tolP)) & ~mb;
    const double dl = lo - xv, du = xv - up;
    uint64_t bl, bu;
    std::memcpy(&bl, &dl, sizeof bl);
    std::memcpy(&bu, &du, sizeof bu);
    const uint64_t b = (bl & mb) | (bu & ma);
    double viol;
    std::memcpy(&viol, &b, sizeof viol);
    return viol;
  }
  void markPosition(int r, double tolP) {
    const int v = head[size_t(r)];
    const double viol = violation(x[size_t(v)], lower[size_t(v)], upper[size_t(v)], tolP);
    infeasVal[size_t(r)] = viol * viol;
    if (viol > 0 && !inList[size_t(r)]) {
      inList[size_t(r)] = 1;
      infeasList.push_back(r);
    }
  }
  // markPosition with the basic value, bounds and tolerance of position r
  // passed in (position arrays): the same value and list effect.
  void markPositionWith(int r, double xv, double lo, double up, double tolP) {
    const double viol = violation(xv, lo, up, tolP);
    infeasVal[size_t(r)] = viol * viol;
    if (viol > 0 && !inList[size_t(r)]) {
      inList[size_t(r)] = 1;
      infeasList.push_back(r);
    }
  }
  // markPositions reading position-indexed basic arrays: bx[r],
  // blo[r], bup[r], btol[r] are x, lower, upper and tolP of head[r].
  void markPositionsAt(const int32_t* pos, int count, int skip, const double* bx, const double* blo, const double* bup,
                       const double* btol) {
    double* const iv = infeasVal.data();
    uint8_t* const in = inList.data();
    size_t sz = infeasList.size();
    infeasList.resize(sz + size_t(count));
    int32_t* const out = infeasList.data();
    for (int a = 0; a < count; ++a) {
      const int r = pos[a];
      const double viol = violation(bx[r], blo[r], bup[r], btol[r]);
      const uint32_t keep = uint32_t(r != skip);
      const double old = iv[r];
      iv[r] = keep ? viol * viol : old;
      const uint32_t add = keep & uint32_t(viol > 0) & uint32_t(in[r] == 0);
      in[r] = uint8_t(in[r] | add);
      out[sz] = r;
      sz += add;
    }
    infeasList.resize(sz);
  }
  // markPosition(pos[a], tolP[head[pos[a]]]) for a = 0..count-1 except
  // position skip, in that order (same values and list order), with the
  // list appends branch-free.
  void markPositions(const int32_t* pos, int count, int skip, const double* tolP) {
    const int32_t* const hd = head.data();
    const double* const xv = x.data();
    const double* const lo = lower.data();
    const double* const up = upper.data();
    double* const iv = infeasVal.data();
    uint8_t* const in = inList.data();
    size_t sz = infeasList.size();
    infeasList.resize(sz + size_t(count));
    int32_t* const out = infeasList.data();
    for (int a = 0; a < count; ++a) {
      const int r = pos[a];
      const int v = hd[r];
      const double viol = violation(xv[v], lo[v], up[v], tolP[v]);
      const uint32_t keep = uint32_t(r != skip);
      const double old = iv[r];
      iv[r] = keep ? viol * viol : old;
      const uint32_t add = keep & uint32_t(viol > 0) & uint32_t(in[r] == 0);
      in[r] = uint8_t(in[r] | add);
      out[sz] = r;
      sz += add;
    }
    infeasList.resize(sz);
  }
};

// A checkpoint: the per-state copy plus the factor mark.
//
// Lean form (every checkpoint): state keeps head, status, x, d, w, shifted,
// wrongSign, infeasList, objective, valid; pos, lower, upper, cost,
// infeasVal and inList stay EMPTY.  They are rebuilt at activation: pos
// from head (O(n + m)), bounds and costs from the loaded model
// plus the sparse diffs below (the tree's pins and branchings, the cost
// shifts and cost edits), infeasVal/inList from the listed positions and their stored
// values (stale zero entries included, so the restored list is bitwise the
// saved one).  45 (n + m) + 21 m bytes per full copy become
// 17 (n + m) + 12 m plus the diffs.  Readers of a lean snapshot that need
// costs or bounds expand it first (DualSimplex::expandCheckpoint).
struct Checkpoint {
  DualState state;
  std::vector<int32_t> boundIdx;  // variables whose bounds differ
  std::vector<double> boundLower, boundUpper;
  std::vector<int32_t> costIdx;  // variables whose cost differs from the loaded model's
  std::vector<double> costValue;
  std::vector<double> infeasValue;  // infeasVal of state.infeasList
  // LP costs of the state (cost edits): structurals whose scaled LP
  // cost (DualSimplex base cost, shifts excluded) differs from the loaded
  // model's, both forms.  Restored by activate (costs are state, like the
  // bounds); empty when no cost was ever edited.
  std::vector<int32_t> baseCostIdx;
  std::vector<double> baseCostValue;
  FactorMark mark;
  // The LP version (row set) the state belongs to; lean bounds expand
  // against its rows.  Activation on another row set reconciles.
  LpData lp;
  uint64_t generation = 0;         // DualSimplex generation (model/seed)
  uint64_t stamp = 0;              // unique per checkpoint() call of one DualSimplex
  mutable uint64_t tallyMark = 0;  // MemoryTally
  // bytes() as written by DualSimplex::checkpoint (0 for storage that
  // never held a checkpoint), read by the tally next to its mark (one cache
  // line per kept state).
  size_t heldBytes = 0;
  // Iterations since x and d were last computed from a factor, at the
  // checkpoint (activation of an epoch past the update cap).
  int sinceFresh = 0;
  // The primal tolerance the infeasibility set was built with, as an index
  // into the DualSimplex's list of tolerances (DualSimplex::setPrimalTolerance).
  // Activation under another tolerance rebuilds the set.
  uint32_t toleranceIndex = 0;
  bool valid() const { return state.valid; }
  // Bytes of a lean checkpoint of an n x m LP without difference lists.
  static size_t leanBytes(int n, int m) { return (size_t(n) + size_t(m)) * (1 + 2 * 8) + size_t(m) * (4 + 8); }
  // Heap bytes by capacity (a recycled pool checkpoint keeps the capacity
  // of its earlier use).
  size_t bytes() const {
    return state.bytes() + heapBytes(boundIdx) + heapBytes(boundLower) + heapBytes(boundUpper) + heapBytes(costIdx) +
           heapBytes(costValue) + heapBytes(infeasValue) + heapBytes(baseCostIdx) + heapBytes(baseCostValue);
  }
};

}}  // namespace beers::lp

#endif
