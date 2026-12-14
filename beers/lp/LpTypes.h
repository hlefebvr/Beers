// Neutral LP value types of Beers LP: the model, the basis and the sparse
// vector the engine reads and writes, with their index, count and infinity
// conventions.  beers/lp_iface/LpSolverTypes.h includes this header and adds
// the request, result and route vocabulary of the LP interface.  This header
// depends on the standard library only.
// Available under the MIT License; see LICENSE.
#ifndef BEERS_LP_LP_TYPES_H_
#define BEERS_LP_LP_TYPES_H_

#include <cstdint>
#include <limits>
#include <vector>

// Row/column index and count (32-bit).
typedef int LpIndex;

// Iteration counts and limits.
typedef int64_t LpCount;

// Infinite bound / no limit.  kLpInf is the canonical value and the one
// the LPs report.  On input, every bound with |v| >= kLpInfiniteBound is
// treated as infinite (the common solver convention; design note).
const double kLpInf = std::numeric_limits<double>::infinity();
const double kLpInfiniteBound = 1e20;

// No iteration limit.
const LpCount kLpCountInf = std::numeric_limits<LpCount>::max();

// Objective sense.
enum class LpSense { kMinimize = 0, kMaximize };

// Which implementation an LP's basis or start tag comes from, for identity
// and basis payloads.  The enumerators name the implementations; nothing else
// in the neutral layer does.  kNone names none (an LpBasis without
// payload); kDefault is the solver object's own basis; kBeersLp labels the
// bases and start tags of the engine's routes (BeersLpRoutes).
enum class BeersLpSource { kNone = 0, kDefault, kBeersLp };

// Nonbasic/basic status of one variable.
//
// Row statuses describe the row ACTIVITY a_i x:
//   kLower  activity at row_lower      kUpper  activity at row_upper
//   kBasic  logical basic              kZero   free row/col, nonbasic at 0
//   kNonbasic  nonbasic, bound left to the solver (input only)
// On an equality row or a fixed column (lower == upper) a nonbasic kLower
// and kUpper are equivalent: a solve may report either, and setBasis
// accepts either.
enum class LpBasisStatus : uint8_t {
  kLower = 0,
  kBasic,
  kUpper,
  kZero,
  kNonbasic,
};

// An LP: min/max c^T x + offset  s.t.  row_lower <= A x <= row_upper,
// col_lower <= x <= col_upper.  A is column-wise (CSC): column j holds
// a_index / a_value [a_start[j], a_start[j + 1]); a_start has num_col + 1
// entries.  Infinite bounds are +-kLpInf.  Continuous variables only.
struct LpModel {
  LpIndex num_col = 0;
  LpIndex num_row = 0;
  LpSense sense = LpSense::kMinimize;
  double offset = 0.0;
  std::vector<double> col_cost;
  std::vector<double> col_lower;
  std::vector<double> col_upper;
  std::vector<double> row_lower;
  std::vector<double> row_upper;
  std::vector<LpIndex> a_start;
  std::vector<LpIndex> a_index;
  std::vector<double> a_value;

  // Sizes agree with num_col / num_row, a_start is monotone from 0 and
  // indices are in range.  Does not check values.
  bool consistent() const;
  void clear();
};

// A basis in neutral form, plus an optional payload of the simplex solver.
//
// A simplex solver may carry state with the basis (a tag of its retained
// state, say), and dropping it on a backtrack would change the trajectory.
// The payload is opaque: its layout and meaning are defined by the
// implementation payload_source names, which alone reads it; every other
// one ignores it.  Callers copy it, never interpret it.
struct LpBasis {
  // The statuses describe a basis at all.
  bool valid = false;
  // Exactly num_row basic variables and consistent statuses, as returned by
  // getBasis().  false = may be incomplete or singular; the simplex
  // solver repairs it.
  bool exact = false;
  std::vector<LpBasisStatus> col_status;
  std::vector<LpBasisStatus> row_status;

  // Opaque payload.  kNone = none.
  BeersLpSource payload_source = BeersLpSource::kNone;
  std::vector<double> payload_values;
  // Fixed size on purpose: bases are copied per search node, and a vector
  // here would add a heap allocation to every copy.  An implementation that
  // needs more integers stores them in payload_values.
  int64_t payload_tags[2] = {-1, -1};

  void clear();
};

// Sparse vector with a dense value array.  index[0..count) lists the
// nonzeros in the order the solve produced them (preserved, so downstream
// aggregation sums in the same order).  array has size dim and is zero
// outside the listed positions.
struct LpSparseVector {
  LpIndex dim = 0;
  LpIndex count = 0;
  std::vector<LpIndex> index;
  std::vector<double> array;

  void setup(LpIndex dimension);
  // Zero the listed positions, count = 0 (O(count)).
  void clear();
};

#endif  // BEERS_LP_LP_TYPES_H_
