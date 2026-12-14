// Available under the MIT License; see LICENSE.
// The conversions between the solver object's LP types (HighsLp,
// HighsBasis, HighsBasisStatus, ObjSense) and the engine's neutral ones
// (beers/lp/LpTypes.h: LpModel, LpBasis, LpBasisStatus, LpSense), used by
// the lp_iface units that translate between the two sides (BeersSimplex,
// BeersObjectLp, the request dump) and by the replay tool.  The engine and
// the neutral lp_iface units name neither them nor the object's types; the
// test programs build their models by hand.
//
// The two basis-status enums have the same values, so a status converts
// by a cast; the static_asserts below state the correspondence.
#ifndef LP_IFACE_BEERS_HIGHS_CONVERSIONS_H_
#define LP_IFACE_BEERS_HIGHS_CONVERSIONS_H_

#include <type_traits>

#include "beers/lp/LpTypes.h"
#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"
#include "lp_data/HighsLp.h"

namespace lp_iface_conversions {

static_assert(std::is_same<std::underlying_type<LpBasisStatus>::type,
                           std::underlying_type<HighsBasisStatus>::type>::value,
              "basis statuses: same underlying type");
static_assert(static_cast<int>(LpBasisStatus::kLower) ==
                  static_cast<int>(HighsBasisStatus::kLower),
              "basis statuses: kLower");
static_assert(static_cast<int>(LpBasisStatus::kBasic) ==
                  static_cast<int>(HighsBasisStatus::kBasic),
              "basis statuses: kBasic");
static_assert(static_cast<int>(LpBasisStatus::kUpper) ==
                  static_cast<int>(HighsBasisStatus::kUpper),
              "basis statuses: kUpper");
static_assert(static_cast<int>(LpBasisStatus::kZero) ==
                  static_cast<int>(HighsBasisStatus::kZero),
              "basis statuses: kZero");
static_assert(static_cast<int>(LpBasisStatus::kNonbasic) ==
                  static_cast<int>(HighsBasisStatus::kNonbasic),
              "basis statuses: kNonbasic");

// One basis status (same value on both sides).
inline LpBasisStatus lpBasisStatus(const HighsBasisStatus status) {
  return static_cast<LpBasisStatus>(status);
}
inline HighsBasisStatus highsBasisStatus(const LpBasisStatus status) {
  return static_cast<HighsBasisStatus>(status);
}

// The objective sense (the two enums have different values).
inline LpSense lpSense(const ObjSense sense) {
  return sense == ObjSense::kMaximize ? LpSense::kMaximize
                                      : LpSense::kMinimize;
}
inline ObjSense objSense(const LpSense sense) {
  return sense == LpSense::kMaximize ? ObjSense::kMaximize
                                     : ObjSense::kMinimize;
}

// The LP's matrix column-wise: the LP's own when it is, else a transpose
// into `scratch` with the LP's dimensions (a HighsLp built by hand may
// leave the matrix's own num_col_ / num_row_ unset, and the transpose
// would then drop every entry).
const HighsSparseMatrix& colwiseMatrix(const HighsLp& lp,
                                       HighsSparseMatrix& scratch);

// The neutral model of a HighsLp.  The integrality is not read: an LP
// solve has none.  The object may keep entries past start_[num_col] after
// a column deletion; the model holds exactly the matrix's entries
// (LpModel::consistent).
void lpModelOf(const HighsLp& from, LpModel& to);
// The HighsLp of a neutral model (column-wise); the rvalue form moves the
// vectors and leaves `from` cleared.
void highsLpOf(const LpModel& from, HighsLp& to);
void highsLpOf(LpModel&& from, HighsLp& to);

// The object's basis as the neutral one: valid as the object's, exact
// unless alien, no payload.
void basisFromObject(const HighsBasis& from, LpBasis& to);
// A caller's basis handed to a solve as the neutral start: valid when the
// basis is valid or only useful, exact when valid and not alien (an alien
// or only useful basis may be singular or have the wrong number of basic
// variables; the engine repairs it), no payload.
void basisFromCaller(const HighsBasis& from, LpBasis& to);
// The neutral basis as the object's: valid as the neutral one, alien
// unless exact (any payload dropped; `useful` and the debug fields of `to`
// are left as they are).
void basisToObject(const LpBasis& from, HighsBasis& to);
// The statuses alone (the flags of `to` are left as they are).
void basisStatusesToObject(const LpBasis& from, HighsBasis& to);

}  // namespace lp_iface_conversions

#endif  // LP_IFACE_BEERS_HIGHS_CONVERSIONS_H_
