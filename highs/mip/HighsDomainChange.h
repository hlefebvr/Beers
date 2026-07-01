/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef HIGHS_DOMAIN_CHANGE_H_
#define HIGHS_DOMAIN_CHANGE_H_

#include "util/HighsInt.h"

enum class HighsBoundType { kLower, kUpper };

struct HighsDomainChange {
  double boundval;
  // Index of the affected entity: a column index normally, or a row index when
  // isRow is true (used for complementarity "row-active" branching, where one
  // child forces an inequality row to equality by tightening its slack side).
  HighsInt column;
  HighsBoundType boundtype;
  bool isRow;

  // C++11 has no aggregate init with default member initializers, so provide
  // constructors.  The 3-argument form keeps every existing
  // {boundval, column, boundtype} brace-init working with isRow == false.
  HighsDomainChange()
      : boundval(0.0),
        column(-1),
        boundtype(HighsBoundType::kLower),
        isRow(false) {}
  HighsDomainChange(double boundval_, HighsInt column_,
                    HighsBoundType boundtype_, bool isRow_ = false)
      : boundval(boundval_),
        column(column_),
        boundtype(boundtype_),
        isRow(isRow_) {}

  bool operator<(const HighsDomainChange& other) const {
    if ((int)isRow != (int)other.isRow) return (int)isRow < (int)other.isRow;
    if (column < other.column) return true;
    if (other.column < column) return false;
    if ((HighsInt)boundtype < (HighsInt)other.boundtype) return true;
    if ((HighsInt)other.boundtype < (HighsInt)boundtype) return false;
    if (boundval < other.boundval) return true;
    return false;
  }

  bool operator==(const HighsDomainChange& other) const {
    return boundtype == other.boundtype && column == other.column &&
           boundval == other.boundval && isRow == other.isRow;
  }

  bool operator!=(const HighsDomainChange& other) const {
    return boundtype != other.boundtype || column != other.column ||
           boundval != other.boundval || isRow != other.isRow;
  }
};

struct HighsSubstitution {
  HighsInt substcol;
  HighsInt staycol;
  double scale;
  double offset;
};

#endif
