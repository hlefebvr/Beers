/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef HIGHS_CUT_SENSE_H_
#define HIGHS_CUT_SENSE_H_

/// The sense in which a separator derived a cut, i.e. how the (inds, vals,
/// rhs) triple it hands to a cut sink is to be read.
///
/// WHY this is spelled out rather than left to convention: the two sinks that
/// accept a derived cut store it in OPPOSITE internal forms --
/// HighsCutPool::addCut keeps a'x <= rhs, HighsLpRelaxation::addLocalCut
/// installs an LP row a'x >= rhs.  Separators routinely feed both from one
/// derived triple, and a triple handed to the wrong sink unchanged installs
/// the NEGATION of the inequality that was proved.  Such a row is not caught
/// by any cut check: it is satisfied at the point it was separated at, so it
/// never looks violated -- it silently forbids the opposite half-space for a
/// whole subtree and yields a wrong "Optimal".  That bug shipped on default
/// paths (HighsSdProjectedCuts, HighsProductMcCormickCuts).
///
/// So every sink takes the caller's sense as a REQUIRED argument -- no default
/// value, so a new call site cannot inherit the wrong one by omission -- and
/// each sink does its own normalization internally.  Callers state what they
/// derived; they never negate by hand.
enum class HighsCutSense {
  kGe,  // a'x >= rhs
  kLe,  // a'x <= rhs
};

#endif
