/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_MIP_CUT_SENSE_H_
#define BEERS_MIP_CUT_SENSE_H_

/// The sense in which a separator derived a cut, i.e. how the (inds, vals,
/// rhs) triple it hands to a cut sink is to be read.
///
/// WHY this is spelled out rather than left to convention: sinks store a
/// derived cut in their own internal form (HighsCutPool::addCut keeps
/// a'x <= rhs, an LP row is installed as a'x >= rhs), separators routinely
/// derive in the other one, and a triple handed to a sink unchanged installs
/// the NEGATION of the inequality that was proved.  Such a row is not caught
/// by any cut check: it is satisfied at the point it was separated at, so it
/// never looks violated -- it silently forbids the opposite half-space for a
/// whole subtree and yields a wrong "Optimal".  That bug shipped on default
/// paths (it was found in the since-deleted SD projected-cut separator).
///
/// So every sink takes the caller's sense as a REQUIRED argument -- no default
/// value, so a new call site cannot inherit the wrong one by omission -- and
/// each sink does its own normalization internally.  Callers state what they
/// derived; they never negate by hand.
enum class CutSense {
  kGe,  // a'x >= rhs
  kLe,  // a'x <= rhs
};

#endif
