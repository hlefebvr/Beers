// -----------------------------------------------------------------------------
/// @file
/// @brief  The structural implied-binary certificate of the exact
///         strong-duality rows:
///
///          - leader_binarization_certified(model, data, S): the structural
///            certificate that the leader polytope projected to the linking
///            vars is integral (box + laminar unit-cardinality rows).  Every
///            leg has a wrong-answer counterexample in
///            beers/check/TestSdCertRefusal.cpp.
///
///          - gated_network_covers_lower_level(data, S): the fingerprint
///            describes the whole lower level, the condition under which
///            its dual bounds (reachability, capacity) are used.
///
///         Both take the gated-network Consensus by const ref; the class's
///         consensus() cache stays where the cache lives.  The rows
///         themselves are built by KktReformulation::enable_sd_exact_mode.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_SD_EXACT_ROW_H
#define BEERS_SD_EXACT_ROW_H 1

#include <cmath>
#include <vector>

#include "Highs.h"

#include <beers/core/gated_network_structure.h>
#include <beers/data/highs_model_ops.h>
#include <beers/data/instance_data.h>
#include <beers/data/sparse_vector.hpp>

namespace beers { namespace core { namespace sd_exact {
  using Real         = double;
  using Index        = int;
  using Count        = int;
  using RealVector   = std::vector<Real>;
  using IndexVector  = std::vector<Index>;
  using InstanceData = beers::util::InstanceData;

      // Certificate that binarizing the linking leader vars is sound
      // (bilevel_sd_exact_row gates on this; the structure report reuses it as its
      // budget_polytope_integral input). The implied-binary theorem needs
      // the leader polytope PROJECTED TO THE LINKING VARS to be INTEGRAL;
      // the class certified here is box + a laminar family of
      // unit-coefficient cardinality rows with integral rhs (nested budgets
      // included), totally unimodular, hence integral vertices.  Checks
      // every leg of that claim: coverage, exact [0,1] boxes, the
      // laminar/unit/integral-rhs shape of every UL row touching a linking
      // var, and Phi integral with Phi <= n.  PURELY STRUCTURAL, by design:
      // declared variable types in data are never consulted.
      // Each guard has a concrete counterexample: see
      // beers/check/TestSdCertRefusal.cpp and docs/sd_capacity_bound.md.
      bool
      leader_binarization_certified(const Highs& model,
                                    const InstanceData& data,
                                    const gated_network::Consensus& S);


      // Whether the gated-network fingerprint describes the WHOLE lower
      // level: every objective-carrying follower column is a node column,
      // and every LL row besides the budget row and the capacity rows has
      // rhs 0 and no leader entry (the edge rows).  The dual bounds stated
      // for the fingerprint (reachability, capacity) are used only then.
      bool
      gated_network_covers_lower_level(const InstanceData& data,
                                       const gated_network::Consensus& S);
}}}  // namespace beers::core::sd_exact

#endif  // BEERS_SD_EXACT_ROW_H
