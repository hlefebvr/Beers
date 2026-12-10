// -----------------------------------------------------------------------------
/// @file
/// @brief  Who says that the linking leader columns are binary, for the
///         exact strong-duality rows:
///
///          - LinkingBinarity / linking_binarity(model, data, net): the
///            per-column answer the builder consumes, from two sources
///            (declared types; the structural implied-binary argument).
///
///          - NetworkFacts / network_facts(data, S): the facts about the
///            gated-network fingerprint that more than one consumer needs,
///            computed once.
///
///          - leader_binarization_certified(model, data, S): the structural
///            certificate that the leader polytope projected to the linking
///            vars is integral (box + laminar unit-cardinality rows).  Every
///            leg has a wrong-answer counterexample in
///            beers/check/TestSdCertRefusal.cpp.
///
///          - gated_network_covers_lower_level(data, S): the fingerprint
///            describes the whole lower level.
///
///         The rows themselves are built by
///         KktReformulation::enable_sd_exact_mode.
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
      // rhs 0 and no leader entry (the edge rows).  Needed wherever an
      // argument speaks about the follower problem as a whole: the implied
      // binarity of the linking columns (a follower row outside the network
      // with a leader entry makes follower feasibility depend on the leader
      // point, and the vertex argument is lost) and the capacity bound.
      bool
      gated_network_covers_lower_level(const InstanceData& data,
                                       const gated_network::Consensus& S);

      // The facts about the gated-network fingerprint that the binarity
      // source and the capacity links both read, computed once per instance
      // (KktReformulation::network_facts).
      struct NetworkFacts
      {
        // Consensus::ok: the strict fingerprint matched.
        bool fingerprint = false;
        // gated_network_covers_lower_level.
        bool covers_lower_level = false;
        // InstanceData::zero_sum_interdiction_certificate(): the leader's
        // objective is -ratio times the follower's on the follower columns.
        bool   zero_sum = false;
        double zero_sum_ratio = 0.0;
      };
      NetworkFacts
      network_facts(const InstanceData& data,
                    const gated_network::Consensus& S);

      // ---------------------------------------------------------------
      // Binarity of the linking leader columns, per column (by position in
      // data.linking_vars_idxs).  The exact strong-duality builder reads
      // this and nothing else about where binarity comes from.
      //
      //   is_binary[k]:      restricting column k to {0, 1} loses no
      //                      bilevel optimum of the model being built.
      //   declare_binary[k]: the model column is not a binary column yet;
      //                      a consumer that relies on is_binary[k] must
      //                      declare it binary.
      //   label:             the source, for the log line.
      //
      // Sources:
      //   Declared: the model column is an integer column with a box inside
      //             [0, 1].  A per-column fact.  Under lp-lp the model is
      //             relaxed, so no column answers.
      //   Implied:  an optimal leader point with binary linking columns
      //             exists.  Needs ALL of: the integral-polytope
      //             certificate (leader_binarization_certified), a zero-sum
      //             objective (the leader's objective is then concave in
      //             the linking columns, so an optimal vertex exists), and
      //             a network that is the whole lower level (the follower
      //             is then feasible at every leader point, so the leader's
      //             feasible set on the linking columns IS that polytope).
      //             The argument is about the whole linking block, so this
      //             source answers for all linking columns or for none; it
      //             cannot complete a model in which only some columns are
      //             declared unless it holds for all of them.
      // ---------------------------------------------------------------
      struct LinkingBinarity
      {
        std::vector<char> is_binary;
        std::vector<char> declare_binary;
        const char* label = "";
        bool all() const
        {
          if (is_binary.empty()) return false;
          for (const char b : is_binary)
            if (!b) return false;
          return true;
        }
      };
      LinkingBinarity
      linking_binarity(const Highs& model, const InstanceData& data,
                       const gated_network::Consensus& S,
                       const NetworkFacts& net);
}}}  // namespace beers::core::sd_exact

#endif  // BEERS_SD_EXACT_ROW_H
