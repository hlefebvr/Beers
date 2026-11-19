// -----------------------------------------------------------------------------
/// @file
/// @brief  The pure leaves of the SD-exact machinery, extracted out of the
///         KktReformulation monolith (the second seam review backlog par.7
///         names -- SCOPE NOTE: the backlog's ~540-line estimate covered
///         add_exact_sd_row and the mode plumbing too, but those have since
///         grown stateful couplings (lambda oracle, capbound links, the
///         u_sd/link maps, both presolve objects) and STAY on the class;
///         what extracts cleanly is exactly what is pure):
///
///          - leader_binarization_certified(model, data, S): the structural
///            certificate that the leader polytope projected to the linking
///            vars is integral (box + laminar unit-cardinality rows).  Every
///            leg has a wrong-answer counterexample in
///            check/bilevel/TestSdCertRefusal.cpp.
///          - SdRowSpec + build_sd_row_spec(data, S): the family-shaped
///            description of the exact strong-duality row.
///
///         Both take the gated-network Consensus by const ref; the class's
///         consensus() cache stays where the cache lives.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_SD_EXACT_ROW_H
#define HIGHS_BILEVEL_SD_EXACT_ROW_H 1

#include <cmath>
#include <vector>

#include "Highs.h"

#include <bilevel/core/gated_network_structure.h>
#include <bilevel/data/highs_model_ops.h>
#include <bilevel/data/instance_data.h>
#include <bilevel/data/sparse_vector.hpp>

namespace highs::bilevel::core::sd_exact
{
  using Real         = double;
  using Index        = int;
  using Count        = int;
  using RealVector   = std::vector<Real>;
  using IndexVector  = std::vector<Index>;
  using InstanceData = highs::bilevel::util::InstanceData;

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
      // check/bilevel/TestSdCertRefusal.cpp and docs/sd_capacity_bound.md.
      bool
      leader_binarization_certified(const Highs& model,
                                    const InstanceData& data,
                                    const gated_network::Consensus& S);

      // ---------------------------------------------------------------------
      // Family-agnostic description of an exact-SD row: what varies between
      // structural families is DATA (which rows get a McCormick term, what
      // direct dual coefficient each row contributes, whether a follower-
      // side budget term exists, which follower vars to sum), not the row-
      // building MATH itself -- add_exact_sd_row() below is the single
      // shared builder; a build_sd_row_spec() overload turns a family's
      // Consensus into this common shape. gated-network is currently the
      // only such family, so the direct_coeff and linking_var < 0 paths are
      // presently unexercised; they are kept because they cost two lines in
      // the builder and make it total over any spec a future family emits.
      //   - follower_cols/follower_weights: sum_v w_v*a_v, one entry per
      //     DISTINCT follower var that appears in at least one linked row
      //     (weight = its LL objective coefficient).
      //   - rows: one entry per LL row contributing a dual term. direct_coeff
      //     is the coefficient on h_row that does NOT need McCormick (0 for
      //     gated-network's cap rows, since K=1 makes it vanish).
      //     linking_var is the leader column whose McCormick term ALSO
      //     contributes h_row's (1-x)-shaped part, or -1 if the row has no
      //     leader var at all -- direct_coeff-only in that case.
      //   - budget_row: LL row index of a follower-side cardinality budget
      //     (gated-network's Lambda), or -1 if the family has none.
      // ---------------------------------------------------------------------
      struct SdRowSpec
      {
        IndexVector follower_cols;
        RealVector  follower_weights;
        struct LinkedRow { Index row; Real direct_coeff; Index linking_var; };
        std::vector<LinkedRow> rows;
        Index budget_row = -1;
        // False when the spec cannot describe the whole lower level (see
        // build_sd_row_spec()'s completeness check). Callers must NOT build
        // a row from an ok == false spec.
        bool ok = true;
      };

      SdRowSpec
      build_sd_row_spec(const InstanceData& data,
                        const gated_network::Consensus& S);
}  // namespace highs::bilevel::core::sd_exact

#endif  // HIGHS_BILEVEL_SD_EXACT_ROW_H
