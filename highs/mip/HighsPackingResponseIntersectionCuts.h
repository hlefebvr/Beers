#ifndef HIGHS_MIP_PACKING_RESPONSE_INTERSECTION_CUTS_H_
#define HIGHS_MIP_PACKING_RESPONSE_INTERSECTION_CUTS_H_

#include <cstddef>
#include <string>
#include <vector>

#include "lp_data/HighsLp.h"
#include "lp_iface/LpSolverTypes.h"

class HighsLpRelaxation;

namespace highs_packing_response_ic {
struct Facet {
  // CURRENT LP structural columns, in strictly increasing index order.
  // The free region is the intersection index/value * z < upper.
  std::vector<HighsInt> index;
  std::vector<double> value;
  double upper = 0.;
};
struct Settings {
  double time_limit = 2., min_margin = 1e-10, min_violation = 1e-7;
  double small_matrix_value = 1e-9, max_dynamism = 1e12;
  HighsInt max_facets = 2001, max_inverse_rows = 2000;
  size_t max_certificate_cells = 8000000;
  bool retain_certificate = false;
};
struct BranchCertificate {
  double basic_upper = 0., anchor_upper = 0., lower_rhs = 0.;
  double max_basic_residual = 0.;
  // Populated only on explicit request, in Cut::nonbasic_index order.
  std::vector<double> nonbasic_upper;
};
struct Cut {
  bool valid = false;
  // Globally valid in the INPUT LP domain: sum value*z[index] >= rhs.
  std::vector<HighsInt> index;
  std::vector<double> value;
  double rhs = 0., violation = 0., seconds = 0.;
  double min_branch_margin = 0.;
  HighsInt inverse_rows = 0;
  // Extended variables (structural columns, then actual row activities).
  std::vector<HighsInt> nonbasic_index;
  std::vector<double> alpha;
  std::vector<BranchCertificate> branches;
  std::string reason;
};

// Mathematical kernel. Input LP rows and boxes must be globally valid in
// the intended cut domain; all outside-free-set alternatives must be present
// in facets. E=[A,-I] acts on (structural z, row activities). Every arbitrary
// represented equality guide is independently repaired with global basic
// boxes; no inverse, LP status, or approximate tableau identity is trusted.
// A root-only caller may pool the result globally. A node-local input domain
// does NOT permit global pooling.
Cut certify_cut(const HighsLp& lp,
                const std::vector<LpBasisStatus>& column_status,
                const std::vector<LpBasisStatus>& row_status,
                const std::vector<Facet>& facets,
                const std::vector<std::vector<double>>& equality_guidance,
                const Settings& settings = Settings());

// Basis rows choose guides only; the mathematical kernel rechecks them.
// The caller owns root/global-domain and free-region proof/mapping guards.
// Includes all structural and logical nonbasic coordinates. No LP solve.
Cut generate_cut(HighsLpRelaxation& lp, const std::vector<Facet>& facets,
                 const Settings& settings = Settings());
}  // namespace highs_packing_response_ic
#endif
