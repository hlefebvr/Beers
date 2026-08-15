// -----------------------------------------------------------------------------
/// @file
/// @brief  Shared per-LL-row view of the follower block: per-row leader (C)
///         and follower (D) entries plus the dense LL rhs, all in LOCAL row
///         indices r = global - ul_num_primal_constraints.
///
///         One assembly for the four consumers (ll_presolve,
///         gated_network_structure, bilevel_greedy, lambda_bound_derivation).
///         Entries whose remapped row index falls outside [0, n_ll) are
///         SKIPPED -- the guarded variant of the former hand copies, a pure
///         robustness upgrade.  Within a row, entries keep the matrix scan
///         order (the loader's matrices are row-sorted, so this preserves the
///         exact per-row order the copies produced).  The rhs scatter
///         accumulates (identical to assignment for the duplicate-free rhs
///         the loader produces).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_LL_ROW_VIEW_CCT
#define HIGHS_BILEVEL_LL_ROW_VIEW_CCT 1

#include <utility>
#include <vector>

#include <bilevel/data/instance_data.hpp>

namespace highs::bilevel
{
  namespace util
  {

    struct LLRowView
    {
      using Real  = double;
      using Index = int;
      using Entry = std::pair<Index, Real>;

      std::vector<std::vector<Entry>> C;    //< per LL row: leader-column entries
      std::vector<std::vector<Entry>> D;    //< per LL row: follower-column entries
      std::vector<Real>               rhs;  //< dense LL rhs
    };

    inline LLRowView
    build_ll_row_view(const InstanceData<double, int, int>& data)
    {
      using Index = LLRowView::Index;
      using Count = int;

      LLRowView view;
      const Index n_ll = data.ll_num_primal_constraints < 0
                           ? 0 : data.ll_num_primal_constraints;
      const Index ul_rows = data.ul_num_primal_constraints;
      view.C.assign(n_ll, {});
      view.D.assign(n_ll, {});
      view.rhs.assign(n_ll, 0.0);

      for (Count p = 0; p < data.C.num_nonzeros(); ++p)
        {
          const Index r = data.C.row(p) - ul_rows;
          if (r >= 0 && r < n_ll)
            view.C[r].push_back({data.C.col(p), data.C.value(p)});
        }
      for (Count p = 0; p < data.D.num_nonzeros(); ++p)
        {
          const Index r = data.D.row(p) - ul_rows;
          if (r >= 0 && r < n_ll)
            view.D[r].push_back({data.D.col(p), data.D.value(p)});
        }
      for (Count p = 0; p < data.b.num_nonzeros(); ++p)
        {
          const Index r = data.b.index(p) - ul_rows;
          if (r >= 0 && r < n_ll) view.rhs[r] += data.b.value(p);
        }
      return view;
    }

  } // namespace util
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_LL_ROW_VIEW_CCT

// Local Variables:
// mode:C++
// End:
