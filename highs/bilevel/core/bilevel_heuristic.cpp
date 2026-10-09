// -----------------------------------------------------------------------------
/// @file
/// @brief  The convention helpers of BilevelHeuristicContext (see
///         bilevel_heuristic.h): the minimize-convention view of the follower
///         objective, the leader objective and the follower row activities,
///         computed from the instance AS STORED (dl in maximize convention,
///         follower rows `<=`), so a user heuristic never has to know either
///         convention.  Everything else in the context is answered by the
///         solver-side implementation (kkt_heuristics.cpp).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <bilevel/core/bilevel_heuristic.h>

namespace highs::bilevel
{
  std::vector<double>
  BilevelHeuristicContext::follower_objective_min() const
  {
    const InstanceData& d = instance();
    std::vector<double> c(d.ll_num_primal_vars, 0.0);
    // dl is stored in MAXIMIZE convention over the GLOBAL column index:
    // maximise dl.y  <=>  minimise (-dl).y
    for (int p = 0; p < d.dl.num_nonzeros(); ++p)
      {
        const int j = d.dl.index(p) - d.ul_num_primal_vars;
        if (j >= 0 && j < d.ll_num_primal_vars)
          c[j] -= d.dl.value(p);
      }
    return c;
  }

  double
  BilevelHeuristicContext::follower_objective_value_min(
    const std::vector<double>& xy) const
  {
    const InstanceData& d = instance();
    double v = 0.0;
    for (int p = 0; p < d.dl.num_nonzeros(); ++p)
      {
        const int j = d.dl.index(p);
        if (j >= 0 && j < int(xy.size()))
          v -= d.dl.value(p) * xy[j];
      }
    return v;
  }

  double
  BilevelHeuristicContext::leader_objective_value(
    const std::vector<double>& xy) const
  {
    const InstanceData& d = instance();
    double v = d.ul_obj_const;
    // cu / du are stored over the GLOBAL column index, already in the
    // leader's minimize convention (the KKT model's objective)
    for (int p = 0; p < d.cu.num_nonzeros(); ++p)
      {
        const int j = d.cu.index(p);
        if (j >= 0 && j < int(xy.size()))
          v += d.cu.value(p) * xy[j];
      }
    for (int p = 0; p < d.du.num_nonzeros(); ++p)
      {
        const int j = d.du.index(p);
        if (j >= 0 && j < int(xy.size()))
          v += d.du.value(p) * xy[j];
      }
    return v;
  }

  std::vector<double>
  BilevelHeuristicContext::follower_row_activity(
    const std::vector<double>& xy) const
  {
    const InstanceData& d = instance();
    const int r0 = d.ul_num_primal_constraints;
    std::vector<double> act(d.ll_num_primal_constraints, 0.0);
    auto add = [&](const ::highs::bilevel::util::SparseMatrix& M) {
      for (int p = 0; p < M.num_nonzeros(); ++p)
        {
          const int r = M.row(p) - r0;
          const int j = M.col(p);
          if (r >= 0 && r < int(act.size()) && j >= 0 && j < int(xy.size()))
            act[r] += M.value(p) * xy[j];
        }
    };
    add(d.C);
    add(d.D);
    return act;
  }

  std::vector<double>
  BilevelHeuristicContext::follower_rhs() const
  {
    const InstanceData& d = instance();
    const int r0 = d.ul_num_primal_constraints;
    std::vector<double> rhs(d.ll_num_primal_constraints, 0.0);
    for (int p = 0; p < d.b.num_nonzeros(); ++p)
      {
        const int r = d.b.index(p) - r0;
        if (r >= 0 && r < int(rhs.size()))
          rhs[r] = d.b.value(p);
      }
    return rhs;
  }

  char
  BilevelHeuristicContext::follower_row_sense(int r) const
  {
    const InstanceData& d = instance();
    const int g = d.ul_num_primal_constraints + r;
    if (r < 0 || g >= int(d.constraint_sense.size()))
      return '<';
    return d.constraint_sense[g];
  }

  std::vector<double>
  BilevelHeuristicContext::lp_leader() const
  {
    const std::vector<double>& z = lp_point();
    const int n = num_leader();
    if (int(z.size()) < n)
      return {};
    return std::vector<double>(z.begin(), z.begin() + n);
  }

  std::vector<double>
  BilevelHeuristicContext::lp_follower() const
  {
    const std::vector<double>& z = lp_point();
    const int a = num_leader(), b = num_primal();
    if (int(z.size()) < b)
      return {};
    return std::vector<double>(z.begin() + a, z.begin() + b);
  }

  std::vector<double>
  BilevelHeuristicContext::lp_duals() const
  {
    const std::vector<double>& z = lp_point();
    const int a = first_dual_col(), b = a + num_duals();
    if (a < 0 || int(z.size()) < b)
      return {};
    return std::vector<double>(z.begin() + a, z.begin() + b);
  }
}  // namespace highs::bilevel
