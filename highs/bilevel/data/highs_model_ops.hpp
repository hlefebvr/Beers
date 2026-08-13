// -----------------------------------------------------------------------------
/// @file
/// @brief  Free-function operations on a fork-native Highs / HighsLp.
///
///         These replace the (now deleted) highs::bilevel::util::BilevelModel
///         facade.  Each hgs_* free function is the exact native Highs/HighsLp
///         operation the old wrapper method performed; overloads are keyed by
///         arity so a uniform `recv.Method(...)` -> `hgs_method(recv, ...)`
///         rewrite is behaviour preserving.
///
///         Constraint sense ('<', '>', '=') and RHS are RECONSTRUCTED on demand
///         from the HighsLp row bounds (the same reconstruction the wrapper ran
///         once after read()).  For rows created with a single sense in
///         {<,>,=} -- the only rows this solver ever builds or reads -- the
///         reconstruction is bijective, so it is identical to the wrapper's
///         cached senses/RHS without any per-model cache.
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_DATA_HIGHS_MODEL_OPS_HPP
#define HIGHS_BILEVEL_DATA_HIGHS_MODEL_OPS_HPP 1

#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-parameter"
#include "Highs.h"
#pragma clang diagnostic pop

#include <vector>
#include <map>
#include <string>
#include <algorithm>
#include <limits>
#include <cstdio>
#include <cstdlib>
#include <unistd.h>

#include <bilevel/data/default_exception.hpp>
#include <bilevel/data/hgs_options.hpp>
#include <bilevel/data/solver_parameters.hpp>
#include <bilevel/data/mip_solver_exit_codes.hpp>

namespace highs::bilevel
{
  namespace util
  {
    // Several helpers below pass std::vector<int>::data() to HiGHS as
    // HighsInt*.  That is only sound while the two types have identical
    // layout; under HIGHSINT64=ON it would silently read 8 bytes per index
    // from a 4-byte-stride array.  Fail the build instead.
    static_assert(sizeof(HighsInt) == sizeof(int),
                  "bilevel model ops assume HighsInt == int; the "
                  "(HighsInt*) casts on std::vector<int>::data() are unsound "
                  "under HIGHSINT64=ON");

    // ------------------------------------------------------------------
    // constants (receiver-less)
    // ------------------------------------------------------------------
    inline constexpr char hgs_equal()          { return '='; }
    inline constexpr char hgs_less_equal()      { return '<'; }
    inline constexpr char hgs_greater_equal()   { return '>'; }
    inline constexpr char hgs_continuous()      { return 'C'; }
    inline constexpr char hgs_binary()          { return 'B'; }
    inline constexpr char hgs_integer()         { return 'I'; }
    inline constexpr int  hgs_maximize()        { return -1; }
    inline constexpr int  hgs_minimize()        { return 1; }
    inline double         hgs_infinity()        { return kHighsInf; }

    // ------------------------------------------------------------------
    // internal helpers
    // ------------------------------------------------------------------
    inline void hgs_check(HighsStatus status, const char* where)
    {
      if (status == HighsStatus::kError)
        throw highs::bilevel::util::DefaultException(
          std::string("HGS_MODEL_OPS::") + where,
          "HiGHS returned an error status");
    }

    inline void hgs_sense_to_bounds(char sense, double rhs, double& lb, double& ub)
    {
      if      (sense == '<') { lb = -kHighsInf; ub = rhs;       }
      else if (sense == '>') { lb = rhs;        ub = kHighsInf; }
      else                   { lb = rhs;        ub = rhs;       }
    }

    inline HighsVarType hgs_char_to_vartype(char type)
    {
      if (type == 'I' || type == 'B') return HighsVarType::kInteger;
      return HighsVarType::kContinuous;
    }

    inline char hgs_vartype_to_char(HighsVarType vtype)
    {
      switch (vtype)
        {
        case HighsVarType::kInteger:     return 'I';
        case HighsVarType::kSemiInteger: return 'I';
        default:                         return 'C';
        }
    }

    // Set output flags on a fresh Highs model (wrapper ctor default: off).
    inline void hgs_init(Highs& m, bool output = false)
    {
      m.setOptionValue("output_flag", output);
      m.setOptionValue("log_to_console", output);
    }

    // ------------------------------------------------------------------
    // sense / rhs reconstruction from row bounds (see file header)
    // ------------------------------------------------------------------
    inline char hgs_constr_sense(const Highs& m, int idx)
    {
      const HighsLp& lp = m.getLp();
      const double lo = lp.row_lower_[idx];
      const double hi = lp.row_upper_[idx];
      const bool lo_inf = lo <= -kHighsInf / 2;
      const bool hi_inf = hi >=  kHighsInf / 2;
      // A FREE row has no (sense, rhs) representation; mapping it to '=' 0
      // would force it to equal zero (silently over-constrained).  No
      // current producer creates free rows (HMpsFF drops non-objective N
      // rows), so fail loudly if one ever appears.
      if (lo_inf && hi_inf)
        throw highs::bilevel::util::DefaultException(
          "HGS_MODEL_OPS::constr_sense",
          "free row " + std::to_string(idx) +
            " has no sense/rhs representation");
      if (lo_inf)           return '<';
      if (hi_inf)           return '>';
      if (lo == hi)         return '=';
      return '<';
    }

    // True for a RANGED row: both bounds finite and different.  Such a row
    // cannot be represented by the single (sense, rhs) pair the two getters
    // below reconstruct -- they map it to '<' with rhs = row_upper, DROPPING
    // the lower side.  Callers that normalize senses must check this and
    // warn (see instance_loader.hpp).
    inline bool hgs_constr_is_ranged(const Highs& m, int idx)
    {
      const HighsLp& lp = m.getLp();
      const double lo = lp.row_lower_[idx];
      const double hi = lp.row_upper_[idx];
      const bool lo_inf = lo <= -kHighsInf / 2;
      const bool hi_inf = hi >=  kHighsInf / 2;
      return !lo_inf && !hi_inf && lo != hi;
    }

    inline double hgs_constr_rhs(const Highs& m, int idx)
    {
      const HighsLp& lp = m.getLp();
      const double lo = lp.row_lower_[idx];
      const double hi = lp.row_upper_[idx];
      const bool lo_inf = lo <= -kHighsInf / 2;
      const bool hi_inf = hi >=  kHighsInf / 2;
      if (lo_inf && hi_inf)
        throw highs::bilevel::util::DefaultException(
          "HGS_MODEL_OPS::constr_rhs",
          "free row " + std::to_string(idx) +
            " has no sense/rhs representation");
      if (lo_inf)           return hi;
      if (hi_inf)           return lo;
      if (lo == hi)         return lo;
      return hi;
    }

    // ------------------------------------------------------------------
    // scalar getters
    // ------------------------------------------------------------------
    inline int hgs_num_vars(const Highs& m)    { return int(m.getNumCol()); }
    inline int hgs_num_constrs(const Highs& m) { return int(m.getNumRow()); }

    inline double hgs_lb(const Highs& m, int idx) { return m.getLp().col_lower_[idx]; }
    inline double hgs_ub(const Highs& m, int idx) { return m.getLp().col_upper_[idx]; }
    inline double hgs_obj(const Highs& m, int idx){ return m.getLp().col_cost_[idx]; }

    // RHS getter (reconstructed); the setter is hgs_rhs(Highs&, int, double).
    inline double hgs_rhs(const Highs& m, int idx) { return hgs_constr_rhs(m, idx); }

    inline double hgs_x(const Highs& m, int idx)
    {
      const HighsSolution& sol = m.getSolution();
      if (idx >= int(sol.col_value.size()))
        throw highs::bilevel::util::DefaultException("HGS_MODEL_OPS", "X: index out of range");
      return sol.col_value[idx];
    }

    inline std::string hgs_var_name(const Highs& m, int idx)
    {
      std::string name;
      hgs_check(const_cast<Highs&>(m).getColName(idx, name), "VarName");
      return name;
    }

    inline std::string hgs_constr_name(const Highs& m, int idx)
    {
      std::string name;
      hgs_check(const_cast<Highs&>(m).getRowName(idx, name), "ConstrName");
      return name;
    }

    inline int hgs_constr_num_nz(const Highs& m, int idx)
    {
      HighsInt num_row, num_nz;
      const_cast<Highs&>(m).getRows(HighsInt(idx), HighsInt(idx), num_row,
                                    nullptr, nullptr, num_nz, nullptr, nullptr, nullptr);
      return int(num_nz);
    }

    inline void hgs_lhs(const Highs& m, int idx, int num_nz,
                        std::vector<int>& var_idxs, std::vector<double>& coeffs)
    {
      HighsInt num_row, numnz;
      std::vector<HighsInt> starts(2);
      var_idxs.resize(num_nz);
      coeffs.resize(num_nz);
      const_cast<Highs&>(m).getRows(HighsInt(idx), HighsInt(idx), num_row,
                                    nullptr, nullptr, numnz, starts.data(),
                                    (HighsInt*)var_idxs.data(), coeffs.data());
    }

    // Bulk row extraction (all rows in one Highs::getRows call).
    //
    // Highs::getRows(from,to,...) does O(num_row) internal bookkeeping
    // (building an index mask over ALL rows, see getSubVectorsTranspose in
    // HighsLpUtils.cpp) EVERY call, regardless of how many rows are actually
    // requested -- calling it once per row to get per-row nnz/lhs data (as
    // hgs_constr_num_nz/hgs_lhs above do) is therefore O(num_row^2), not
    // O(num_row). Fetching the full [0, num_row-1] range in a single call
    // pays that O(num_row) setup cost exactly once; num_nz(idx) and the
    // per-row slice are then O(1)/O(row nnz) lookups into the result below.
    struct HgsAllConstrsLhs
    {
      std::vector<int> row_start; // size num_row + 1
      std::vector<int> var_idxs;  // size total nnz
      std::vector<double> coeffs; // size total nnz
      int num_nz(int idx) const { return row_start[idx + 1] - row_start[idx]; }
    };

    inline HgsAllConstrsLhs hgs_all_constrs_lhs(const Highs& m)
    {
      HgsAllConstrsLhs result;
      const HighsInt num_row = const_cast<Highs&>(m).getNumRow();
      result.row_start.assign(size_t(num_row) + 1, 0);
      if (num_row == 0) return result;

      HighsInt num_row_out, num_nz;
      // pass 1: sizes only (start filled, index/value left null)
      const_cast<Highs&>(m).getRows(HighsInt(0), HighsInt(num_row - 1), num_row_out,
                                    nullptr, nullptr, num_nz,
                                    result.row_start.data(), nullptr, nullptr);
      result.var_idxs.resize(num_nz);
      result.coeffs.resize(num_nz);
      // pass 2: fill index/value now that buffers are sized
      const_cast<Highs&>(m).getRows(HighsInt(0), HighsInt(num_row - 1), num_row_out,
                                    nullptr, nullptr, num_nz,
                                    result.row_start.data(),
                                    (HighsInt*)result.var_idxs.data(),
                                    result.coeffs.data());
      // getRows only fills row_start[0..num_row-1] (the per-row start
      // offsets); it does NOT write a num_row+1'th sentinel entry, so the
      // last row's end boundary is only known via the separately-returned
      // total num_nz. Set it explicitly to make row_start a proper
      // (num_row+1)-length CSR array, as num_nz(idx) assumes.
      result.row_start[num_row] = num_nz;
      return result;
    }

    inline double hgs_slack(const Highs& m, int idx)
    {
      const HighsSolution& sol = m.getSolution();
      if (idx >= int(sol.row_value.size())) return 0.0;
      const double row_val = sol.row_value[idx];
      const char sense = hgs_constr_sense(m, idx);
      const double rhs  = hgs_constr_rhs(m, idx);
      if      (sense == '<') return rhs - row_val;
      else if (sense == '>') return row_val - rhs;
      else                   return 0.0;
    }

    inline double hgs_obj_val(const Highs& m)
    {
      return const_cast<Highs&>(m).getObjectiveValue();
    }

    inline double hgs_mip_dual_bound(const Highs& m)
    {
      double lb = -kHighsInf;
      const_cast<Highs&>(m).getInfoValue("mip_dual_bound", lb);
      return lb;
    }

    inline int64_t hgs_mip_node_count(const Highs& m)
    {
      int64_t n = 0;
      const_cast<Highs&>(m).getInfoValue("mip_node_count", n);
      return n;
    }

    inline int hgs_model_sense(const Highs& m)
    {
      ObjSense sense;
      const_cast<Highs&>(m).getObjectiveSense(sense);
      return (sense == ObjSense::kMaximize) ? -1 : 1;
    }

    inline char hgs_vtype(const Highs& m, int idx)
    {
      HighsVarType vtype;
      hgs_check(const_cast<Highs&>(m).getColIntegrality(HighsInt(idx), vtype), "VType get");
      return hgs_vartype_to_char(vtype);
    }

    inline bool hgs_is_qcp(const Highs&) { return false; }

    inline std::string hgs_version(const Highs& m)
    {
      return "HiGHS " + const_cast<Highs&>(m).version();
    }

    // Instance-free variant (the version is a build constant): lets the
    // config banner print before any model object exists.
    inline std::string hgs_version()
    {
      return std::string("HiGHS ") + highsVersion();
    }

    // ------------------------------------------------------------------
    // setters
    // ------------------------------------------------------------------
    inline void hgs_lb(Highs& m, int idx, double value)
    {
      hgs_check(m.changeColBounds(HighsInt(idx), value, m.getLp().col_upper_[idx]), "LB set");
    }

    inline void hgs_ub(Highs& m, int idx, double value)
    {
      hgs_check(m.changeColBounds(HighsInt(idx), m.getLp().col_lower_[idx], value), "UB set");
    }

    inline void hgs_obj_coeff(Highs& m, int idx, double value)
    {
      hgs_check(m.changeColCost(HighsInt(idx), value), "ObjCoeff set");
    }

    // batch objective set (wrapper ObjCoeffs(vector))
    inline void hgs_obj_coeffs(Highs& m, const std::vector<double>& coeffs)
    {
      HighsInt num_col = m.getNumCol();
      if ((HighsInt)coeffs.size() < num_col) num_col = (HighsInt)coeffs.size();
      if (num_col == 0) return;
      hgs_check(m.changeColsCost(0, num_col - 1, coeffs.data()), "ObjCoeffs set");
    }

    // Sparse objective set: only touches the given columns, O(idx.size())
    // instead of O(num_col) -- see Highs::changeColsCost(num_set_entries,
    // set, cost) / changeLpCosts, which loop over the SET, not the whole
    // model, when given a set (as opposed to an interval or mask). Used to
    // re-point a re-solved LP's objective at a new sparse row/column vector
    // without resetting -- and re-validating -- every other column's cost
    // on every call (see optimize_over in kkt_reformulation.hpp).
    inline void hgs_obj_coeffs_sparse(Highs& m, const std::vector<int>& idx,
                                      const std::vector<double>& val)
    {
      if (idx.empty()) return;
      hgs_check(m.changeColsCost(HighsInt(idx.size()), (const HighsInt*)idx.data(),
                                 val.data()),
               "ObjCoeffs sparse set");
    }

    // objective get (wrapper ObjCoeffs(num_vars))
    inline std::vector<double> hgs_obj_coeffs(Highs& m, int num_vars)
    {
      std::vector<double> coeffs(num_vars, 0.0);
      if (num_vars == 0) return coeffs;
      HighsInt num_col, num_nz;
      m.getCols(0, (HighsInt)num_vars - 1, num_col, coeffs.data(), nullptr, nullptr,
                num_nz, nullptr, nullptr, nullptr);
      return coeffs;
    }

    inline void hgs_model_sense(Highs& m, int model_sense)
    {
      ObjSense sense = (model_sense == -1) ? ObjSense::kMaximize : ObjSense::kMinimize;
      hgs_check(m.changeObjectiveSense(sense), "ModelSense set");
    }

    inline void hgs_vtype(Highs& m, int idx, char vtype)
    {
      hgs_check(m.changeColIntegrality(HighsInt(idx), hgs_char_to_vartype(vtype)), "VType set");
    }

    // Batched variant over a contiguous range [from, to]: ONE
    // changeColsIntegrality call. The per-column setter above is O(num_col)
    // PER CALL inside HiGHS (a full HighsOptions copy plus an isMip() scan
    // of the whole integrality vector), so a loop over it is O(num_col^2)
    // -- 400+ s of the supportcase19_0_100 build went into exactly that.
    //
    // PRECONDITION: only for models built by ModelBuilder (i.e. through
    // hgs_add_var/hgs_add_vars, whose hgs_char_to_vartype yields ONLY
    // kContinuous or kInteger). This writes `vtype` unconditionally over
    // the whole range, whereas the per-column loops it replaced read the
    // current type first and rewrote only integer/binary columns -- so on
    // a model that can hold kSemiContinuous or kImplicitInteger (e.g. one
    // filled by Highs::passModel or read from MPS) this would silently
    // clobber those types instead of preserving them.
    inline void hgs_vtype_range(Highs& m, int from, int to, char vtype)
    {
      if (to < from) return;
      std::vector<HighsVarType> types(size_t(to - from + 1),
                                      hgs_char_to_vartype(vtype));
      hgs_check(m.changeColsIntegrality(HighsInt(from), HighsInt(to),
                                        types.data()),
                "VType range set");
    }

    // Same batching for a NON-contiguous column set (one changeColsIntegrality
    // set call instead of one changeColIntegrality per column). Same
    // precondition as hgs_vtype_range above.
    //
    // The set overload sorts internally but REJECTS duplicates (its create()
    // reports kIndexCollectionCreateIllegalSetOrder, which hgs_check turns
    // into a throw), so deduplicate here rather than trusting every caller's
    // index list to be unique.
    inline void hgs_vtype_set(Highs& m, std::vector<int> cols, char vtype)
    {
      if (cols.empty()) return;
      std::sort(cols.begin(), cols.end());
      cols.erase(std::unique(cols.begin(), cols.end()), cols.end());
      std::vector<HighsVarType> types(cols.size(), hgs_char_to_vartype(vtype));
      hgs_check(m.changeColsIntegrality(HighsInt(cols.size()),
                                        (const HighsInt*)cols.data(),
                                        types.data()),
                "VType set-of-columns set");
    }

    inline void hgs_constr_sense(Highs& m, int idx, char sense)
    {
      const double rhs = hgs_constr_rhs(m, idx);
      double lb, ub;
      hgs_sense_to_bounds(sense, rhs, lb, ub);
      hgs_check(m.changeRowBounds(HighsInt(idx), lb, ub), "ConstrSense set");
    }

    inline void hgs_rhs(Highs& m, int idx, double rhs)
    {
      const char sense = hgs_constr_sense(m, idx);
      double lb, ub;
      hgs_sense_to_bounds(sense, rhs, lb, ub);
      hgs_check(m.changeRowBounds(HighsInt(idx), lb, ub), "RHS set");
    }

    // ------------------------------------------------------------------
    // model construction
    // ------------------------------------------------------------------
    inline void hgs_add_var(Highs& m, double lb, double ub, double obj, char type,
                            std::string name = "", int nz_num = 0,
                            const std::vector<int>& nz_ind = std::vector<int>(),
                            const std::vector<double>& nz_coeff = std::vector<double>())
    {
      const HighsInt* ind_ptr = nz_num > 0 ? (const HighsInt*)nz_ind.data() : nullptr;
      const double*   val_ptr = nz_num > 0 ? nz_coeff.data() : nullptr;
      hgs_check(m.addCol(obj, lb, ub, (HighsInt)nz_num, ind_ptr, val_ptr), "addVar");
      HighsInt col = m.getNumCol() - 1;
      if (type == 'I' || type == 'B')
        m.changeColIntegrality(col, HighsVarType::kInteger);
      if (!name.empty())
        m.passColName(col, name);
    }

    inline void hgs_add_vars(Highs& m, int numvars,
                             const std::vector<double>& lbs,
                             const std::vector<double>& ubs,
                             const std::vector<char>& types,
                             const std::vector<std::string>& names = std::vector<std::string>())
    {
      std::vector<double> costs(numvars, 0.0);
      hgs_check(m.addCols(numvars, costs.data(), lbs.data(), ubs.data(),
                          0, nullptr, nullptr, nullptr), "addVars");
      HighsInt base = m.getNumCol() - numvars;
      // Integrality in ONE batched call: the per-column setter is
      // O(num_col) inside HiGHS, so a per-column loop over a large block
      // is quadratic (see hgs_vtype_range).
      bool any_integer = false;
      std::vector<HighsVarType> vtypes(numvars, HighsVarType::kContinuous);
      for (int i = 0; i < numvars; ++i)
        if (types[i] == 'I' || types[i] == 'B')
          {
            vtypes[i] = HighsVarType::kInteger;
            any_integer = true;
          }
      if (any_integer)
        hgs_check(m.changeColsIntegrality(base, base + (HighsInt)numvars - 1,
                                          vtypes.data()),
                  "addVars integrality");
      for (int i = 0; i < numvars; ++i)
        if (!names.empty() && !names[i].empty())
          m.passColName(base + (HighsInt)i, names[i]);
    }

    inline void hgs_add_constr(Highs& m, int numnz, const std::vector<int>& var_idxs,
                               const std::vector<double>& coeffs, char sense, double rhs,
                               std::string name = "")
    {
      double lb, ub;
      hgs_sense_to_bounds(sense, rhs, lb, ub);
      hgs_check(m.addRow(lb, ub, (HighsInt)numnz, (const HighsInt*)var_idxs.data(),
                         coeffs.data()), "addConstr");
      if (!name.empty())
        m.passRowName(m.getNumRow() - 1, name);
    }

    inline void hgs_add_constrs(Highs& m, int numconstrs, int numnzs,
                                const std::vector<int>& row_begins,
                                const std::vector<int>& col_indices,
                                const std::vector<double>& coeffs,
                                const std::vector<char>& senses,
                                const std::vector<double>& rhs,
                                const std::vector<std::string>& names)
    {
      std::vector<double> lbs(numconstrs), ubs(numconstrs);
      for (int i = 0; i < numconstrs; ++i)
        hgs_sense_to_bounds(senses[i], rhs[i], lbs[i], ubs[i]);
      hgs_check(m.addRows(numconstrs, lbs.data(), ubs.data(), (HighsInt)numnzs,
                          (const HighsInt*)row_begins.data(),
                          (const HighsInt*)col_indices.data(), coeffs.data()), "addConstrs");
      HighsInt base = m.getNumRow() - numconstrs;
      for (int i = 0; i < numconstrs; ++i)
        if (!names.empty() && !names[i].empty())
          m.passRowName(base + (HighsInt)i, names[i]);
    }

    inline void hgs_add_qconstr(Highs&, int, const std::vector<int>&, const std::vector<double>&,
                                int, const std::vector<int>&, const std::vector<int>&,
                                const std::vector<double>&, char, double, std::string = "")
    {
      throw highs::bilevel::util::DefaultException(
        "HGS_MODEL_OPS", "addQConstr: HiGHS does not support quadratic constraints");
    }

    inline void hgs_remove_constr(Highs& m, int idx)
    {
      HighsInt i = (HighsInt)idx;
      hgs_check(m.deleteRows(1, &i), "removeConstr");
    }

    // ------------------------------------------------------------------
    // quadratic objective staging (preserved for correctness; unused on
    // LP-LP).  addQObjCoeffs merges (i,j,value) triplets into the model's
    // HiGHS (upper-triangular CSC) hessian immediately:
    //   diagonal (r==c): H[r,r] += 2*v ;  off-diagonal: H[min,max] += v.
    // ------------------------------------------------------------------
    inline void hgs_pass_hessian_from_map(Highs& m,
                                          const std::map<std::pair<HighsInt,HighsInt>,double>& hess)
    {
      HighsInt dim = m.getNumCol();
      if (dim == 0) return;
      HighsInt nnz = (HighsInt)hess.size();
      std::vector<HighsInt> starts(dim + 1, 0);
      std::vector<HighsInt> index(nnz);
      std::vector<double>   value(nnz);
      for (const auto& e : hess) starts[e.first.second + 1]++;
      for (HighsInt j = 0; j < dim; ++j) starts[j + 1] += starts[j];
      std::vector<HighsInt> col_pos(dim, 0);
      for (const auto& e : hess)
        {
          HighsInt r = e.first.first, c = e.first.second;
          HighsInt pos = starts[c] + col_pos[c];
          index[pos] = r; value[pos] = e.second; col_pos[c]++;
        }
      hgs_check(m.passHessian(dim, nnz, (HighsInt)HessianFormat::kTriangular,
                              starts.data(), index.data(), value.data()), "passHessian");
    }

    inline std::map<std::pair<HighsInt,HighsInt>,double> hgs_read_hessian(const Highs& m)
    {
      std::map<std::pair<HighsInt,HighsInt>,double> hess;
      const HighsHessian& h = m.getModel().hessian_;
      const HighsInt dim = h.dim_;
      for (HighsInt j = 0; j < dim; ++j)
        for (HighsInt k = h.start_[j]; k < h.start_[j + 1]; ++k)
          hess[{h.index_[k], j}] += h.value_[k];
      return hess;
    }

    inline void hgs_add_qobj_coeffs(Highs& m, const std::vector<int>& rows,
                                    const std::vector<int>& cols,
                                    const std::vector<double>& vals)
    {
      auto hess = hgs_read_hessian(m);
      for (std::size_t k = 0; k < vals.size(); ++k)
        {
          HighsInt r = (HighsInt)rows[k], c = (HighsInt)cols[k];
          if (r > c) std::swap(r, c);
          hess[{r, c}] += ((r == c) ? 2.0 : 1.0) * vals[k];
        }
      hgs_pass_hessian_from_map(m, hess);
    }

    inline void hgs_remove_qobj(Highs& m)
    {
      HighsInt dim = m.getNumCol();
      if (dim > 0)
        {
          std::vector<HighsInt> starts(dim + 1, 0);
          m.passHessian(dim, 0, (HighsInt)HessianFormat::kTriangular,
                        starts.data(), nullptr, nullptr);
        }
    }

    inline int hgs_num_qnzs(const Highs& m)
    {
      const HighsHessian& h = m.getModel().hessian_;
      return h.dim_ > 0 ? int(h.numNz()) : 0;
    }

    inline int hgs_num_qconstrs(const Highs&) { return 0; }

    // Quadratic objective read (wrapper QObjCoeffs): reconstruct (i,j,value)
    // triplets from the HiGHS triangular hessian (diagonal /2).  On LP-LP the
    // hessian is empty and this returns nothing.
    inline std::vector<double> hgs_qobj_coeffs(const Highs& m, int numQNZs,
                                               std::vector<int>& col_var_idxs,
                                               std::vector<int>& row_var_idxs)
    {
      std::vector<double> vals(numQNZs, 0.0);
      col_var_idxs.resize(numQNZs);
      row_var_idxs.resize(numQNZs);
      const HighsHessian& h = m.getModel().hessian_;
      const HighsInt dim = h.dim_;
      int pos = 0;
      for (HighsInt j = 0; j < dim && pos < numQNZs; ++j)
        for (HighsInt k = h.start_[j]; k < h.start_[j + 1] && pos < numQNZs; ++k)
          {
            HighsInt r = h.index_[k];
            row_var_idxs[pos] = r;
            col_var_idxs[pos] = j;
            vals[pos] = (r == j) ? 0.5 * h.value_[k] : h.value_[k];
            ++pos;
          }
      return vals;
    }

    inline void hgs_qconstr_num_nz(const Highs&, int, int&, int&)
    {
      throw highs::bilevel::util::DefaultException(
        "HGS_MODEL_OPS", "QConstrNumNZ: HiGHS does not support quadratic constraints");
    }
    inline void hgs_qlhs(const Highs&, int, int, std::vector<int>&, std::vector<double>&,
                         int, std::vector<int>&, std::vector<int>&, std::vector<double>&)
    {
      throw highs::bilevel::util::DefaultException(
        "HGS_MODEL_OPS", "QLHS: HiGHS does not support quadratic constraints");
    }
    inline char hgs_qcsense(const Highs&, int)
    {
      throw highs::bilevel::util::DefaultException(
        "HGS_MODEL_OPS", "QCSense: HiGHS does not support quadratic constraints");
    }

    // ------------------------------------------------------------------
    // options
    // ------------------------------------------------------------------
    inline void hgs_set_int_option(Highs& m, const std::string& name, HighsInt value)
    { m.setOptionValue(name, value); }
    inline void hgs_set_bool_option(Highs& m, const std::string& name, bool value)
    { m.setOptionValue(name, value); }
    inline void hgs_set_string_option(Highs& m, const std::string& name, const std::string& value)
    { m.setOptionValue(name, value); }

    inline std::string hgs_int_param_name(SolverIntParam name)
    {
      switch (name)
        {
        case SolverIntParam::OUTPUT_FLAG:    return "output_flag";
        case SolverIntParam::NUM_THREADS:    return "threads";
        case SolverIntParam::PRESOLVE:       return "presolve";
        case SolverIntParam::SOLUTION_LIMIT: return "mip_max_improving_sols";
        case SolverIntParam::NODE_LIMIT:     return "mip_max_nodes";
        case SolverIntParam::LP_METHOD:      return "simplex_strategy";
        default:                               return "";
        }
    }

    inline std::string hgs_real_param_name(SolverRealParam name)
    {
      switch (name)
        {
        case SolverRealParam::TIME_LIMIT:                return "time_limit";
        case SolverRealParam::FEASIBILITY_TOLERANCE:     return "primal_feasibility_tolerance";
        case SolverRealParam::INT_FEASIBILITY_TOLERANCE: return "mip_feasibility_tolerance";
        case SolverRealParam::BEST_OBJ_STOP:             return "objective_target";
        case SolverRealParam::CUTOFF:                    return "objective_bound";
        default:                                           return "";
        }
    }

    inline void hgs_param(Highs& m, SolverIntParam name, int val, bool output = true)
    {
      std::string param = hgs_int_param_name(name);
      if (param.empty()) return;
      if (name == SolverIntParam::OUTPUT_FLAG)
        {
          bool flag = (val != 0);
          m.setOptionValue("output_flag", flag);
          m.setOptionValue("log_to_console", flag);
        }
      else if (name == SolverIntParam::PRESOLVE)
        {
          m.setOptionValue("presolve", val != 0 ? "on" : "off");
        }
      else if (name == SolverIntParam::LP_METHOD)
        {
          if (val == 3)
            m.setOptionValue("solver", "ipm");
          else
            {
              m.setOptionValue("solver", (val == 0) ? "choose" : "simplex");
              HighsInt strategy = (val == 1) ? 4 : (val == 2) ? 1 : 0;
              m.setOptionValue("simplex_strategy", strategy);
            }
        }
      else
        {
          m.setOptionValue(param, (HighsInt)val);
        }
      if (output)
        std::cout << "Set parameter " << param << " to " << val << "." << std::endl;
    }

    inline void hgs_param(Highs& m, SolverRealParam name, double val, bool output = true)
    {
      std::string param = hgs_real_param_name(name);
      if (param.empty()) return;
      m.setOptionValue(param, (double)val);
      if (output)
        std::cout << "Set parameter " << param << " to " << val << "." << std::endl;
    }

    inline void hgs_configure(Highs& m, const HGSOptions& opts, bool output = true)
    {
      m.setOptionValue("primal_feasibility_tolerance", opts.feasibility_tol());
      if (output)
        std::cout << "Set parameter primal_feasibility_tolerance to "
                  << opts.feasibility_tol() << "." << std::endl;
      m.setOptionValue("mip_feasibility_tolerance", opts.int_feas_tol());
      if (output)
        std::cout << "Set parameter mip_feasibility_tolerance to "
                  << opts.int_feas_tol() << "." << std::endl;
      if (opts.num_threads() >= 0)
        {
          m.setOptionValue("threads", (HighsInt)opts.num_threads());
          if (output)
            std::cout << "Set parameter threads to " << opts.num_threads()
                      << "." << std::endl;
        }
      const std::string presolve_str = (opts.presolve() == 0) ? "off" : "on";
      m.setOptionValue("presolve", presolve_str);
      if (output)
        std::cout << "Set parameter presolve to " << presolve_str << "." << std::endl;
      if (output)
        {
          if (opts.cuts_factor()         != double(-1))  std::cout << "Warning: Cuts Factor cannot be set in HiGHS." << std::endl;
          if (opts.heuristic_time_perc() != double(-1))  std::cout << "Warning: Heuristic Time Percentage cannot be set in HiGHS." << std::endl;
          if (opts.pre_sos1_bigM()       != double(-1))  std::cout << "Warning: Pre SOS1 BigM cannot be set in HiGHS." << std::endl;
          if (opts.numeric_focus()       != int(-1))     std::cout << "Warning: Numeric Focus cannot be set in HiGHS." << std::endl;
          if (opts.mip_focus()           != int(-1))     std::cout << "Warning: MIP Focus cannot be set in HiGHS." << std::endl;
          if (opts.cb_presolved_model()  != int(-1))     std::cout << "Warning: CB Presolved Model cannot be set in HiGHS." << std::endl;
          if (opts.node_presolve()       != int(-1))     std::cout << "Warning: Node Presolve cannot be set in HiGHS." << std::endl;
          if (opts.repeat_presolve()     != int(-1))     std::cout << "Warning: Repeat Presolve cannot be set in HiGHS." << std::endl;
          if (opts.heuristic_node_freq() != int(-1))     std::cout << "Warning: Heuristic Node Frequency cannot be set in HiGHS." << std::endl;
        }
    }

    // ------------------------------------------------------------------
    // solve / io  (update() is a wrapper no-op: HiGHS updates lazily)
    // ------------------------------------------------------------------
    inline void hgs_update(Highs&) {}

    inline void hgs_optimize(Highs& m, const std::vector<double>& mip_start = std::vector<double>())
    {
      if (!mip_start.empty() && (HighsInt)mip_start.size() == m.getNumCol())
        {
          HighsSolution start;
          start.col_value = mip_start;
          start.value_valid = true;
          m.setSolution(start);
        }
      const HighsStatus rc = m.run();
      // kSolveError is a DIAGNOSED outcome, not an opaque failure: the MIP
      // solver sets it when the solution it would otherwise have reported as
      // optimal violates a complementarity pair of the original model (see
      // HighsMipSolver::cleanupSolve).  highsStatusFromHighsModelStatus maps
      // every *Error model status to HighsStatus::kError, so letting
      // hgs_check throw here would replace the solver's own verdict with
      // "HiGHS returned an error status" and skip the solving report
      // entirely.  Let it through instead: hgs_status turns kSolveError into
      // MIPSolverExitCode::NUMERIC, which the solver renders as "Numerical
      // trouble".  Every other error status still throws.
      if (const_cast<Highs&>(m).getModelStatus() == HighsModelStatus::kSolveError)
        return;
      hgs_check(rc, "optimize");
    }

    inline MIPSolverExitCode hgs_status(const Highs& m)
    {
      HighsModelStatus status = const_cast<Highs&>(m).getModelStatus();
      switch (status)
        {
        case HighsModelStatus::kNotset:                return MIPSolverExitCode::LOADED;
        case HighsModelStatus::kOptimal:               return MIPSolverExitCode::OPTIMAL;
        case HighsModelStatus::kInfeasible:            return MIPSolverExitCode::INFEASIBLE;
        case HighsModelStatus::kUnboundedOrInfeasible: return MIPSolverExitCode::INFEASIBLE_OR_UNBOUNDED;
        case HighsModelStatus::kUnbounded:             return MIPSolverExitCode::UNBOUNDED;
        case HighsModelStatus::kObjectiveBound:        return MIPSolverExitCode::USER_OBJ_LIMIT;
        case HighsModelStatus::kObjectiveTarget:       return MIPSolverExitCode::USER_OBJ_LIMIT;
        case HighsModelStatus::kTimeLimit:             return MIPSolverExitCode::TIME_LIMIT;
        case HighsModelStatus::kIterationLimit:        return MIPSolverExitCode::ITERATION_LIMIT;
        case HighsModelStatus::kSolutionLimit:         return MIPSolverExitCode::SOLUTION_LIMIT;
        case HighsModelStatus::kSolveError:            return MIPSolverExitCode::NUMERIC;
        case HighsModelStatus::kUnknown:               return MIPSolverExitCode::SUBOPTIMAL;
        default:
          throw highs::bilevel::util::DefaultException(
            "HGS_MODEL_OPS",
            std::string("Unknown HiGHS model status = ")
              + std::to_string(static_cast<int>(status)));
        }
    }

    // POSIX-shell single-quote: safe against spaces and metacharacters in
    // user-supplied paths handed to std::system.
    inline std::string hgs_shell_quote(const std::string& s)
    {
      std::string q;
      q.reserve(s.size() + 2);
      q += '\'';
      for (char c : s)
        {
          if (c == '\'') q += "'\\''";
          else q += c;
        }
      q += '\'';
      return q;
    }

    inline void hgs_read(Highs& m, std::string filename)
    {
      if (filename.size() >= 3 && filename.substr(filename.size() - 3) == ".gz")
        {
          // HiGHS reads .mps.gz natively when built with zlib; only fall
          // back to an external gunzip when that fails.
          if (m.readModel(filename) == HighsStatus::kOk) return;
          char tmp_base[] = "/tmp/highs_mps_XXXXXX";
          int fd = mkstemp(tmp_base);
          if (fd == -1)
            throw highs::bilevel::util::DefaultException("HGS_MODEL_OPS::read", "mkstemp failed");
          ::close(fd);
          std::string tmp_file = std::string(tmp_base) + ".mps";
          std::string cmd = "gunzip -c " + hgs_shell_quote(filename) + " > " +
                            hgs_shell_quote(tmp_file);
          int rc = std::system(cmd.c_str());
          if (rc != 0)
            {
              std::remove(tmp_base);
              throw highs::bilevel::util::DefaultException(
                "HGS_MODEL_OPS::read", "gunzip failed for " + filename);
            }
          HighsStatus status = m.readModel(tmp_file);
          std::remove(tmp_base);
          std::remove(tmp_file.c_str());
          hgs_check(status, "read");
        }
      else
        {
          hgs_check(m.readModel(filename), "read");
        }
    }

    inline void hgs_write(const Highs& m, std::string filename = "default.lp")
    {
      hgs_check(const_cast<Highs&>(m).writeModel(filename), "write");
    }

    // ------------------------------------------------------------------
    // complementarity registration (fork-native)
    // ------------------------------------------------------------------
    // at_upper selects which of s_col's own model bounds the s-side residual
    // is measured from (see Highs::addComplementarityPair): false keeps the
    // historic "value vs zero lower bound" semantic, true reads "s_col at
    // its UPPER bound, or lam_col == 0" -- a variable-bound complementarity
    // with no slack column and no defining row.
    inline void hgs_add_compl_pair(Highs& m, int s_col, int lam_col,
                                   bool at_upper = false)
    {
      hgs_check(m.addComplementarityPair((HighsInt)s_col, (HighsInt)lam_col,
                                         at_upper),
                "addComplementarityPair");
    }

    // at_upper selects which of `row`'s own bounds the residual is measured
    // from (see Highs::addComplementarityRowPair), mirroring the column-pair
    // helper above: 1 = upper (<= row), 0 = lower (>= row), -1 (default) =
    // infer from the row's bound structure.  Inference covers every row the
    // bilevel layer registers -- the loader normalizes each LL row to a
    // single sense -- so callers pass nothing.  A RANGED row must name its
    // side and takes one call per side.
    inline void hgs_add_compl_row_pair(Highs& m, int row, int lam_col,
                                       int at_upper = -1)
    {
      hgs_check(m.addComplementarityRowPair((HighsInt)row, (HighsInt)lam_col,
                                            (HighsInt)at_upper),
                "addComplementarityRowPair");
    }

    inline void hgs_add_product_triple(Highs& m, int z_col, int u_col, int num_nz,
                                       const std::vector<int>& index,
                                       const std::vector<double>& value,
                                       double expr_lb = -std::numeric_limits<double>::infinity(),
                                       double expr_ub =  std::numeric_limits<double>::infinity())
    {
      std::vector<HighsInt> idx(index.begin(), index.begin() + num_nz);
      hgs_check(m.addProductTriple((HighsInt)z_col, (HighsInt)u_col, (HighsInt)num_nz,
                                   idx.data(), value.data(), expr_lb, expr_ub),
                "addProductTriple");
    }

    inline void hgs_add_seeded_cut(Highs& m, int num_nz, const std::vector<int>& index,
                                   const std::vector<double>& value, double rhs)
    {
      std::vector<HighsInt> idx(index.begin(), index.begin() + num_nz);
      hgs_check(m.addSeededCut((HighsInt)num_nz, idx.data(), value.data(), rhs),
                "addSeededCut");
    }

    inline void hgs_clear_compl_data(Highs& m)
    {
      hgs_check(m.clearComplementarityData(), "clearComplementarityData");
    }

    inline void hgs_set_sd_template(Highs& m,
                                    const std::vector<int>& base_idx,
                                    const std::vector<double>& base_val,
                                    double base_const,
                                    const std::vector<int>& link_u,
                                    const std::vector<std::vector<int>>& link_expr_idx,
                                    const std::vector<std::vector<double>>& link_expr_val,
                                    const std::vector<double>& link_expr_lb,
                                    const std::vector<double>& link_expr_ub,
                                    const std::vector<double>& link_u_lb,
                                    const std::vector<double>& link_u_ub,
                                    std::shared_ptr<HighsLp::HighsSdBoundRefiner>
                                        refiner = nullptr,
                                    bool presolve_transform = false)
    {
      HighsLp::HighsSdTemplate t;
      t.refiner = std::move(refiner);
      t.presolve_transform = presolve_transform;
      t.base_index.assign(base_idx.begin(), base_idx.end());
      t.base_value.assign(base_val.begin(), base_val.end());
      t.base_const = base_const;
      t.links.reserve(link_u.size());
      for (std::size_t i = 0; i < link_u.size(); ++i)
        {
          HighsLp::HighsSdLink lk;
          lk.u_col = (HighsInt)link_u[i];
          lk.expr_index.assign(link_expr_idx[i].begin(), link_expr_idx[i].end());
          lk.expr_value.assign(link_expr_val[i].begin(), link_expr_val[i].end());
          lk.expr_lb = link_expr_lb[i];
          lk.expr_ub = link_expr_ub[i];
          lk.u_lb = link_u_lb[i];
          lk.u_ub = link_u_ub[i];
          t.links.push_back(std::move(lk));
        }
      hgs_check(m.setSdTemplate(t), "setSdTemplate");
    }

  } // namespace util
} // namespace highs::bilevel

#endif // HIGHS_BILEVEL_DATA_HIGHS_MODEL_OPS_HPP
