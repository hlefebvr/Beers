// -----------------------------------------------------------------------------
/// @file
/// @brief  C++ wrapper for HiGHS
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef HIGHS_BILEVEL_DATA_BILEVEL_MODEL_HPP
#define HIGHS_BILEVEL_DATA_BILEVEL_MODEL_HPP 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------

#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wunused-parameter"
#include "Highs.h"
#pragma clang diagnostic pop

#include <vector>
#include <map>
#include <memory>
#include <algorithm>
#include <iostream>
#include <cstdio>
#include <unistd.h>

#include <bilevel/data/pbc.hpp>
#include <bilevel/data/default_exception.hpp>
#include <bilevel/data/solver_parameters.hpp>
#include <bilevel/data/hgs_options.hpp>
#include <bilevel/data/mip_solver_exit_codes.hpp>


// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace bilevel_solver
{
  namespace util
  {
    // set HiGHS specific types
    using HGS_Real      = double;
    using HGS_IntValue  = int;
    using HGS_Dimension = int;
    using HGS_Count     = int;

    /**
     * @brief  C++ wrapper for HiGHS
     *
     * Basis status integer encoding (compatible with Gurobi convention):
     *   0  = BASIC
     *  -1  = NONBASIC_LOWER
     *  -2  = NONBASIC_UPPER
     *  -3  = SUPERBASIC (maps to HighsBasisStatus::kZero)
     *
     * Constraint sense encoding: '<', '>', '=' (same as Gurobi/CPLEX).
     * HiGHS uses row bounds [lower, upper]; this wrapper converts between
     * the two representations, storing original senses/RHS locally.
     *
     * Quadratic objective:  HiGHS interprets the Hessian H as 0.5*x'Hx.
     * Gurobi-style triplets (r, c, v) represent v*x_r*x_c, so:
     *   diagonal (r==c): H[r,r] = 2*v
     *   off-diagonal:    H[min(r,c), max(r,c)] = v
     */
    class BilevelModel
    {
    public:

      /** @name  Type definitions. */
      //@{
      using Real            = double;
      using IntValue        = int;
      using Dimension       = int;
      using Count           = int;
      using Index           = int;
      using Solver_Options  = HGS_Options;

      using Real_Vector     = std::vector<Real>;
      using IntValue_Vector = std::vector<IntValue>;
      using Index_Vector    = std::vector<Index>;
      using Count_Vector    = std::vector<Count>;
      using Char_Vector     = std::vector<char>;
      using String_Vector   = std::vector<std::string>;
      //@}

      /**
       *  @brief  Constructor.
       */
      BilevelModel(bool output=false)
	: M_highs(new Highs())
      {
	M_highs->setOptionValue("output_flag", output);
	M_highs->setOptionValue("log_to_console", output);
      }

      /**
       * @brief  Copy constructor — creates an independent model copy.
       * Required so Bound_Tightener can pass wrappers by value.
       */
      BilevelModel(const BilevelModel& other)
	: M_highs(new Highs())
	, M_constr_senses(other.M_constr_senses)
	, M_constr_rhs(other.M_constr_rhs)
	, M_q_rows(other.M_q_rows)
	, M_q_cols(other.M_q_cols)
	, M_q_vals(other.M_q_vals)
	, M_has_quad_obj(other.M_has_quad_obj)
	, M_is_mip(other.M_is_mip)
	, M_mip_start(other.M_mip_start)
      {
	M_highs->setOptionValue("output_flag", false);
	M_highs->setOptionValue("log_to_console", false);
	M_highs->passModel(other.M_highs->getModel());
      }

      /** @name Input/output stuff */
      //@{
      void
      read(std::string filename)

      {
	// HiGHS may lack zlib support; decompress .gz files via a system pipe.
	// The temp file needs a .mps extension so HiGHS identifies the format.
	if (filename.size() >= 3 &&
	    filename.substr(filename.size() - 3) == ".gz")
	  {
	    char tmp_base[] = "/tmp/highs_mps_XXXXXX";
	    int fd = mkstemp(tmp_base);
	    if (fd == -1)
	      throw bilevel_solver::util::Default_Exception(
		"HGS_C_WRAPPER::read", "mkstemp failed");
	    ::close(fd);
	    std::string tmp_file = std::string(tmp_base) + ".mps";
	    std::string cmd = "gunzip -c " + filename + " > " + tmp_file;
	    int rc = std::system(cmd.c_str());
	    if (rc != 0)
	      {
		std::remove(tmp_base);
		throw bilevel_solver::util::Default_Exception(
		  "HGS_C_WRAPPER::read", "gunzip failed for " + filename);
	      }
	    HighsStatus status = M_highs->readModel(tmp_file);
	    std::remove(tmp_base);
	    std::remove(tmp_file.c_str());
	    M_error_handling(status, "read");
	  }
	else
	  {
	    HighsStatus status = M_highs->readModel(filename);
	    M_error_handling(status, "read");
	  }
	M_sync_from_model();
      }

      void
      write(std::string filename="default.lp")
	const
      {
	HighsStatus status = const_cast<Highs*>(M_highs.get())->writeModel(filename);
	M_error_handling(status, "write");
      }
      //@}


      /** @name  General model methods */
      //@{
      void
      reset()
      const

      {
	HighsStatus status = const_cast<Highs*>(M_highs.get())->clearSolver();
	M_error_handling(status, "reset");
      }

      void
      update()

      {
	// HiGHS updates lazily; no explicit update step needed.
      }

      void
      optimize()

      {
	if (M_has_quad_obj)
	  M_pass_hessian();
	if (!M_mip_start.empty() &&
	    (HighsInt)M_mip_start.size() == M_highs->getNumCol())
	  {
	    HighsSolution start;
	    start.col_value = M_mip_start;
	    start.value_valid = true;
	    M_highs->setSolution(start);
	  }
	HighsStatus status = M_highs->run();
	M_error_handling(status, "optimize");
      }

      void
      terminate()

      {
	// HiGHS does not expose an async terminate(); set a zero time limit so
	// the next call to optimize() returns immediately.
	M_highs->setOptionValue("time_limit", 0.0);
      }

      void
      close()

      {
	M_highs->clearModel();
	M_constr_senses.clear();
	M_constr_rhs.clear();
	M_q_rows.clear();
	M_q_cols.clear();
	M_q_vals.clear();
	M_has_quad_obj = false;
	M_is_mip       = false;
	M_mip_start.clear();
      }
      //@}


      /** @name Model build methods. */
      //@{
      void
      addVar(Real lb,
	     Real ub,
	     Real obj,
	     char type,
	     std::string name="",
	     Count nz_num=0,
	     const Index_Vector& nz_ind = Index_Vector(),
	     const Real_Vector& nz_coeff = Real_Vector())

      {
	const HighsInt* ind_ptr = nz_num > 0 ? (const HighsInt*)nz_ind.data() : nullptr;
	const double*   val_ptr = nz_num > 0 ? nz_coeff.data() : nullptr;
	HighsStatus status = M_highs->addCol(obj, lb, ub, (HighsInt)nz_num, ind_ptr, val_ptr);
	M_error_handling(status, "addVar");

	HighsInt col = M_highs->getNumCol() - 1;

	if (type == 'I' || type == 'B')
	  {
	    M_highs->changeColIntegrality(col, HighsVarType::kInteger);
	    M_is_mip = true;
	  }

	if (!name.empty())
	  M_highs->passColName(col, name);
      }

      void
      addVars(Dimension numvars,
	      const Real_Vector& lbs,
	      const Real_Vector& ubs,
	      const Char_Vector& types,
	      const String_Vector& names=String_Vector())

      {
	std::vector<double> costs(numvars, 0.0);
	HighsStatus status = M_highs->addCols(numvars, costs.data(), lbs.data(), ubs.data(),
					     0, nullptr, nullptr, nullptr);
	M_error_handling(status, "addVars");

	HighsInt base = M_highs->getNumCol() - numvars;
	for (Index i = 0; i < numvars; ++i)
	  {
	    if (types[i] == 'I' || types[i] == 'B')
	      {
		M_highs->changeColIntegrality(base + (HighsInt)i, HighsVarType::kInteger);
		M_is_mip = true;
	      }
	    if (!names.empty() && !names[i].empty())
	      M_highs->passColName(base + (HighsInt)i, names[i]);
	  }
      }

      void
      addConstr(Count numnz,
		const Index_Vector& var_idxs,
		const Real_Vector& coeffs,
		char sense,
		Real rhs,
		std::string name="")

      {
	double lb, ub;
	M_sense_to_bounds(sense, rhs, lb, ub);
	HighsStatus status = M_highs->addRow(lb, ub, (HighsInt)numnz,
					    (const HighsInt*)var_idxs.data(),
					    coeffs.data());
	M_error_handling(status, "addConstr");

	M_constr_senses.push_back(sense);
	M_constr_rhs.push_back(rhs);

	if (!name.empty())
	  {
	    HighsInt row = M_highs->getNumRow() - 1;
	    M_highs->passRowName(row, name);
	  }
      }

      void
      addConstrs(Dimension numconstrs,
		 Count numnzs,
		 const Count_Vector& row_begins,
		 const Index_Vector& col_indices,
		 const Real_Vector& coeffs,
		 const Char_Vector& senses,
		 const Real_Vector& rhs,
		 const String_Vector& names)

      {
	std::vector<double> lbs(numconstrs), ubs(numconstrs);
	for (Index i = 0; i < numconstrs; ++i)
	  {
	    M_sense_to_bounds(senses[i], rhs[i], lbs[i], ubs[i]);
	    M_constr_senses.push_back(senses[i]);
	    M_constr_rhs.push_back(rhs[i]);
	  }

	HighsStatus status = M_highs->addRows(numconstrs, lbs.data(), ubs.data(),
					     (HighsInt)numnzs,
					     (const HighsInt*)row_begins.data(),
					     (const HighsInt*)col_indices.data(),
					     coeffs.data());
	M_error_handling(status, "addConstrs");

	HighsInt base = M_highs->getNumRow() - numconstrs;
	for (Index i = 0; i < numconstrs; ++i)
	  if (!names.empty() && !names[i].empty())
	    M_highs->passRowName(base + (HighsInt)i, names[i]);
      }

      void
      addQConstr(Count /*num_lnz*/,
		 const Index_Vector& /*l_var_idxs*/,
		 const Real_Vector& /*l_coeffs*/,
		 Count /*num_qnz*/,
		 const Index_Vector& /*q_row_var_idxs*/,
		 const Index_Vector& /*q_col_var_idxs*/,
		 const Real_Vector& /*q_coeffs*/,
		 char /*sense*/,
		 Real /*rhs*/,
		 std::string /*constr_name*/ = "")

      {
	throw Default_Exception("HGS_C_Wrapper",
				"addQConstr: HiGHS does not support quadratic constraints");
      }

      void
      addSOS(Count /*num_members*/,
	     const IntValue /*sos_type*/,
	     const Index_Vector& /*sos_idxs*/,
	     const Real_Vector& /*sos_weights*/)

      {
	throw Default_Exception("HGS_C_Wrapper",
				"addSOS: HiGHS does not support SOS constraints");
      }

      void
      addSOSs(Dimension /*num_sos*/,
	      Count /*num_members*/,
	      const IntValue_Vector& /*sos_types*/,
	      const Count_Vector& /*sos_begins*/,
	      const Index_Vector& /*sos_idxs*/,
	      const Real_Vector& /*sos_weights*/)

      {
	throw Default_Exception("HGS_C_Wrapper",
				"addSOSs: HiGHS does not support SOS constraints");
      }

#ifdef HGS_HAS_COMPLEMENTARITY
      // Only available when linked against the bilevel HiGHS fork (submodule),
      // which adds Highs::addComplementarityPair.  Vanilla HiGHS lacks it, so
      // this method is compiled out for the KKT/PADM solvers.
      void
      addComplementarityPair(Index s_col, Index lam_col)
      {
	HighsStatus status = M_highs->addComplementarityPair(
	  (HighsInt)s_col, (HighsInt)lam_col);
	M_error_handling(status, "addComplementarityPair");
      }

      // Row-based complementarity: residual of inequality `row` perp `lam_col`.
      void
      addComplementarityRowPair(Index row, Index lam_col)
      {
	HighsStatus status = M_highs->addComplementarityRowPair(
	  (HighsInt)row, (HighsInt)lam_col);
	M_error_handling(status, "addComplementarityRowPair");
      }

      // Product link z = u * (a'x) for node-local bound tightening of z.
      // Requires presolve off and MIP restarts disabled (no index remap).
      void
      addProductTriple(Index z_col, Index u_col, Count num_nz,
		       const Index_Vector& index, const Real_Vector& value,
		       Real expr_lb = -std::numeric_limits<Real>::infinity(),
		       Real expr_ub = std::numeric_limits<Real>::infinity())
      {
	std::vector<HighsInt> idx(index.begin(), index.begin() + num_nz);
	HighsStatus status = M_highs->addProductTriple(
	  (HighsInt)z_col, (HighsInt)u_col, (HighsInt)num_nz,
	  idx.data(), value.data(), expr_lb, expr_ub);
	M_error_handling(status, "addProductTriple");
      }

      // Seeded cut a'x <= rhs, feasibility-valid in this model's column
      // space; remapped into the presolved space and pooled by the MIP
      // solver (dropped if presolve removed or transformed a support col).
      void
      addSeededCut(Count num_nz, const Index_Vector& index,
		   const Real_Vector& value, Real rhs)
      {
	std::vector<HighsInt> idx(index.begin(), index.begin() + num_nz);
	HighsStatus status = M_highs->addSeededCut(
	  (HighsInt)num_nz, idx.data(), value.data(), rhs);
	M_error_handling(status, "addSeededCut");
      }

      // Clear all complementarity metadata (pairs, product triples, seeded
      // cuts): required on model copies that must solve as plain LPs.
      void
      clearComplementarityData()
      {
	HighsStatus status = M_highs->clearComplementarityData();
	M_error_handling(status, "clearComplementarityData");
      }

      // Install a strong-duality projected-cut template: base linear form
      // (base_idx/base_val/base_const) plus per-link data (u_col, expr,
      // valid expr bounds).  HighsSdProjectedCuts separates z-free McCormick
      // cuts from it on demand.
      void
      setSdTemplate(const Index_Vector& base_idx, const Real_Vector& base_val,
		    Real base_const,
		    const std::vector<Index>& link_u,
		    const std::vector<Index_Vector>& link_expr_idx,
		    const std::vector<Real_Vector>& link_expr_val,
		    const Real_Vector& link_expr_lb,
		    const Real_Vector& link_expr_ub,
		    const Real_Vector& link_u_lb,
		    const Real_Vector& link_u_ub)
      {
	HighsLp::HighsSdTemplate t;
	t.base_index.assign(base_idx.begin(), base_idx.end());
	t.base_value.assign(base_val.begin(), base_val.end());
	t.base_const = base_const;
	t.links.reserve(link_u.size());
	for (Count i = 0; i < (Count)link_u.size(); ++i)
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
	HighsStatus status = M_highs->setSdTemplate(t);
	M_error_handling(status, "setSdTemplate");
      }
#endif

      Real
      MIPDualBound() const
      {
	double lb = -kHighsInf;
	M_highs->getInfoValue("mip_dual_bound", lb);
	return Real(lb);
      }

      int64_t
      MIPNodeCount() const
      {
	int64_t n = 0;
	M_highs->getInfoValue("mip_node_count", n);
	return n;
      }

      void
      setIntOption(const std::string& name, HighsInt value)
      {
	M_highs->setOptionValue(name, value);
      }

      void
      setBoolOption(const std::string& name, bool value)
      {
	M_highs->setOptionValue(name, value);
      }

      void
      setStringOption(const std::string& name, const std::string& value)
      {
	M_highs->setOptionValue(name, value);
      }

      void
      addQObjCoeffs(const Index_Vector& rows,
		    const Index_Vector& cols,
		    const Real_Vector& vals)

      {
	for (std::size_t k = 0; k < vals.size(); ++k)
	  {
	    M_q_rows.push_back((HighsInt)rows[k]);
	    M_q_cols.push_back((HighsInt)cols[k]);
	    M_q_vals.push_back(vals[k]);
	  }
	M_has_quad_obj = true;
      }

      void
      chgCoeffs(const Index_Vector& constraint_idxs,
		const Index_Vector& var_idxs,
		const Real_Vector& coeffs)

      {
	for (std::size_t k = 0; k < coeffs.size(); ++k)
	  {
	    HighsStatus status = M_highs->changeCoeff((HighsInt)constraint_idxs[k],
						     (HighsInt)var_idxs[k],
						     coeffs[k]);
	    M_error_handling(status, "chgCoeffs");
	  }
      }

      void
      removeVar(Index var_idx)

      {
	HighsInt idx = (HighsInt)var_idx;
	HighsStatus status = M_highs->deleteVars(1, &idx);
	M_error_handling(status, "removeVar");
      }

      void
      removeConstr(Index const_idx)

      {
	HighsInt idx = (HighsInt)const_idx;
	HighsStatus status = M_highs->deleteRows(1, &idx);
	M_error_handling(status, "removeConstr");
	if (const_idx < (Index)M_constr_senses.size())
	  {
	    M_constr_senses.erase(M_constr_senses.begin() + const_idx);
	    M_constr_rhs.erase(M_constr_rhs.begin() + const_idx);
	  }
      }

      void
      removeQConstr(Index /*q_const_idx*/)

      {
	throw Default_Exception("HGS_C_Wrapper",
				"removeQConstr: HiGHS does not support quadratic constraints");
      }

      void
      removeQObj()

      {
	M_q_rows.clear();
	M_q_cols.clear();
	M_q_vals.clear();
	M_has_quad_obj = false;
	// Clear the hessian in HiGHS by passing an empty one
	HighsInt dim = M_highs->getNumCol();
	if (dim > 0)
	  {
	    std::vector<HighsInt> starts(dim + 1, 0);
	    M_highs->passHessian(dim, 0,
				(HighsInt)HessianFormat::kTriangular,
				starts.data(), nullptr, nullptr);
	  }
      }

      void
      removeSOS(Index /*sos_idx*/)

      {
	throw Default_Exception("HGS_C_Wrapper",
				"removeSOS: HiGHS does not support SOS constraints");
      }
      //@}


      /** @name  Set model attributes. */
      //@{
      void
      VType(Index idx, char vtype)

      {
	HighsVarType htype = M_char_to_vartype(vtype);
	HighsStatus status = M_highs->changeColIntegrality((HighsInt)idx, htype);
	M_error_handling(status, "VType set");
	if (vtype == 'I' || vtype == 'B') M_is_mip = true;
      }

      void
      VBasis(Index idx, IntValue vbasis)

      {
	HighsBasis basis = M_highs->getBasis();
	if (idx < (Index)basis.col_status.size())
	  basis.col_status[idx] = M_int_to_basis_status(vbasis);
	basis.valid = false;
	basis.alien = true;
	M_highs->setBasis(basis);
      }

      void
      LB(Index idx, Real value)

      {
	HighsInt num_col, num_nz;
	double cost, lb, ub;
	M_highs->getCols((HighsInt)idx, (HighsInt)idx,
			num_col, &cost, &lb, &ub,
			num_nz, nullptr, nullptr, nullptr);
	HighsStatus status = M_highs->changeColBounds((HighsInt)idx, value, ub);
	M_error_handling(status, "LB set");
      }

      void
      UB(Index idx, Real value)

      {
	HighsInt num_col, num_nz;
	double cost, lb, ub;
	M_highs->getCols((HighsInt)idx, (HighsInt)idx,
			num_col, &cost, &lb, &ub,
			num_nz, nullptr, nullptr, nullptr);
	HighsStatus status = M_highs->changeColBounds((HighsInt)idx, lb, value);
	M_error_handling(status, "UB set");
      }

      void
      Start(Index idx, Real value)

      {
	HighsInt num_col = M_highs->getNumCol();
	if (M_mip_start.empty())
	  M_mip_start.assign(num_col, kHighsInf);
	if (idx < num_col)
	  M_mip_start[idx] = value;
      }

      void
      Start(Real_Vector values)

      {
	M_mip_start = values;
      }

      void
      BranchPriority(Index /*idx*/, IntValue /*priority*/)

      {
	// HiGHS does not support user branch priorities.
      }

      void
      Obj(Index idx, Real coeff)

      {
	HighsStatus status = M_highs->changeColCost((HighsInt)idx, coeff);
	M_error_handling(status, "Obj set");
      }

      void
      ConstrSense(Index idx, char sense)

      {
	if (idx < (Index)M_constr_senses.size())
	  {
	    M_constr_senses[idx] = sense;
	    double rhs = M_constr_rhs[idx];
	    double lb, ub;
	    M_sense_to_bounds(sense, rhs, lb, ub);
	    HighsStatus status = M_highs->changeRowBounds((HighsInt)idx, lb, ub);
	    M_error_handling(status, "ConstrSense set");
	  }
      }

      void
      RHS(Index idx, Real rhs)

      {
	if (idx < (Index)M_constr_rhs.size())
	  {
	    M_constr_rhs[idx] = rhs;
	    char sense = M_constr_senses[idx];
	    double lb, ub;
	    M_sense_to_bounds(sense, rhs, lb, ub);
	    HighsStatus status = M_highs->changeRowBounds((HighsInt)idx, lb, ub);
	    M_error_handling(status, "RHS set");
	  }
      }

      void
      CBasis(Index idx, IntValue cbasis)

      {
	HighsBasis basis = M_highs->getBasis();
	if (idx < (Index)basis.row_status.size())
	  basis.row_status[idx] = M_int_to_basis_status(cbasis);
	basis.valid = false;
	basis.alien = true;
	M_highs->setBasis(basis);
      }

      // Sparse single-coefficient objective update (HiGHS-wrapper-specific,
      // used by the Slater aux LPs to flip small objectives without paying
      // num_col changeColCost calls per solve).
      void
      ObjCoeff(Index idx, Real value)
      {
	HighsStatus status = M_highs->changeColCost((HighsInt)idx, value);
	M_error_handling(status, "ObjCoeff set");
      }

      void
      ObjCoeffs(const Real_Vector& coeffs)

      {
	HighsInt num_col = M_highs->getNumCol();
	if ((HighsInt)coeffs.size() < num_col) num_col = (HighsInt)coeffs.size();
	if (num_col == 0) return;
	// batch interval form: one interface call instead of one per column
	HighsStatus status = M_highs->changeColsCost(0, num_col - 1, coeffs.data());
	M_error_handling(status, "ObjCoeffs set");
      }

      void
      ModelSense(IntValue model_sense)

      {
	// Convention: 1 = minimize, -1 = maximize (same as Gurobi)
	ObjSense sense = (model_sense == -1) ? ObjSense::kMaximize : ObjSense::kMinimize;
	HighsStatus status = M_highs->changeObjectiveSense(sense);
	M_error_handling(status, "ModelSense set");
      }
      //@}


      /** @name  Get attributes. */
      //@{
      char
      VType(Index idx)
	const

      {
	HighsVarType vtype;
	HighsStatus status = M_highs->getColIntegrality((HighsInt)idx, vtype);
	M_error_handling(status, "VType get");
	return M_vartype_to_char(vtype);
      }

      IntValue
      VBasis(Index idx)
	const

      {
	const HighsBasis& basis = M_highs->getBasis();
	if (idx >= (Index)basis.col_status.size())
	  return IntValue(-1); // NONBASIC_LOWER as default
	return M_basis_status_to_int(basis.col_status[idx]);
      }

      Real
      LB(Index idx)
	const

      {
	HighsInt num_col, num_nz;
	double cost = 0, lb = 0, ub = 0;
	const_cast<Highs*>(M_highs.get())->getCols((HighsInt)idx, (HighsInt)idx,
					    num_col, &cost, &lb, &ub,
					    num_nz, nullptr, nullptr, nullptr);
	return Real(lb);
      }

      Real
      UB(Index idx)
	const

      {
	HighsInt num_col, num_nz;
	double cost = 0, lb = 0, ub = 0;
	const_cast<Highs*>(M_highs.get())->getCols((HighsInt)idx, (HighsInt)idx,
					    num_col, &cost, &lb, &ub,
					    num_nz, nullptr, nullptr, nullptr);
	return Real(ub);
      }

      Real
      Obj(Index idx)
	const

      {
	HighsInt num_col, num_nz;
	double cost = 0, lb = 0, ub = 0;
	const_cast<Highs*>(M_highs.get())->getCols((HighsInt)idx, (HighsInt)idx,
					    num_col, &cost, &lb, &ub,
					    num_nz, nullptr, nullptr, nullptr);
	return Real(cost);
      }

      Real
      X(Index idx)
	const

      {
	const HighsSolution& sol = M_highs->getSolution();
	if (idx >= (Index)sol.col_value.size())
	  throw Default_Exception("HGS_C_Wrapper", "X: index out of range");
	return Real(sol.col_value[idx]);
      }

      Real
      Xn(Index idx)
	const

      {
	// HiGHS does not support a solution pool; return the primary solution
	return X(idx);
      }

      std::string
      VarName(Index idx)
	const

      {
	std::string name;
	HighsStatus status = M_highs->getColName((HighsInt)idx, name);
	M_error_handling(status, "VarName");
	return name;
      }

      Count
      ConstrNumNZ(Index idx)
	const

      {
	HighsInt num_row, num_nz;
	const_cast<Highs*>(M_highs.get())->getRows((HighsInt)idx, (HighsInt)idx,
					    num_row, nullptr, nullptr,
					    num_nz, nullptr, nullptr, nullptr);
	return Count(num_nz);
      }

      void
      LHS(Index idx,
	  Count num_nz,
	  Index_Vector& var_idxs,
	  Real_Vector& coeffs)
	const

      {
	HighsInt num_row, numnz;
	std::vector<HighsInt> starts(2);
	var_idxs.resize(num_nz);
	coeffs.resize(num_nz);
	const_cast<Highs*>(M_highs.get())->getRows((HighsInt)idx, (HighsInt)idx,
					    num_row,
					    nullptr, nullptr,
					    numnz,
					    starts.data(),
					    (HighsInt*)var_idxs.data(),
					    coeffs.data());
      }

      char
      ConstrSense(Index idx)
	const

      {
	if (idx < (Index)M_constr_senses.size())
	  return M_constr_senses[idx];
	return '=';
      }

      Real
      RHS(Index idx)
	const

      {
	if (idx < (Index)M_constr_rhs.size())
	  return Real(M_constr_rhs[idx]);
	return Real(0);
      }

      std::string
      ConstrName(Index idx)
	const

      {
	std::string name;
	HighsStatus status = M_highs->getRowName((HighsInt)idx, name);
	M_error_handling(status, "ConstrName");
	return name;
      }

      Real
      Slack(Index idx)
	const

      {
	const HighsSolution& sol = M_highs->getSolution();
	if (idx >= (Index)sol.row_value.size())
	  return Real(0);
	double row_val = sol.row_value[idx];
	if (idx < (Index)M_constr_rhs.size())
	  {
	    char   sense = M_constr_senses[idx];
	    double rhs   = M_constr_rhs[idx];
	    if      (sense == '<') return Real(rhs - row_val);
	    else if (sense == '>') return Real(row_val - rhs);
	    else                   return Real(0.0);
	  }
	return Real(0);
      }

      IntValue
      CBasis(Index idx)
	const

      {
	const HighsBasis& basis = M_highs->getBasis();
	if (idx >= (Index)basis.row_status.size())
	  return IntValue(-1);
	return M_basis_status_to_int(basis.row_status[idx]);
      }

      void
      QConstrNumNZ(Index /*idx*/,
		   Count& /*num_lnz*/,
		   Count& /*num_qnz*/)
	const

      {
	throw Default_Exception("HGS_C_Wrapper",
				"QConstrNumNZ: HiGHS does not support quadratic constraints");
      }

      void
      QLHS(Index /*idx*/,
	   Count /*num_lnz*/,
	   Index_Vector& /*l_var_idxs*/,
	   Real_Vector& /*l_coeffs*/,
	   Count /*num_qnz*/,
	   Index_Vector& /*q_row_var_idxs*/,
	   Index_Vector& /*q_col_var_idxs*/,
	   Real_Vector& /*q_coeffs*/)
	const

      {
	throw Default_Exception("HGS_C_Wrapper",
				"QLHS: HiGHS does not support quadratic constraints");
      }

      char
      QCSense(Index /*idx*/)
	const

      {
	throw Default_Exception("HGS_C_Wrapper",
				"QCSense: HiGHS does not support quadratic constraints");
	return '=';
      }

      Dimension
      NumVars()
	const

      {
	return Dimension(M_highs->getNumCol());
      }

      Dimension
      NumConstrs()
	const

      {
	return Dimension(M_highs->getNumRow());
      }

      Dimension
      NumQConstrs()
	const

      {
	return Dimension(0);
      }

      Dimension
      NumSOS()
	const

      {
	return Dimension(0);
      }

      Count
      NumQNZs()
	const

      {
	return Count(M_q_vals.size());
      }

      Real_Vector
      ObjCoeffs(Dimension num_vars)

      {
	Real_Vector coeffs(num_vars, 0.0);
	if (num_vars == 0) return coeffs;
	HighsInt num_col, num_nz;
	M_highs->getCols(0, (HighsInt)num_vars - 1,
			num_col, coeffs.data(), nullptr, nullptr,
			num_nz, nullptr, nullptr, nullptr);
	return coeffs;
      }

      Real_Vector
      QObjCoeffs(Count numQNZs,
		 Index_Vector& col_var_idxs,
		 Index_Vector& row_var_idxs)

      {
	// Return locally stored quadratic coefficients
	HighsInt n = std::min((HighsInt)numQNZs, (HighsInt)M_q_vals.size());
	Real_Vector vals(numQNZs, 0.0);
	col_var_idxs.resize(numQNZs);
	row_var_idxs.resize(numQNZs);
	for (HighsInt k = 0; k < n; ++k)
	  {
	    row_var_idxs[k] = M_q_rows[k];
	    col_var_idxs[k] = M_q_cols[k];
	    vals[k]         = M_q_vals[k];
	  }
	return vals;
      }

      Real
      MinObjCoeff()
	const

      {
	HighsInt num_col = M_highs->getNumCol();
	if (num_col == 0) return Real(0);
	std::vector<double> costs(num_col);
	HighsInt nc, num_nz;
	const_cast<Highs*>(M_highs.get())->getCols(0, num_col - 1,
					    nc, costs.data(), nullptr, nullptr,
					    num_nz, nullptr, nullptr, nullptr);
	return Real(*std::min_element(costs.begin(), costs.end()));
      }

      Real
      MaxObjCoeff()
	const

      {
	HighsInt num_col = M_highs->getNumCol();
	if (num_col == 0) return Real(0);
	std::vector<double> costs(num_col);
	HighsInt nc, num_nz;
	const_cast<Highs*>(M_highs.get())->getCols(0, num_col - 1,
					    nc, costs.data(), nullptr, nullptr,
					    num_nz, nullptr, nullptr, nullptr);
	return Real(*std::max_element(costs.begin(), costs.end()));
      }

      bool
      isQCP()
	const

      {
	return false; // HiGHS does not support QCP
      }

      bool
      isMIP()
	const

      {
	return M_is_mip;
      }

      IntValue
      ModelSense()
	const

      {
	ObjSense sense;
	M_highs->getObjectiveSense(sense);
	// Convention: 1 = minimize, -1 = maximize
	return (sense == ObjSense::kMaximize) ? IntValue(-1) : IntValue(1);
      }

      Count
      SolCount()
	const

      {
	const HighsSolution& sol = M_highs->getSolution();
	return Count(sol.col_value.empty() ? 0 : 1);
      }

      Real
      ObjVal()
	const

      {
	return Real(M_highs->getObjectiveValue());
      }

      Real
      BestBound()
	const

      {
	// HiGHS does not expose a best bound attribute directly.
	// For MIP: approximate via mip_gap = (primal - dual) / |primal|
	// => dual = primal - mip_gap * |primal|
	double obj = M_highs->getObjectiveValue();
	if (!M_is_mip || M_highs->getModelStatus() == HighsModelStatus::kOptimal)
	  return Real(obj);
	double gap = 0.0;
	M_highs->getInfoValue("mip_gap", gap);
	if (gap >= 1e30) return Real(-kHighsInf); // no bound yet
	ObjSense sense;
	M_highs->getObjectiveSense(sense);
	if (sense == ObjSense::kMinimize)
	  return Real(obj - gap * std::abs(obj));
	else
	  return Real(obj + gap * std::abs(obj));
      }

      Real
      MIPGap()
	const

      {
	double gap = 0.0;
	M_highs->getInfoValue("mip_gap", gap);
	return Real(gap);
      }

      MIP_Solver_Exit_Code
      Status()
	const

      {
	HighsModelStatus status = M_highs->getModelStatus();
	switch (status)
	  {
	  case HighsModelStatus::kNotset:
	    return MIP_Solver_Exit_Code::LOADED;
	  case HighsModelStatus::kOptimal:
	    return MIP_Solver_Exit_Code::OPTIMAL;
	  case HighsModelStatus::kInfeasible:
	    return MIP_Solver_Exit_Code::INFEASIBLE;
	  case HighsModelStatus::kUnboundedOrInfeasible:
	    return MIP_Solver_Exit_Code::INFEASIBLE_OR_UNBOUNDED;
	  case HighsModelStatus::kUnbounded:
	    return MIP_Solver_Exit_Code::UNBOUNDED;
	  case HighsModelStatus::kObjectiveBound:
	    return MIP_Solver_Exit_Code::USER_OBJ_LIMIT;
	  case HighsModelStatus::kObjectiveTarget:
	    return MIP_Solver_Exit_Code::USER_OBJ_LIMIT;
	  case HighsModelStatus::kTimeLimit:
	    return MIP_Solver_Exit_Code::TIME_LIMIT;
	  case HighsModelStatus::kIterationLimit:
	    return MIP_Solver_Exit_Code::ITERATION_LIMIT;
	  case HighsModelStatus::kSolutionLimit:
	    return MIP_Solver_Exit_Code::SOLUTION_LIMIT;
	  case HighsModelStatus::kSolveError:
	    return MIP_Solver_Exit_Code::NUMERIC;
	  case HighsModelStatus::kUnknown:
	    return MIP_Solver_Exit_Code::SUBOPTIMAL;
	  default:
	    {
	      std::string msg = std::string("Unknown HiGHS model status = ")
		+ std::to_string(static_cast<int>(status));
	      throw Default_Exception("HGS_C_Wrapper", msg);
	    }
	  }
      }

      Real
      Runtime()
	const

      {
	return Real(M_highs->getRunTime());
      }

      Count
      NodeCount()
	const

      {
	int64_t node_count = 0;
	M_highs->getInfoValue("mip_node_count", node_count);
	return Count(node_count);
      }

      Real
      maxBoundVio()
	const

      {
	const HighsSolution& sol = M_highs->getSolution();
	HighsInt num_col = M_highs->getNumCol();
	double max_vio = 0.0;
	for (HighsInt i = 0; i < num_col && i < (HighsInt)sol.col_value.size(); ++i)
	  {
	    double lb_i = LB(i), ub_i = UB(i);
	    double vio = std::max(lb_i - sol.col_value[i],
				 sol.col_value[i] - ub_i);
	    max_vio = std::max(max_vio, std::max(0.0, vio));
	  }
	return Real(max_vio);
      }

      Real
      maxIntFeasVio()
	const

      {
	if (!M_is_mip) return Real(0.0);
	double max_vio = 0.0;
	M_highs->getInfoValue("max_integrality_violation", max_vio);
	return Real(max_vio);
      }

      Real
      maxConstrVio()
	const

      {
	double max_vio = 0.0;
	M_highs->getInfoValue("max_primal_infeasibility", max_vio);
	return Real(max_vio);
      }
      //@}

      /**  @name Set parameters */
      //@{
      void
      configure(const Solver_Options& opts, bool output=true)

      {
	// Feasibility tolerance
	M_highs->setOptionValue("primal_feasibility_tolerance", opts.feasibility_tol());
	if (output)
	  std::cout << "Set parameter primal_feasibility_tolerance to "
		    << opts.feasibility_tol() << "." << std::endl;

	// MIP integrality tolerance
	M_highs->setOptionValue("mip_feasibility_tolerance", opts.int_feas_tol());
	if (output)
	  std::cout << "Set parameter mip_feasibility_tolerance to "
		    << opts.int_feas_tol() << "." << std::endl;

	// Threads
	if (opts.num_threads() >= 0)
	  {
	    M_highs->setOptionValue("threads", (HighsInt)opts.num_threads());
	    if (output)
	      std::cout << "Set parameter threads to "
			<< opts.num_threads() << "." << std::endl;
	  }

	// Presolve
	const std::string presolve_str = (opts.presolve() == 0) ? "off" : "on";
	M_highs->setOptionValue("presolve", presolve_str);
	if (output)
	  std::cout << "Set parameter presolve to " << presolve_str << "." << std::endl;

	if (output)
	  {
	    if (opts.cuts_factor()         != Real(-1))     std::cout << "Warning: Cuts Factor cannot be set in HiGHS." << std::endl;
	    if (opts.heuristic_time_perc() != Real(-1))     std::cout << "Warning: Heuristic Time Percentage cannot be set in HiGHS." << std::endl;
	    if (opts.pre_sos1_bigM()       != Real(-1))     std::cout << "Warning: Pre SOS1 BigM cannot be set in HiGHS." << std::endl;
	    if (opts.numeric_focus()       != IntValue(-1)) std::cout << "Warning: Numeric Focus cannot be set in HiGHS." << std::endl;
	    if (opts.mip_focus()           != IntValue(-1)) std::cout << "Warning: MIP Focus cannot be set in HiGHS." << std::endl;
	    if (opts.cb_presolved_model()  != IntValue(-1)) std::cout << "Warning: CB Presolved Model cannot be set in HiGHS." << std::endl;
	    if (opts.node_presolve()       != IntValue(-1)) std::cout << "Warning: Node Presolve cannot be set in HiGHS." << std::endl;
	    if (opts.repeat_presolve()     != IntValue(-1)) std::cout << "Warning: Repeat Presolve cannot be set in HiGHS." << std::endl;
	    if (opts.heuristic_node_freq() != IntValue(-1)) std::cout << "Warning: Heuristic Node Frequency cannot be set in HiGHS." << std::endl;
	  }
      }

      void
      Param(Solver_Int_Param name, IntValue val, bool output=true)

      {
	std::string param = M_get_hgs_int_param(name);
	if (param.empty()) return; // silently ignore unsupported params

	if (name == Solver_Int_Param::OUTPUT_FLAG)
	  {
	    bool flag = (val != 0);
	    M_highs->setOptionValue("output_flag", flag);
	    M_highs->setOptionValue("log_to_console", flag);
	  }
	else if (name == Solver_Int_Param::PRESOLVE)
	  {
	    M_highs->setOptionValue("presolve", val != 0 ? "on" : "off");
	  }
	else if (name == Solver_Int_Param::LP_METHOD)
	  {
	    // generic convention: 0 auto, 1 primal simplex, 2 dual simplex, 3 barrier
	    if (val == 3)
	      M_highs->setOptionValue("solver", "ipm");
	    else
	      {
		M_highs->setOptionValue("solver", (val == 0) ? "choose" : "simplex");
		// HiGHS simplex_strategy: 0 choose, 1 dual, 4 primal
		HighsInt strategy = (val == 1) ? 4 : (val == 2) ? 1 : 0;
		M_highs->setOptionValue("simplex_strategy", strategy);
	      }
	  }
	else
	  {
	    M_highs->setOptionValue(param, (HighsInt)val);
	  }

	if (output)
	  std::cout << "Set parameter " << param << " to " << val << "." << std::endl;
      }

      void
      Param(Solver_Real_Param name, Real val, bool output=true)

      {
	std::string param = M_get_hgs_real_param(name);
	if (param.empty()) return; // silently ignore unsupported params

	M_highs->setOptionValue(param, (double)val);

	if (output)
	  std::cout << "Set parameter " << param << " to " << val << "." << std::endl;
      }
      //@}

      /** @name  Get Parameters. */
      //@{
      IntValue
      Param(Solver_Int_Param name)
	const
      {
	std::string param = M_get_hgs_int_param(name);
	if (param.empty()) return IntValue(0);

	if (name == Solver_Int_Param::OUTPUT_FLAG)
	  {
	    bool val = false;
	    M_highs->getOptionValue("output_flag", val);
	    return IntValue(val ? 1 : 0);
	  }
	else if (name == Solver_Int_Param::PRESOLVE)
	  {
	    std::string val;
	    M_highs->getOptionValue("presolve", val);
	    return IntValue(val == "off" ? 0 : 1);
	  }
	else
	  {
	    HighsInt val = 0;
	    M_highs->getOptionValue(param, val);
	    return IntValue(val);
	  }
      }

      Real
      Param(Solver_Real_Param name)
	const
      {
	std::string param = M_get_hgs_real_param(name);
	if (param.empty()) return Real(0.0);

	double val = 0.0;
	M_highs->getOptionValue(param, val);
	return Real(val);
      }
      //@}

      /** @name Getter for constants */
      //@{
      IntValue  maximize()	      const  { return IntValue(-1); }
      IntValue  minimize()	      const  { return IntValue(1); }
      Real      infinity()	      const  { return Real(kHighsInf); }
      IntValue  sos_type_1()	      const  { return IntValue(1); }
      char      less_equal()	      const  { return '<'; }
      char      greater_equal()	      const  { return '>'; }
      char      equal()		      const  { return '='; }
      char      continuous()	      const  { return 'C'; }
      char      binary()	      const  { return 'B'; }
      char      integer()	      const  { return 'I'; }
      IntValue  basic()		      const  { return IntValue(0); }
      IntValue  nonbasic_lower()      const  { return IntValue(-1); }
      IntValue  nonbasic_upper()      const  { return IntValue(-2); }
      IntValue  superbasic()	      const  { return IntValue(-3); }
      //@}

      /** @name Get the solver name and version. */
      std::string
      version()
	const

      {
	return "HiGHS " + M_highs->version();
      }

      /**
       *  @brief  Access the underlying HiGHS instance.
       *
       *  Needed for HiGHS-specific features the generic wrapper interface
       *  does not cover (e.g. callback registration).
       */
      Highs&
      raw_highs()
      {
	return *M_highs;
      }


    private:

      void
      M_sense_to_bounds(char sense, double rhs, double& lb, double& ub)
	const
      {
	if      (sense == '<') { lb = -kHighsInf; ub = rhs;       }
	else if (sense == '>') { lb = rhs;        ub = kHighsInf; }
	else                   { lb = rhs;        ub = rhs;        }
      }

      HighsVarType
      M_char_to_vartype(char type)
	const
      {
	if (type == 'I' || type == 'B') return HighsVarType::kInteger;
	return HighsVarType::kContinuous;
      }

      char
      M_vartype_to_char(HighsVarType vtype)
	const
      {
	switch (vtype)
	  {
	  case HighsVarType::kInteger:      return 'I';
	  case HighsVarType::kSemiInteger:  return 'I';
	  default:                          return 'C';
	  }
      }

      HighsBasisStatus
      M_int_to_basis_status(IntValue v)
	const
      {
	switch (v)
	  {
	  case  0: return HighsBasisStatus::kBasic;
	  case -1: return HighsBasisStatus::kLower;
	  case -2: return HighsBasisStatus::kUpper;
	  case -3: return HighsBasisStatus::kZero;
	  default: return HighsBasisStatus::kNonbasic;
	  }
      }

      IntValue
      M_basis_status_to_int(HighsBasisStatus bs)
	const
      {
	switch (bs)
	  {
	  case HighsBasisStatus::kBasic:    return IntValue(0);
	  case HighsBasisStatus::kLower:    return IntValue(-1);
	  case HighsBasisStatus::kUpper:    return IntValue(-2);
	  case HighsBasisStatus::kZero:     return IntValue(-3);
	  case HighsBasisStatus::kNonbasic: return IntValue(-1);
	  default:                          return IntValue(-1);
	  }
      }

      // Build HiGHS upper-triangular CSC Hessian from accumulated triplets.
      //
      // Gurobi interpretation:  objective += val * x[row] * x[col]
      // HiGHS interpretation:   objective += 0.5 * x' * H * x
      //
      // Conversion (for a symmetric matrix stored in upper-triangular form):
      //   diagonal (r == c):  H[r,r]  = 2 * val  (0.5 * H[r,r] * xr^2 = val * xr^2)
      //   off-diagonal:       H[r',c'] = val      (upper-tri r' <= c',
      //                                             0.5*(H[r',c']+H[c',r'])*xr'*xc' = val*xr'*xc')
      void
      M_pass_hessian()
      {
	HighsInt dim = M_highs->getNumCol();
	if (dim == 0 || M_q_vals.empty()) return;

	// Accumulate into a map (key = (row,col) with row <= col)
	std::map<std::pair<HighsInt,HighsInt>, double> hess;
	for (std::size_t k = 0; k < M_q_vals.size(); ++k)
	  {
	    HighsInt r = M_q_rows[k];
	    HighsInt c = M_q_cols[k];
	    double   v = M_q_vals[k];
	    if (r > c) std::swap(r, c);
	    double scale = (r == c) ? 2.0 : 1.0;
	    hess[{r, c}] += scale * v;
	  }

	// Build column-major (CSC) representation for upper-triangular entries.
	// In HiGHS triangular format: start[j] is the begin of column j,
	// with row indices index[k] satisfying index[k] <= j.
	HighsInt nnz = (HighsInt)hess.size();
	std::vector<HighsInt> starts(dim + 1, 0);
	std::vector<HighsInt> index(nnz);
	std::vector<double>   value(nnz);

	// Count entries per column
	for (auto& entry : hess)
	  starts[entry.first.second + 1]++;

	// Prefix sum
	for (HighsInt j = 0; j < dim; ++j)
	  starts[j + 1] += starts[j];

	// Fill index and value arrays (map is sorted by {row,col})
	std::vector<HighsInt> col_pos(dim, 0);
	for (auto& entry : hess)
	  {
	    HighsInt row = entry.first.first;
	    HighsInt col = entry.first.second;
	    HighsInt pos = starts[col] + col_pos[col];
	    index[pos]   = row;
	    value[pos]   = entry.second;
	    col_pos[col]++;
	  }

	HighsStatus status = M_highs->passHessian(dim, nnz,
						 (HighsInt)HessianFormat::kTriangular,
						 starts.data(),
						 index.data(),
						 value.data());
	M_error_handling(status, "passHessian");
      }

      // Reconstruct constraint senses and RHS from HiGHS row bounds (after read()).
      void
      M_sync_from_model()
      {
	HighsInt num_row = M_highs->getNumRow();
	M_constr_senses.assign(num_row, '=');
	M_constr_rhs.assign(num_row, 0.0);
	if (num_row == 0) return;

	std::vector<double> lbs(num_row), ubs(num_row);
	HighsInt nr, nz;
	M_highs->getRows(0, num_row - 1, nr, lbs.data(), ubs.data(),
			nz, nullptr, nullptr, nullptr);

	for (HighsInt i = 0; i < num_row; ++i)
	  {
	    bool lo_inf = lbs[i] <= -kHighsInf / 2;
	    bool hi_inf = ubs[i] >=  kHighsInf / 2;
	    if (lo_inf && hi_inf)
	      { M_constr_senses[i] = '='; M_constr_rhs[i] = 0.0; }
	    else if (lo_inf)
	      { M_constr_senses[i] = '<'; M_constr_rhs[i] = ubs[i]; }
	    else if (hi_inf)
	      { M_constr_senses[i] = '>'; M_constr_rhs[i] = lbs[i]; }
	    else if (lbs[i] == ubs[i])
	      { M_constr_senses[i] = '='; M_constr_rhs[i] = lbs[i]; }
	    else
	      { M_constr_senses[i] = '<'; M_constr_rhs[i] = ubs[i]; }
	  }

	// Detect MIP
	HighsInt num_col = M_highs->getNumCol();
	for (HighsInt j = 0; j < num_col && !M_is_mip; ++j)
	  {
	    HighsVarType vtype;
	    if (M_highs->getColIntegrality(j, vtype) == HighsStatus::kOk)
	      if (vtype == HighsVarType::kInteger || vtype == HighsVarType::kSemiInteger)
		M_is_mip = true;
	  }
      }

      std::string
      M_get_hgs_int_param(Solver_Int_Param name)
	const
      {
	switch (name)
	  {
	  case Solver_Int_Param::OUTPUT_FLAG:    return "output_flag";
	  case Solver_Int_Param::NUM_THREADS:    return "threads";
	  case Solver_Int_Param::PRESOLVE:       return "presolve";
	  case Solver_Int_Param::SOLUTION_LIMIT: return "mip_max_improving_sols";
	  case Solver_Int_Param::NODE_LIMIT:     return "mip_max_nodes";
	  case Solver_Int_Param::LP_METHOD:      return "simplex_strategy";
	  default:                               return "";
	  }
      }

      std::string
      M_get_hgs_real_param(Solver_Real_Param name)
	const
      {
	switch (name)
	  {
	  case Solver_Real_Param::TIME_LIMIT:                 return "time_limit";
	  case Solver_Real_Param::FEASIBILITY_TOLERANCE:      return "primal_feasibility_tolerance";
	  case Solver_Real_Param::INT_FEASIBILITY_TOLERANCE:  return "mip_feasibility_tolerance";
	  case Solver_Real_Param::BEST_OBJ_STOP:              return "objective_target";
	  case Solver_Real_Param::CUTOFF:                     return "objective_bound";
	  default:                                             return "";
	  }
      }

      void
      M_error_handling(HighsStatus status, const std::string& where)
	const
      {
	if (status == HighsStatus::kError)
	  throw Default_Exception(std::string("HGS_C_WRAPPER::") + where,
				  "HiGHS returned an error status");
      }

      /** Data members. */
      //@{
      std::unique_ptr<Highs> M_highs;

      /// Constraint senses ('<', '>', '=') for each row
      std::vector<char>   M_constr_senses;
      /// Constraint RHS values for each row
      std::vector<double> M_constr_rhs;

      /// Accumulated quadratic objective triplets (row, col, val)
      std::vector<HighsInt> M_q_rows;
      std::vector<HighsInt> M_q_cols;
      std::vector<double>   M_q_vals;
      bool                  M_has_quad_obj = false;

      /// Whether the model contains integer/binary variables
      bool M_is_mip = false;

      /// Optional MIP warm-start vector (set via Start())
      std::vector<double> M_mip_start;
      //@}

    }; // class BilevelModel

  } // namespace util
} // namespace bilevel_solver
#endif // HIGHS_BILEVEL_DATA_BILEVEL_MODEL_HPP

// Local Variables:
// mode:C++
// End:
