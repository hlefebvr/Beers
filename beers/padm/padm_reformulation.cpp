// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies for PadmReformulation (see padm_reformulation.h):
///         the two-block penalty-ADM reformulation used by the PADM heuristic
///         (build/update of the 1st and 2nd block models, strong-duality error
///         evaluation, objective cut, penalty weights).  Trivial accessors stay
///         inline in the header.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#include <algorithm>
#include <beers/padm/padm_reformulation.h>

namespace beers
{
  namespace padm_heuristic
  {
PadmReformulation::PadmReformulation(const InstanceData& instance_data,
		      RelaxationMode relaxation_mode)
	:	  data_(),
	  map_Gl_index_to_Gl_unique_pos_(),
	  relaxation_mode_(relaxation_mode),
	  has_objective_cut_(false),
	  objective_cut_row_(0),
	  strong_duality_error_(4.2e6),
	  ul_objective_value_(0),
	  ul_p_objective_value_(0),
	  ll_objective_value_(0)
      {
	data_ = instance_data;
      }

void
PadmReformulation::build_models()
      {
	// idempotent: a persistent instance (in-tree node heuristic) is
	// solved repeatedly through PadmHeuristic::solve, which calls
	// build_models each time
	if (models_built_) return;
	models_built_ = true;

	// map each Gl index to its position among Gl.unique_indices()
	// (holes for indices not present)
	map_Gl_index_to_Gl_unique_pos_.resize(data_.num_primal_vars);
	Count Gl_unique_pos = 0;
	for (Index global_var_idx : data_.Gl.unique_indices())
	  {
	    map_Gl_index_to_Gl_unique_pos_[global_var_idx] = Gl_unique_pos;
	    ++Gl_unique_pos;
	  }

	build_1st();

	build_2nd();

	// diagnostics: enable solver logging via environment variable --
	// never on a quiet instance (set_quiet), whose output stays off
	if (quiet_)
	  {
	    block_1st_.set_output(false);
	    block_2nd_.set_output(false);
	  }
	else if (::beers::util::beers_env_on("BEERS_PADM_SOLVER_LOG", false))
	  {
	    block_1st_.set_output(true);
	    block_2nd_.set_output(true);
	    auto unique_pairs = [](const SparseMatrix& m) {
	      std::set<std::pair<Index, Index>> s;
	      for (Count pos = 0; pos < m.num_nonzeros(); ++pos)
		s.insert({m.row(pos), m.col(pos)});
	      return s.size();
	    };
	    std::cout << "[padm-debug] split: ul_constrs " << data_.ul_num_primal_constraints
		      << ", ll_constrs " << data_.ll_num_primal_constraints
		      << ", ul_vars " << data_.ul_num_primal_vars
		      << ", ll_vars " << data_.ll_num_primal_vars << std::endl;
	    std::cout << "[padm-debug] instance matrices (nnz/unique): "
		      << "A " << data_.A.num_nonzeros() << "/" << unique_pairs(data_.A)
		      << ", B " << data_.B.num_nonzeros() << "/" << unique_pairs(data_.B)
		      << ", C " << data_.C.num_nonzeros() << "/" << unique_pairs(data_.C)
		      << ", D " << data_.D.num_nonzeros() << "/" << unique_pairs(data_.D)
		      << ", dl " << data_.dl.num_nonzeros()
		      << ", ll_lb " << data_.ll_num_var_with_lb
		      << ", ll_ub " << data_.ll_num_var_with_ub
		      << " | model1 " << block_1st_.num_vars() << "x" << block_1st_.num_constrs()
		      << ", model2 " << block_2nd_.num_vars() << "x" << block_2nd_.num_constrs()
		      << std::endl;
	  }
      }

MIPSolverExitCode
PadmReformulation::solve_1st(Real time_limit, double tick_clamp)
      {
	// Budget already spent: report the deadline instead of asking the
	// solver to solve in ~0 seconds (a limit <= kMinSolveSecs aborts the
	// simplex at iteration 0 -> not set -> error -> throw).  Load-bearing:
	// the terminator checks the wall deadline only at the TOP of the ADM
	// loop.  A pre-check on the INPUT, never a reclassification of the
	// output -- mapping a real error to TIME_LIMIT would silently swallow
	// genuine faults.  (bug history: docs/determinism.md)
	if (time_limit <= kMinSolveSecs) return MIPSolverExitCode::TIME_LIMIT;
	// a real solve supersedes an externally seeded 1st-block solution
	seeded_1st_.clear();
	PadmBlock::TraceTag tag;
	tag.block = "1st";
	tag.owner = this;
	tag.other_work = block_2nd_.work();
	const MIPSolverExitCode code =
	  block_1st_.solve(time_limit, tick_clamp, stop_flag_, tag);
	if (block_1st_.clamp_hit()) ++clamp_hits_;
	return code;
      }

MIPSolverExitCode
PadmReformulation::solve_2nd(Real time_limit, double tick_clamp)
      {
	// see solve_1st: an exhausted budget is a deadline, not an error
	if (time_limit <= kMinSolveSecs) return MIPSolverExitCode::TIME_LIMIT;
	// a real solve supersedes an externally seeded 2nd-block solution
	seeded_2nd_.clear();
	PadmBlock::TraceTag tag;
	tag.block = "2nd";
	tag.owner = this;
	tag.other_work = block_1st_.work();
	const MIPSolverExitCode code =
	  block_2nd_.solve(time_limit, tick_clamp, stop_flag_, tag);
	if (block_2nd_.clamp_hit()) ++clamp_hits_;
	return code;
      }

void
PadmReformulation::seed_2nd_solution(const RealVector& duals)
      {
	require(Dimension(duals.size()) == block_2nd_.num_vars());
	seeded_2nd_ = duals;
      }

PadmReformulation::Count
PadmReformulation::restrict_dual_columns(const RealVector& lb, const RealVector& ub)
      {
	require(models_built_);
	require(lb.size() == ub.size());
	const Index n_cols = block_2nd_.num_vars();
	const Index n = std::min(Index(lb.size()), n_cols);
	Count n_tightened = Count(0);
	for (Index k = Index(0); k < n; ++k)
	  {
	    bool changed = false;
	    if (lb[k] > block_2nd_.lb(k))
	      {
		block_2nd_.set_lb(k, lb[k]);
		changed = true;
	      }
	    if (ub[k] < block_2nd_.ub(k))
	      {
		block_2nd_.set_ub(k, ub[k]);
		changed = true;
	      }
	    if (changed) ++n_tightened;
	  }
	return n_tightened;
      }

PadmReformulation::Count
PadmReformulation::restrict_primal_columns(const RealVector& lb, const RealVector& ub)
      {
	require(models_built_);
	require(lb.size() == ub.size());
	const Index n_cols = block_1st_.num_vars();
	const Index n = std::min(Index(lb.size()), n_cols);
	Count n_tightened = Count(0);
	for (Index k = Index(0); k < n; ++k)
	  {
	    const Real cl = block_1st_.lb(k);
	    const Real cu = block_1st_.ub(k);
	    const Real nl = std::max(cl, lb[k]);
	    const Real nu = std::min(cu, ub[k]);
	    if (nl > nu) continue;   // never cross a box (numerical dust)
	    if (nl > cl || nu < cu)
	      {
		block_1st_.set_bounds(k, nl, nu);
		++n_tightened;
	      }
	  }
	return n_tightened;
      }

void
PadmReformulation::seed_1st_solution(const RealVector& primals)
      {
	require(Dimension(primals.size()) == block_1st_.num_vars());
	seeded_1st_ = primals;
      }

void
PadmReformulation::configure_models(IntValue threads, bool output)
      {
	for (PadmBlock* block : {&block_1st_, &block_2nd_})
	  {
	    block->set_threads(threads);
	    block->set_output(output);
	  }
      }

void
PadmReformulation::set_solver_controls(
  const std::vector<std::pair<std::string, std::string>>& controls)
      {
	for (const auto& control : controls)
	  for (PadmBlock* block : {&block_1st_, &block_2nd_})
	    if (!block->set_control(control.first, control.second))
	      throw ::beers::util::DefaultException(
		"PadmReformulation::set_solver_controls",
		"no solver option '" + control.first + "' = '"
		+ control.second + "'");
      }

void
PadmReformulation::update_1st(Real penalty_param)
      {
	// 1. update the linear coeffs, starting from the invariant part
	// cu^T x + du^T y (cached on first call)
	if (base_coeffs_1st_.empty())
	  {
	    base_coeffs_1st_.assign(block_1st_.num_vars(), 0);

	    /// c_u ^T x
	    for (Count pos=0; pos<data_.cu.num_nonzeros(); ++pos)
	      {
		Index var_idx = data_.cu.index(pos);
		Real val = data_.cu.value(pos);
		base_coeffs_1st_[var_idx] += val;
	      }

	    /// du^T y
	    for (Count pos=0; pos<data_.du.num_nonzeros(); ++pos)
	      {
		Index idx = data_.du.index(pos);
		Real val = data_.du.value(pos);
		base_coeffs_1st_[idx] += val;
	      }
	  }
	// member scratch: copies the cached base INTO the existing buffer
	// instead of allocating a fresh dense vector per ADM iteration
	coeffs_scratch_1st_ = base_coeffs_1st_;
	RealVector& coeffs = coeffs_scratch_1st_;

	/// - (mu*C^T lambda)^T x
	/// fetch the 2nd solution once instead of one X() call per nonzero
	const RealVector& lambda = solution_2nd();
	for(Count pos=0; pos<data_.C.num_nonzeros(); ++pos)
	  {
	    Index col_idx = data_.C.col(pos); // this equals the variable index
	    Index row_idx = data_.C.row(pos);
	    Real C_val = data_.C.value(pos);
	    Index lambda_idx = row_idx - data_.ul_num_primal_constraints; // row idx due to C^T
	    coeffs[col_idx] -= penalty_param * C_val * lambda[lambda_idx];
	  }

	/// -mu*dl^T y
	for (Count pos=0; pos<data_.dl.num_nonzeros(); ++pos)
	  {
	    Index idx = data_.dl.index(pos);
	    Real val = data_.dl.value(pos);
	    coeffs[idx] -= penalty_param*val;
	  }

	// set linear objective coefficents
	block_1st_.set_costs(coeffs);

	// 2. update the quadratic coeffs
	///   this depends whether or not the lower level is quadratic!
	///   if the lower level is linear, then all quadratric terms remain unchanged
	if (data_.Gl.num_nonzeros() > 0)
	  {
	    // the full quadratic objective is 0.5 x Hu x + 0.5 y Gu y - 0.5 mu y Gl y
	    //
	    // The 0.5 Hu + 0.5 Gu part is model-constant (data_ never
	    // changes), so its triangular map is built ONCE; only the
	    // penalty-scaled Gl merge varies per iteration.  This replaces
	    // the remove_qobj + 3x hgs_add_qobj_coeffs sequence, each of
	    // which re-READ the model hessian into a fresh std::map every
	    // ADM iteration.  hgs_pass_hessian_from_map replaces the model
	    // hessian wholesale, so the end state is identical.
	    if (!hess_1st_base_built_)
	      {
		auto add = [this](const SparseMatrix& mat, Real scale)
		{
		  for (Count pos = 0; pos < mat.num_nonzeros(); ++pos)
		    {
		      HighsInt r = (HighsInt)mat.row(pos);
		      HighsInt c = (HighsInt)mat.col(pos);
		      if (r > c) std::swap(r, c);
		      hess_1st_base_[{r, c}] +=
			((r == c) ? 2.0 : 1.0) * scale * mat.value(pos);
		    }
		};
		add(data_.Hu, Real(0.5));
		add(data_.Gu, Real(0.5));
		hess_1st_base_built_ = true;
	      }
	    auto hess = hess_1st_base_;
	    for (Count pos = 0; pos < data_.Gl.num_nonzeros(); ++pos)
	      {
		HighsInt r = (HighsInt)data_.Gl.row(pos);
		HighsInt c = (HighsInt)data_.Gl.col(pos);
		if (r > c) std::swap(r, c);
		hess[{r, c}] += ((r == c) ? 2.0 : 1.0)
		  * (-0.5 * penalty_param) * data_.Gl.value(pos);
	      }
	    block_1st_.pass_hessian(hess);
	  }

      }

void
PadmReformulation::update_2nd()
      {
	// 1. update the linear coeffs, starting from the invariant part
	// b^T lambda - y.lb^T lambda_lower + y.ub^T lambda_upper (cached on
	// first call; the model bounds never change during the iteration)
	if (base_coeffs_2nd_.empty())
	  {
	    base_coeffs_2nd_.assign(block_2nd_.num_vars(), 0);

	    /// b^T * \lambda
	    for (Count pos = 0; pos < data_.b.num_nonzeros(); ++pos)
	      {
		const Real b_entry =  data_.b.value(pos); // b
		const Index lambda_idx = data_.b.index(pos) - data_.ul_num_primal_constraints;
		base_coeffs_2nd_[lambda_idx] += b_entry;
	      }

	    /// - y.lb^T * lambda_lower + y.ub^T * lambda_upper
	    for (Index pos = 0; pos < data_.ll_num_var_with_lb; ++pos)
	      {
		const Index primal_var_idx = data_.ll_var_with_lb_idxs[pos];
		const Real coeff = block_1st_.lb(primal_var_idx);
		const Index dual_var_idx = data_.lb_dual_pos(pos);
		base_coeffs_2nd_[dual_var_idx] -= coeff;
	      }
	    for (Index pos = 0; pos < data_.ll_num_var_with_ub; ++pos)
	      {
		const Index primal_var_idx = data_.ll_var_with_ub_idxs[pos];
		const Real coeff = block_1st_.ub(primal_var_idx);
		const Index dual_var_idx = data_.ub_dual_pos(pos);
		base_coeffs_2nd_[dual_var_idx] += coeff;
	      }
	  }
	// member scratch, same rationale as coeffs_scratch_1st_ in update_1st
	RealVector& coeffs = coeffs_scratch_2nd_;
	/// fetch the 1st solution once instead of one X() call per nonzero
	const RealVector& x = solution_1st();
	coeffs = base_coeffs_2nd_;

	/// - x^T * C^T * lambda == - (Cx)^T * lambda
	for (Count pos = 0; pos < data_.C.num_nonzeros(); ++pos)
	  {
	    const Index col_idx = data_.C.col(pos);
	    const Index row_idx = data_.C.row(pos);
	    const Real c_ij = data_.C.value(pos);
	    const Index lambda_idx = row_idx - data_.ul_num_primal_constraints;
	    coeffs[lambda_idx] -= c_ij * x[col_idx];
	  }

	/// set linear objective of the 2nd padm problem
	block_2nd_.set_costs(coeffs);

	// 2. update/set the quadratic objective.  NOTE: must happen after the
	// initial feasible point for the 2nd PADM exists, else the model with
	// quadratic terms set may be unbounded.
	if (data_.Gl.num_nonzeros() > 0)
	  {
	    // -0.5 mu Gl mu at the shifted dual indices.  The map is
	    // MODEL-CONSTANT (no penalty factor here), so it is built once
	    // and re-passed wholesale each iteration -- the old
	    // remove_qobj + hgs_add_qobj_coeffs pair re-read the model
	    // hessian into a fresh std::map every call for the same result.
	    if (!hess_2nd_built_)
	      {
		// index shift to arrive at the dual variables mu for the
		// primal variables
		const Index idx_shift = data_.num_ll_duals();
		const Index n2 = block_2nd_.num_vars();
		for (Count pos = 0; pos < data_.Gl.num_nonzeros(); ++pos)
		  {
		    const Index col =
		      map_Gl_index_to_Gl_unique_pos_[data_.Gl.col(pos)] + idx_shift;
		    ensure(col >= 0);
		    ensure(col < n2);
		    const Index row =
		      map_Gl_index_to_Gl_unique_pos_[data_.Gl.row(pos)] + idx_shift;
		    ensure(row >= 0);
		    ensure(row < n2);
		    HighsInt r = (HighsInt)row, c = (HighsInt)col;
		    if (r > c) std::swap(r, c);
		    hess_2nd_[{r, c}] +=
		      ((r == c) ? 2.0 : 1.0) * (-0.5) * data_.Gl.value(pos);
		  }
		hess_2nd_built_ = true;
	      }
	    block_2nd_.pass_hessian(hess_2nd_);
	  }
      }

void
PadmReformulation::save_warm_state()
      {
	warm_state_.set = true;
	block_1st_.get_basis(warm_state_.basis_1st);
	block_2nd_.get_basis(warm_state_.basis_2nd);
	warm_state_.mip_start_1st = block_1st_.mip_start();
      }

bool
PadmReformulation::restore_warm_state()
      {
	if (!warm_state_.set) return false;
	// a block that had no basis at the record keeps its own: recorded
	// after a full ADM iteration, both blocks have one
	bool ok = block_1st_.set_basis(warm_state_.basis_1st);
	ok = block_2nd_.set_basis(warm_state_.basis_2nd) && ok;
	if (block_1st_.is_mip())
	  block_1st_.set_mip_start(warm_state_.mip_start_1st);
	return ok;
      }

void
PadmReformulation::use_primal_simplex()
      {
	block_1st_.use_primal_simplex();
	block_2nd_.use_primal_simplex();
      }

bool
PadmReformulation::ul_objective_is_linear() const
      {
	return (data_.Hu.num_nonzeros() == 0) && (data_.Gu.num_nonzeros() == 0);
      }

void
PadmReformulation::add_or_update_objective_cut(Real rhs)
      {
	if (!has_objective_cut_)
	  {
	    // accumulate cu^T x + du^T y into dense coefficients
	    RealVector dense_coeffs(block_1st_.num_vars(), 0);
	    for (Count pos = 0; pos < data_.cu.num_nonzeros(); ++pos)
	      {
		dense_coeffs[data_.cu.index(pos)] += data_.cu.value(pos);
	      }
	    for (Count pos = 0; pos < data_.du.num_nonzeros(); ++pos)
	      {
		dense_coeffs[data_.du.index(pos)] += data_.du.value(pos);
	      }
	    // compress to sparse representation
	    IndexVector cut_idxs;
	    RealVector cut_coeffs;
	    for (Index var_idx = 0; var_idx < Index(dense_coeffs.size()); ++var_idx)
	      {
		if (dense_coeffs[var_idx] != Real(0))
		  {
		    cut_idxs.push_back(var_idx);
		    cut_coeffs.push_back(dense_coeffs[var_idx]);
		  }
	      }
	    objective_cut_row_ = block_1st_.num_constrs();
	    block_1st_.add_constr(cut_idxs, cut_coeffs,
				  ::beers::util::hgs_less_equal(), rhs,
				  "ul_objective_cut");
	    has_objective_cut_ = true;
	  }
	else
	  {
	    block_1st_.set_rhs(objective_cut_row_, rhs);
	  }
      }

PadmReformulation::Real
PadmReformulation::eval_strong_duality_error()
      {
	strong_duality_error_ = 0;
	// -0.5 mu * Gl * mu + (b-Cx)^T \lambda + bounds_stuff
	strong_duality_error_ += block_2nd_.objective_value();

	/// fetch the 1st solution once instead of one X() call per nonzero
	const RealVector& xy = solution_1st();
	// -dl^T y
      	for(Count pos=0; pos < data_.dl.num_nonzeros(); ++pos)
      	{
      	  strong_duality_error_ -= data_.dl.value(pos) * xy[data_.dl.index(pos)];
      	}

	// additional stuff if lower level is quadratic
	// if lower level is linear the respective matrices are empty...
	// -0.5 y^T Gl y
	for (Count pos = 0; pos < data_.Gl.num_nonzeros(); ++pos)
	  {
	    const Real y_l = xy[data_.Gl.row(pos)];
	    const Real y_r = xy[data_.Gl.col(pos)];
	    strong_duality_error_ -= y_l * 0.5 * data_.Gl.value(pos) * y_r;
	  }
	return strong_duality_error_;
      }

void
PadmReformulation::eval_lower_level_objective_value()
      {
	ll_objective_value_ = 0;
	/// fetch the 1st solution once instead of one X() call per nonzero
	const RealVector& xy = solution_1st();
	// dl^T y
      	for(Count pos=0; pos < data_.dl.num_nonzeros(); ++pos)
      	{
      	  ll_objective_value_ += data_.dl.value(pos) * xy[data_.dl.index(pos)];
      	}
	// 0.5 y^T Gl y
	for (Count pos = 0; pos < data_.Gl.num_nonzeros(); ++pos)
	  {
	    const Real y_l = xy[data_.Gl.row(pos)];
	    const Real y_r = xy[data_.Gl.col(pos)];
	    ll_objective_value_ += y_l * data_.Gl.value(pos) * y_r;
	  }
      }

void
PadmReformulation::eval_upper_level_objective_value()
      {
	// Null upper level value
	ul_objective_value_ = 0;
	/// fetch the 1st solution once instead of one X() call per nonzero
	const RealVector& xy = solution_1st();
	// cu^T x
	for (Count pos=0; pos<data_.cu.num_nonzeros(); ++pos)
	  {
	    ul_objective_value_ += data_.cu.value(pos) * xy[data_.cu.index(pos)];
	  }
	// du^T y
	for (Count pos=0; pos<data_.du.num_nonzeros(); ++pos)
	  {
	    ul_objective_value_ += data_.du.value(pos) * xy[data_.du.index(pos)];
	  }
	// 0.5 * x Hu x
	for (Count pos=0; pos<data_.Hu.num_nonzeros(); ++pos)
	  {
	    const Real x_l = xy[data_.Hu.row(pos)];
	    const Real x_r = xy[data_.Hu.col(pos)];
	    ul_objective_value_ += 0.5 * x_l * data_.Hu.value(pos) * x_r;
	  }
	// 0.5 * y Gu y
	for (Count pos=0; pos<data_.Gu.num_nonzeros(); ++pos)
	  {
	    const Real y_l = xy[data_.Gu.row(pos)];
	    const Real y_r = xy[data_.Gu.col(pos)];
	    ul_objective_value_ += 0.5 * y_l * data_.Gu.value(pos) * y_r;
	  }
      }

void
PadmReformulation::eval_upper_level_p_objective_value(Real penalty_param)
      {
	ul_p_objective_value_ = ul_objective_value_
	  + penalty_param * strong_duality_error_;
      }

const PadmReformulation::RealVector&
PadmReformulation::solution_1st()
      {
	if (!seeded_1st_.empty())
	  {
	    return seeded_1st_;
	  }
	// The old per-entry hgs_x copy THREW on an unseeded pre-solve access;
	// a ref to a short col_value would instead hand callers silent OOB.
	// Keep the loud failure mode.
	const RealVector& x = block_1st_.solution();
	require((Index)x.size() >= block_1st_.num_vars());
	return x;
      }

const PadmReformulation::RealVector&
PadmReformulation::solution_2nd()
      {
	if (!seeded_2nd_.empty())
	  {
	    return seeded_2nd_;
	  }
	const RealVector& x = block_2nd_.solution();
	require((Index)x.size() >= block_2nd_.num_vars());
	return x;
      }

void
PadmReformulation::impose_integrality(const std::vector<Index>& cols)
      {
	// batched: the per-column setter is O(num_col) inside HiGHS, and this
	// runs right after the (batched) relax_integer_vars above -- leaving
	// it per-column would put the O(num_col^2) build back on the default
	// PADM path, once per portfolio member.
	block_1st_.impose_integrality(cols);
      }

double
PadmReformulation::synthetic_ticks() const
      {
        return block_1st_.work() + block_2nd_.work();
      }

void
PadmReformulation::build_1st()
      {
	// build the first PADM models.  INVARIANT: ModelBuilder::hpr adds the
	// primal columns in data_.primal_vars order, exactly as it does for the
	// KKT model, so block_1st_ column k IS KKT column k for every
	// k < num_primal_vars (restrict_primal_columns relies on it).
	Highs& model = block_1st_.model();
	ModelBuilder::hpr(model, data_);
	/// relax integer/binary to continuous if requested
	relax_integer_vars();
	/// require that model matches needed properties for the theory to work
	require(ModelSanityChecker::sizes_are_sane(model, data_));
	require(ModelSanityChecker::constraints_all_linear(model));
	require(ModelSanityChecker::inequalities_have_correct_sense(model,
								      data_.ul_num_primal_constraints,
								      data_.ll_num_primal_constraints));
	require(ModelSanityChecker::ll_vars_all_continuous(model,
							     data_.ul_num_primal_vars,
							     data_.ll_num_primal_vars));
	// update_1st gives the block a quadratic objective when the lower
	// level has one: it is then never an LP-interface block
	if (data_.Gl.num_nonzeros() > 0) block_1st_.set_quadratic();
      }

void
PadmReformulation::relax_integer_vars()
      {
	if (relaxation_mode_ == RelaxationMode::NONE)
	  return;
	const Index ul = data_.ul_num_primal_vars;
	const Index ll = data_.ll_num_primal_vars;
	Index start = (relaxation_mode_ == RelaxationMode::LP_LP) ? Index(0) : ul;
	const Index end = ul + ll;
	// batched: the per-column setter is O(num_col) inside HiGHS
	::beers::util::hgs_vtype_range(
	    block_1st_.model(), start, end - 1, ::beers::util::hgs_continuous());
      }

void
PadmReformulation::build_2nd()
      {
	Highs& model = block_2nd_.model();
	ModelBuilder::dual_lower_level_native(model, data_, Index(0));
	/// delete objective of the 2nd padm problem
	RealVector coeffs(block_2nd_.num_vars(), 0);
	block_2nd_.set_costs(coeffs);
	if (data_.Gl.num_nonzeros() > 0)
	  {
	    block_2nd_.remove_qobj();
	    // update_2nd passes the quadratic objective after the first
	    // solve: the block is never an LP-interface block
	    block_2nd_.set_quadratic();
	  }
	// The linearity check must run AFTER this model exists (build_1st runs
	// first and would only see an empty model).  NB currently vacuous:
	// hgs_is_qcp is hardcoded false because HiGHS has no quadratic
	// constraints at all -- kept as the correct place for the check should
	// that ever change.
	ensure(ModelSanityChecker::constraints_all_linear(model));
      }

  } // namespace padm_heuristic
} // namespace beers
