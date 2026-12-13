// Dual-vertex search (bilevel_dvs_seeded) -- see dual_vertex_search.h for the idea.
#include "beers/core/dual_vertex_search.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <unordered_set>

#include <beers/data/aux_lp.h>
#include <beers/data/model_ops.h>

#include "beers/lp_iface/BeersObjectLp.h"

namespace beers
{
  namespace core
  {
    namespace
    {
      uint64_t fnv(uint64_t h, uint64_t v)
      {
        h ^= v + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        return h * 1099511628211ULL;
      }
      double lp_size(const BeersObjectLp& m)
      {
        const Highs& h = m.highs();
        return double(h.getNumNz() + h.getNumRow() + h.getNumCol());
      }
      // The scaling for the walk's dual LP (performance only): off for the
      // walk, the default (1) for a presolved dual start.
      void set_simplex_scaling(BeersObjectLp& m, int strategy)
      {
        m.setOption("simplex_scale_strategy", HighsInt(strategy));
      }
      // DETERMINISTIC WORK MODEL of a DVS call, in tick-equivalents (one
      // effort second = det_ticks_per_sec() of them).  Simplex ticks alone
      // miss most of DVS's cost: a warm pinned LP is ~10 iterations but
      // the per-solve overhead (computeDual, matrix update, setup) scales
      // with the model and dominates (xuLarge1000: 6-11 ms per ~10-iteration
      // re-solve).  Least-squares fit of the call wall on the M2 laptop
      // (2026-09-25, 64 DVS calls / 24k solves over 50 instances, the
      // recommended stack in wall mode), relative-error weighted, with
      // sz = nnz + rows + cols of the solved LP:
      //   per solve   kTick * ticks + kSolve * sz + kIterRow * iters * rows
      //   presolved   + kPresolve * sz;   IPM  + kIpm * sz per iteration
      //   per FTRAN   kFtran * size(D)
      //   gap LP      + kGapSolve * sz (the elastic LP gets a new objective
      //               over all columns each call; mine-90-10_50_50: 1.9 ms
      //               per ~10-iteration gap solve where the pinned-LP terms
      //               predict 0.44 ms)
      // Predicted/actual on calls > 50 ms: median 0.94, p10 0.40, p90 1.30
      // (cold, time-capped start LPs are under-predicted) -- the ~3x
      // tolerance det_effort.hpp documents for ticks alone.  So on this
      // machine an effort second is ~ a wall second, as the caps were tuned.
      // kTick was 0.26 against the synthetic ticks.  Since 2026-11-16 the LP
      // effort also carries the PRICE / CHUZC / CHUZR scans, which the
      // per-solve and per-iteration terms had absorbed: over the 191 root DVS
      // calls of the 2026-11-16 census the honest booking ran a median 1.108x
      // the tick-only one (p10 1.033, p90 1.150).  0.23 centres it back:
      // all-call median honest / old 1.00 at 0.227, and on the calls over 50 ms
      // the old median booked work per wall second (0.921) at 0.231.
      const double kTick = 0.23;
      const double kSolve = 0.85;
      const double kIterRow = 0.2;
      const double kFtran = 0.65;
      const double kIpm = 77.0;
      const double kPresolve = 425.0;
      const double kGapSolve = 9.8;
    }  // namespace

    double DualVertexSearch::wall() const
    {
      return std::chrono::duration<double>(
               std::chrono::steady_clock::now() - t0_).count();
    }

    double DualVertexSearch::effort() const
    {
      return det_ ? work_ / tps_ : wall();
    }

    LpSolveResult DualVertexSearch::run_lp(BeersObjectLp& m,
                                           double* t_acc, bool presolved,
                                           LpSolveRequest request)
    {
      // the engine answers the walk's LPs where the instance routes them
      request.hints |= ::beers::util::aux_lp_hints(m);
      const double left = cap_ - effort();
      // Every limit is per solve (plp_/dlp_/elp_ persist across solves AND
      // across DVS calls -- lane, seeded walk, fallback).
      if (det_)
        {
          // the budget is enforced in work units (deterministic); the wall
          // limit is only the -t safety net
          request.time_limit = std::max(0.0, wall_cap_ - wall());
          // For the IPM dual start this bounds the counted part, the
          // simplex clean-up after crossover (honoursWorkLimit); the
          // interior point itself is bounded by its iteration limit
          // (dual_start).
          request.work_limit = std::max(1.0, left * tps_ / kTick);
        }
      else
        request.time_limit = std::max(0.05, left);
      const double tk0 = m.effort();
      const auto tl0 = std::chrono::steady_clock::now();
      LpSolveResult result;
      bool threw = false;
      try
        {
          m.solve(request, result);
        }
      catch (...)
        {
          threw = true;
          result = LpSolveResult();
          result.status = LpStatus::kError;
        }
      if (t_acc)
        *t_acc += std::chrono::duration<double>(
          std::chrono::steady_clock::now() - tl0).count();
      const double ticks = m.effort() - tk0;
      const double sz = lp_size(m);
      stats_.ticks += ticks;
      work_ += kTick * ticks + kSolve * sz;
      if (presolved) work_ += kPresolve * sz;
      if (&m == elp_.get()) work_ += kGapSolve * sz;
      if (!threw)
        {
          work_ += kIterRow
                     * double(std::max<LpCount>(0, result.simplex_iterations))
                     * double(m.highs().getNumRow())
                   + kIpm * sz
                     * double(std::max<LpCount>(0, result.ipm_iterations));
        }
      return result;
    }

    DualVertexSearch::DualVertexSearch(const Highs& src, int first_dual,
                                       int n_dual,
                                       const std::vector<double>* col_lb,
                                       const std::vector<double>* col_ub)
      : first_dual_(first_dual), n_dual_(n_dual)
    {
      ok_ = build(src, col_lb, col_ub);
    }

    bool DualVertexSearch::build(const Highs& src,
                                 const std::vector<double>* col_lb,
                                 const std::vector<double>* col_ub)
    {
      host_ = &src;
      HighsLp lp = src.getLp();
      // Effective KKT bounds, when supplied, replace the column box for
      // every model built here: plp_ (primal + dual boxes), dlp_ (the dual
      // block, so presolve's pins shrink D and its finite ubs bound D's
      // rays) and elp_.  Intersection-only by construction (see the header).
      //
      // NB for the pair side list below, which is deliberately left as is:
      // a lambda pinned to 0 here means pair k can never enter the support;
      // a primal side pinned TIGHT at its reference bound leaves lambda_k
      // unconstrained by complementarity, but the support logic does not
      // exploit that yet (a candidate follow-up, to be measured first).
      if (col_lb && col_ub && col_lb->size() == lp.col_lower_.size() &&
          col_ub->size() == lp.col_upper_.size())
        {
          lp.col_lower_ = *col_lb;
          lp.col_upper_ = *col_ub;
        }
      if (lp.bilevel_.pairs.empty() && lp.bilevel_.row_pairs.empty())
        return false;
      n_col_ = (int)lp.num_col_;
      n_row_ = (int)lp.num_row_;
      if (n_dual_ <= 0 || first_dual_ < 0 || first_dual_ + n_dual_ > n_col_)
        return false;
      // Integer columns (an integer leader under -r mip-lp, the linking
      // columns the exact strong-duality rows declare binary in either
      // relaxation) stay in plp_ and elp_ as continuous columns that every
      // run fixes at the start point's rounded value (fix_integers): the
      // walk moves on the follower's dual polyhedron D at a fixed integral
      // point of them, so every pinned LP optimum is integral there.  D
      // does not read them; an integer column inside the dual block would
      // be pinned by the walk itself, so such a model is not supported.
      int_cols_.clear();
      for (int j = 0; j < (int)lp.integrality_.size() && j < n_col_; ++j)
        if (lp.integrality_[j] != HighsVarType::kContinuous)
          {
            if (j >= first_dual_ && j < first_dual_ + n_dual_) return false;
            int_cols_.push_back(j);
          }
      side_.assign(n_dual_, Side());
      col_sides_.assign(n_col_, {});
      for (const auto& p : lp.bilevel_.pairs)
        {
          const int k = (int)p.second - first_dual_;
          if (k < 0 || k >= n_dual_ || p.first < 0 || p.first >= n_col_)
            continue;
          side_[k] = {1, (int)p.first, p.at_upper, p.bound_val};
          col_sides_[p.first].push_back(k);
        }
      for (const auto& p : lp.bilevel_.row_pairs)
        {
          const int k = (int)p.second - first_dual_;
          if (k < 0 || k >= n_dual_ || p.first < 0 || p.first >= n_row_)
            continue;
          side_[k] = {2, (int)p.first, p.at_upper, p.bound_val};
        }
      col_lo_ = lp.col_lower_;
      col_hi_ = lp.col_upper_;
      int_lo_.clear();
      int_hi_.clear();
      for (int j : int_cols_)
        {
          int_lo_.push_back(col_lo_[j]);
          int_hi_.push_back(col_hi_[j]);
        }
      row_lo_ = lp.row_lower_;
      row_hi_ = lp.row_upper_;
      dlo_.assign(col_lo_.begin() + first_dual_,
                  col_lo_.begin() + first_dual_ + n_dual_);
      dhi_.assign(col_hi_.begin() + first_dual_,
                  col_hi_.begin() + first_dual_ + n_dual_);

      lp.ensureColwise();
      // D rows: rows every nonzero of which sits in the dual block.
      std::vector<char> has(n_row_, 0), mixed(n_row_, 0);
      const auto& st = lp.a_matrix_.start_;
      const auto& ix = lp.a_matrix_.index_;
      const auto& vl = lp.a_matrix_.value_;
      for (int j = 0; j < n_col_; ++j)
        {
          const bool in = j >= first_dual_ && j < first_dual_ + n_dual_;
          for (HighsInt p = st[j]; p < st[j + 1]; ++p)
            {
              has[ix[p]] = 1;
              if (!in) mixed[ix[p]] = 1;
            }
        }
      std::vector<int> map(n_row_, -1);
      for (int r = 0; r < n_row_; ++r)
        if (has[r] && !mixed[r])
          {
            map[r] = (int)drow_src_.size();
            drow_src_.push_back(r);
          }
      if (drow_src_.empty()) return false;
      // row entries of row-kind sides (elastic gap objective, run_relax)
      {
        std::vector<std::vector<int>> row_sides(n_row_);
        for (int k = 0; k < n_dual_; ++k)
          if (side_[k].kind == 2) row_sides[side_[k].idx].push_back(k);
        side_row_.assign(n_dual_, {});
        for (int j = 0; j < n_col_; ++j)
          for (HighsInt p = st[j]; p < st[j + 1]; ++p)
            for (int k : row_sides[ix[p]])
              side_row_[k].push_back({j, vl[p]});
      }

      HighsLp dl;
      dl.num_col_ = n_dual_;
      dl.num_row_ = (HighsInt)drow_src_.size();
      dl.col_cost_.assign(n_dual_, 0.0);
      dl.col_lower_ = dlo_;
      dl.col_upper_ = dhi_;
      for (int r : drow_src_)
        {
          dl.row_lower_.push_back(row_lo_[r]);
          dl.row_upper_.push_back(row_hi_[r]);
        }
      dl.a_matrix_.format_ = MatrixFormat::kColwise;
      dl.a_matrix_.num_col_ = n_dual_;
      dl.a_matrix_.num_row_ = dl.num_row_;
      dl.a_matrix_.start_.assign(1, 0);
      for (int k = 0; k < n_dual_; ++k)
        {
          const int j = first_dual_ + k;
          for (HighsInt p = st[j]; p < st[j + 1]; ++p)
            if (map[ix[p]] >= 0)
              {
                dl.a_matrix_.index_.push_back(map[ix[p]]);
                dl.a_matrix_.value_.push_back(vl[p]);
              }
          dl.a_matrix_.start_.push_back(
            (HighsInt)dl.a_matrix_.index_.size());
        }
      // Auxiliary LPs (aux_lp): silent, one thread, presolve off.
      const LpSettings aux =
        ::beers::util::aux_lp_settings(1, /*presolve_off=*/true);
      dlp_ = ::beers::util::make_aux_lp(aux, src,
                                        ::beers::util::AuxLpOwner::kDvs);
      if (!dlp_) return false;
      set_simplex_scaling(*dlp_, 0);
      if (::beers::util::aux_lp_load(*dlp_, std::move(dl))
            != LpReturn::kOk)
        return false;
      d_size_ = lp_size(*dlp_);

      lp.integrality_.clear();
      lp.bilevel_.pairs.clear();
      lp.bilevel_.row_pairs.clear();
      plp_ = ::beers::util::make_aux_lp(aux, src,
                                        ::beers::util::AuxLpOwner::kDvs);
      if (!plp_ ||
          ::beers::util::aux_lp_load(*plp_, std::move(lp))
            != LpReturn::kOk)
        return false;
      applied_.assign(n_dual_, 2);
      return true;
    }

    double DualVertexSearch::residual(int k, const std::vector<double>& z,
                                      const std::vector<double>& row_act) const
    {
      const Side& s = side_[k];
      double r = 0.0;
      if (s.kind == 1)
        r = s.at_upper ? s.bound - z[s.idx] : z[s.idx] - s.bound;
      else if (s.kind == 2)
        r = s.at_upper ? s.bound - row_act[s.idx] : row_act[s.idx] - s.bound;
      return std::max(0.0, r);
    }

    void DualVertexSearch::set_col_bounds(int col)
    {
      double lo = col_lo_[col], hi = col_hi_[col];
      for (int k : col_sides_[col])
        if (applied_[k] == 1)
          {
            if (side_[k].at_upper) lo = std::max(lo, side_[k].bound);
            else hi = std::min(hi, side_[k].bound);
          }
      plp_->highs().changeColsBounds(1, &col, &lo, &hi);
    }

    void DualVertexSearch::apply(const std::vector<char>& in)
    {
      std::vector<int> dirty;
      for (int k = 0; k < n_dual_; ++k)
        {
          const Side& s = side_[k];
          if (s.kind == 0 || applied_[k] == in[k]) continue;
          applied_[k] = in[k];
          const int dc = first_dual_ + k;
          if (in[k]) plp_->highs().changeColsBounds(1, &dc, &dlo_[k], &dhi_[k]);
          else {
            // Out of support the dual is ZERO by complementarity, so pin it
            // there -- projected onto the column's own range so a dual that
            // cannot reach 0 pins to its nearest bound instead of getting
            // bounds outside its range.  min(lo,0)/min(hi,0) only pinned
            // when dlo_ == 0: a FREE dual (dlo_ < 0, which equality
            // lower-level rows produce) came out as [dlo_, 0] -- not pinned
            // at all, so V(S) could return a non-complementary point that
            // only addIncumbent's certification rejects later.
            const double z = std::max(dlo_[k], std::min(dhi_[k], 0.0));
            plp_->highs().changeColsBounds(1, &dc, &z, &z);
          }
          if (s.kind == 1)
            dirty.push_back(s.idx);
          else
            {
              double lo = row_lo_[s.idx], hi = row_hi_[s.idx];
              if (in[k])
                {
                  if (s.at_upper) lo = s.bound;
                  else hi = s.bound;
                }
              plp_->highs().changeRowsBounds(1, &s.idx, &lo, &hi);
            }
        }
      for (int c : dirty) set_col_bounds(c);
    }

    bool DualVertexSearch::fix_integers(std::vector<double>& z)
    {
      for (size_t k = 0; k < int_cols_.size(); ++k)
        {
          const int j = int_cols_[k];
          const double lo = std::ceil(int_lo_[k] - 1e-9);
          const double hi = std::floor(int_hi_[k] + 1e-9);
          if (!(lo <= hi)) return false;
          const double v = std::max(lo, std::min(hi, std::round(z[j])));
          z[j] = v;
          col_lo_[j] = col_hi_[j] = v;
          set_col_bounds(j);
          if (elp_) elp_->highs().changeColsBounds(1, &j, &v, &v);
        }
      return true;
    }

    int DualVertexSearch::primal_rows_violated(const std::vector<double>& z) const
    {
      // Activities of the rows that hold no dual column (drow_src_ are the
      // dual-only rows; a row with a dual column is a follower row whose
      // dual side the walk owns), on plp_'s matrix.
      HighsSparseMatrix colwise;
      const HighsLp& lp = plp_->highs().getLp();
      const HighsSparseMatrix* a = &BeersObjectLp::colwiseMatrix(lp, colwise);
      std::vector<double> act(n_row_, 0.0);
      std::vector<char> has_dual(n_row_, 0);
      for (int j = 0; j < n_col_; ++j)
        for (HighsInt p = a->start_[j]; p < a->start_[j + 1]; ++p)
          {
            act[a->index_[p]] += a->value_[p] * z[j];
            if (j >= first_dual_ && j < first_dual_ + n_dual_)
              has_dual[a->index_[p]] = 1;
          }
      int n = 0;
      for (int r = 0; r < n_row_; ++r)
        if (!has_dual[r] && (act[r] < row_lo_[r] - 1e-6 * (1 + std::fabs(row_lo_[r]))
                             || act[r] > row_hi_[r] + 1e-6 * (1 + std::fabs(row_hi_[r]))))
          ++n;
      return n;
    }

    double DualVertexSearch::solve_primal(bool presolved)
    {
      ++stats_.lps;
      // the first pinned LP of a call may be presolved (run_impl)
      LpSolveRequest request;
      if (presolved) request.presolve = LpToggle::kOn;
      const LpSolveResult r = run_lp(*plp_, &stats_.t_lp, presolved, request);
      stats_.lp_iters += std::max<LpCount>(0, r.simplex_iterations);
      if (r.status != LpStatus::kOptimal)
        return kHighsInf;
      return r.objective;
    }

    bool DualVertexSearch::read_dual_state()
    {
      lam_ = dlp_->colValues();
      drow_act_ = dlp_->rowValues();
      if (!dlp_->highs().basisValid()) return false;
      const int nc = dlp_->highs().getNumCol(), nr = dlp_->highs().getNumRow();
      cstat_.resize(nc);
      for (int j = 0; j < nc; ++j) cstat_[j] = dlp_->colBasisStatus(j);
      rstat_.resize(nr);
      for (int i = 0; i < nr; ++i) rstat_[i] = dlp_->rowBasisStatus(i);
      // basic variable per position (the header's variable index: j for a
      // column, nc + i for the logical of row i) as -(i+1) for rows
      basic_.resize(drow_src_.size());
      // No rows, no header (getBasicVariables returned kOk for an empty
      // basis); build() never makes such a D, but keep the semantics.
      if (nr == 0) return (int)lam_.size() == n_dual_;
      const HighsInt* header = dlp_->basicHeader();
      if (!header) return false;
      for (size_t p = 0; p < basic_.size(); ++p)
        basic_[p] = header[p] < nc ? header[p] : -(1 + header[p] - nc);
      return (int)lam_.size() == n_dual_;
    }

    bool DualVertexSearch::dual_start(const std::vector<double>& z)
    {
      std::vector<double> row_act(n_row_, 0.0);
      // The column-wise matrix (a converted copy, should the object hold
      // it row-wise).
      HighsSparseMatrix colwise;
      const HighsSparseMatrix* a =
        &BeersObjectLp::colwiseMatrix(plp_->highs().getLp(), colwise);
      const HighsInt* st = a->start_.data();
      const HighsInt* ix = a->index_.data();
      const double* vl = a->value_.data();
      for (int j = 0; j < n_col_; ++j)
        for (HighsInt p = st[j]; p < st[j + 1]; ++p)
          row_act[ix[p]] += vl[p] * z[j];
      std::vector<double> cost(n_dual_, 0.0);
      std::vector<LpIndex> idx(n_dual_);
      for (int k = 0; k < n_dual_; ++k)
        {
          idx[k] = k;
          cost[k] = residual(k, z, row_act);
        }
      dlp_->highs().changeColsCost(n_dual_, idx.data(), cost.data());
      LpSolveRequest request;
      // On the engine the presolved dual start is a cold dual simplex solve
      // behind the LP presolve: the engine has no interior point method,
      // and the scaling option belongs to the other solver (changing it
      // would drop the engine's state).
      const bool engine = ::beers::util::aux_lp_hints(*dlp_) != 0;
      if (dstart_presolve_)
        {
          request.presolve = LpToggle::kOn;
          if (!engine) set_simplex_scaling(*dlp_, 1);
          if (dstart_ipm_ && !engine)
            {
              request.method = LpMethod::kBarrier;
              // crossover as configured before (run_crossover "on", the
              // default), stated: its simplex clean-up is the part the work
              // limit bounds (run_lp)
              request.crossover = LpToggle::kOn;
            }
        }
      // The dual start LP obeys the budget too: unbounded, a 1 s lane
      // spent 26-70 s here on supportcase6 / sing326.  An IPM solve accrues
      // no simplex work, so under det its budget is an iteration limit
      // derived from the per-iteration charge.
      const bool ipm = dstart_presolve_ && dstart_ipm_ && !engine;
      if (ipm && det_)
        request.ipm_iteration_limit = LpCount(
          int(std::max(1.0, std::min(1e9, (cap_ - effort()) * tps_
                                              / (kIpm * d_size_)))));
      LpSolveResult r = run_lp(*dlp_, nullptr, dstart_presolve_, request);
      if (dstart_presolve_ && !engine)
        set_simplex_scaling(*dlp_, 0);
      if (r.status != LpStatus::kOptimal) return false;
      std::fill(cost.begin(), cost.end(), 0.0);
      dlp_->highs().changeColsCost(n_dual_, idx.data(), cost.data());
      // the zero-cost re-solve shares the budget instead of getting a
      // second full one
      r = run_lp(*dlp_, nullptr);
      if (r.status != LpStatus::kOptimal) return false;
      return read_dual_state();
    }

    std::vector<char> DualVertexSearch::support_of(
      const std::vector<double>& lam) const
    {
      std::vector<char> in(n_dual_, 0);
      for (int k = 0; k < n_dual_; ++k)
        in[k] = side_[k].kind != 0 && std::fabs(lam[k]) > 1e-9;
      return in;
    }

    double DualVertexSearch::solve_gap(const std::vector<char>& in)
    {
      if (!elp_)
        {
          // plp_'s model, original boxes, zero objective
          LpModel lp;
          if (BeersObjectLp::fromHighsLp(plp_->highs().getLp(), lp) ==
              LpReturn::kError)
            return kHighsInf;
          lp.col_lower = col_lo_;
          lp.col_upper = col_hi_;
          lp.row_lower = row_lo_;
          lp.row_upper = row_hi_;
          lp.col_cost.assign(n_col_, 0.0);
          lp.offset = 0.0;
          elp_ = ::beers::util::make_aux_lp(
            ::beers::util::aux_lp_settings(1, /*presolve_off=*/true), *host_,
            ::beers::util::AuxLpOwner::kDvs);
          if (!elp_ || elp_->loadModel(std::move(lp)) != LpReturn::kOk)
            {
              elp_.reset();
              return kHighsInf;
            }
          e_applied_.assign(n_dual_, 1);
        }
      // dual pins as in apply(); primal sides stay SOFT (in the objective)
      for (int k = 0; k < n_dual_; ++k)
        {
          if (side_[k].kind == 0 || e_applied_[k] == in[k]) continue;
          e_applied_[k] = in[k];
          const int dc = first_dual_ + k;
          if (in[k]) elp_->highs().changeColsBounds(1, &dc, &dlo_[k], &dhi_[k]);
          else {
            // mirror of the pinned-LP branch above
            const double z = std::max(dlo_[k], std::min(dhi_[k], 0.0));
            elp_->highs().changeColsBounds(1, &dc, &z, &z);
          }
        }
      std::vector<double> cost(n_col_, 0.0);
      double off = 0.0;
      for (int k = 0; k < n_dual_; ++k)
        {
          const Side& s = side_[k];
          if (s.kind == 0 || !in[k]) continue;
          const double sg = s.at_upper ? -1.0 : 1.0;
          off -= sg * s.bound;
          if (s.kind == 1) cost[s.idx] += sg;
          else
            for (const auto& e : side_row_[k]) cost[e.first] += sg * e.second;
        }
      std::vector<LpIndex> idx(n_col_);
      for (int j = 0; j < n_col_; ++j) idx[j] = j;
      elp_->highs().changeColsCost(n_col_, idx.data(), cost.data());
      ++stats_.lps;
      ++stats_.feas_lps;
      const LpSolveResult r = run_lp(*elp_, &stats_.t_lp);
      stats_.lp_iters += std::max<LpCount>(0, r.simplex_iterations);
      if (r.status != LpStatus::kOptimal)
        return kHighsInf;
      return std::max(0.0, r.objective + off);
    }

    bool DualVertexSearch::run(const std::vector<double>& z, double z_obj,
                               const Params& P)
    {
      return run_impl(z, z_obj, P, false);
    }

    bool DualVertexSearch::run_relax(const std::vector<double>& z,
                                     const Params& P)
    {
      return run_impl(z, kHighsInf, P, true);
    }

    bool DualVertexSearch::run_impl(const std::vector<double>& z,
                                    double z_obj, const Params& P, bool relax)
    {
      stats_ = Stats();
      best_obj_ = 1e300;
      best_full_.clear();
      t0_ = std::chrono::steady_clock::now();
      det_ = P.det;
      tps_ = P.ticks_per_sec > 0.0 ? P.ticks_per_sec : 2.1e8;
      cap_ = P.time_cap;
      wall_cap_ = P.wall_cap;
      work_ = 0.0;
      // budget spent: the cap in budget units, or (det) the -t safety net
      auto out_of_time = [&]() {
        return effort() >= P.time_cap || (det_ && wall() >= wall_cap_);
      };
      auto elapsed = [&]() { return effort(); };
      const auto dry_window = [&]() {
        if (!(P.dry_rel > 0.0)) return P.dry_secs;
        return std::min(P.dry_secs,
                        std::max(P.dry_min, P.dry_rel * stats_.t_best));
      };
      auto finish = [&](const char* res) {
        stats_.result = res;
        stats_.secs = wall();
        stats_.effort = effort();
        stats_.best_obj = best_obj_;
        if (relax) return !best_full_.empty();
        return best_obj_ < z_obj - 1e-6 * std::max(1.0, std::fabs(z_obj));
      };
      if (!ok_ || (int)z.size() != n_col_) return finish("unsupported");
      // The integer columns are fixed at the start point's rounded values
      // for the whole run (a seeded start is integral already), and the
      // dual start reads the point as fixed.
      std::vector<double> z_int;
      if (!int_cols_.empty())
        {
          z_int = z;
          if (!fix_integers(z_int)) return finish("int-empty-box");
          stats_.int_fixed = (int)int_cols_.size();
          if (P.count_row_viol)
            stats_.int_row_viol = primal_rows_violated(z_int);
        }
      const std::vector<double>& z0 = int_cols_.empty() ? z : z_int;
      dstart_presolve_ = P.start_presolve;
      dstart_ipm_ = P.dstart_ipm;
      if (!dual_start(z0)) return finish("dual-start-fail");
      stats_.t_dual_start = elapsed();
      std::vector<char> in = support_of(lam_);

      // Evaluation of a support: phase 2 = pinned LP (feasible or not);
      // phase 1 = elastic gap, plus the pinned LP once the gap is ~0.
      struct Eval
      {
        bool feas = false;
        double v = kHighsInf;
      };
      const double gtol = 1e-6;
      bool phase1 = false;
      std::vector<double> ez, erow;  // solution of the last evaluation
      bool start_presolve = false;   // the first pinned LP is presolved
      auto evaluate = [&](const std::vector<char>& s) {
        Eval e;
        // hard deadline: every LP gets only what is left of the budget
        // (run_lp; a per-LP limit of the whole cap let a 25 s fallback run
        // 50 s)
        if (phase1)
          {
            const double g = solve_gap(s);
            e.v = g;
            if (g < kHighsInf)
              {
                ez = elp_->colValues();
                erow = elp_->rowValues();
              }
            if (!(g <= gtol)) return e;
          }
        apply(s);
        const double v = solve_primal(start_presolve);
        if (v < kHighsInf)
          {
            e.feas = true;
            e.v = v;
            ez = plp_->colValues();
            erow = plp_->rowValues();
          }
        return e;
      };
      auto better = [](const Eval& a, const Eval& b) {
        if (a.feas != b.feas) return a.feas;
        if (!(a.v < kHighsInf)) return false;
        return a.v < b.v - 1e-9 * std::max(1.0, std::fabs(a.v));
      };

      start_presolve = P.start_presolve;
      Eval cur = evaluate(in);
      start_presolve = false;
      stats_.t_start_lp = elapsed() - stats_.t_dual_start;
      stats_.start_obj = cur.feas ? cur.v : kHighsInf;
      if (!cur.feas)
        {
          if (!relax) return finish("start-infeasible");
          phase1 = true;
          cur = evaluate(in);
          stats_.start_gap = stats_.min_gap = cur.v;
          if (!(cur.v < kHighsInf)) return finish("gap-lp-fail");
        }
      std::vector<double> cur_z = ez, cur_row = erow;
      double p1_best = phase1 ? cur.v : 0.0;
      // the best point attains the stop objective (root dual bound): no
      // better point exists, the rest of the walk is pure wall clock
      const auto at_bound = [&]() {
        return best_obj_ <= P.stop_obj + 1e-9 * std::max(1.0, std::fabs(P.stop_obj))
          || best_obj_ - P.stop_obj
               <= std::max(P.stop_gap * std::fabs(best_obj_), P.stop_abs_gap);
      };
      if (cur.feas)
        {
          // The dry clock starts with the WALK, not with the (possibly
          // expensive, cold) start solves.  This has to happen on BOTH
          // paths: t_best defaults to 0, so a seeded walk was measuring its
          // dry window from the call start and charging the dual-start LP,
          // the zero-cost re-solve and the pinned start LP against it.  With
          // the seeded window at 0.03 effort seconds that truncates or kills
          // the walk outright as soon as the start solves are not trivial --
          // lotsize_0_100 returns result=dry with iters=0 and start solves
          // of 0.031, and t_best printed 0.000 on every seeded call in the
          // 434-instance rpv2-300 archive.  t_feas stays relax-only: it
          // means "time to reach feasibility", which is -1 by construction
          // for a walk that starts feasible.
          if (relax) stats_.t_feas = elapsed();
          stats_.t_best = elapsed();
          phase1 = false;
          best_obj_ = cur.v;
          best_full_ = cur_z;
          if (at_bound()) return finish("bound");
        }

      const int nb = (int)drow_src_.size();
      auto basis_hash = [&](const std::vector<int>& b) {
        std::vector<int> s(b);
        std::sort(s.begin(), s.end());
        uint64_t h = 1469598103934665603ULL;
        for (int v : s) h = fnv(h, (uint64_t)(v + 2));
        return h;
      };
      auto supp_hash = [&](const std::vector<char>& s) {
        uint64_t h = 1469598103934665603ULL;
        for (int k = 0; k < n_dual_; ++k)
          if (s[k]) h = fnv(h, (uint64_t)k + 1);
        return h;
      };
      std::unordered_set<uint64_t> visited;
      visited.insert(basis_hash(basic_));
      std::unordered_map<uint64_t, Eval> vcache;
      vcache[supp_hash(in)] = cur;

      LpSparseVector w;
      int stall = 0, deg_run = 0;
      const char* res = "iter-limit";
      while (stats_.iters < P.max_iter)
        {
          if (out_of_time())
            {
              res = phase1 ? "time-nofeas" : "time";
              break;
            }
          if (!phase1 && elapsed() - stats_.t_best >= dry_window())
            {
              res = "dry";
              break;
            }
          ++stats_.iters;
          // rank movable nonbasic columns by the residual of their primal
          // side at the current point (a small residual = cheap to tighten)
          std::vector<std::pair<double, int>> cand;
          for (int j = 0; j < n_dual_; ++j)
            {
              const LpBasisStatus s = cstat_[j];
              if (s == LpBasisStatus::kBasic) continue;
              if (!(dhi_[j] > dlo_[j])) continue;
              if (s != LpBasisStatus::kLower &&
                  s != LpBasisStatus::kUpper &&
                  s != LpBasisStatus::kZero)
                continue;
              cand.push_back({residual(j, cur_z, cur_row), j});
            }
          std::sort(cand.begin(), cand.end());

          struct Move
          {
            Eval e;
            int j = -1, leave_pos = -1;
            bool leave_to_upper = false, flip = false;
            std::vector<char> in;
            std::vector<double> z, row;
          } best, bestnew;
          int evaluated = 0, scanned = 0;
          for (const auto& c : cand)
            {
              if (evaluated >= P.max_cand || scanned >= 4 * P.max_cand) break;
              if (out_of_time()) break;
              // the dry window is enforced per candidate, not only between
              // iterations: one iteration evaluates up to max_cand LPs, and
              // on the larger models (xuLarge) that let a 0.3 dry window
              // run to 0.7 after the last improvement
              if (!phase1 && elapsed() - stats_.t_best >= dry_window())
                break;
              const int j = c.second;
              const double dir =
                cstat_[j] == LpBasisStatus::kUpper ? -1.0 : 1.0;
              const auto tf0 = std::chrono::steady_clock::now();
              // the tableau column B^{-1} a_j, nonzeros in the LP's
              // order (the ties below break in that order)
              const LpReturn fst = dlp_->tableauColumn(j, w);
              stats_.t_ftran += std::chrono::duration<double>(
                std::chrono::steady_clock::now() - tf0).count();
              work_ += kFtran * d_size_;
              if (fst != LpReturn::kOk) continue;
              const int nnz = w.count;
              const std::vector<LpIndex>& widx = w.index;
              ++stats_.ftran;
              double tbest = (std::isfinite(dhi_[j]) && std::isfinite(dlo_[j]))
                               ? dhi_[j] - dlo_[j]
                               : kHighsInf;
              int lpos = -1;
              bool lup = false;
              double lw = 0.0;
              for (int q = 0; q < nnz; ++q)
                {
                  const int i = widx[q];
                  const double wi = dir * w.array[i];
                  if (std::fabs(wi) < 1e-9) continue;
                  const int v = basic_[i];
                  double ratio;
                  bool to_up = false;
                  if (v >= 0)
                    {
                      const double val = lam_[v];
                      if (wi > 0)
                        {
                          if (!std::isfinite(dlo_[v])) continue;
                          ratio = (val - dlo_[v]) / wi;
                        }
                      else
                        {
                          if (!std::isfinite(dhi_[v])) continue;
                          ratio = (dhi_[v] - val) / (-wi);
                          to_up = true;
                        }
                    }
                  else
                    {
                      // a basic logical of a D row (equality: redundant
                      // row) blocks at once
                      ratio = 0.0;
                    }
                  ratio = std::max(0.0, ratio);
                  if (ratio < tbest - 1e-12 ||
                      (ratio <= tbest + 1e-12 && lpos >= 0 &&
                       std::fabs(wi) > lw))
                    {
                      tbest = ratio;
                      lpos = i;
                      lup = to_up;
                      lw = std::fabs(wi);
                    }
                }
              if (!(tbest < kHighsInf)) continue;  // ray
              // neighbour basis (for the tabu set)
              std::vector<int> nbas = basic_;
              if (lpos >= 0) nbas[lpos] = j;
              const uint64_t bh = basis_hash(nbas);
              if (lpos >= 0 && visited.count(bh)) continue;
              // neighbour support
              std::vector<char> nin = in;
              for (int q = 0; q < nnz; ++q)
                {
                  const int i = widx[q];
                  const int v = basic_[i];
                  if (v < 0 || side_[v].kind == 0) continue;
                  const double nv = lam_[v] - dir * tbest * w.array[i];
                  nin[v] = std::fabs(nv) > 1e-9;
                }
              if (lpos >= 0 && basic_[lpos] >= 0 &&
                  side_[basic_[lpos]].kind != 0)
                nin[basic_[lpos]] = 0;
              if (side_[j].kind != 0)
                {
                  const double nj = lam_[j] + dir * tbest;
                  nin[j] = std::fabs(nj) > 1e-9;
                }
              ++scanned;
              const uint64_t sh = supp_hash(nin);
              Eval ev;
              bool fresh = false;
              auto it = vcache.find(sh);
              if (it != vcache.end())
                {
                  ev = it->second;
                  ++stats_.cache_hits;
                }
              else
                {
                  ev = evaluate(nin);
                  vcache[sh] = ev;
                  fresh = true;
                  ++evaluated;
                }
              if (!phase1 && !ev.feas) continue;
              auto record = [&](Move& m) {
                m.e = ev;
                m.j = j;
                m.leave_pos = lpos;
                m.leave_to_upper = lup;
                m.flip = lpos < 0;
                m.in = nin;
                if (fresh)
                  {
                    m.z = ez;
                    m.row = erow;
                  }
                else
                  {
                    m.z.clear();
                    m.row.clear();
                  }
              };
              if (better(ev, best.e)) record(best);
              if (nin != in && better(ev, bestnew.e)) record(bestnew);
              // First improvement: the scan runs in residual order (the
              // cheapest side to tighten first), so the first freshly
              // evaluated neighbour that beats the current vertex is taken
              // at once.  Best improvement over the whole scan evaluated
              // ~30 pinned LPs per move -- on xuLarge a capped lane then
              // made only 3-6 moves; first improvement spends 25-39% less
              // lane effort at equal or more root optima (miss99, easy).
              if (fresh && nin != in
                  && ((ev.feas && !cur.feas)
                      || (ev.feas == cur.feas
                          && ev.v < cur.v - 1e-7 * std::max(1.0, std::fabs(cur.v)))))
                break;
            }
          // dry window spent inside this iteration: only a move to a new
          // global best is still taken
          if (!phase1 && elapsed() - stats_.t_best >= dry_window()
              && !(best.j >= 0 && best.e.feas
                   && best.e.v < best_obj_ - 1e-9 * std::max(1.0, std::fabs(best.e.v))))
            {
              res = "dry";
              break;
            }
          if (best.j < 0)
            {
              res = phase1 ? "stuck-nofeas" : "stuck";
              break;
            }
          // Tabu walk: always take the best unvisited neighbour (uphill
          // too); stop after P.tabu moves without a new GLOBAL best.
          const double tol = 1e-7 * std::max(1.0, std::fabs(cur.v));
          if ((best.e.feas && !cur.feas) ||
              (best.e.feas == cur.feas && best.e.v < cur.v - tol))
            ++stats_.improving;
          else if (deg_run >= P.deg_max && bestnew.j >= 0)
            best = std::move(bestnew);  // leave the degenerate plateau
          deg_run = best.in == in ? deg_run + 1 : 0;
          if (stall >= P.tabu)
            {
              res = phase1 ? "patience-nofeas" : "patience";
              break;
            }
          ++stall;
          // take the move on D
          // the pivoted basis, inexact: the LP repairs it if needed
          // (an alien HighsBasis on HiGHS, as the fresh one built here was)
          LpBasis b;
          b.valid = true;
          b.exact = false;
          b.col_status = cstat_;
          b.row_status = rstat_;
          if (best.flip)
            b.col_status[best.j] = cstat_[best.j] == LpBasisStatus::kUpper
                                     ? LpBasisStatus::kLower
                                     : LpBasisStatus::kUpper;
          else
            {
              b.col_status[best.j] = LpBasisStatus::kBasic;
              const int v = basic_[best.leave_pos];
              if (v >= 0)
                b.col_status[v] = best.leave_to_upper
                                    ? LpBasisStatus::kUpper
                                    : LpBasisStatus::kLower;
              else
                b.row_status[-1 - v] = LpBasisStatus::kLower;
            }
          if (dlp_->setBasis(b) != LpReturn::kOk)
            {
              res = "setbasis-fail";
              break;
            }
          // the pivot re-solve obeys the budget like every other LP
          const LpSolveResult pr = run_lp(*dlp_, &stats_.t_move);
          if (pr.status != LpStatus::kOptimal || !read_dual_state())
            {
              res = "pivot-fail";
              break;
            }
          ++stats_.moves;
          visited.insert(basis_hash(basic_));
          std::vector<char> now = support_of(lam_);
          if (now != best.in || best.z.empty())
            {
              // numerics moved the vertex or the point was a cache hit:
              // re-solve the pattern actually in force
              const Eval e = evaluate(now);
              vcache[supp_hash(now)] = e;
              if (!phase1 && !e.feas)
                {
                  res = "move-infeasible";
                  break;
                }
              if (phase1 && !(e.v < kHighsInf))
                {
                  res = "gap-lp-fail";
                  break;
                }
              best.e = e;
              best.z = ez;
              best.row = erow;
            }
          in = now;
          cur = best.e;
          cur_z = std::move(best.z);
          cur_row = std::move(best.row);
          if (phase1)
            {
              if (cur.feas)
                {
                  // first feasible pattern: switch to the improvement walk
                  phase1 = false;
                  vcache.clear();
                  vcache[supp_hash(in)] = cur;
                  stats_.t_feas = elapsed();
                  stats_.feas_moves = stats_.moves;
                  best_obj_ = cur.v;
                  best_full_ = cur_z;
                  stall = 0;
                  stats_.t_best = elapsed();
                  if (at_bound())
                    {
                      res = "bound";
                      break;
                    }
                }
              else if (cur.v < p1_best - 1e-9 * std::max(1.0, p1_best))
                {
                  p1_best = cur.v;
                  stats_.min_gap = cur.v;
                  stall = 0;
                }
            }
          else if (cur.v < best_obj_ - 1e-9 * std::max(1.0, std::fabs(cur.v)))
            {
              best_obj_ = cur.v;
              best_full_ = cur_z;
              stall = 0;
              stats_.max_dry = std::max(stats_.max_dry,
                                        elapsed() - stats_.t_best);
              stats_.t_best = elapsed();
              if (at_bound())
                {
                  res = "bound";
                  break;
                }
            }
        }
      return finish(res);
    }
  }  // namespace core
}  // namespace beers
