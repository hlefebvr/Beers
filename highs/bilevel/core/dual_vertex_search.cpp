// Dual-vertex search (HBS_DVS) -- see dual_vertex_search.h for the idea.
#include "bilevel/core/dual_vertex_search.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <unordered_map>
#include <unordered_set>

#include <bilevel/data/env_flag.hpp>
#include <bilevel/data/highs_model_ops.h>

namespace highs::bilevel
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
    }  // namespace

    DualVertexSearch::DualVertexSearch(const Highs& src, int first_dual,
                                       int n_dual)
      : first_dual_(first_dual), n_dual_(n_dual)
    {
      ok_ = build(src);
    }

    bool DualVertexSearch::build(const Highs& src)
    {
      HighsLp lp = src.getLp();
      for (auto t : lp.integrality_)
        if (t != HighsVarType::kContinuous) return false;
      if (lp.bilevel_.pairs.empty() && lp.bilevel_.row_pairs.empty())
        return false;
      n_col_ = (int)lp.num_col_;
      n_row_ = (int)lp.num_row_;
      if (n_dual_ <= 0 || first_dual_ < 0 || first_dual_ + n_dual_ > n_col_)
        return false;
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
      dlp_.reset(new Highs());
      ::highs::bilevel::util::hgs_aux_lp(*dlp_, 1, true, 0.0, false);
      dlp_->setOptionValue("simplex_scale_strategy", 0);
      if (dlp_->passModel(dl) != HighsStatus::kOk) return false;

      lp.integrality_.clear();
      lp.bilevel_.pairs.clear();
      lp.bilevel_.row_pairs.clear();
      plp_.reset(new Highs());
      ::highs::bilevel::util::hgs_aux_lp(*plp_, 1, true, 0.0, false);
      if (plp_->passModel(lp) != HighsStatus::kOk) return false;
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
      plp_->changeColBounds(col, lo, hi);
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
          if (in[k]) plp_->changeColBounds(dc, dlo_[k], dhi_[k]);
          else plp_->changeColBounds(dc, std::min(dlo_[k], 0.0),
                                     std::min(dhi_[k], 0.0));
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
              plp_->changeRowBounds(s.idx, lo, hi);
            }
        }
      for (int c : dirty) set_col_bounds(c);
    }

    double DualVertexSearch::solve_primal()
    {
      ++stats_.lps;
      const auto tl0 = std::chrono::steady_clock::now();
      try
        {
          plp_->run();
        }
      catch (...)
        {
          return kHighsInf;
        }
      stats_.t_lp += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - tl0).count();
      stats_.lp_iters += plp_->getInfo().simplex_iteration_count;
      if (plp_->getModelStatus() != HighsModelStatus::kOptimal)
        return kHighsInf;
      return plp_->getInfo().objective_function_value;
    }

    bool DualVertexSearch::read_dual_state()
    {
      const HighsSolution& sol = dlp_->getSolution();
      lam_ = sol.col_value;
      drow_act_ = sol.row_value;
      const HighsBasis& b = dlp_->getBasis();
      if (!b.valid) return false;
      cstat_ = b.col_status;
      rstat_ = b.row_status;
      basic_.assign(drow_src_.size(), 0);
      if (dlp_->getBasicVariables(basic_.data()) != HighsStatus::kOk)
        return false;
      return (int)lam_.size() == n_dual_;
    }

    bool DualVertexSearch::dual_start(const std::vector<double>& z)
    {
      std::vector<double> row_act(n_row_, 0.0);
      const HighsLp& lp = plp_->getLp();
      const auto& st = lp.a_matrix_.start_;
      const auto& ix = lp.a_matrix_.index_;
      const auto& vl = lp.a_matrix_.value_;
      for (int j = 0; j < n_col_; ++j)
        for (HighsInt p = st[j]; p < st[j + 1]; ++p)
          row_act[ix[p]] += vl[p] * z[j];
      std::vector<double> cost(n_dual_, 0.0);
      std::vector<HighsInt> idx(n_dual_);
      for (int k = 0; k < n_dual_; ++k)
        {
          idx[k] = k;
          cost[k] = residual(k, z, row_act);
        }
      dlp_->changeColsCost(n_dual_, idx.data(), cost.data());
      if (dstart_presolve_)
        {
          dlp_->setOptionValue("presolve", "on");
          dlp_->setOptionValue("simplex_scale_strategy", 1);
          if (dstart_ipm_)
            dlp_->setOptionValue("solver", "ipm");
        }
      // The dual start LP obeys the run's wall cap too: unbounded, a 1 s
      // lane spent 26-70 s here on supportcase6 / sing326.
      dlp_->setOptionValue("time_limit", dstart_tl_);
      const auto td = std::chrono::steady_clock::now();
      dlp_->run();
      if (dstart_presolve_)
        {
          dlp_->setOptionValue("presolve", "off");
          dlp_->setOptionValue("simplex_scale_strategy", 0);
          dlp_->setOptionValue("solver", "choose");
        }
      if (dlp_->getModelStatus() != HighsModelStatus::kOptimal) return false;
      std::fill(cost.begin(), cost.end(), 0.0);
      dlp_->changeColsCost(n_dual_, idx.data(), cost.data());
      // the zero-cost re-solve shares the start LP's cap instead of getting
      // a second full one
      dlp_->setOptionValue(
        "time_limit",
        std::max(0.05, dstart_tl_ - std::chrono::duration<double>(
                                      std::chrono::steady_clock::now() - td)
                                      .count()));
      dlp_->run();
      if (dlp_->getModelStatus() != HighsModelStatus::kOptimal) return false;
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
          HighsLp lp = plp_->getLp();
          lp.col_lower_ = col_lo_;
          lp.col_upper_ = col_hi_;
          lp.row_lower_ = row_lo_;
          lp.row_upper_ = row_hi_;
          lp.col_cost_.assign(n_col_, 0.0);
          lp.offset_ = 0.0;
          elp_.reset(new Highs());
          ::highs::bilevel::util::hgs_aux_lp(*elp_, 1, true, 0.0, false);
          if (elp_->passModel(lp) != HighsStatus::kOk)
            {
              elp_.reset();
              return kHighsInf;
            }
          e_applied_.assign(n_dual_, 1);
        }
      elp_->setOptionValue("time_limit", std::max(0.05, lp_tl_));
      // dual pins as in apply(); primal sides stay SOFT (in the objective)
      for (int k = 0; k < n_dual_; ++k)
        {
          if (side_[k].kind == 0 || e_applied_[k] == in[k]) continue;
          e_applied_[k] = in[k];
          const int dc = first_dual_ + k;
          if (in[k]) elp_->changeColBounds(dc, dlo_[k], dhi_[k]);
          else elp_->changeColBounds(dc, std::min(dlo_[k], 0.0),
                                     std::min(dhi_[k], 0.0));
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
      std::vector<HighsInt> idx(n_col_);
      for (int j = 0; j < n_col_; ++j) idx[j] = j;
      elp_->changeColsCost(n_col_, idx.data(), cost.data());
      ++stats_.lps;
      ++stats_.feas_lps;
      const auto tl0 = std::chrono::steady_clock::now();
      try
        {
          elp_->run();
        }
      catch (...)
        {
          return kHighsInf;
        }
      stats_.t_lp += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - tl0).count();
      stats_.lp_iters += elp_->getInfo().simplex_iteration_count;
      if (elp_->getModelStatus() != HighsModelStatus::kOptimal)
        return kHighsInf;
      return std::max(0.0, elp_->getInfo().objective_function_value + off);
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
      const auto t0 = std::chrono::steady_clock::now();
      auto elapsed = [&]() {
        return std::chrono::duration<double>(
                 std::chrono::steady_clock::now() - t0).count();
      };
      auto finish = [&](const char* res) {
        stats_.result = res;
        stats_.secs = elapsed();
        stats_.best_obj = best_obj_;
        if (relax) return !best_full_.empty();
        return best_obj_ < z_obj - 1e-6 * std::max(1.0, std::fabs(z_obj));
      };
      if (!ok_ || (int)z.size() != n_col_) return finish("unsupported");
      dstart_presolve_ = P.start_presolve;
      dstart_ipm_ = P.dstart_ipm >= 0 ? P.dstart_ipm > 0
                                      : ::highs::bilevel::util::hbs_env_on("HBS_DVS_DSTART_IPM", false);
      dstart_tl_ = std::max(0.05, P.time_cap);
      if (!dual_start(z)) return finish("dual-start-fail");
      stats_.t_dual_start = elapsed();
      std::vector<char> in = support_of(lam_);
      lp_tl_ = std::max(0.05, P.time_cap);
      plp_->setOptionValue("time_limit", lp_tl_);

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
      auto evaluate = [&](const std::vector<char>& s) {
        Eval e;
        // hard deadline: every LP gets only what is left of the cap
        // (a per-LP limit of the whole cap let a 25 s fallback run 50 s)
        lp_tl_ = std::max(0.05, P.time_cap - elapsed());
        plp_->setOptionValue("time_limit", lp_tl_);
        if (phase1)
          {
            const double g = solve_gap(s);
            e.v = g;
            if (g < kHighsInf)
              {
                ez = elp_->getSolution().col_value;
                erow = elp_->getSolution().row_value;
              }
            if (!(g <= gtol)) return e;
          }
        apply(s);
        const double v = solve_primal();
        if (v < kHighsInf)
          {
            e.feas = true;
            e.v = v;
            ez = plp_->getSolution().col_value;
            erow = plp_->getSolution().row_value;
          }
        return e;
      };
      auto better = [](const Eval& a, const Eval& b) {
        if (a.feas != b.feas) return a.feas;
        if (!(a.v < kHighsInf)) return false;
        return a.v < b.v - 1e-9 * std::max(1.0, std::fabs(a.v));
      };

      if (P.start_presolve) plp_->setOptionValue("presolve", "on");
      Eval cur = evaluate(in);
      if (P.start_presolve) plp_->setOptionValue("presolve", "off");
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
        return best_obj_ <= P.stop_obj + 1e-9 * std::max(1.0, std::fabs(P.stop_obj));
      };
      if (cur.feas)
        {
          // the dry clock starts with the walk, not with the (possibly
          // expensive, cold) start solves
          if (relax) stats_.t_feas = stats_.t_best = elapsed();
          phase1 = false;
          best_obj_ = cur.v;
          best_full_ = cur_z;
          if (at_bound()) return finish("bound");
        }

      const int nb = (int)drow_src_.size();
      auto basis_hash = [&](const std::vector<HighsInt>& b) {
        std::vector<HighsInt> s(b);
        std::sort(s.begin(), s.end());
        uint64_t h = 1469598103934665603ULL;
        for (HighsInt v : s) h = fnv(h, (uint64_t)(v + 2));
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

      std::vector<double> w(nb);
      std::vector<HighsInt> widx(nb);
      int stall = 0, deg_run = 0;
      const char* res = "iter-limit";
      while (stats_.iters < P.max_iter)
        {
          if (elapsed() >= P.time_cap)
            {
              res = phase1 ? "time-nofeas" : "time";
              break;
            }
          if (!phase1 && elapsed() - stats_.t_best >= P.dry_secs)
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
              const HighsBasisStatus s = cstat_[j];
              if (s == HighsBasisStatus::kBasic) continue;
              if (!(dhi_[j] > dlo_[j])) continue;
              if (s != HighsBasisStatus::kLower &&
                  s != HighsBasisStatus::kUpper &&
                  s != HighsBasisStatus::kZero)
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
              if (elapsed() >= P.time_cap) break;
              const int j = c.second;
              const double dir =
                cstat_[j] == HighsBasisStatus::kUpper ? -1.0 : 1.0;
              HighsInt nnz = 0;
              const auto tf0 = std::chrono::steady_clock::now();
              const HighsStatus fst =
                dlp_->getReducedColumn(j, w.data(), &nnz, widx.data());
              stats_.t_ftran += std::chrono::duration<double>(
                std::chrono::steady_clock::now() - tf0).count();
              if (fst != HighsStatus::kOk) continue;
              ++stats_.ftran;
              double tbest = (std::isfinite(dhi_[j]) && std::isfinite(dlo_[j]))
                               ? dhi_[j] - dlo_[j]
                               : kHighsInf;
              int lpos = -1;
              bool lup = false;
              double lw = 0.0;
              for (HighsInt q = 0; q < nnz; ++q)
                {
                  const int i = widx[q];
                  const double wi = dir * w[i];
                  if (std::fabs(wi) < 1e-9) continue;
                  const HighsInt v = basic_[i];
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
              std::vector<HighsInt> nbas = basic_;
              if (lpos >= 0) nbas[lpos] = j;
              const uint64_t bh = basis_hash(nbas);
              if (lpos >= 0 && visited.count(bh)) continue;
              // neighbour support
              std::vector<char> nin = in;
              for (HighsInt q = 0; q < nnz; ++q)
                {
                  const int i = widx[q];
                  const HighsInt v = basic_[i];
                  if (v < 0 || side_[v].kind == 0) continue;
                  const double nv = lam_[v] - dir * tbest * w[i];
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
          HighsBasis b;
          b.valid = true;
          b.col_status = cstat_;
          b.row_status = rstat_;
          if (best.flip)
            b.col_status[best.j] = cstat_[best.j] == HighsBasisStatus::kUpper
                                     ? HighsBasisStatus::kLower
                                     : HighsBasisStatus::kUpper;
          else
            {
              b.col_status[best.j] = HighsBasisStatus::kBasic;
              const HighsInt v = basic_[best.leave_pos];
              if (v >= 0)
                b.col_status[v] = best.leave_to_upper
                                    ? HighsBasisStatus::kUpper
                                    : HighsBasisStatus::kLower;
              else
                b.row_status[-1 - v] = HighsBasisStatus::kLower;
            }
          const auto tm0 = std::chrono::steady_clock::now();
          if (dlp_->setBasis(b) != HighsStatus::kOk)
            {
              res = "setbasis-fail";
              break;
            }
          // the pivot re-solve obeys the hard deadline like every other LP
          // (dlp_ still carries the dual start's full-cap limit otherwise)
          dlp_->setOptionValue("time_limit",
                               std::max(0.05, P.time_cap - elapsed()));
          dlp_->run();
          stats_.t_move += std::chrono::duration<double>(
            std::chrono::steady_clock::now() - tm0).count();
          if (dlp_->getModelStatus() != HighsModelStatus::kOptimal ||
              !read_dual_state())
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
}  // namespace highs::bilevel
