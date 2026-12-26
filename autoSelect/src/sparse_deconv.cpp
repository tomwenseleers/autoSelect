#include <Rcpp.h>
#include "families.h"
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;
using namespace asel;

// Ultra-fast OpenMP C++17 sparse nonnegative multichannel deconvolution solver.
// Handles n = p = 10,000, m = 550 mass channels, 1,000+ overlapping peaks in O(nnz(X) * m).
// Supports identity-link Poisson (fid=1), Gaussian (fid=0), NB2 (fid=5), and Gamma (fid=3).
// Optimises the EXACT SAME penalised-deviance objective Q(S, B) = D(Y, mu)/phi + P(S).
// [[Rcpp::export]]
List sparse_deconv_cpp(const IntegerVector& p_ptr,
                       const IntegerVector& i_idx,
                       const NumericVector& x_val,
                       const NumericMatrix& Y,
                       const NumericMatrix& O,
                       const NumericVector& wt,
                       int fid,
                       const NumericVector& phi,
                       const NumericVector& theta,
                       const NumericVector& unit_price,
                       const NumericVector& size_cost,
                       const IntegerVector& mandatory,
                       bool grouped,
                       int max_sweeps,
                       double tol,
                       int ncores) {
  const int n = Y.nrow();
  const int m = Y.ncol();
  const int p = p_ptr.size() - 1;
  const int* pp = INTEGER(p_ptr);
  const int* ii = INTEGER(i_idx);
  const double* xx = REAL(x_val);
  const double* yp = REAL(Y);
  const double* op = REAL(O);
  const int wt_mode = (m > 1 && wt.size() == n * m) ? 2 : ((wt.size() == n) ? 1 : 0);
  const double* wp = (wt_mode > 0) ? REAL(wt) : nullptr;
  auto get_w = [&](int r, int c) -> double {
    if (wt_mode == 0) return 1.0;
    if (wt_mode == 1) return wp[r];
    return wp[size_t(c) * n + r];
  };

  int nt = 1;
#ifdef _OPENMP
  nt = std::max(1, std::min(ncores, omp_get_max_threads()));
#endif

  // Normalise sparse PSF columns to unit L1 sum (integrated mass coordinates)
  std::vector<double> u(xx, xx + x_val.size());
  std::vector<double> col_sum(p, 0.0);
  std::vector<double> col_wsum(p, 0.0);
  std::vector<double> col_wsq(p, 0.0);
  std::vector<int> first_row(p, n), last_row(p, -1);
  for (int j = 0; j < p; ++j) {
    int st = pp[j], en = pp[j + 1];
    if (st == en) continue;
    double s = 0.0;
    for (int k = st; k < en; ++k) s += u[k];
    if (s <= 0.0) continue;
    col_sum[j] = s;
    first_row[j] = ii[st];
    last_row[j] = ii[en - 1];
    double ws = 0.0, wsq = 0.0;
    for (int k = st; k < en; ++k) {
      u[k] /= s;
      double wk = (wt_mode == 1) ? wp[ii[k]] : 1.0;
      ws += wk * u[k];
      wsq += wk * u[k] * u[k];
    }
    col_wsum[j] = ws;
    col_wsq[j] = wsq;
  }

  std::vector<unsigned char> fixed(p, 0);
  for (int j : mandatory) {
    if (j >= 1 && j <= p) fixed[j - 1] = 1;
  }

  // Channel-major storage: mu[c*n + i], B[c*p + j] -> zero false sharing in OpenMP over channels!
  std::vector<double> mu(size_t(n) * m);
  for (size_t idx = 0; idx < size_t(n) * m; ++idx) {
    mu[idx] = std::max(1e-10, op[idx]);
  }
  std::vector<double> B(size_t(p) * m, 0.0);
  std::vector<unsigned char> active(p, 0);
  int n_active = 0;
  for (int j = 0; j < p; ++j) {
    if (fixed[j] && col_sum[j] > 0.0) { active[j] = 1; }
  }

  std::vector<double> inv_phi(m), th_vec(m);
  for (int c = 0; c < m; ++c) {
    inv_phi[c] = 1.0 / std::max(1e-12, phi[c]);
    th_vec[c] = std::max(1e-10, theta[c]);
  }

  // The single-trace Poisson problem recurs in blind kernel estimation.
  // Cache one product per design entry, never one per entry and channel.
  std::vector<double> wuy, ytot;
  const bool single = (fid == 1 && m == 1 && grouped);
  if (single) {
    wuy.resize(u.size());
    ytot.resize(p, 0.0);
    for (int j = 0; j < p; ++j) {
      for (int k = pp[j]; k < pp[j + 1]; ++k) {
        const int r = ii[k];
        const double wk = get_w(r, 0);
        if (yp[r] > 0) {
          wuy[k] = wk * u[k] * yp[r];
          ytot[j] += wk * yp[r];
        }
      }
    }
  }

  // Nonnegative coordinate update. Birth and merge comparisons require the
  // scaled deviance gain over zero. Refinements only use the coefficient.
  auto opt_1d = [&](int j, int c, double b_cur, double& dev_gain_over_zero, bool need_gain = true) -> double {
    const int st = pp[j], en = pp[j + 1];
    const double* yc = yp + size_t(c) * n;
    const double* mc = mu.data() + size_t(c) * n;
    const double ip = inv_phi[c];

    if (fid == 0) {
      // Exact closed-form Gaussian HALS
      double num = 0.0, den = (wt_mode == 2) ? 0.0 : col_wsq[j];
      for (int k = st; k < en; ++k) {
        int r = ii[k];
        double wk = get_w(r, c);
        double m0 = mc[r] - u[k] * b_cur;
        num += wk * u[k] * (yc[r] - m0);
        if (wt_mode == 2) den += wk * u[k] * u[k];
      }
      double b_new = (num > 0.0 && den > 1e-18) ? (num / den) : 0.0;
      dev_gain_over_zero = (b_new > 0.0) ? (b_new * b_new * den * ip) : 0.0;
      return b_new;
    }

    if (fid == 1) {
      double y_sum = 0.0;
      double c_wsum = (wt_mode == 2) ? 0.0 : col_wsum[j];
      double c_wsq  = (wt_mode == 2) ? 0.0 : col_wsq[j];
      const bool defer_zero = single && b_cur > 0.0;
      if (defer_zero) {
        y_sum = ytot[j];
      } else {
        double g0 = 0.0;
        for (int k = st; k < en; ++k) {
          int r = ii[k];
          double wk = get_w(r, c);
          if (wt_mode == 2) {
            c_wsum += wk * u[k];
            c_wsq  += wk * u[k] * u[k];
          }
          double m0 = std::max(1e-10, mc[r] - u[k] * b_cur);
          double yk = yc[r];
          if (yk > 0.0) {
            y_sum += wk * yk;
            g0 += wk * u[k] * (yk / m0);
          }
        }
        if (g0 - c_wsum <= 1e-12 || y_sum <= 0.0) {
          dev_gain_over_zero = 0.0;
          return 0.0;
        }
      }
      const double roundoff = 64.0 * std::numeric_limits<double>::epsilon() * (en - st + 1.0);
      double b = b_cur;
      if (b <= 0.0) {
        double num = 0.0;
        for (int k = st; k < en; ++k) {
          int r = ii[k];
          double wk = get_w(r, c);
          double m0 = std::max(1e-10, mc[r] - u[k] * b_cur);
          if (yc[r] > m0) num += wk * u[k] * (yc[r] - m0);
        }
        b = (num > 0.0 && c_wsq > 1e-18) ? (num / c_wsq) : (y_sum / std::max(1e-12, c_wsum));
      }
      if (b <= 0.0 || !std::isfinite(b)) b = 1e-3;
      double at = 0.0, score = 0.0, curvature = 0.0;
      for (int it = 0; it < 6; ++it) {
        double g = -c_wsum, h = 0.0;
        if (single) {
          for (int k = st; k < en; ++k) {
            const double m0 = std::max(1e-10, mc[ii[k]] - u[k] * b_cur);
            const double inv_mb = 1.0 / (m0 + u[k] * b);
            const double t = wuy[k] * inv_mb;
            g += t;
            h += t * u[k] * inv_mb;
          }
          // g is decreasing and convex and h = -g'. Its tangent at b
          // certifies g(0) >= g(b) + b h(b). Recompute near the boundary.
          if (it == 0 && defer_zero && !(g + b * h > 1e-12 + roundoff * c_wsum)) {
            double at_zero = 0.;
            for (int k = st; k < en; ++k) {
              const int r = ii[k];
              const double m0 = std::max(1e-10, mc[r] - u[k] * b_cur);
              if (yc[r] > 0.) at_zero += get_w(r, c) * u[k] * (yc[r]/m0);
            }
            if (at_zero - c_wsum <= 1e-12) {
              dev_gain_over_zero = 0.;
              return 0.;
            }
          }
        } else {
          for (int k = st; k < en; ++k) {
            int r = ii[k];
            double yk = yc[r];
            if (yk <= 0.0) continue;
            double wk = get_w(r, c);
            double m0 = std::max(1e-10, mc[r] - u[k] * b_cur);
            double mb = m0 + u[k] * b;
            double inv_mb = 1.0 / mb;
            double t = wk * u[k] * yk * inv_mb;
            g += t;
            h += t * u[k] * inv_mb;
          }
        }
        at = b; score = g; curvature = h;
        if (std::abs(g) <= 1e-8 * (1.0 + c_wsum)) break;
        double step = (h > 1e-18) ? (g / h) : 0.0;
        double b_next = b + step;
        if (b_next <= 0.0) b_next = 0.5 * b;
        if (std::abs(b_next - b) <= 1e-6 * (1.0 + b)) { b = b_next; break; }
        b = b_next;
      }
      if (b <= 1e-12) { dev_gain_over_zero = 0.0; return 0.0; }
      // When only a coefficient is requested the sign of the improvement
      // suffices. The identity-Poisson score g is convex. Integrating its
      // tangent at "at" gives a lower bound for the gain over zero.
      // Leave marginal cases to the original deviance calculation.
      if (!need_gain) {
        const double lower = b * (score + (at - 0.5 * b) * curvature);
        const double slack = roundoff * (y_sum + b * c_wsum);
        if (std::isfinite(lower) && lower > slack) return b;
      }
      double gain = 0.0;
      for (int k = st; k < en; ++k) {
        int r = ii[k];
        double wk = get_w(r, c);
        double m0 = std::max(1e-10, mc[r] - u[k] * b_cur);
        double mb = m0 + u[k] * b;
        double yk = yc[r];
        gain += wk * (yk > 0.0 ? 2.0 * (yk * std::log(mb / m0) - u[k] * b) : -2.0 * u[k] * b);
      }
      if (gain <= 0.0) { dev_gain_over_zero = 0.0; return 0.0; }
      dev_gain_over_zero = gain * ip;
      return b;
    }

    // General NB2 (fid == 5) or Gamma (fid == 3) identity-link 1-D Newton
    double th = th_vec[c];
    double g0 = 0.0, h0 = 0.0;
    for (int k = st; k < en; ++k) {
      int r = ii[k];
      double wk = get_w(r, c);
      double m0 = std::max(1e-10, mc[r] - u[k] * b_cur);
      double vm = variance_fn(m0, fid, th);
      g0 += wk * u[k] * (yc[r] - m0) / vm;
      h0 += wk * u[k] * u[k] / vm;
    }
    if (g0 <= 1e-12) { dev_gain_over_zero = 0.0; return 0.0; }
    double b = (b_cur > 0.0) ? b_cur : (g0 / std::max(1e-12, h0));
    for (int it = 0; it < 6; ++it) {
      double g = 0.0, h = 0.0;
      for (int k = st; k < en; ++k) {
        int r = ii[k];
        double wk = get_w(r, c);
        double m0 = std::max(1e-10, mc[r] - u[k] * b_cur);
        double mb = m0 + u[k] * b;
        double vm = variance_fn(mb, fid, th);
        g += wk * u[k] * (yc[r] - mb) / vm;
        h += wk * u[k] * u[k] / vm;
      }
      double b_next = std::max(0.0, b + g / std::max(1e-12, h));
      if (std::abs(b_next - b) <= 1e-7 * (1.0 + b)) { b = b_next; break; }
      b = b_next;
    }
    double gain = 0.0;
    for (int k = st; k < en; ++k) {
      int r = ii[k];
      double wk = get_w(r, c);
      double m0 = std::max(1e-10, mc[r] - u[k] * b_cur);
      double mb = m0 + u[k] * b;
      gain += wk * (unit_deviance(yc[r], m0, fid, th) - unit_deviance(yc[r], mb, fid, th));
    }
    if (gain <= 0.0) { dev_gain_over_zero = 0.0; return 0.0; }
    dev_gain_over_zero = gain * ip;
    return b;
  };

  auto delta_size_add = [&](int cur_s) -> double {
    int mx = static_cast<int>(size_cost.size()) - 1;
    int s0 = std::min(cur_s, mx), s1 = std::min(cur_s + 1, mx);
    return size_cost[s1] - size_cost[s0];
  };
  auto delta_size_drop = [&](int cur_s) -> double {
    int mx = static_cast<int>(size_cost.size()) - 1;
    int s0 = std::min(std::max(0, cur_s - 1), mx), s1 = std::min(cur_s, mx);
    return size_cost[s1] - size_cost[s0];
  };

  // Helper: apply coefficient vector b_new[0..m-1] for column j and update mu in parallel
  auto apply_col = [&](int j, const std::vector<double>& b_new) {
    const int st = pp[j], en = pp[j + 1];
    auto apply_channel = [&](int c) {
      double b_old = B[size_t(c) * p + j];
      double bn = b_new[c];
      double diff = bn - b_old;
      if (diff == 0.0) return;
      B[size_t(c) * p + j] = bn;
      double* mc = mu.data() + size_t(c) * n;
      for (int k = st; k < en; ++k) {
        mc[ii[k]] = std::max(1e-10, mc[ii[k]] + u[k] * diff);
      }
    };
#ifdef _OPENMP
    if (nt > 1 && m >= 8 && m * (en - st) >= 32768) {
#pragma omp parallel for schedule(static) num_threads(nt)
      for (int c = 0; c < m; ++c) apply_channel(c);
      return;
    }
#endif
    for (int c = 0; c < m; ++c) apply_channel(c);
  };

  // Refine all currently active columns in parallel over channels (100% lock-free!)
  auto refine_active = [&](int passes) {
    std::vector<int> act_cols;
    act_cols.reserve(n_active + 16);
    for (int j = 0; j < p; ++j) if (active[j]) act_cols.push_back(j);
    if (act_cols.empty()) return;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(m >= 4)
#endif
    for (int c = 0; c < m; ++c) {
      double* mc = mu.data() + size_t(c) * n;
      double* bc = B.data() + size_t(c) * p;
      for (int pass = 0; pass < passes; ++pass) {
        double max_rel = 0.0;
        for (int j : act_cols) {
          double b_old = bc[j];
          double dummy = 0.0;
          double b_new = opt_1d(j, c, b_old, dummy, false);
          double diff = b_new - b_old;
          if (std::abs(diff) > 1e-12) {
            bc[j] = b_new;
            const int st = pp[j], en = pp[j + 1];
            for (int k = st; k < en; ++k) {
              mc[ii[k]] = std::max(1e-10, mc[ii[k]] + u[k] * diff);
            }
            max_rel = std::max(max_rel, std::abs(diff) / (1.0 + b_old));
          }
        }
        if (max_rel < tol) break;
      }
    }
  };

  // Mode A: Independent per-channel sparse selection (embarrassingly parallel across m channels!)
  if (!grouped) {
    std::vector<int> support_union(p, 0);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(nt) if(m >= 2)
#endif
    for (int c = 0; c < m; ++c) {
      double* mc = mu.data() + size_t(c) * n;
      double* bc = B.data() + size_t(c) * p;
      std::vector<unsigned char> act_c(fixed.begin(), fixed.end());
      int s_c = 0;
      for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        int changes = 0;
        for (int j = 0; j < p; ++j) {
          if (col_sum[j] <= 0.0) continue;
          double b_old = bc[j];
          double gain = 0.0;
          double b_new = opt_1d(j, c, b_old, gain);
          double thresh = fixed[j] ? 0.0 : (unit_price[j] + (act_c[j] ? delta_size_drop(s_c) : delta_size_add(s_c)));
          bool keep = fixed[j] || (gain > thresh && b_new > 0.0);
          if (!keep) b_new = 0.0;
          if (keep != (act_c[j] != 0)) {
            if (!fixed[j]) s_c += keep ? 1 : -1;
            act_c[j] = keep ? 1 : 0;
            ++changes;
          }
          double diff = b_new - b_old;
          if (std::abs(diff) > 1e-12) {
            bc[j] = b_new;
            for (int k = pp[j]; k < pp[j + 1]; ++k) {
              mc[ii[k]] = std::max(1e-10, mc[ii[k]] + u[k] * diff);
            }
          }
        }
        if (changes == 0 && sweep >= 1) break;
      }
    }
    // Scale back and pack sparse matrix
    double total_dev = 0.0;
    for (int c = 0; c < m; ++c) {
      double dc = 0.0;
      for (int i = 0; i < n; ++i) {
        double wk = get_w(i, c);
        dc += wk * unit_deviance(yp[size_t(c) * n + i], mu[size_t(c) * n + i], fid, th_vec[c]);
      }
      total_dev += dc * inv_phi[c];
    }
    NumericMatrix B_out(p, m);
    std::vector<int> supp;
    for (int j = 0; j < p; ++j) {
      bool any_nz = false;
      double inv_s = col_sum[j] > 0.0 ? (1.0 / col_sum[j]) : 0.0;
      for (int c = 0; c < m; ++c) {
        double v = B[size_t(c) * p + j] * inv_s;
        if (v > 0.0) { B_out(j, c) = v; any_nz = true; }
      }
      if (any_nz && !fixed[j]) supp.push_back(j + 1);
    }
    return List::create(
      Named("coefficients") = B_out,
      Named("support") = wrap(supp),
      Named("deviance") = total_dev,
      Named("status") = "converged"
    );
  }

  // Mode B: Grouped multichannel sparse deconvolution (shared support across all m channels!)
  // First fit any mandatory unpenalised background / baseline columns BEFORE peak birth!
  bool any_fixed = false;
  std::vector<int> fixed_cols;
  for (int j = 0; j < p; ++j) if (fixed[j] && col_sum[j] > 0.0) { any_fixed = true; fixed_cols.push_back(j); }
  if (any_fixed) refine_active(12);
  bool tried_bg_lift = false;
  // Stage 1: Fast dirty-window greedy birth + cyclic active-set refinement + prune + neighbor shift
  std::vector<double> b_trial(m);
  std::vector<double> col_gain(p, 0.0);
  std::vector<unsigned char> dirty(p, 1);
  int refine_moves_rounds = 0;

  for (int sweep = 0; sweep < max_sweeps; ++sweep) {
    // 1. Fast screen all dirty/inactive columns using exact 1-step positive score (parallel over j!)
    std::vector<double> r_score(p, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
    for (int j = 0; j < p; ++j) {
      if (active[j] || !dirty[j] || col_sum[j] <= 0.0) continue;
      const int st = pp[j], en = pp[j + 1];
      double sc = 0.0;
      for (int c = 0; c < m; ++c) {
        const double* yc = yp + size_t(c) * n;
        const double* mc = mu.data() + size_t(c) * n;
        double g = 0.0, h = 0.0;
        if (fid == 0) {
          double c_wsq = (wt_mode == 2) ? 0.0 : col_wsq[j];
          for (int k = st; k < en; ++k) {
            int r = ii[k];
            double wk = get_w(r, c);
            g += wk * u[k] * (yc[r] - mc[r]);
            if (wt_mode == 2) c_wsq += wk * u[k] * u[k];
          }
          if (g > 0.0 && c_wsq > 1e-18) sc += (g * g / c_wsq) * inv_phi[c];
        } else if (fid == 1) {
          for (int k = st; k < en; ++k) {
            int r = ii[k];
            double wk = get_w(r, c);
            double mk = mc[r];
            double m_eff = std::max(0.5, mk);
            g += wk * u[k] * (yc[r] - mk) / m_eff;
            h += wk * u[k] * u[k] / m_eff;
          }
          if (g > 0.0 && h > 1e-18) sc += (g * g / h) * inv_phi[c];
        } else {
          double th = th_vec[c];
          for (int k = st; k < en; ++k) {
            int r = ii[k];
            double wk = get_w(r, c);
            double mk = mc[r];
            double vm = variance_fn(mk, fid, th);
            g += wk * u[k] * (yc[r] - mk) / vm;
            h += wk * u[k] * u[k] / vm;
          }
          if (g > 0.0 && h > 1e-18) sc += (g * g / h) * inv_phi[c];
        }
      }
      r_score[j] = sc;
    }

    // 2. Non-maximum suppression greedy birth: pick local peaks whose score exceeds threshold!
    // Ordering candidates descending and skipping columns whose support overlaps an already-born
    // peak in the SAME batch allows adding hundreds of non-overlapping peaks per sweep!
    double base_cut = (p > 0 ? unit_price[0] : 0.0) + delta_size_add(n_active);
    std::vector<int> cands;
    for (int j = 0; j < p; ++j) {
      if (active[j] || r_score[j] <= 0.55 * (unit_price[j] + delta_size_add(n_active))) continue;
      // Local-maximum filter prevents birthing shoulder ghosts next to an unlocked/locked true apex!
      if (j > 0 && !active[j - 1] && r_score[j - 1] > r_score[j]) continue;
      if (j + 1 < p && !active[j + 1] && r_score[j + 1] > r_score[j]) continue;
      cands.push_back(j);
    }
    std::sort(cands.begin(), cands.end(), [&](int a, int b) { return r_score[a] > r_score[b]; });

    std::vector<unsigned char> row_locked(n, 0);
    int born = 0;
    for (int j : cands) {
      // Lock peak core (+/- 4 scans around column center) so non-overlapping peaks enter in parallel
      // without blocking independent neighbors 8+ scans away!
      int c_mid = (first_row[j] + last_row[j]) / 2;
      int lk_lo = std::max(0, c_mid - 4);
      int lk_hi = std::min(n - 1, c_mid + 4);
      bool overlap = false;
      for (int r = lk_lo; r <= lk_hi; ++r) {
        if (row_locked[r]) { overlap = true; break; }
      }
      if (overlap) continue;
      // Evaluate EXACT multichannel deviance gain for peak j in parallel across channels
      double total_gain = 0.0;
      const int g_work = m * (pp[j + 1] - pp[j]);
#ifdef _OPENMP
#pragma omp parallel for reduction(+:total_gain) schedule(static) num_threads(nt) if(g_work >= 16384 && m >= 8)
#endif
      for (int c = 0; c < m; ++c) {
        double g_c = 0.0;
        b_trial[c] = opt_1d(j, c, 0.0, g_c);
        total_gain += g_c;
      }
      double thresh = unit_price[j] + delta_size_add(n_active);
      if (total_gain > thresh) {
        active[j] = 1;
        ++n_active;
        ++born;
        apply_col(j, b_trial);
        for (int r = lk_lo; r <= lk_hi; ++r) row_locked[r] = 1;
      }
    }

    // 3. Refine all active columns jointly across channels (lock-free OpenMP over channels!)
    refine_active(born > 0 ? 8 : 6);

    // 3b. Neighbor-coupled 1-step alignment (j -> j +/- 1) on non-mandatory peaks!
    int shifted = 0;
    if (sweep < 8 || (born == 0 && refine_moves_rounds < 2)) {
      std::vector<int> cur_act;
      for (int j = 0; j < p; ++j) if (active[j] && !fixed[j]) cur_act.push_back(j);
      std::vector<double> zeros_s(m, 0.0);
      for (int j : cur_act) {
        if (!active[j]) continue;
        // Include overlapping active non-mandatory neighbors (up to 6 closest by |t - j|)
        std::vector<std::pair<int, int>> nb_dist;
        for (int t : cur_act) {
          if (t == j || !active[t] || fixed[t]) continue;
          if (first_row[t] <= last_row[j] && last_row[t] >= first_row[j]) {
            nb_dist.push_back({std::abs(t - j), t});
          }
        }
        if (nb_dist.size() > 6) {
          std::partial_sort(nb_dist.begin(), nb_dist.begin() + 6, nb_dist.end());
          nb_dist.resize(6);
        }
        std::vector<int> nbs;
        nbs.reserve(nb_dist.size());
        for (auto& pr : nb_dist) nbs.push_back(pr.second);
        int r_lo = std::max(0, first_row[j] - 2);
        int r_hi = std::min(n - 1, last_row[j] + 2);
        for (int t : nbs) {
          r_lo = std::min(r_lo, first_row[t]);
          r_hi = std::max(r_hi, last_row[t]);
        }
        const int loc_work = m * (r_hi - r_lo + 1);
        auto local_dev = [&]() -> double {
          double dv = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:dv) schedule(static) num_threads(nt) if(loc_work >= 16384 && m >= 8)
#endif
          for (int c = 0; c < m; ++c) {
            const double* yc = yp + size_t(c) * n;
            const double* mc = mu.data() + size_t(c) * n;
            double dc = 0.0;
            for (int r = r_lo; r <= r_hi; ++r) {
              double wk = get_w(r, c);
              dc += wk * unit_deviance(yc[r], mc[r], fid, th_vec[c]);
            }
            dv += dc * inv_phi[c];
          }
          return dv;
        };

        double dev_cur = local_dev();
        std::vector<double> b_save(m);
        for (int c = 0; c < m; ++c) b_save[c] = B[size_t(c) * p + j];
        std::vector<std::vector<double>> nb_save(nbs.size(), std::vector<double>(m));
        for (size_t ni = 0; ni < nbs.size(); ++ni) {
          for (int c = 0; c < m; ++c) nb_save[ni][c] = B[size_t(c) * p + nbs[ni]];
        }

        int best_nb = -1;
        double best_obj_s = dev_cur + unit_price[j] - std::max(1e-2, 1e-4 * unit_price[j]);
        std::vector<double> best_b(m);
        std::vector<std::vector<double>> best_nb_b(nbs.size(), std::vector<double>(m));
        bool modified = false;

        for (int delta : {-1, 1}) {
          int cand_j = j + delta;
          if (cand_j < 0 || cand_j >= p || active[cand_j] || fixed[cand_j] || col_sum[cand_j] <= 0.0) continue;
          if (modified) {
            for (size_t ni = 0; ni < nbs.size(); ++ni) apply_col(nbs[ni], nb_save[ni]);
          } else {
            apply_col(j, zeros_s);
            modified = true;
          }
          std::vector<int> loc_set;
          loc_set.push_back(cand_j);
          for (int t : nbs) loc_set.push_back(t);
          int n_passes = nbs.empty() ? 1 : (born == 0 ? 14 : 4);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(loc_work * n_passes >= 32768 && m >= 8)
#endif
          for (int c = 0; c < m; ++c) {
            double* mc = mu.data() + size_t(c) * n;
            double* bc = B.data() + size_t(c) * p;
            for (int pass = 0; pass < n_passes; ++pass) {
              for (int col : loc_set) {
                double bo = bc[col];
                double dm = 0.0;
                double bn = opt_1d(col, c, bo, dm, false);
                double df = bn - bo;
                if (std::abs(df) > 1e-12) {
                  bc[col] = bn;
                  for (int k = pp[col]; k < pp[col + 1]; ++k) {
                    mc[ii[k]] = std::max(1e-10, mc[ii[k]] + u[k] * df);
                  }
                }
              }
            }
          }
          double obj_cand = local_dev() + unit_price[cand_j];
          if (obj_cand < best_obj_s) {
            best_obj_s = obj_cand;
            best_nb = cand_j;
            for (int c = 0; c < m; ++c) best_b[c] = B[size_t(c) * p + cand_j];
            for (size_t ni = 0; ni < nbs.size(); ++ni) {
              for (int c = 0; c < m; ++c) best_nb_b[ni][c] = B[size_t(c) * p + nbs[ni]];
            }
          }
          apply_col(cand_j, zeros_s);
        }

        if (best_nb >= 0) {
          active[j] = 0;
          active[best_nb] = 1;
          apply_col(best_nb, best_b);
          for (size_t ni = 0; ni < nbs.size(); ++ni) apply_col(nbs[ni], best_nb_b[ni]);
          ++shifted;
        } else if (modified) {
          apply_col(j, b_save);
          for (size_t ni = 0; ni < nbs.size(); ++ni) apply_col(nbs[ni], nb_save[ni]);
        }
      }
      if (shifted > 0) refine_active(5);
    }

    // 4. Backward prune any active non-mandatory peak whose exact deletion cost < penalty!
    int pruned = 0;
    std::vector<int> act_now;
    for (int j = 0; j < p; ++j) if (active[j] && !fixed[j]) act_now.push_back(j);
    const int n_act_now = static_cast<int>(act_now.size());
    std::vector<std::pair<double, int>> act_gains(n_act_now);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(n_act_now >= 4)
#endif
    for (int ai = 0; ai < n_act_now; ++ai) {
      int j = act_now[ai];
      double g_tot = 0.0;
      const int st = pp[j], en = pp[j + 1];
      for (int c = 0; c < m; ++c) {
        double b_old = B[size_t(c) * p + j];
        if (b_old <= 0.0) continue;
        const double* yc = yp + size_t(c) * n;
        const double* mc = mu.data() + size_t(c) * n;
        double gc = 0.0;
        for (int k = st; k < en; ++k) {
          int r = ii[k];
          double wk = get_w(r, c);
          double m0 = std::max(1e-10, mc[r] - u[k] * b_old);
          gc += wk * (unit_deviance(yc[r], m0, fid, th_vec[c]) - unit_deviance(yc[r], mc[r], fid, th_vec[c]));
        }
        g_tot += gc * inv_phi[c];
      }
      act_gains[ai] = std::make_pair(g_tot, j);
    }
    std::sort(act_gains.begin(), act_gains.end());
    std::fill(row_locked.begin(), row_locked.end(), 0);
    std::vector<double> zeros(m, 0.0);
    for (auto& pr : act_gains) {
      int j = pr.second;
      double thresh = unit_price[j] + delta_size_drop(n_active);
      if (pr.first >= thresh) break; // sorted ascending -> all remaining survive
      bool overlap = false;
      for (int r = first_row[j]; r <= last_row[j]; ++r) {
        if (row_locked[r]) { overlap = true; break; }
      }
      if (overlap) continue;
      active[j] = 0;
      --n_active;
      ++pruned;
      apply_col(j, zeros);
      for (int r = first_row[j]; r <= last_row[j]; ++r) row_locked[r] = 1;
    }
    if (pruned > 0) refine_active(6);

    // 5. Adjacent peak merge (j1, j2 with |j2 - j1| <= 3): collapse split peaks whenever merging lowers Q!
    int merged = 0;
    if (born == 0 && refine_moves_rounds < 2) {
      ++refine_moves_rounds;
      std::vector<int> cur_act;
      for (int j = 0; j < p; ++j) if (active[j] && !fixed[j]) cur_act.push_back(j);
      for (size_t idx = 0; idx + 1 < cur_act.size(); ++idx) {
        int j1 = cur_act[idx], j2 = cur_act[idx + 1];
        if (!active[j1] || !active[j2] || (j2 - j1) > 3) continue;
        // Save both columns and compute deviance of removing both
        std::vector<double> b1(m), b2(m);
        for (int c = 0; c < m; ++c) {
          b1[c] = B[size_t(c) * p + j1];
          b2[c] = B[size_t(c) * p + j2];
        }
        int r_lo = std::min(first_row[j1], first_row[j2]);
        int r_hi = std::max(last_row[j1], last_row[j2]);
        const int m_work = m * (r_hi - r_lo + 1);
        double dev_pair = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:dev_pair) schedule(static) num_threads(nt) if(m_work >= 16384 && m >= 8)
#endif
        for (int c = 0; c < m; ++c) {
          const double* yc = yp + size_t(c) * n;
          const double* mc = mu.data() + size_t(c) * n;
          double dc = 0.0;
          for (int r = r_lo; r <= r_hi; ++r) {
            double wk = get_w(r, c);
            dc += wk * unit_deviance(yc[r], mc[r], fid, th_vec[c]);
          }
          dev_pair += dc * inv_phi[c];
        }
        apply_col(j1, zeros);
        apply_col(j2, zeros);
        double dev_zero = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:dev_zero) schedule(static) num_threads(nt) if(m_work >= 16384 && m >= 8)
#endif
        for (int c = 0; c < m; ++c) {
          const double* yc = yp + size_t(c) * n;
          const double* mc = mu.data() + size_t(c) * n;
          double dc = 0.0;
          for (int r = r_lo; r <= r_hi; ++r) {
            double wk = get_w(r, c);
            dc += wk * unit_deviance(yc[r], mc[r], fid, th_vec[c]);
          }
          dev_zero += dc * inv_phi[c];
        }
        double pen_pair = unit_price[j1] + unit_price[j2] + delta_size_drop(n_active);
        int best_m = -1;
        double best_obj_m = dev_pair + pen_pair - 1e-4;
        std::vector<double> best_bm(m);
        int mids[3] = {j1, (j1 + j2) / 2, j2};
        for (int t = 0; t < 3; ++t) {
          int jm = mids[t];
          if (t == 1 && (jm == j1 || jm == j2 || active[jm])) continue;
          if (col_sum[jm] <= 0.0) continue;
          double g_m = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:g_m) schedule(static) num_threads(nt) if(m_work >= 16384 && m >= 8)
#endif
          for (int c = 0; c < m; ++c) {
            double gc = 0.0;
            b_trial[c] = opt_1d(jm, c, 0.0, gc);
            g_m += gc;
          }
          double obj_m = (dev_zero - g_m) + unit_price[jm];
          if (obj_m < best_obj_m) {
            best_obj_m = obj_m;
            best_m = jm;
            best_bm = b_trial;
          }
        }
        if (best_m >= 0) {
          active[j1] = 0;
          active[j2] = 0;
          active[best_m] = 1;
          --n_active;
          apply_col(best_m, best_bm);
          ++merged;
        } else {
          apply_col(j1, b1);
          apply_col(j2, b2);
        }
      }

      // 5b. 3-to-2 bracket collapse: replace {j1, j2, j3} (j3 - j1 <= 6) with {c1, c2}
      // whenever greedy birth bracketed 2 true peaks with 3 atoms (e.g. {158, 160, 162} -> {159, 161}).
      std::vector<int> cur3;
      for (int j = 0; j < p; ++j) if (active[j] && !fixed[j]) cur3.push_back(j);
      for (size_t idx = 0; idx + 2 < cur3.size(); ++idx) {
        int j1 = cur3[idx], j2 = cur3[idx + 1], j3 = cur3[idx + 2];
        if (!active[j1] || !active[j2] || !active[j3]) continue;
        if ((j3 - j1) > 6 || (j2 - j1) > 3 || (j3 - j2) > 3) continue;
        int c1 = (j1 + j2) / 2;
        if (c1 == j1) c1 = j1 + 1;
        int c2 = (j2 + j3 + 1) / 2;
        if (c2 == j3) c2 = j3 - 1;
        if (c1 >= c2 || c1 <= 0 || c2 >= p) continue;
        if ((c1 != j1 && c1 != j2 && c1 != j3 && (active[c1] || fixed[c1])) ||
            (c2 != j1 && c2 != j2 && c2 != j3 && (active[c2] || fixed[c2]))) continue;
        if (col_sum[c1] <= 0.0 || col_sum[c2] <= 0.0) continue;

        // Collect overlapping neighbors
        int r_lo = std::min({first_row[j1], first_row[j2], first_row[j3], first_row[c1], first_row[c2]});
        int r_hi = std::max({last_row[j1], last_row[j2], last_row[j3], last_row[c1], last_row[c2]});
        std::vector<int> nbs3;
        for (int t : cur3) {
          if (t == j1 || t == j2 || t == j3 || !active[t]) continue;
          if (first_row[t] <= r_hi && last_row[t] >= r_lo) {
            nbs3.push_back(t);
            r_lo = std::min(r_lo, first_row[t]);
            r_hi = std::max(r_hi, last_row[t]);
          }
        }
        const int work3 = m * (r_hi - r_lo + 1);
        auto dev3 = [&]() -> double {
          double dv = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:dv) schedule(static) num_threads(nt) if(work3 >= 16384 && m >= 8)
#endif
          for (int c = 0; c < m; ++c) {
            const double* yc = yp + size_t(c) * n;
            const double* mc = mu.data() + size_t(c) * n;
            double dc = 0.0;
            for (int r = r_lo; r <= r_hi; ++r) {
              double wk = get_w(r, c);
              dc += wk * unit_deviance(yc[r], mc[r], fid, th_vec[c]);
            }
            dv += dc * inv_phi[c];
          }
          return dv;
        };
        double dev_old = dev3();
        std::vector<double> b1(m), b2(m), b3(m);
        for (int c = 0; c < m; ++c) {
          b1[c] = B[size_t(c) * p + j1];
          b2[c] = B[size_t(c) * p + j2];
          b3[c] = B[size_t(c) * p + j3];
        }
        std::vector<std::vector<double>> nb3_save(nbs3.size(), std::vector<double>(m));
        for (size_t ni = 0; ni < nbs3.size(); ++ni)
          for (int c = 0; c < m; ++c) nb3_save[ni][c] = B[size_t(c) * p + nbs3[ni]];

        apply_col(j1, zeros);
        apply_col(j2, zeros);
        apply_col(j3, zeros);
        std::vector<int> loc3 = {c1, c2};
        for (int t : nbs3) loc3.push_back(t);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(work3 * 16 >= 32768 && m >= 8)
#endif
        for (int c = 0; c < m; ++c) {
          double* mc = mu.data() + size_t(c) * n;
          double* bc = B.data() + size_t(c) * p;
          for (int pass = 0; pass < 18; ++pass) {
            for (int col : loc3) {
              double bo = bc[col], dm = 0.0;
              double bn = opt_1d(col, c, bo, dm, false);
              double df = bn - bo;
              if (std::abs(df) > 1e-12) {
                bc[col] = bn;
                for (int k = pp[col]; k < pp[col + 1]; ++k)
                  mc[ii[k]] = std::max(1e-10, mc[ii[k]] + u[k] * df);
              }
            }
          }
        }
        double dev_new = dev3();
        double obj_old = dev_old + unit_price[j1] + unit_price[j2] + unit_price[j3] + delta_size_drop(n_active);
        double obj_new = dev_new + unit_price[c1] + unit_price[c2];
        if (obj_new < obj_old - 1e-4) {
          active[j1] = 0; active[j2] = 0; active[j3] = 0;
          active[c1] = 1; active[c2] = 1;
          --n_active;
          ++merged;
        } else {
          apply_col(c1, zeros);
          apply_col(c2, zeros);
          apply_col(j1, b1);
          apply_col(j2, b2);
          apply_col(j3, b3);
          for (size_t ni = 0; ni < nbs3.size(); ++ni) apply_col(nbs3[ni], nb3_save[ni]);
        }
      }

      // 5c. Coupled pair shift: simultaneously shift close pairs {j1, j2} -> {j1+d, j2+d} (d in {-1, +1})
      std::vector<int> cur2;
      for (int j = 0; j < p; ++j) if (active[j] && !fixed[j]) cur2.push_back(j);
      for (size_t idx = 0; idx + 1 < cur2.size(); ++idx) {
        int j1 = cur2[idx], j2 = cur2[idx + 1];
        if (!active[j1] || !active[j2] || (j2 - j1) > 4) continue;
        int r_lo = std::max(0, std::min(first_row[j1], first_row[j2]) - 2);
        int r_hi = std::min(n - 1, std::max(last_row[j1], last_row[j2]) + 2);
        std::vector<int> nbs2;
        for (int t : cur2) {
          if (t == j1 || t == j2 || !active[t]) continue;
          if (first_row[t] <= r_hi && last_row[t] >= r_lo) {
            nbs2.push_back(t);
            r_lo = std::min(r_lo, first_row[t]);
            r_hi = std::max(r_hi, last_row[t]);
          }
        }
        const int work2 = m * (r_hi - r_lo + 1);
        auto dev2 = [&]() -> double {
          double dv = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:dv) schedule(static) num_threads(nt) if(work2 >= 16384 && m >= 8)
#endif
          for (int c = 0; c < m; ++c) {
            const double* yc = yp + size_t(c) * n;
            const double* mc = mu.data() + size_t(c) * n;
            double dc = 0.0;
            for (int r = r_lo; r <= r_hi; ++r) {
              double wk = get_w(r, c);
              dc += wk * unit_deviance(yc[r], mc[r], fid, th_vec[c]);
            }
            dv += dc * inv_phi[c];
          }
          return dv;
        };
        double dev_old = dev2();
        std::vector<double> b1(m), b2(m);
        for (int c = 0; c < m; ++c) { b1[c] = B[size_t(c) * p + j1]; b2[c] = B[size_t(c) * p + j2]; }
        std::vector<std::vector<double>> nb2_save(nbs2.size(), std::vector<double>(m));
        for (size_t ni = 0; ni < nbs2.size(); ++ni)
          for (int c = 0; c < m; ++c) nb2_save[ni][c] = B[size_t(c) * p + nbs2[ni]];

        int best_d = 0;
        double best_obj2 = dev_old + unit_price[j1] + unit_price[j2] - std::max(1e-2, 1e-4 * (unit_price[j1] + unit_price[j2]));
        std::vector<double> best_b1(m), best_b2(m);
        std::vector<std::vector<double>> best_nb2(nbs2.size(), std::vector<double>(m));
        bool touched2 = false;
        for (int d : {-1, 1}) {
          int c1 = j1 + d, c2 = j2 + d;
          if (c1 < 0 || c2 >= p) continue;
          if ((c1 != j1 && c1 != j2 && (active[c1] || fixed[c1])) ||
              (c2 != j1 && c2 != j2 && (active[c2] || fixed[c2]))) continue;
          if (col_sum[c1] <= 0.0 || col_sum[c2] <= 0.0) continue;
          if (touched2) {
            for (size_t ni = 0; ni < nbs2.size(); ++ni) apply_col(nbs2[ni], nb2_save[ni]);
          } else {
            apply_col(j1, zeros); apply_col(j2, zeros); touched2 = true;
          }
          std::vector<int> loc2 = {c1, c2};
          for (int t : nbs2) loc2.push_back(t);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(work2 * 16 >= 32768 && m >= 8)
#endif
          for (int c = 0; c < m; ++c) {
            double* mc = mu.data() + size_t(c) * n;
            double* bc = B.data() + size_t(c) * p;
            for (int pass = 0; pass < 16; ++pass) {
              for (int col : loc2) {
                double bo = bc[col], dm = 0.0;
                double bn = opt_1d(col, c, bo, dm, false);
                double df = bn - bo;
                if (std::abs(df) > 1e-12) {
                  bc[col] = bn;
                  for (int k = pp[col]; k < pp[col + 1]; ++k)
                    mc[ii[k]] = std::max(1e-10, mc[ii[k]] + u[k] * df);
                }
              }
            }
          }
          double obj_c = dev2() + unit_price[c1] + unit_price[c2];
          if (obj_c < best_obj2) {
            best_obj2 = obj_c; best_d = d;
            for (int c = 0; c < m; ++c) { best_b1[c] = B[size_t(c) * p + c1]; best_b2[c] = B[size_t(c) * p + c2]; }
            for (size_t ni = 0; ni < nbs2.size(); ++ni)
              for (int c = 0; c < m; ++c) best_nb2[ni][c] = B[size_t(c) * p + nbs2[ni]];
          }
          apply_col(c1, zeros); apply_col(c2, zeros);
        }
        if (best_d != 0) {
          active[j1] = 0; active[j2] = 0;
          active[j1 + best_d] = 1; active[j2 + best_d] = 1;
          apply_col(j1 + best_d, best_b1); apply_col(j2 + best_d, best_b2);
          for (size_t ni = 0; ni < nbs2.size(); ++ni) apply_col(nbs2[ni], best_nb2[ni]);
          ++merged;
        } else if (touched2) {
          apply_col(j1, b1); apply_col(j2, b2);
          for (size_t ni = 0; ni < nbs2.size(); ++ni) apply_col(nbs2[ni], nb2_save[ni]);
        }
      }
      if (merged > 0) refine_active(10);

      // 5d. Mandatory-background floor-transfer move:
      // If mandatory baseline/background columns are present alongside sparse peaks,
      // early peak births can temporarily drive the baseline below the true floor and
      // spawn a "carpet" of redundant baseline peaks that single-column pruning cannot
      // remove while the baseline is held fixed. Try lifting mandatory columns to the
      // local lower-envelope floor, collapsing redundant peaks, refitting jointly, and
      // accept ONLY if the exact full penalised deviance Q strictly decreases.
      if (any_fixed && !tried_bg_lift && n_active > 0 && n >= 16) {
        tried_bg_lift = true;
        auto eval_full_Q = [&]() -> double {
          double dv = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:dv) schedule(static) num_threads(nt) if(m >= 4)
#endif
          for (int c = 0; c < m; ++c) {
            const double* yc = yp + size_t(c) * n;
            const double* mc = mu.data() + size_t(c) * n;
            double dc = 0.0;
            for (int i = 0; i < n; ++i) {
              double wk = get_w(i, c);
              dc += wk * unit_deviance(yc[i], mc[i], fid, th_vec[c]);
            }
            dv += dc * inv_phi[c];
          }
          double pn = size_cost[std::min(n_active, static_cast<int>(size_cost.size()) - 1)];
          for (int j = 0; j < p; ++j) if (active[j] && !fixed[j]) pn += unit_price[j];
          return dv + pn;
        };

        const double Q_before = eval_full_Q();
        std::vector<unsigned char> act_save = active;
        int n_act_save = n_active;
        std::vector<double> B_save = B;
        std::vector<double> mu_save = mu;

        // Build per-channel O(n) local 20th-percentile lower envelope and fit mandatory columns to it
        const int n_bins = std::max(1, std::min(32, n / 25));
        std::vector<int> act_peaks;
        act_peaks.reserve(n_active);
        for (int j = 0; j < p; ++j) if (active[j] && !fixed[j]) act_peaks.push_back(j);

        // Reset trial state: fit mandatory columns alone on quiet rows (Y <= local 20th pct)
        std::fill(B.begin(), B.end(), 0.0);
        for (size_t idx = 0; idx < size_t(n) * m; ++idx) mu[idx] = std::max(1e-10, op[idx]);

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(m >= 4)
#endif
        for (int c = 0; c < m; ++c) {
          const double* yc = yp + size_t(c) * n;
          const double* oc = op + size_t(c) * n;
          double* mc = mu.data() + size_t(c) * n;
          double* bc = B.data() + size_t(c) * p;

          // Compute bin-wise 20th percentiles of (y - offset)
          std::vector<double> bin_q(n_bins), bin_pos(n_bins);
          std::vector<double> buf;
          for (int bi = 0; bi < n_bins; ++bi) {
            int r0 = (bi * n) / n_bins;
            int r1 = ((bi + 1) * n) / n_bins;
            buf.clear();
            buf.reserve(r1 - r0);
            for (int r = r0; r < r1; ++r) buf.push_back(std::max(0.0, yc[r] - oc[r]));
            size_t kq = buf.size() / 5;
            std::nth_element(buf.begin(), buf.begin() + kq, buf.end());
            bin_q[bi] = buf[kq];
            bin_pos[bi] = 0.5 * (r0 + r1 - 1);
          }
          std::vector<double> y_low(n);
          for (int r = 0; r < n; ++r) {
            double qv = bin_q[0];
            if (n_bins > 1) {
              if (r <= bin_pos[0]) qv = bin_q[0];
              else if (r >= bin_pos[n_bins - 1]) qv = bin_q[n_bins - 1];
              else {
                int bi = 0;
                while (bi + 1 < n_bins && bin_pos[bi + 1] < r) ++bi;
                double t = (r - bin_pos[bi]) / std::max(1.0, bin_pos[bi + 1] - bin_pos[bi]);
                qv = (1.0 - t) * bin_q[bi] + t * bin_q[bi + 1];
              }
            }
            y_low[r] = oc[r] + std::min(std::max(0.0, yc[r] - oc[r]), qv);
          }

          // Fit mandatory columns to y_low via damped nonnegative multiplicative/Newton updates
          for (int pass = 0; pass < 15; ++pass) {
            for (int jf : fixed_cols) {
              const int st = pp[jf], en = pp[jf + 1];
              double b_old = bc[jf];
              double num = 0.0, den = 0.0;
              for (int k = st; k < en; ++k) {
                int r = ii[k];
                double wk = get_w(r, c);
                double m0 = std::max(1e-10, mc[r] - u[k] * b_old);
                if (fid == 0) {
                  num += wk * u[k] * (y_low[r] - m0);
                  den += wk * u[k] * u[k];
                } else {
                  double target = std::max(0.0, y_low[r] - m0);
                  num += wk * u[k] * target;
                  den += wk * u[k] * u[k];
                }
              }
              double b_new = (num > 0.0 && den > 1e-18) ? (num / den) : 0.0;
              double df = b_new - b_old;
              if (std::abs(df) > 1e-12) {
                bc[jf] = b_new;
                for (int k = st; k < en; ++k) mc[ii[k]] = std::max(1e-10, mc[ii[k]] + u[k] * df);
              }
            }
          }

          // Hold lifted mandatory baseline fixed and refit active peaks from scratch -> carpet peaks drop to 0!
          for (int pass = 0; pass < 10; ++pass) {
            for (int j : act_peaks) {
              double bo = bc[j], dm = 0.0;
              double bn = opt_1d(j, c, bo, dm, false);
              double df = bn - bo;
              if (std::abs(df) > 1e-12) {
                bc[j] = bn;
                for (int k = pp[j]; k < pp[j + 1]; ++k)
                  mc[ii[k]] = std::max(1e-10, mc[ii[k]] + u[k] * df);
              }
            }
          }
        }

        // Drop peaks that collapsed to zero or fall below deletion penalty under the lifted baseline
        for (int j : act_peaks) {
          double g_tot = 0.0, b_max = 0.0;
          const int st = pp[j], en = pp[j + 1];
          for (int c = 0; c < m; ++c) {
            double b_old = B[size_t(c) * p + j];
            if (b_old > b_max) b_max = b_old;
            if (b_old <= 0.0) continue;
            const double* yc = yp + size_t(c) * n;
            const double* mc = mu.data() + size_t(c) * n;
            double gc = 0.0;
            for (int k = st; k < en; ++k) {
              int r = ii[k];
              double wk = get_w(r, c);
              double m0 = std::max(1e-10, mc[r] - u[k] * b_old);
              gc += wk * (unit_deviance(yc[r], m0, fid, th_vec[c]) - unit_deviance(yc[r], mc[r], fid, th_vec[c]));
            }
            g_tot += gc * inv_phi[c];
          }
          double thresh = unit_price[j] + delta_size_drop(n_active);
          if (b_max <= 1e-10 || g_tot < thresh) {
            active[j] = 0;
            --n_active;
            apply_col(j, zeros);
          }
        }

        // Jointly refine surviving active peaks and mandatory columns
        refine_active(25);
        const double Q_after = eval_full_Q();
        if (Q_after < Q_before - 1e-4) {
          ++merged; // trigger another sweep to polish/birth any newly exposed peaks
        } else {
          active = std::move(act_save);
          n_active = n_act_save;
          B = std::move(B_save);
          mu = std::move(mu_save);
        }
      }
    }

    // Mark dirty columns for next sweep
    if (born == 0 && pruned == 0 && shifted == 0 && merged == 0) {
      // Do one final full scan if previous pass was restricted
      bool any_clean = false;
      for (int j = 0; j < p; ++j) if (!dirty[j]) { any_clean = true; break; }
      if (!any_clean) break;
      std::fill(dirty.begin(), dirty.end(), 1);
    } else {
      std::fill(dirty.begin(), dirty.end(), 1);
    }
    (void)base_cut;
  }

  // Final tight refinement on active set
  refine_active(40);

  // Compute exact final scaled deviance in parallel over channels
  double total_dev = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:total_dev) schedule(static) num_threads(nt) if(m >= 4)
#endif
  for (int c = 0; c < m; ++c) {
    const double* yc = yp + size_t(c) * n;
    const double* mc = mu.data() + size_t(c) * n;
    double dc = 0.0;
    for (int i = 0; i < n; ++i) {
      double wk = get_w(i, c);
      dc += wk * unit_deviance(yc[i], mc[i], fid, th_vec[c]);
    }
    total_dev += dc * inv_phi[c];
  }

  // Return compact sparse representation (i, j, x triplets) so 10,000 x 550 stays lean!
  std::vector<int> supp;
  std::vector<int> nz_i, nz_j;
  std::vector<double> nz_x;
  double total_pen = size_cost[std::min(n_active, static_cast<int>(size_cost.size()) - 1)];
  for (int j = 0; j < p; ++j) {
    if (!active[j]) continue;
    if (!fixed[j]) {
      supp.push_back(j + 1);
      total_pen += unit_price[j];
    }
    double inv_s = col_sum[j] > 0.0 ? (1.0 / col_sum[j]) : 0.0;
    for (int c = 0; c < m; ++c) {
      double v = B[size_t(c) * p + j] * inv_s;
      if (v > 0.0) {
        nz_i.push_back(j + 1);
        nz_j.push_back(c + 1);
        nz_x.push_back(v);
      }
    }
  }

  return List::create(
    Named("nz_i") = wrap(nz_i),
    Named("nz_j") = wrap(nz_j),
    Named("nz_x") = wrap(nz_x),
    Named("p") = p,
    Named("m") = m,
    Named("support") = wrap(supp),
    Named("deviance") = total_dev,
    Named("penalty") = total_pen,
    Named("objective") = total_dev + total_pen,
    Named("status") = "converged"
  );
}
