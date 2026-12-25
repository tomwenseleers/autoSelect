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

namespace {

using VI = std::vector<int>;
using VD = std::vector<double>;
constexpr double INF = std::numeric_limits<double>::infinity();

// Lightweight zero-copy column accessor unifying dense and sparse (CSC) designs
struct DesignView {
  bool is_sparse;
  int n, p;
  const double* dense_x;
  const int* sp_p;
  const int* sp_i;
  const double* sp_x;

  void extract_cols(const VI& cols, VD& buf) const {
    const int d = static_cast<int>(cols.size());
    buf.assign(size_t(n) * d, 0.0);
    if (!is_sparse) {
      for (int a = 0; a < d; ++a) {
        const double* src = dense_x + size_t(cols[a]) * n;
        double* dst = buf.data() + size_t(a) * n;
        std::copy(src, src + n, dst);
      }
    } else {
      for (int a = 0; a < d; ++a) {
        int j = cols[a];
        double* dst = buf.data() + size_t(a) * n;
        for (int k = sp_p[j]; k < sp_p[j + 1]; ++k) {
          dst[sp_i[k]] = sp_x[k];
        }
      }
    }
  }

  double col_dot(int j, const double* v) const {
    double s = 0.0;
    if (!is_sparse) {
      const double* xj = dense_x + size_t(j) * n;
      for (int i = 0; i < n; ++i) s += xj[i] * v[i];
    } else {
      for (int k = sp_p[j]; k < sp_p[j + 1]; ++k) s += sp_x[k] * v[sp_i[k]];
    }
    return s;
  }

  double col_wsq(int j, const double* w) const {
    double s = 0.0;
    if (!is_sparse) {
      const double* xj = dense_x + size_t(j) * n;
      for (int i = 0; i < n; ++i) s += xj[i] * xj[i] * w[i];
    } else {
      for (int k = sp_p[j]; k < sp_p[j + 1]; ++k) {
        double v = sp_x[k];
        s += v * v * w[sp_i[k]];
      }
    }
    return s;
  }
};

// Exact Cholesky solver on principal submatrix indexed by `free`
bool chol_solve_sub(const VD& H, const VD& rhs, int d, const VI& free_idx, VD& sol) {
  const int k = static_cast<int>(free_idx.size());
  sol.assign(d, 0.0);
  if (k == 0) return true;
  VD L(size_t(k) * k, 0.0);
  VD z(k, 0.0);
  for (int i = 0; i < k; ++i) {
    int ui = free_idx[i];
    double diag_ref = std::max(1e-15, H[size_t(ui) * d + ui]);
    for (int j = 0; j <= i; ++j) {
      int uj = free_idx[j];
      double s = H[size_t(ui) * d + uj];
      for (int a = 0; a < j; ++a) s -= L[size_t(i) * k + a] * L[size_t(j) * k + a];
      if (i == j) {
        if (!(s > 1e-11 * diag_ref) || !std::isfinite(s)) return false;
        L[size_t(i) * k + i] = std::sqrt(s);
      } else {
        L[size_t(i) * k + j] = s / L[size_t(j) * k + j];
      }
    }
    double r = rhs[ui];
    for (int j = 0; j < i; ++j) r -= L[size_t(i) * k + j] * z[j];
    z[i] = r / L[size_t(i) * k + i];
  }
  for (int i = k - 1; i >= 0; --i) {
    double s = z[i];
    for (int j = i + 1; j < k; ++j) s -= L[size_t(j) * k + i] * sol[free_idx[j]];
    double val = s / L[size_t(i) * k + i];
    if (!std::isfinite(val)) return false;
    sol[free_idx[i]] = val;
  }
  return true;
}

// Signed or active-set nonnegative WLS quadratic solver (first `n_signed` vars unconstrained)
bool solve_quad(const VD& H, const VD& rhs, int d, int n_signed, bool nonnegative, VD& b) {
  if (d == 0) { b.clear(); return true; }
  if (!nonnegative || n_signed >= d) {
    VI all(d);
    std::iota(all.begin(), all.end(), 0);
    return chol_solve_sub(H, rhs, d, all, b);
  }
  // Active-set Lawson-Hanson NNLS with unconstrained prefix 0..n_signed-1
  if (static_cast<int>(b.size()) != d) b.assign(d, 0.0);
  VI free_idx;
  free_idx.reserve(d);
  for (int j = 0; j < d; ++j) {
    if (j < n_signed || b[j] > 0.0) free_idx.push_back(j);
    else b[j] = 0.0;
  }
  VD trial(d, 0.0);
  int max_it = 8 * d + 40;
  for (int it = 0; it < max_it; ++it) {
    if (!chol_solve_sub(H, rhs, d, free_idx, trial)) {
      // Fallback: tiny diagonal jitter only if boundary face is near-singular
      VD Hreg = H;
      for (int j = 0; j < d; ++j) Hreg[size_t(j) * d + j] += 1e-10 * std::max(1.0, H[size_t(j) * d + j]);
      if (!chol_solve_sub(Hreg, rhs, d, free_idx, trial)) return false;
    }
    int leave = -1;
    double step = 1.0;
    for (int j : free_idx) {
      if (j >= n_signed && trial[j] < 0.0) {
        double alpha = b[j] / (b[j] - trial[j]);
        if (alpha <= step) { step = alpha; leave = j; }
      }
    }
    if (leave >= 0) {
      for (int j : free_idx) b[j] += step * (trial[j] - b[j]);
      b[leave] = 0.0;
      free_idx.erase(std::find(free_idx.begin(), free_idx.end(), leave));
      continue;
    }
    b = trial;
    double best_dual = 1e-10;
    int add = -1;
    for (int j = n_signed; j < d; ++j) {
      if (b[j] <= 0.0) {
        double grad = rhs[j];
        const double* Hj = H.data() + size_t(j) * d;
        for (int a = 0; a < d; ++a) grad -= Hj[a] * b[a];
        double scaled = grad / std::sqrt(std::max(1e-30, H[size_t(j) * d + j]));
        if (scaled > best_dual && std::find(free_idx.begin(), free_idx.end(), j) == free_idx.end()) {
          best_dual = scaled;
          add = j;
        }
      }
    }
    if (add < 0) return true;
    free_idx.push_back(add);
  }
  return true;
}

// Apply GEE working inverse correlation R(rho)^{-1} to an n x d matrix A (column-major).
// corr_type: 0 = independence, 1 = exchangeable, 2 = AR(1)
// cl_sizes: contiguous cluster sizes summing to n.
void apply_gee_inv_corr(VD& A, int n, int d, int corr_type, double rho, const VI& cl_sizes) {
  if (corr_type == 0 || std::abs(rho) < 1e-14) return;
  if (corr_type == 1) {
    // Exact Sherman-Morrison per cluster: (1-rho)^{-1} (I - (rho / (1 + (m-1)*rho)) 1 1')
    double inv1mr = 1.0 / (1.0 - rho);
    for (int col = 0; col < d; ++col) {
      double* ac = A.data() + size_t(col) * n;
      int offset = 0;
      for (int m : cl_sizes) {
        if (m <= 1) { offset += m; continue; }
        double s = 0.0;
        for (int i = 0; i < m; ++i) s += ac[offset + i];
        double c = rho / (1.0 + (m - 1) * rho);
        for (int i = 0; i < m; ++i) ac[offset + i] = (ac[offset + i] - c * s) * inv1mr;
        offset += m;
      }
    }
  } else if (corr_type == 2) {
    // Exact AR(1) tridiagonal inverse R^{-1}:
    // diag = (1, 1+r^2, ..., 1+r^2, 1) / (1-r^2), off-diag = -r / (1-r^2)
    double denom = 1.0 / (1.0 - rho * rho);
    double d_mid = (1.0 + rho * rho) * denom;
    double off = -rho * denom;
    VD tmp(n);
    for (int col = 0; col < d; ++col) {
      double* ac = A.data() + size_t(col) * n;
      int offset = 0;
      for (int m : cl_sizes) {
        if (m <= 1) { offset += m; continue; }
        tmp[offset] = denom * ac[offset] + off * ac[offset + 1];
        for (int i = 1; i < m - 1; ++i) {
          tmp[offset + i] = off * ac[offset + i - 1] + d_mid * ac[offset + i] + off * ac[offset + i + 1];
        }
        tmp[offset + m - 1] = off * ac[offset + m - 2] + denom * ac[offset + m - 1];
        std::copy(tmp.begin() + offset, tmp.begin() + offset + m, ac + offset);
        offset += m;
      }
    }
  }
}

struct FitResult {
  double deviance = INF;
  VD B;     // d_active x m (column-major)
  VD eta;   // n x m (column-major)
  bool ok = false;
};

struct ProblemCtx {
  DesignView X;
  const double* Y;      // n x m (or n x 2 for Cox: col 0 = time_desc, col 1 = status_desc)
  const double* O;      // n x m
  const double* wt;     // n x m_w (m_w == 1 or m)
  int m;                // number of response columns (1 for Cox; K for multinomial)
  int m_w;              // 1 or m
  int fid, lid;
  VD phi;               // length m
  VD theta;             // length m
  bool nonnegative;
  int corr_type;
  double rho;
  VI cl_sizes;
  int max_irls;
  double tol;
  VI always_cols;
  std::vector<VI> group_cols; // size G, 0-based group index -> 0-based col indices
  int G;
  VD unit_price;        // length G
  VD size_cost;         // length max_groups + 1
  int max_groups;
  int ncores;
  bool precomputed_gram = false;
  VD full_XtX;          // optional p x p Gram for fast small-p Gaussian
  VD full_XtY;          // optional p x m crossprod for fast small-p Gaussian
  double null_y_ss = 0.0;

  double penalty_of(const VI& supp) const {
    double pen = size_cost[std::min(static_cast<int>(supp.size()), static_cast<int>(size_cost.size()) - 1)];
    for (int g : supp) pen += unit_price[g];
    return pen;
  }

  VI build_cols(const VI& supp) const {
    VI cols = always_cols;
    for (int g : supp) {
      for (int j : group_cols[g]) cols.push_back(j);
    }
    return cols;
  }

  // Exact refit of a candidate support `supp` across all m channels
  FitResult refit(const VI& supp, const VD* warm_B = nullptr) const {
    FitResult res;
    const int n = X.n;
    const VI cols = build_cols(supp);
    const int d = static_cast<int>(cols.size());
    const int n_signed = static_cast<int>(always_cols.size());

    // Fast path 1: Gaussian identity without GEE using precomputed Gram (if available)
    if (fid == 0 && lid == 0 && corr_type == 0 && precomputed_gram) {
      res.B.assign(size_t(d) * m, 0.0);
      res.eta.assign(size_t(n) * m, 0.0);
      if (d == 0) {
        res.deviance = null_y_ss;
        for (int c = 0; c < m; ++c) {
          std::copy(O + size_t(c) * n, O + size_t(c + 1) * n, res.eta.data() + size_t(c) * n);
        }
        res.ok = true;
        return res;
      }
      VD H(size_t(d) * d);
      for (int a = 0; a < d; ++a) {
        int ja = cols[a];
        for (int b = 0; b <= a; ++b) {
          int jb = cols[b];
          double v = full_XtX[size_t(ja) * X.p + jb];
          H[size_t(a) * d + b] = v;
          H[size_t(b) * d + a] = v;
        }
      }
      double drop = 0.0;
      for (int c = 0; c < m; ++c) {
        VD rhs(d);
        for (int a = 0; a < d; ++a) rhs[a] = full_XtY[size_t(c) * X.p + cols[a]];
        VD bc(d, 0.0);
        if (!solve_quad(H, rhs, d, n_signed, nonnegative, bc)) return res;
        std::copy(bc.begin(), bc.end(), res.B.data() + size_t(c) * d);
        // Exact deviance reduction: 2*b'rhs - b'Hb
        double b_rhs = 0.0, b_Hb = 0.0;
        for (int a = 0; a < d; ++a) {
          b_rhs += bc[a] * rhs[a];
          double s = 0.0;
          for (int b = 0; b < d; ++b) s += H[size_t(a) * d + b] * bc[b];
          b_Hb += bc[a] * s;
        }
        drop += (2.0 * b_rhs - b_Hb) / phi[c];
      }
      res.deviance = std::max(0.0, null_y_ss - drop);
      res.ok = true;
      return res;
    }

    // Extract active submatrix Xs (n x d)
    VD Xs;
    X.extract_cols(cols, Xs);

    // Special case: Cox proportional hazards (fid == 7)
    if (fid == 7) {
      const double* time_d = Y;
      const double* stat_d = Y + n;
      res.B.assign(d, 0.0);
      res.eta.assign(O, O + n);
      if (warm_B && static_cast<int>(warm_B->size()) == d) res.B = *warm_B;
      auto compute_eta = [&](const VD& b, VD& et) {
        for (int i = 0; i < n; ++i) et[i] = O[i];
        for (int a = 0; a < d; ++a) {
          double ba = b[a];
          if (ba == 0.0) continue;
          const double* xa = Xs.data() + size_t(a) * n;
          for (int i = 0; i < n; ++i) et[i] += xa[i] * ba;
        }
      };
      compute_eta(res.B, res.eta);
      VD grad, hdiag;
      double dev = cox_breslow(res.eta.data(), time_d, stat_d, wt, n, grad, hdiag);
      if (d == 0) { res.deviance = dev / phi[0]; res.ok = true; return res; }
      VD H(size_t(d) * d), rhs(d), step_b(d), cand_b(d), cand_eta(n);
      for (int it = 0; it < max_irls; ++it) {
        std::fill(H.begin(), H.end(), 0.0);
        std::fill(rhs.begin(), rhs.end(), 0.0);
        for (int a = 0; a < d; ++a) {
          const double* xa = Xs.data() + size_t(a) * n;
          double ra = 0.0;
          for (int i = 0; i < n; ++i) ra += xa[i] * (grad[i] + hdiag[i] * (res.eta[i] - O[i]));
          rhs[a] = ra;
          for (int b = 0; b <= a; ++b) {
            const double* xb = Xs.data() + size_t(b) * n;
            double hab = 0.0;
            for (int i = 0; i < n; ++i) hab += xa[i] * xb[i] * hdiag[i];
            H[size_t(a) * d + b] = hab;
            H[size_t(b) * d + a] = hab;
          }
          H[size_t(a) * d + a] += 1e-8 * std::max(1.0, H[size_t(a) * d + a]);
        }
        step_b = res.B;
        if (!solve_quad(H, rhs, d, n_signed, nonnegative, step_b)) break;
        double alpha = 1.0, new_dev = dev;
        bool improved = false;
        for (int ls = 0; ls < 12; ++ls) {
          for (int a = 0; a < d; ++a) cand_b[a] = res.B[a] + alpha * (step_b[a] - res.B[a]);
          compute_eta(cand_b, cand_eta);
          VD tg, th;
          new_dev = cox_breslow(cand_eta.data(), time_d, stat_d, wt, n, tg, th);
          if (std::isfinite(new_dev) && new_dev <= dev + 1e-8 * (1.0 + std::abs(dev))) {
            res.B = cand_b;
            res.eta = cand_eta;
            grad = std::move(tg);
            hdiag = std::move(th);
            improved = true;
            break;
          }
          alpha *= 0.5;
        }
        if (!improved) break;
        if (std::abs(dev - new_dev) <= tol * (1.0 + std::abs(dev))) { dev = new_dev; break; }
        dev = new_dev;
      }
      res.deviance = dev / phi[0];
      res.ok = std::isfinite(res.deviance);
      return res;
    }

    // Special case: Multinomial CLR softmax (fid == 6)
    if (fid == 6) {
      const int K = m;
      const double lam_sep = (theta.empty() ? 0.0 : std::max(0.0, theta[0]));
      res.B.assign(size_t(d) * K, 0.0);
      res.eta.assign(O, O + size_t(n) * K);
      // Column mean-squared scale s_a^2 for scale-invariant separation-guard ridge
      VD col_s2(d, 0.0);
      for (int a = n_signed; a < d; ++a) {
        const double* xa = Xs.data() + size_t(a) * n;
        double ss = 0.0;
        for (int i = 0; i < n; ++i) ss += xa[i] * xa[i];
        col_s2[a] = std::max(1e-12, ss / std::max(1, n));
      }
      auto sep_pen = [&](const VD& Bmat) {
        if (lam_sep <= 0.0) return 0.0;
        double psum = 0.0;
        for (int k = 0; k < K; ++k) {
          for (int a = n_signed; a < d; ++a) {
            double bak = Bmat[size_t(k) * d + a];
            psum += col_s2[a] * bak * bak;
          }
        }
        return lam_sep * psum;
      };
      auto center_clr = [&](VD& Bmat) {
        for (int a = 0; a < d; ++a) {
          double mean_a = 0.0;
          for (int k = 0; k < K; ++k) mean_a += Bmat[size_t(k) * d + a];
          mean_a /= K;
          for (int k = 0; k < K; ++k) Bmat[size_t(k) * d + a] -= mean_a;
        }
      };
      auto compute_eta_k = [&](const VD& Bmat, VD& et) {
        for (int k = 0; k < K; ++k) {
          double* ek = et.data() + size_t(k) * n;
          const double* ok = O + size_t(k) * n;
          std::copy(ok, ok + n, ek);
          for (int a = 0; a < d; ++a) {
            double bak = Bmat[size_t(k) * d + a];
            if (bak == 0.0) continue;
            const double* xa = Xs.data() + size_t(a) * n;
            for (int i = 0; i < n; ++i) ek[i] += xa[i] * bak;
          }
        }
      };
      if (warm_B && warm_B->size() == res.B.size()) { res.B = *warm_B; center_clr(res.B); }
      compute_eta_k(res.B, res.eta);
      VD probs, grad, hdiag;
      double dev = multinom_eval(res.eta.data(), Y, wt, n, K, probs, grad, hdiag) + sep_pen(res.B);
      if (d == 0) { res.deviance = dev; res.ok = true; return res; }
      VD H(size_t(d) * d), rhs(d), bk(d), cand_B(res.B.size()), cand_eta(res.eta.size());
      for (int it = 0; it < max_irls; ++it) {
        cand_B = res.B;
        // Diagonal-block Newton step per class k, followed by exact CLR projection + line search
        for (int k = 0; k < K; ++k) {
          const double* gk = grad.data() + size_t(k) * n;
          const double* hk = hdiag.data() + size_t(k) * n;
          const double* ek = res.eta.data() + size_t(k) * n;
          const double* ok = O + size_t(k) * n;
          std::fill(H.begin(), H.end(), 0.0);
          std::fill(rhs.begin(), rhs.end(), 0.0);
          for (int a = 0; a < d; ++a) {
            const double* xa = Xs.data() + size_t(a) * n;
            double ra = 0.0;
            for (int i = 0; i < n; ++i) ra += xa[i] * (gk[i] + hk[i] * (ek[i] - ok[i]));
            rhs[a] = ra;
            for (int b = 0; b <= a; ++b) {
              const double* xb = Xs.data() + size_t(b) * n;
              double hab = 0.0;
              for (int i = 0; i < n; ++i) hab += xa[i] * xb[i] * hk[i];
              H[size_t(a) * d + b] = hab;
              H[size_t(b) * d + a] = hab;
            }
            double rdg_a = (a >= n_signed) ? (lam_sep * col_s2[a]) : 0.0;
            H[size_t(a) * d + a] += rdg_a + 1e-6 * std::max(1.0, H[size_t(a) * d + a]);
          }
          bk.assign(res.B.data() + size_t(k) * d, res.B.data() + size_t(k + 1) * d);
          if (solve_quad(H, rhs, d, d, false, bk)) {
            std::copy(bk.begin(), bk.end(), cand_B.data() + size_t(k) * d);
          }
        }
        center_clr(cand_B);
        double alpha = 1.0, new_dev = dev;
        bool improved = false;
        VD step_B(res.B.size());
        for (int ls = 0; ls < 12; ++ls) {
          for (size_t idx = 0; idx < res.B.size(); ++idx) {
            step_B[idx] = res.B[idx] + alpha * (cand_B[idx] - res.B[idx]);
          }
          compute_eta_k(step_B, cand_eta);
          VD tp, tg, th;
          new_dev = multinom_eval(cand_eta.data(), Y, wt, n, K, tp, tg, th) + sep_pen(step_B);
          if (std::isfinite(new_dev) && new_dev <= dev + 1e-8 * (1.0 + std::abs(dev))) {
            res.B = step_B;
            res.eta = cand_eta;
            probs = std::move(tp); grad = std::move(tg); hdiag = std::move(th);
            improved = true;
            break;
          }
          alpha *= 0.5;
        }
        if (!improved) break;
        if (std::abs(dev - new_dev) <= tol * (1.0 + std::abs(dev))) { dev = new_dev; break; }
        dev = new_dev;
      }
      res.deviance = dev;
      res.ok = std::isfinite(dev);
      return res;
    }

    // Standard Exponential Dispersion Family GLMs + GEE across m channels
    res.B.assign(size_t(d) * m, 0.0);
    res.eta.assign(size_t(n) * m, 0.0);
    double total_scaled_dev = 0.0;
    bool all_ok = true;

    for (int c = 0; c < m; ++c) {
      const double* yc = Y + size_t(c) * n;
      const double* oc = O + size_t(c) * n;
      const double* wc = wt + (m_w == 1 ? 0 : size_t(c) * n);
      const double phic = phi[c];
      const double thc = theta[c];
      double* bc_out = res.B.data() + size_t(c) * d;
      double* ec_out = res.eta.data() + size_t(c) * n;

      // Fast exact 1-step Gaussian identity (including GEE working-correlation!)
      if (fid == 0 && lid == 0) {
        if (d == 0) {
          double dev = 0.0;
          for (int i = 0; i < n; ++i) {
            ec_out[i] = oc[i];
            double r = yc[i] - oc[i];
            dev += wc[i] * r * r;
          }
          total_scaled_dev += dev / phic;
          continue;
        }
        // Build weighted / GEE-preconditioned normal equations
        VD AX(size_t(n) * d);
        VD Ay(n);
        for (int i = 0; i < n; ++i) {
          double sw = std::sqrt(std::max(0.0, wc[i]));
          Ay[i] = sw * (yc[i] - oc[i]);
          for (int a = 0; a < d; ++a) AX[size_t(a) * n + i] = sw * Xs[size_t(a) * n + i];
        }
        VD Rinv_AX = AX;
        VD Rinv_Ay = Ay;
        if (corr_type > 0) {
          apply_gee_inv_corr(Rinv_AX, n, d, corr_type, rho, cl_sizes);
          apply_gee_inv_corr(Rinv_Ay, n, 1, corr_type, rho, cl_sizes);
        }
        VD H(size_t(d) * d, 0.0);
        VD rhs(d, 0.0);
        for (int a = 0; a < d; ++a) {
          const double* xa = AX.data() + size_t(a) * n;
          double ra = 0.0;
          for (int i = 0; i < n; ++i) ra += xa[i] * Rinv_Ay[i];
          rhs[a] = ra;
          for (int b = 0; b <= a; ++b) {
            const double* xb = Rinv_AX.data() + size_t(b) * n;
            double hab = 0.0;
            for (int i = 0; i < n; ++i) hab += xa[i] * xb[i];
            H[size_t(a) * d + b] = hab;
            H[size_t(b) * d + a] = hab;
          }
        }
        VD bc(d, 0.0);
        if (!solve_quad(H, rhs, d, n_signed, nonnegative, bc)) { all_ok = false; break; }
        std::copy(bc.begin(), bc.end(), bc_out);
        double dev = 0.0;
        for (int i = 0; i < n; ++i) {
          double e = oc[i];
          for (int a = 0; a < d; ++a) e += Xs[size_t(a) * n + i] * bc[a];
          ec_out[i] = e;
          double r = yc[i] - e;
          dev += wc[i] * r * r;
        }
        total_scaled_dev += dev / phic;
        continue;
      }

      // General GLM / GEE IRLS with monotone safeguarded step-halving
      VD bc(d, 0.0);
      if (warm_B && static_cast<int>(warm_B->size()) == d * m) {
        std::copy(warm_B->data() + size_t(c) * d, warm_B->data() + size_t(c + 1) * d, bc.begin());
      } else if (d > 0 && n_signed > 0 && Xs[0] == 1.0) {
        // Smart intercept start at weighted mean response
        double sy = 0.0, sw = 0.0;
        for (int i = 0; i < n; ++i) { sy += wc[i] * yc[i]; sw += wc[i]; }
        double m0 = std::max(1e-4, sy / std::max(1e-12, sw));
        if (fid == 2) m0 = std::max(0.02, std::min(0.98, m0));
        if (lid == 0) bc[0] = m0;
        else if (lid == 1) bc[0] = std::log(m0);
        else if (lid == 2) bc[0] = std::log(m0 / (1.0 - m0));
        else if (lid == 5) bc[0] = std::sqrt(m0);
        else if (lid == 6) bc[0] = 1.0 / m0;
      }

      auto eval_dev = [&](const VD& b_vec, VD& et) {
        double dev = 0.0;
        for (int i = 0; i < n; ++i) {
          double e = oc[i];
          for (int a = 0; a < d; ++a) e += Xs[size_t(a) * n + i] * b_vec[a];
          if (lid == 0 && (fid == 1 || fid == 3 || fid == 4 || fid == 5) && e <= 1e-10) {
            e = 1e-10;
          }
          et[i] = e;
          double mu = inv_link(e, fid, lid);
          dev += wc[i] * unit_deviance(yc[i], mu, fid, thc);
        }
        return dev;
      };

      VD et(n);
      double dev = eval_dev(bc, et);
      if (d == 0) {
        std::copy(et.begin(), et.end(), ec_out);
        total_scaled_dev += dev / phic;
        continue;
      }

      VD H(size_t(d) * d), rhs(d), cand_b(d), cand_et(n);
      VD WX(size_t(n) * d), Wz(n), Rinv_WX, Rinv_Wz;
      for (int it = 0; it < max_irls; ++it) {
        for (int i = 0; i < n; ++i) {
          double mu = inv_link(et[i], fid, lid);
          double dm = dmu_deta(et[i], mu, fid, lid);
          double vm = variance_fn(mu, fid, thc);
          double w_irls = wc[i] * (dm * dm) / vm;
          double sw = std::sqrt(std::max(1e-16, w_irls));
          double z_res = (yc[i] - mu) / dm + (et[i] - oc[i]);
          Wz[i] = sw * z_res;
          for (int a = 0; a < d; ++a) WX[size_t(a) * n + i] = sw * Xs[size_t(a) * n + i];
        }
        const VD* pWX = &WX;
        const VD* pWz = &Wz;
        if (corr_type > 0) {
          Rinv_WX = WX;
          Rinv_Wz = Wz;
          apply_gee_inv_corr(Rinv_WX, n, d, corr_type, rho, cl_sizes);
          apply_gee_inv_corr(Rinv_Wz, n, 1, corr_type, rho, cl_sizes);
          pWX = &Rinv_WX;
          pWz = &Rinv_Wz;
        }
        std::fill(H.begin(), H.end(), 0.0);
        std::fill(rhs.begin(), rhs.end(), 0.0);
        for (int a = 0; a < d; ++a) {
          const double* xa = WX.data() + size_t(a) * n;
          double ra = 0.0;
          for (int i = 0; i < n; ++i) ra += xa[i] * (*pWz)[i];
          rhs[a] = ra;
          for (int b = 0; b <= a; ++b) {
            const double* xb = pWX->data() + size_t(b) * n;
            double hab = 0.0;
            for (int i = 0; i < n; ++i) hab += xa[i] * xb[i];
            H[size_t(a) * d + b] = hab;
            H[size_t(b) * d + a] = hab;
          }
          H[size_t(a) * d + a] += 1e-10 * std::max(1.0, H[size_t(a) * d + a]);
        }
        VD target_b = bc;
        if (!solve_quad(H, rhs, d, n_signed, nonnegative, target_b)) {
          if (it == 0) all_ok = false;
          break;
        }
        // Monotone safeguarded step-halving (for GEE allow quasi-likelihood step directly if close)
        double alpha = 1.0, new_dev = dev;
        bool accepted = false;
        int max_ls = (corr_type > 0) ? 4 : 12;
        for (int ls = 0; ls < max_ls; ++ls) {
          for (int a = 0; a < d; ++a) cand_b[a] = bc[a] + alpha * (target_b[a] - bc[a]);
          new_dev = eval_dev(cand_b, cand_et);
          if (std::isfinite(new_dev) && (corr_type > 0 || new_dev <= dev + 1e-7 * (1.0 + std::abs(dev)))) {
            double max_diff = 0.0;
            for (int a = 0; a < d; ++a) max_diff = std::max(max_diff, std::abs(cand_b[a] - bc[a]));
            bc = cand_b;
            et = cand_et;
            accepted = true;
            if (corr_type > 0 && max_diff < tol) { dev = new_dev; it = max_irls; }
            break;
          }
          alpha *= 0.5;
        }
        if (!accepted) break;
        if (std::abs(dev - new_dev) <= tol * (1.0 + std::abs(dev))) { dev = new_dev; break; }
        dev = new_dev;
      }
      std::copy(bc.begin(), bc.end(), bc_out);
      std::copy(et.begin(), et.end(), ec_out);
      total_scaled_dev += dev / phic;
    }

    res.deviance = total_scaled_dev;
    res.ok = all_ok && std::isfinite(total_scaled_dev);
    return res;
  }

  // Compute Rao/Fisher score for every inactive group against current eta
  VD score_inactive(const FitResult& cur, const std::vector<unsigned char>& active_mask) const {
    const int n = X.n;
    VD scores(G, 0.0);
    // Build working score residuals R_w (n x m) and Fisher weights W_w (n x m)
    VD Rw(size_t(n) * m, 0.0);
    VD Ww(size_t(n) * m, 1.0);
    if (fid == 7) {
      VD g, h;
      cox_breslow(cur.eta.data(), Y, Y + n, wt, n, g, h);
      for (int i = 0; i < n; ++i) { Rw[i] = g[i] / phi[0]; Ww[i] = h[i] / phi[0]; }
    } else if (fid == 6) {
      VD p, g, h;
      multinom_eval(cur.eta.data(), Y, wt, n, m, p, g, h);
      Rw = std::move(g);
      Ww = std::move(h);
    } else {
      for (int c = 0; c < m; ++c) {
        const double* yc = Y + size_t(c) * n;
        const double* ec = cur.eta.data() + size_t(c) * n;
        const double* wc = wt + (m_w == 1 ? 0 : size_t(c) * n);
        double* rc = Rw.data() + size_t(c) * n;
        double* fc = Ww.data() + size_t(c) * n;
        double phic = phi[c], thc = theta[c];
        for (int i = 0; i < n; ++i) {
          double mu = inv_link(ec[i], fid, lid);
          double dm = dmu_deta(ec[i], mu, fid, lid);
          double vm = variance_fn(mu, fid, thc);
          rc[i] = wc[i] * (yc[i] - mu) * dm / (phic * vm);
          fc[i] = std::max(1e-16, wc[i] * dm * dm / (phic * vm));
        }
      }
    }
    int nt = 1;
#ifdef _OPENMP
    nt = std::max(1, std::min(ncores, omp_get_max_threads()));
#endif
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt) if(G >= 64)
#endif
    for (int g = 0; g < G; ++g) {
      if (active_mask[g]) continue;
      double tot = 0.0;
      for (int j : group_cols[g]) {
        for (int c = 0; c < m; ++c) {
          double gr = X.col_dot(j, Rw.data() + size_t(c) * n);
          if (nonnegative && gr <= 0.0) continue;
          double hr = X.col_wsq(j, Ww.data() + size_t(c) * n);
          if (hr > 1e-18) tot += (gr * gr) / hr;
        }
      }
      scores[g] = tot;
    }
    return scores;
  }
};

// Recursively enumerate all subsets up to max_groups (for exact small-G mode)
void enumerate_rec(int start_g, int G, int cap, VI& cur, std::vector<VI>& all_models) {
  all_models.push_back(cur);
  if (static_cast<int>(cur.size()) >= cap) return;
  for (int g = start_g; g < G; ++g) {
    cur.push_back(g);
    enumerate_rec(g + 1, G, cap, cur, all_models);
    cur.pop_back();
  }
}

} // namespace

// Unified C++17 active-set IRLS + splicing solver (handles dense & sparse designs,
// all 8 families, GEE working correlations, nonnegativity, exact enumeration, and fixed refit).
// [[Rcpp::export]]
List active_splicing_cpp(SEXP X_dense_or_null,
                         const IntegerVector& sp_p,
                         const IntegerVector& sp_i,
                         const NumericVector& sp_x,
                         int n, int p,
                         const NumericMatrix& Y,
                         const NumericMatrix& O,
                         const NumericMatrix& wt,
                         const IntegerVector& group_id,
                         int G,
                         int fid, int lid,
                         const NumericVector& phi,
                         const NumericVector& theta,
                         bool nonnegative,
                         int corr_type, double rho,
                         const IntegerVector& cl_sizes,
                         const NumericVector& unit_price,
                         const NumericVector& size_cost,
                         int max_groups,
                         const IntegerVector& start_support,
                         bool fixed_support,
                         bool exact_enum,
                         int screen_width,
                         bool pair_swaps,
                         int max_moves,
                         int max_irls,
                         double tol,
                         int ncores) {
  ProblemCtx ctx;
  ctx.X.is_sparse = Rf_isNull(X_dense_or_null);
  ctx.X.n = n;
  ctx.X.p = p;
  if (!ctx.X.is_sparse) {
    ctx.X.dense_x = REAL(X_dense_or_null);
    ctx.X.sp_p = nullptr; ctx.X.sp_i = nullptr; ctx.X.sp_x = nullptr;
  } else {
    ctx.X.dense_x = nullptr;
    ctx.X.sp_p = INTEGER(sp_p);
    ctx.X.sp_i = INTEGER(sp_i);
    ctx.X.sp_x = REAL(sp_x);
  }
  ctx.Y = REAL(Y);
  ctx.O = REAL(O);
  ctx.wt = REAL(wt);
  ctx.m = (fid == 7) ? 1 : Y.ncol();
  ctx.m_w = wt.ncol();
  ctx.fid = fid;
  ctx.lid = lid;
  ctx.phi.assign(phi.begin(), phi.end());
  ctx.theta.assign(theta.begin(), theta.end());
  ctx.nonnegative = nonnegative;
  ctx.corr_type = corr_type;
  ctx.rho = rho;
  ctx.cl_sizes.assign(cl_sizes.begin(), cl_sizes.end());
  ctx.max_irls = max_irls;
  ctx.tol = tol;
  ctx.G = G;
  ctx.unit_price.assign(unit_price.begin(), unit_price.end());
  ctx.size_cost.assign(size_cost.begin(), size_cost.end());
  ctx.max_groups = std::min(G, std::max(0, max_groups));
  ctx.ncores = ncores;

  ctx.group_cols.assign(G, VI());
  const int* gp = INTEGER(group_id);
  for (int j = 0; j < p; ++j) {
    if (gp[j] == 0) ctx.always_cols.push_back(j);
    else if (gp[j] >= 1 && gp[j] <= G) ctx.group_cols[gp[j] - 1].push_back(j);
  }

  // Precompute Gram matrix for fast small-to-moderate Gaussian without GEE (p <= 400)
  if (fid == 0 && lid == 0 && corr_type == 0 && ctx.m_w == 1 && p <= 400) {
    ctx.precomputed_gram = true;
    ctx.full_XtX.assign(size_t(p) * p, 0.0);
    ctx.full_XtY.assign(size_t(p) * ctx.m, 0.0);
    VD Xmat;
    VI allp(p);
    std::iota(allp.begin(), allp.end(), 0);
    ctx.X.extract_cols(allp, Xmat);
    const double* w0 = ctx.wt;
    for (int a = 0; a < p; ++a) {
      const double* xa = Xmat.data() + size_t(a) * n;
      for (int b = 0; b <= a; ++b) {
        const double* xb = Xmat.data() + size_t(b) * n;
        double s = 0.0;
        for (int i = 0; i < n; ++i) s += w0[i] * xa[i] * xb[i];
        ctx.full_XtX[size_t(a) * p + b] = s;
        ctx.full_XtX[size_t(b) * p + a] = s;
      }
      for (int c = 0; c < ctx.m; ++c) {
        const double* yc = ctx.Y + size_t(c) * n;
        const double* oc = ctx.O + size_t(c) * n;
        double s = 0.0;
        for (int i = 0; i < n; ++i) s += w0[i] * xa[i] * (yc[i] - oc[i]);
        ctx.full_XtY[size_t(c) * p + a] = s;
      }
    }
    double yss = 0.0;
    for (int c = 0; c < ctx.m; ++c) {
      const double* yc = ctx.Y + size_t(c) * n;
      const double* oc = ctx.O + size_t(c) * n;
      double sc = 0.0;
      for (int i = 0; i < n; ++i) {
        double r = yc[i] - oc[i];
        sc += w0[i] * r * r;
      }
      yss += sc / ctx.phi[c];
    }
    ctx.null_y_ss = yss;
  }

  VI best_supp;
  for (int g : start_support) {
    if (g >= 1 && g <= G) best_supp.push_back(g - 1);
  }
  std::sort(best_supp.begin(), best_supp.end());
  best_supp.erase(std::unique(best_supp.begin(), best_supp.end()), best_supp.end());

  int n_fits = 0;
  std::string status = "converged";

  auto pack_result = [&](const VI& supp, const FitResult& fr) -> List {
    VI cols = ctx.build_cols(supp);
    int d = static_cast<int>(cols.size());
    NumericMatrix B_full(p, ctx.m);
    for (int c = 0; c < ctx.m; ++c) {
      for (int a = 0; a < d; ++a) {
        B_full(cols[a], c) = fr.B[size_t(c) * d + a];
      }
    }
    IntegerVector supp_r(supp.size());
    for (size_t i = 0; i < supp.size(); ++i) supp_r[i] = supp[i] + 1;
    // Always populate eta on final output
    NumericMatrix eta_out(n, ctx.m);
    for (int c = 0; c < ctx.m; ++c) {
      for (int i = 0; i < n; ++i) eta_out(i, c) = ctx.O[size_t(c) * n + i];
      for (int a = 0; a < d; ++a) {
        double bval = fr.B[size_t(c) * d + a];
        if (bval == 0.0) continue;
        int j = cols[a];
        if (!ctx.X.is_sparse) {
          const double* xj = ctx.X.dense_x + size_t(j) * n;
          for (int i = 0; i < n; ++i) eta_out(i, c) += xj[i] * bval;
        } else {
          for (int k = ctx.X.sp_p[j]; k < ctx.X.sp_p[j + 1]; ++k) {
            eta_out(ctx.X.sp_i[k], c) += ctx.X.sp_x[k] * bval;
          }
        }
      }
    }
    double pen = ctx.penalty_of(supp);
    return List::create(
      Named("coefficients") = B_full,
      Named("eta") = eta_out,
      Named("support") = supp_r,
      Named("deviance") = fr.deviance,
      Named("penalty") = pen,
      Named("objective") = fr.deviance + pen,
      Named("n_fits") = n_fits,
      Named("status") = status
    );
  };

  // Mode 1: Fixed support refit
  if (fixed_support) {
    FitResult fr = ctx.refit(best_supp);
    n_fits = 1;
    status = fr.ok ? "fixed" : "failed";
    return pack_result(best_supp, fr);
  }

  // Mode 2: Exact exhaustive enumeration (small G)
  if (exact_enum && G <= 18) {
    std::vector<VI> all_models;
    VI tmp;
    enumerate_rec(0, G, ctx.max_groups, tmp, all_models);
    double best_obj = INF;
    FitResult best_fr;
    for (const VI& mod : all_models) {
      FitResult fr = ctx.refit(mod);
      ++n_fits;
      if (!fr.ok) continue;
      double obj = fr.deviance + ctx.penalty_of(mod);
      if (obj < best_obj - 1e-10) {
        best_obj = obj;
        best_supp = mod;
        best_fr = std::move(fr);
      }
    }
    status = "enumerated";
    return pack_result(best_supp, best_fr);
  }

  // Mode 3: Unified Active-Set Forward Birth + Backward Prune + Splicing
  FitResult best_fr = ctx.refit(best_supp);
  ++n_fits;
  double best_obj = best_fr.deviance + ctx.penalty_of(best_supp);

  std::vector<unsigned char> active_mask(G, 0);
  for (int g : best_supp) active_mask[g] = 1;

  // Need full eta for scoring when precomputed_gram skipped filling eta
  auto ensure_eta = [&](const VI& supp, FitResult& fr) {
    if (ctx.precomputed_gram && fr.eta.size() == size_t(n) * ctx.m) {
      VI cols = ctx.build_cols(supp);
      int d = static_cast<int>(cols.size());
      for (int c = 0; c < ctx.m; ++c) {
        double* ec = fr.eta.data() + size_t(c) * n;
        std::copy(ctx.O + size_t(c) * n, ctx.O + size_t(c + 1) * n, ec);
        for (int a = 0; a < d; ++a) {
          double bv = fr.B[size_t(c) * d + a];
          if (bv == 0.0) continue;
          int j = cols[a];
          if (!ctx.X.is_sparse) {
            const double* xj = ctx.X.dense_x + size_t(j) * n;
            for (int i = 0; i < n; ++i) ec[i] += xj[i] * bv;
          } else {
            for (int k = ctx.X.sp_p[j]; k < ctx.X.sp_p[j + 1]; ++k) {
              ec[ctx.X.sp_i[k]] += ctx.X.sp_x[k] * bv;
            }
          }
        }
      }
    }
  };

  for (int move = 0; move < max_moves; ++move) {
    bool changed = false;

    // Score inactive groups on exact working residuals
    ensure_eta(best_supp, best_fr);
    VD scores = ctx.score_inactive(best_fr, active_mask);
    VI inactive_rank;
    inactive_rank.reserve(G);
    for (int g = 0; g < G; ++g) if (!active_mask[g] && scores[g] > 0.0) inactive_rank.push_back(g);
    int w_add = std::min(screen_width, static_cast<int>(inactive_rank.size()));
    if (w_add > 0) {
      std::partial_sort(inactive_rank.begin(), inactive_rank.begin() + w_add, inactive_rank.end(),
                        [&](int a, int b) { return scores[a] > scores[b]; });
    }

    // Step A: Forward add best screened inactive group (fast greedy growth first!)
    if (static_cast<int>(best_supp.size()) < ctx.max_groups && w_add > 0) {
      int add_g = -1;
      double add_obj = best_obj - 1e-8;
      FitResult add_fr;
      int w_try = std::min(w_add, 8);
      for (int k = 0; k < w_try; ++k) {
        int g = inactive_rank[k];
        VI cand = best_supp;
        cand.push_back(g);
        std::sort(cand.begin(), cand.end());
        FitResult fr = ctx.refit(cand);
        ++n_fits;
        if (!fr.ok) continue;
        double obj = fr.deviance + ctx.penalty_of(cand);
        if (obj < add_obj) {
          add_obj = obj;
          add_g = g;
          add_fr = std::move(fr);
        }
      }
      if (add_g >= 0) {
        active_mask[add_g] = 1;
        best_supp.push_back(add_g);
        std::sort(best_supp.begin(), best_supp.end());
        best_fr = std::move(add_fr);
        best_obj = add_obj;
        changed = true;
        continue;
      }
    }

    // Step B: Backward prune any redundant active group once forward additions saturate
    if (!best_supp.empty()) {
      int drop_idx = -1;
      double drop_obj = best_obj - 1e-8;
      FitResult drop_fr;
      for (size_t idx = 0; idx < best_supp.size(); ++idx) {
        VI cand = best_supp;
        cand.erase(cand.begin() + idx);
        FitResult fr = ctx.refit(cand);
        ++n_fits;
        if (!fr.ok) continue;
        double obj = fr.deviance + ctx.penalty_of(cand);
        if (obj < drop_obj) {
          drop_obj = obj;
          drop_idx = static_cast<int>(idx);
          drop_fr = std::move(fr);
        }
      }
      if (drop_idx >= 0) {
        active_mask[best_supp[drop_idx]] = 0;
        best_supp.erase(best_supp.begin() + drop_idx);
        best_fr = std::move(drop_fr);
        best_obj = drop_obj;
        changed = true;
        continue;
      }
    }

    // Step C: 1-for-1 Splicing swaps between active groups and top screened inactive groups
    if (!best_supp.empty() && w_add > 0) {
      int w_swap = std::min(w_add, 10);
      int swap_out = -1, swap_in = -1;
      double swap_obj = best_obj - 1e-8;
      FitResult swap_fr;
      for (size_t idx = 0; idx < best_supp.size(); ++idx) {
        for (int k = 0; k < w_swap; ++k) {
          int g_in = inactive_rank[k];
          VI cand = best_supp;
          cand[idx] = g_in;
          std::sort(cand.begin(), cand.end());
          FitResult fr = ctx.refit(cand);
          ++n_fits;
          if (!fr.ok) continue;
          double obj = fr.deviance + ctx.penalty_of(cand);
          if (obj < swap_obj) {
            swap_obj = obj;
            swap_out = static_cast<int>(idx);
            swap_in = g_in;
            swap_fr = std::move(fr);
          }
        }
      }
      if (swap_out >= 0) {
        active_mask[best_supp[swap_out]] = 0;
        active_mask[swap_in] = 1;
        best_supp[swap_out] = swap_in;
        std::sort(best_supp.begin(), best_supp.end());
        best_fr = std::move(swap_fr);
        best_obj = swap_obj;
        changed = true;
        continue;
      }
    }

    // Step D: Optional top-pair 2-for-1 / 2-add / 2-for-2 combinatorial moves (eliminates suppressor traps)
    if (pair_swaps && w_add >= 2) {
      int wp = std::min(w_add, 6);
      // 2-add (handles correlated suppressor pairs where neither enters alone!)
      if (static_cast<int>(best_supp.size()) + 2 <= ctx.max_groups) {
        int a1 = -1, a2 = -1;
        double p_obj = best_obj - 1e-8;
        FitResult p_fr;
        for (int i1 = 0; i1 < wp; ++i1) {
          for (int i2 = i1 + 1; i2 < wp; ++i2) {
            VI cand = best_supp;
            cand.push_back(inactive_rank[i1]);
            cand.push_back(inactive_rank[i2]);
            std::sort(cand.begin(), cand.end());
            FitResult fr = ctx.refit(cand);
            ++n_fits;
            if (!fr.ok) continue;
            double obj = fr.deviance + ctx.penalty_of(cand);
            if (obj < p_obj) {
              p_obj = obj;
              a1 = inactive_rank[i1]; a2 = inactive_rank[i2];
              p_fr = std::move(fr);
            }
          }
        }
        if (a1 >= 0) {
          active_mask[a1] = 1; active_mask[a2] = 1;
          best_supp.push_back(a1); best_supp.push_back(a2);
          std::sort(best_supp.begin(), best_supp.end());
          best_fr = std::move(p_fr);
          best_obj = p_obj;
          changed = true;
          continue;
        }
      }
      // 1-out, 2-in (splits a mis-merged peak/proxy into two true components!)
      if (!best_supp.empty() && static_cast<int>(best_supp.size()) + 1 <= ctx.max_groups) {
        int wp_s = std::min(w_add, 5);
        int out_i = -1, in1 = -1, in2 = -1;
        double p_obj = best_obj - 1e-8;
        FitResult p_fr;
        for (size_t idx = 0; idx < best_supp.size(); ++idx) {
          for (int i1 = 0; i1 < wp_s; ++i1) {
            for (int i2 = i1 + 1; i2 < wp_s; ++i2) {
              VI cand = best_supp;
              cand[idx] = inactive_rank[i1];
              cand.push_back(inactive_rank[i2]);
              std::sort(cand.begin(), cand.end());
              FitResult fr = ctx.refit(cand);
              ++n_fits;
              if (!fr.ok) continue;
              double obj = fr.deviance + ctx.penalty_of(cand);
              if (obj < p_obj) {
                p_obj = obj;
                out_i = static_cast<int>(idx);
                in1 = inactive_rank[i1]; in2 = inactive_rank[i2];
                p_fr = std::move(fr);
              }
            }
          }
        }
        if (out_i >= 0) {
          active_mask[best_supp[out_i]] = 0;
          active_mask[in1] = 1; active_mask[in2] = 1;
          best_supp[out_i] = in1;
          best_supp.push_back(in2);
          std::sort(best_supp.begin(), best_supp.end());
          best_fr = std::move(p_fr);
          best_obj = p_obj;
          changed = true;
          continue;
        }
      }
    }

    if (!changed) break;
  }

  return pack_result(best_supp, best_fr);
}
