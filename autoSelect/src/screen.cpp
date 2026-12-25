#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

// Fast OpenMP column-wise Fisher-score screening for dense designs (zero-copy REAL pointer).
// Supports univariate & multichannel (grouped or independent), signed or nonnegative,
// and optional precomputed column Fisher norms col_h (speeding up repeated Gaussian ISIS passes).
// [[Rcpp::export]]
NumericMatrix screen_dense_cpp(const NumericMatrix& X,
                               const NumericMatrix& R_work,
                               const NumericMatrix& W_work,
                               const IntegerVector& group_id,
                               int G,
                               bool nonnegative,
                               bool grouped,
                               const NumericVector& col_h,
                               int ncores) {
  const int n = X.nrow();
  const int p = X.ncol();
  const int m = R_work.ncol();
  const bool common_w = (W_work.ncol() == 1);
  const bool use_pre_h = (col_h.size() == p);
  const double* xp = REAL(X);
  const double* rp = REAL(R_work);
  const double* wp = REAL(W_work);
  const double* hp = use_pre_h ? REAL(col_h) : nullptr;
  const int* gp = INTEGER(group_id);

  int nt = 1;
#ifdef _OPENMP
  nt = std::max(1, std::min(ncores, omp_get_max_threads()));
#endif

  if (grouped) {
    // Compute per-column score sum across channels in parallel, then aggregate to groups
    std::vector<double> col_score(p, 0.0);
    if (m == 1) {
      const double* r0 = rp;
      const double* w0 = wp;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
      for (int j = 0; j < p; ++j) {
        if (gp[j] <= 0) continue;
        const double* xj = xp + size_t(j) * n;
        double g = 0.0;
        if (use_pre_h) {
          for (int i = 0; i < n; ++i) g += xj[i] * r0[i];
          double h = hp[j];
          if (h > 1e-18) {
            if (!nonnegative || g > 0.0) col_score[j] = (g * g) / h;
          }
        } else {
          double h = 0.0;
          for (int i = 0; i < n; ++i) {
            double v = xj[i];
            g += v * r0[i];
            h += v * v * w0[i];
          }
          if (h > 1e-18) {
            if (!nonnegative || g > 0.0) col_score[j] = (g * g) / h;
          }
        }
      }
    } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
      for (int j = 0; j < p; ++j) {
        if (gp[j] <= 0) continue;
        const double* xj = xp + size_t(j) * n;
        double h_common = 0.0;
        if (common_w) {
          if (use_pre_h) {
            h_common = hp[j];
          } else {
            for (int i = 0; i < n; ++i) {
              double v = xj[i];
              h_common += v * v * wp[i];
            }
          }
          if (h_common <= 1e-18) continue;
        }
        double tot = 0.0;
        for (int c = 0; c < m; ++c) {
          const double* rc = rp + size_t(c) * n;
          double g = 0.0;
          double h = h_common;
          if (common_w) {
            for (int i = 0; i < n; ++i) g += xj[i] * rc[i];
          } else {
            const double* wc = wp + size_t(c) * n;
            h = 0.0;
            for (int i = 0; i < n; ++i) {
              double v = xj[i];
              g += v * rc[i];
              h += v * v * wc[i];
            }
          }
          if (h > 1e-18 && (!nonnegative || g > 0.0)) {
            tot += (g * g) / h;
          }
        }
        col_score[j] = tot;
      }
    }
    NumericMatrix out(G, 1);
    double* op = REAL(out);
    std::fill(op, op + G, 0.0);
    for (int j = 0; j < p; ++j) {
      int g = gp[j];
      if (g >= 1 && g <= G) op[g - 1] += col_score[j];
    }
    return out;
  } else {
    // Independent per-outcome scores (G x m)
    NumericMatrix out(G, m);
    double* op = REAL(out);
    std::fill(op, op + size_t(G) * m, 0.0);
    std::vector<double> col_sc(size_t(p) * m, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
    for (int j = 0; j < p; ++j) {
      if (gp[j] <= 0) continue;
      const double* xj = xp + size_t(j) * n;
      double h_common = 0.0;
      if (common_w) {
        if (use_pre_h) {
          h_common = hp[j];
        } else {
          for (int i = 0; i < n; ++i) {
            double v = xj[i];
            h_common += v * v * wp[i];
          }
        }
      }
      for (int c = 0; c < m; ++c) {
        const double* rc = rp + size_t(c) * n;
        double g = 0.0;
        double h = h_common;
        if (common_w) {
          for (int i = 0; i < n; ++i) g += xj[i] * rc[i];
        } else {
          const double* wc = wp + size_t(c) * n;
          h = 0.0;
          for (int i = 0; i < n; ++i) {
            double v = xj[i];
            g += v * rc[i];
            h += v * v * wc[i];
          }
        }
        if (h > 1e-18 && (!nonnegative || g > 0.0)) {
          col_sc[size_t(c) * p + j] = (g * g) / h;
        }
      }
    }
    for (int c = 0; c < m; ++c) {
      double* oc = op + size_t(c) * G;
      const double* sc = col_sc.data() + size_t(c) * p;
      for (int j = 0; j < p; ++j) {
        int g = gp[j];
        if (g >= 1 && g <= G) oc[g - 1] += sc[j];
      }
    }
    return out;
  }
}

// Fast OpenMP precomputation of weighted column Fisher norms sum_i w_i * x_ij^2 for dense X.
// [[Rcpp::export]]
NumericVector dense_col_norms_cpp(const NumericMatrix& X,
                                  const NumericVector& wt,
                                  int ncores) {
  const int n = X.nrow();
  const int p = X.ncol();
  const double* xp = REAL(X);
  const bool has_w = (wt.size() == n);
  const double* wp = has_w ? REAL(wt) : nullptr;
  NumericVector out(p);
  double* op = REAL(out);
  int nt = 1;
#ifdef _OPENMP
  nt = std::max(1, std::min(ncores, omp_get_max_threads()));
#endif
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
  for (int j = 0; j < p; ++j) {
    const double* xj = xp + size_t(j) * n;
    double s = 0.0;
    if (has_w) {
      for (int i = 0; i < n; ++i) s += wp[i] * xj[i] * xj[i];
    } else {
      for (int i = 0; i < n; ++i) s += xj[i] * xj[i];
    }
    op[j] = s;
  }
  return out;
}

// Fast OpenMP combined column Fisher norm + top-k index extraction for dense X.
// Returns top_k 1-based group indices (avoiding O(p log p) R sorting on p = 1,000,000!)
// and optionally computes column weighted sums of squares on the first pass in ONE memory sweep.
// [[Rcpp::export]]
List screen_dense_topk_cpp(const NumericMatrix& X,
                           const NumericMatrix& R_work,
                           const NumericMatrix& W_work,
                           const IntegerVector& group_id,
                           int G,
                           bool nonnegative,
                           const NumericVector& col_h,
                           const IntegerVector& exclude_groups,
                           int top_k,
                           int ncores) {
  const int n = X.nrow();
  const int p = X.ncol();
  const int m = R_work.ncol();
  const bool common_w = (W_work.ncol() == 1);
  const bool have_h = (col_h.size() == p);
  const double* xp = REAL(X);
  const double* rp = REAL(R_work);
  const double* wp = REAL(W_work);
  const int* gp = INTEGER(group_id);

  int nt = 1;
#ifdef _OPENMP
  nt = std::max(1, std::min(ncores, omp_get_max_threads()));
#endif

  NumericVector out_h;
  const double* hp = nullptr;
  double* h_write = nullptr;
  if (have_h) {
    hp = REAL(col_h);
  } else if (common_w) {
    out_h = NumericVector(p);
    h_write = REAL(out_h);
  }

  std::vector<double> col_score(p, 0.0);
  if (m == 1) {
    const double* r0 = rp;
    const double* w0 = wp;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
    for (int j = 0; j < p; ++j) {
      if (gp[j] <= 0) { if (h_write) h_write[j] = 0.0; continue; }
      const double* xj = xp + size_t(j) * n;
      double g = 0.0;
      double h = 0.0;
      if (have_h) {
        for (int i = 0; i < n; ++i) g += xj[i] * r0[i];
        h = hp[j];
      } else {
        for (int i = 0; i < n; ++i) {
          double v = xj[i];
          g += v * r0[i];
          h += v * v * w0[i];
        }
        if (h_write) h_write[j] = h;
      }
      if (h > 1e-18 && (!nonnegative || g > 0.0)) col_score[j] = (g * g) / h;
    }
  } else {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
    for (int j = 0; j < p; ++j) {
      if (gp[j] <= 0) { if (h_write) h_write[j] = 0.0; continue; }
      const double* xj = xp + size_t(j) * n;
      double h_common = 0.0;
      if (common_w) {
        if (have_h) {
          h_common = hp[j];
        } else {
          for (int i = 0; i < n; ++i) { double v = xj[i]; h_common += v * v * wp[i]; }
          if (h_write) h_write[j] = h_common;
        }
        if (h_common <= 1e-18) continue;
      }
      double tot = 0.0;
      for (int c = 0; c < m; ++c) {
        const double* rc = rp + size_t(c) * n;
        double g = 0.0, h = h_common;
        if (common_w) {
          for (int i = 0; i < n; ++i) g += xj[i] * rc[i];
        } else {
          const double* wc = wp + size_t(c) * n;
          h = 0.0;
          for (int i = 0; i < n; ++i) { double v = xj[i]; g += v * rc[i]; h += v * v * wc[i]; }
        }
        if (h > 1e-18 && (!nonnegative || g > 0.0)) tot += (g * g) / h;
      }
      col_score[j] = tot;
    }
  }

  std::vector<double> g_score(G, 0.0);
  for (int j = 0; j < p; ++j) {
    int g = gp[j];
    if (g >= 1 && g <= G) g_score[g - 1] += col_score[j];
  }
  for (int g : exclude_groups) {
    if (g >= 1 && g <= G) g_score[g - 1] = -1.0;
  }

  // O(G) partial selection of top_k indices via nth_element (0.002s for G = 1,000,000!)
  std::vector<int> idx(G);
  std::iota(idx.begin(), idx.end(), 0);
  int k = std::max(0, std::min(top_k, G));
  if (k > 0 && k < G) {
    std::nth_element(idx.begin(), idx.begin() + k, idx.end(),
                     [&](int a, int b) { return g_score[a] > g_score[b]; });
    std::sort(idx.begin(), idx.begin() + k,
              [&](int a, int b) { return g_score[a] > g_score[b]; });
  } else if (k == G) {
    std::sort(idx.begin(), idx.end(),
              [&](int a, int b) { return g_score[a] > g_score[b]; });
  }
  std::vector<int> top_idx;
  std::vector<double> top_sc;
  top_idx.reserve(k);
  top_sc.reserve(k);
  for (int t = 0; t < k; ++t) {
    if (g_score[idx[t]] > 0.0) {
      top_idx.push_back(idx[t] + 1);
      top_sc.push_back(g_score[idx[t]]);
    }
  }
  return List::create(
    Named("top_groups") = wrap(top_idx),
    Named("top_scores") = wrap(top_sc),
    Named("col_h") = out_h
  );
}

// Fast OpenMP Rao/Fisher score screening for sparse CSC (dgCMatrix) designs.
// [[Rcpp::export]]
NumericMatrix screen_sparse_cpp(const IntegerVector& p_ptr,
                                const IntegerVector& i_idx,
                                const NumericVector& x_val,
                                int n,
                                const NumericMatrix& R_work,
                                const NumericMatrix& W_work,
                                const IntegerVector& group_id,
                                int G,
                                bool nonnegative,
                                bool grouped,
                                int ncores) {
  const int p = p_ptr.size() - 1;
  const int m = R_work.ncol();
  const bool common_w = (W_work.ncol() == 1);
  const int* pp = INTEGER(p_ptr);
  const int* ii = INTEGER(i_idx);
  const double* xx = REAL(x_val);
  const double* rp = REAL(R_work);
  const double* wp = REAL(W_work);
  const int* gp = INTEGER(group_id);

  int nt = 1;
#ifdef _OPENMP
  nt = std::max(1, std::min(ncores, omp_get_max_threads()));
#endif

  if (grouped) {
    std::vector<double> col_score(p, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
    for (int j = 0; j < p; ++j) {
      if (gp[j] <= 0) continue;
      int start = pp[j], end = pp[j + 1];
      if (start == end) continue;
      double h_common = 0.0;
      if (common_w) {
        for (int k = start; k < end; ++k) {
          double v = xx[k];
          h_common += v * v * wp[ii[k]];
        }
        if (h_common <= 1e-18) continue;
      }
      double tot = 0.0;
      for (int c = 0; c < m; ++c) {
        const double* rc = rp + size_t(c) * n;
        double g = 0.0;
        double h = h_common;
        if (common_w) {
          for (int k = start; k < end; ++k) g += xx[k] * rc[ii[k]];
        } else {
          const double* wc = wp + size_t(c) * n;
          h = 0.0;
          for (int k = start; k < end; ++k) {
            double v = xx[k];
            int row = ii[k];
            g += v * rc[row];
            h += v * v * wc[row];
          }
        }
        if (h > 1e-18 && (!nonnegative || g > 0.0)) {
          tot += (g * g) / h;
        }
      }
      col_score[j] = tot;
    }
    NumericMatrix out(G, 1);
    double* op = REAL(out);
    std::fill(op, op + G, 0.0);
    for (int j = 0; j < p; ++j) {
      int g = gp[j];
      if (g >= 1 && g <= G) op[g - 1] += col_score[j];
    }
    return out;
  } else {
    NumericMatrix out(G, m);
    double* op = REAL(out);
    std::fill(op, op + size_t(G) * m, 0.0);
    std::vector<double> col_sc(size_t(p) * m, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
    for (int j = 0; j < p; ++j) {
      if (gp[j] <= 0) continue;
      int start = pp[j], end = pp[j + 1];
      if (start == end) continue;
      double h_common = 0.0;
      if (common_w) {
        for (int k = start; k < end; ++k) {
          double v = xx[k];
          h_common += v * v * wp[ii[k]];
        }
      }
      for (int c = 0; c < m; ++c) {
        const double* rc = rp + size_t(c) * n;
        double g = 0.0;
        double h = h_common;
        if (common_w) {
          for (int k = start; k < end; ++k) g += xx[k] * rc[ii[k]];
        } else {
          const double* wc = wp + size_t(c) * n;
          h = 0.0;
          for (int k = start; k < end; ++k) {
            double v = xx[k];
            int row = ii[k];
            g += v * rc[row];
            h += v * v * wc[row];
          }
        }
        if (h > 1e-18 && (!nonnegative || g > 0.0)) {
          col_sc[size_t(c) * p + j] = (g * g) / h;
        }
      }
    }
    for (int c = 0; c < m; ++c) {
      double* oc = op + size_t(c) * G;
      const double* sc = col_sc.data() + size_t(c) * p;
      for (int j = 0; j < p; ++j) {
        int g = gp[j];
        if (g >= 1 && g <= G) oc[g - 1] += sc[j];
      }
    }
    return out;
  }
}
