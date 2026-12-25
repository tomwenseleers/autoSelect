#ifndef AUTOSELECT_FAMILIES_H
#define AUTOSELECT_FAMILIES_H

#include <cmath>
#include <algorithm>
#include <vector>

namespace asel {

// Family IDs:
// 0 = gaussian, 1 = poisson/quasipoisson, 2 = binomial/quasibinomial,
// 3 = Gamma, 4 = inverse.gaussian, 5 = NB2, 6 = multinomial, 7 = cox
// Link IDs:
// 0 = identity, 1 = log, 2 = logit, 3 = probit, 4 = cloglog,
// 5 = sqrt, 6 = inverse, 7 = 1/mu^2, 8 = softmax

inline double clamp_eta(double eta, int fid, int lid) {
  if (!std::isfinite(eta)) eta = 0.0;
  switch (lid) {
    case 0: // identity
      if (fid == 1 || fid == 3 || fid == 4 || fid == 5) {
        return std::max(1e-10, std::min(1e12, eta));
      }
      if (fid == 2) {
        return std::max(1e-8, std::min(1.0 - 1e-8, eta));
      }
      return std::max(-1e12, std::min(1e12, eta));
    case 1: // log
      if (fid == 2) return std::max(-30.0, std::min(-1e-8, eta));
      return std::max(-25.0, std::min(25.0, eta));
    case 2: // logit
      return std::max(-16.0, std::min(16.0, eta));
    case 3: // probit
      return std::max(-7.0, std::min(7.0, eta));
    case 4: // cloglog
      return std::max(-25.0, std::min(3.5, eta));
    case 5: // sqrt
      return std::max(1e-6, std::min(1e6, eta));
    case 6: // inverse
      return std::max(1e-8, std::min(1e8, eta));
    case 7: // 1/mu^2
      return std::max(1e-8, std::min(1e8, eta));
    case 8: // softmax
      return std::max(-30.0, std::min(30.0, eta));
    default:
      return eta;
  }
}

inline double norm_cdf(double x) {
  return 0.5 * std::erfc(-x * 0.7071067811865475244);
}

inline double norm_pdf(double x) {
  return 0.39894228040143267794 * std::exp(-0.5 * x * x);
}

inline double inv_link(double eta, int fid, int lid) {
  eta = clamp_eta(eta, fid, lid);
  switch (lid) {
    case 0: return eta;
    case 1: return std::exp(eta);
    case 2: {
      if (eta >= 0.0) {
        double e = std::exp(-eta);
        return 1.0 / (1.0 + e);
      } else {
        double e = std::exp(eta);
        return e / (1.0 + e);
      }
    }
    case 3: return std::max(1e-12, std::min(1.0 - 1e-12, norm_cdf(eta)));
    case 4: return std::max(1e-12, std::min(1.0 - 1e-12, -std::expm1(-std::exp(eta))));
    case 5: return eta * eta;
    case 6: return 1.0 / eta;
    case 7: return 1.0 / std::sqrt(eta);
    default: return eta;
  }
}

inline double dmu_deta(double eta, double mu, int fid, int lid) {
  eta = clamp_eta(eta, fid, lid);
  switch (lid) {
    case 0: return 1.0;
    case 1: return std::max(1e-12, mu);
    case 2: return std::max(1e-12, mu * (1.0 - mu));
    case 3: return std::max(1e-12, norm_pdf(eta));
    case 4: {
      double ee = std::exp(eta);
      return std::max(1e-12, ee * std::exp(-ee));
    }
    case 5: return std::max(1e-12, 2.0 * eta);
    case 6: return -1.0 / (eta * eta);
    case 7: return -0.5 / (eta * std::sqrt(eta));
    default: return 1.0;
  }
}

inline double variance_fn(double mu, int fid, double theta) {
  switch (fid) {
    case 0: return 1.0;
    case 1: return std::max(1e-12, mu);
    case 2: return std::max(1e-12, mu * (1.0 - mu));
    case 3: return std::max(1e-12, mu * mu);
    case 4: return std::max(1e-12, mu * mu * mu);
    case 5: return std::max(1e-12, mu + (mu * mu) / std::max(1e-10, theta));
    default: return 1.0;
  }
}

inline double unit_deviance(double y, double mu, int fid, double theta) {
  switch (fid) {
    case 0: {
      double r = y - mu;
      return r * r;
    }
    case 1: {
      double m = std::max(1e-12, mu);
      if (y <= 0.0) return 2.0 * m;
      return 2.0 * (y * std::log(y / m) - (y - m));
    }
    case 2: {
      double m = std::max(1e-12, std::min(1.0 - 1e-12, mu));
      double d = 0.0;
      if (y > 0.0) d += y * std::log(y / m);
      if (y < 1.0) d += (1.0 - y) * std::log((1.0 - y) / (1.0 - m));
      return 2.0 * d;
    }
    case 3: {
      double m = std::max(1e-12, mu);
      double yy = std::max(1e-12, y);
      return 2.0 * (-std::log(yy / m) + (yy - m) / m);
    }
    case 4: {
      double m = std::max(1e-12, mu);
      double yy = std::max(1e-12, y);
      double r = yy - m;
      return (r * r) / (m * m * yy);
    }
    case 5: {
      double m = std::max(1e-12, mu);
      double th = std::max(1e-10, theta);
      double d = 0.0;
      if (y > 0.0) d += y * std::log(y / m);
      d -= (y + th) * std::log((y + th) / (m + th));
      return 2.0 * d;
    }
    default: {
      double r = y - mu;
      return r * r;
    }
  }
}

// Exact Breslow partial deviance (-2 * partial_loglik), score, and diagonal Fisher info.
// Assumes rows are ordered in DESCENDING time (tied times contiguous).
inline double cox_breslow(const double* eta, const double* time_desc,
                          const double* status_desc, const double* wt_desc,
                          int n, std::vector<double>& grad,
                          std::vector<double>& hess_diag) {
  grad.assign(n, 0.0);
  hess_diag.assign(n, 0.0);
  std::vector<double> ex(n);
  double max_e = -1e30;
  for (int i = 0; i < n; ++i) {
    double e = std::max(-25.0, std::min(25.0, eta[i]));
    if (e > max_e) max_e = e;
  }
  for (int i = 0; i < n; ++i) {
    double e = std::max(-25.0, std::min(25.0, eta[i])) - max_e;
    ex[i] = wt_desc[i] * std::exp(e);
  }
  // Pass 1: risk set cumulative sums S0 (descending time)
  std::vector<double> S0(n, 0.0);
  double cum = 0.0;
  int i = 0;
  while (i < n) {
    int j = i;
    while (j < n && time_desc[j] == time_desc[i]) {
      cum += ex[j];
      ++j;
    }
    for (int k = i; k < j; ++k) S0[k] = std::max(1e-30, cum);
    i = j;
  }
  // Pass 2: partial log-likelihood (any order) and cumulative hazard H1, H2
  // Individual k is at risk for all events with time_m <= time_k.
  // Since time_desc is descending (largest time at 0, smallest at n-1),
  // we accumulate d_m / S0(t_m) BACKWARDS from n-1 down to 0!
  double pll = 0.0;
  double cum_h1 = 0.0;
  double cum_h2 = 0.0;
  int end = n - 1;
  while (end >= 0) {
    int start = end;
    double d_sum = 0.0;
    while (start >= 0 && time_desc[start] == time_desc[end]) {
      if (status_desc[start] > 0.5) {
        double wj = wt_desc[start];
        double ej = std::max(-25.0, std::min(25.0, eta[start])) - max_e;
        pll += wj * (ej - std::log(S0[end]));
        d_sum += wj;
      }
      --start;
    }
    if (d_sum > 0.0) {
      cum_h1 += d_sum / S0[end];
      cum_h2 += d_sum / (S0[end] * S0[end]);
    }
    for (int k = start + 1; k <= end; ++k) {
      double haz = ex[k] * cum_h1;
      grad[k] = (status_desc[k] > 0.5 ? wt_desc[k] : 0.0) - haz;
      double h = haz - ex[k] * ex[k] * cum_h2;
      hess_diag[k] = std::max(1e-10, h);
    }
    end = start;
  }
  return -2.0 * pll;
}

// Exact softmax multinomial deviance (-2 * loglik), gradient, and diagonal Fisher info.
// eta is n x K (column-major), Y is n x K (counts or 0/1 indicators), wt is n.
inline double multinom_eval(const double* eta, const double* Y, const double* wt,
                            int n, int K, std::vector<double>& probs,
                            std::vector<double>& grad,
                            std::vector<double>& hess_diag) {
  probs.resize(size_t(n) * K);
  grad.resize(size_t(n) * K);
  hess_diag.resize(size_t(n) * K);
  double nll2 = 0.0;
  for (int i = 0; i < n; ++i) {
    double mx = -1e30;
    double row_tot = 0.0;
    for (int k = 0; k < K; ++k) {
      double e = std::max(-30.0, std::min(30.0, eta[size_t(k) * n + i]));
      if (e > mx) mx = e;
      row_tot += Y[size_t(k) * n + i];
    }
    double denom = 0.0;
    for (int k = 0; k < K; ++k) {
      double e = std::max(-30.0, std::min(30.0, eta[size_t(k) * n + i])) - mx;
      double p = std::exp(e);
      probs[size_t(k) * n + i] = p;
      denom += p;
    }
    double wi = wt[i];
    double log_den = std::log(std::max(1e-30, denom));
    for (int k = 0; k < K; ++k) {
      size_t idx = size_t(k) * n + i;
      double p = probs[idx] / denom;
      probs[idx] = p;
      double yik = Y[idx];
      if (yik > 0.0) {
        double e = std::max(-30.0, std::min(30.0, eta[idx])) - mx;
        nll2 -= 2.0 * wi * yik * (e - log_den);
      }
      grad[idx] = wi * (yik - row_tot * p);
      hess_diag[idx] = std::max(1e-10, wi * row_tot * p * (1.0 - p));
    }
  }
  return nll2;
}

} // namespace asel

#endif // AUTOSELECT_FAMILIES_H
