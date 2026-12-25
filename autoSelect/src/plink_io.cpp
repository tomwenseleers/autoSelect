// Fast Zero-Dependency 2-Bit PLINK 1.9 (.bed) Binary Reader, Writer & Out-of-Core GWAS Screener
// Implements the official PLINK SNP-major 2-bit binary format (magic 0x6C 0x1B 0x01):
//   00 (0) -> 2 copies of A1 (minor allele homozygote)
//   01 (1) -> missing (NA)
//   10 (2) -> 1 copy of A1  (heterozygote)
//   11 (3) -> 0 copies of A1 (major allele homozygote -> sparse 0!)
// 100% bit-for-bit compatible with PLINK 1.9, ADMIXTURE, fastmixture, and Neural ADMIXTURE.

#include <Rcpp.h>
#include <fstream>
#include <vector>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <numeric>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

// [[Rcpp::export]]
List read_plink_bed_cpp(const std::string& bed_path, int n, int p,
                        bool as_sparse, int impute_mode) {
  // impute_mode: 0 = keep NA, 1 = per-SNP mean imputation (2*MAF), 2 = zero
  std::ifstream in(bed_path, std::ios::binary);
  if (!in) stop("Cannot open PLINK .bed file: " + bed_path);

  unsigned char magic[3];
  in.read(reinterpret_cast<char*>(magic), 3);
  if (in.gcount() != 3 || magic[0] != 0x6c || magic[1] != 0x1b) {
    stop("Invalid PLINK .bed magic bytes in: " + bed_path);
  }
  if (magic[2] != 0x01) {
    stop("Only SNP-major PLINK .bed files (mode byte 0x01) are supported.");
  }

  const size_t bytes_per_snp = (static_cast<size_t>(n) + 3u) / 4u;
  const size_t expected_bytes = bytes_per_snp * static_cast<size_t>(p);
  std::vector<unsigned char> buf(expected_bytes);
  in.read(reinterpret_cast<char*>(buf.data()), static_cast<std::streamsize>(expected_bytes));
  if (static_cast<size_t>(in.gcount()) != expected_bytes) {
    stop("Truncated PLINK .bed file: byte count does not match n x p from .fam/.bim.");
  }

  static const int8_t dec[4] = {2, -1, 1, 0};

  if (!as_sparse) {
    NumericMatrix Y(n, p);
    double* yd = REAL(Y);
    size_t n_miss = 0;
    for (int j = 0; j < p; ++j) {
      const unsigned char* row = buf.data() + static_cast<size_t>(j) * bytes_per_snp;
      double* col = yd + static_cast<size_t>(j) * n;
      int i = 0;
      double sum_g = 0.0;
      int n_obs = 0;
      int miss_j = 0;
      for (size_t b = 0; b < bytes_per_snp; ++b) {
        unsigned char byte = row[b];
        for (int shift = 0; shift < 8 && i < n; shift += 2, ++i) {
          int8_t g = dec[(byte >> shift) & 0x03];
          if (g < 0) {
            col[i] = NA_REAL;
            ++miss_j;
          } else {
            col[i] = static_cast<double>(g);
            sum_g += static_cast<double>(g);
            ++n_obs;
          }
        }
      }
      n_miss += static_cast<size_t>(miss_j);
      if (miss_j > 0 && impute_mode > 0) {
        double fill = (impute_mode == 1 && n_obs > 0) ? (sum_g / static_cast<double>(n_obs)) : 0.0;
        for (int r = 0; r < n; ++r) {
          if (!std::isfinite(col[r])) col[r] = fill;
        }
      }
    }
    return List::create(Named("dense") = Y, Named("n_missing") = static_cast<double>(n_miss));
  }

  // Sparse CSC (dgCMatrix slots: p, i, x)
  IntegerVector csc_p(p + 1);
  std::vector<double> col_mean(p, 0.0);
  size_t nnz = 0;
  size_t n_miss = 0;
  for (int j = 0; j < p; ++j) {
    const unsigned char* row = buf.data() + static_cast<size_t>(j) * bytes_per_snp;
    int i = 0;
    double sum_g = 0.0;
    int n_obs = 0;
    for (size_t b = 0; b < bytes_per_snp; ++b) {
      unsigned char byte = row[b];
      for (int shift = 0; shift < 8 && i < n; shift += 2, ++i) {
        int8_t g = dec[(byte >> shift) & 0x03];
        if (g < 0) {
          ++n_miss;
          if (impute_mode != 2) ++nnz;
        } else {
          sum_g += static_cast<double>(g);
          ++n_obs;
          if (g != 0) ++nnz;
        }
      }
    }
    col_mean[j] = (n_obs > 0) ? (sum_g / static_cast<double>(n_obs)) : 0.0;
    csc_p[j + 1] = static_cast<int>(nnz);
  }

  IntegerVector csc_i(static_cast<R_xlen_t>(nnz));
  NumericVector csc_x(static_cast<R_xlen_t>(nnz));
  size_t pos = 0;
  for (int j = 0; j < p; ++j) {
    const unsigned char* row = buf.data() + static_cast<size_t>(j) * bytes_per_snp;
    int i = 0;
    for (size_t b = 0; b < bytes_per_snp; ++b) {
      unsigned char byte = row[b];
      for (int shift = 0; shift < 8 && i < n; shift += 2, ++i) {
        int8_t g = dec[(byte >> shift) & 0x03];
        if (g < 0) {
          if (impute_mode == 0) {
            csc_i[pos] = i;
            csc_x[pos] = NA_REAL;
            ++pos;
          } else if (impute_mode == 1) {
            csc_i[pos] = i;
            csc_x[pos] = col_mean[j];
            ++pos;
          }
        } else if (g != 0) {
          csc_i[pos] = i;
          csc_x[pos] = static_cast<double>(g);
          ++pos;
        }
      }
    }
  }
  return List::create(Named("p") = csc_p, Named("i") = csc_i, Named("x") = csc_x,
                      Named("n_missing") = static_cast<double>(n_miss));
}

// [[Rcpp::export]]
void write_plink_bed_cpp(const std::string& bed_path,
                         SEXP Y_dense_or_null,
                         const IntegerVector& sp_p,
                         const IntegerVector& sp_i,
                         const NumericVector& sp_x,
                         int n, int p) {
  std::ofstream out(bed_path, std::ios::binary);
  if (!out) stop("Cannot open output PLINK .bed file for writing: " + bed_path);

  const unsigned char magic[3] = {0x6c, 0x1b, 0x01};
  out.write(reinterpret_cast<const char*>(magic), 3);

  const size_t bytes_per_snp = (static_cast<size_t>(n) + 3u) / 4u;
  std::vector<unsigned char> row_buf(bytes_per_snp);
  std::vector<unsigned char> col_code(n);

  auto encode_val = [](double v) -> unsigned char {
    if (!std::isfinite(v)) return 1u;
    int g = static_cast<int>(std::lround(v));
    if (g <= 0) return 3u;
    if (g == 1) return 2u;
    return 0u;
  };

  if (Rf_isNull(Y_dense_or_null)) {
    for (int j = 0; j < p; ++j) {
      std::fill(col_code.begin(), col_code.end(), 3u);
      for (int idx = sp_p[j]; idx < sp_p[j + 1]; ++idx) {
        int r = sp_i[idx];
        if (r >= 0 && r < n) col_code[r] = encode_val(sp_x[idx]);
      }
      std::fill(row_buf.begin(), row_buf.end(), 0u);
      for (int i = 0; i < n; ++i) {
        row_buf[static_cast<size_t>(i) >> 2] |= static_cast<unsigned char>(col_code[i] << ((i & 3) * 2));
      }
      out.write(reinterpret_cast<const char*>(row_buf.data()), static_cast<std::streamsize>(bytes_per_snp));
    }
  } else {
    NumericMatrix Ym(Y_dense_or_null);
    const double* yd = REAL(Ym);
    for (int j = 0; j < p; ++j) {
      const double* col = yd + static_cast<size_t>(j) * n;
      std::fill(row_buf.begin(), row_buf.end(), 0u);
      for (int i = 0; i < n; ++i) {
        unsigned char code = encode_val(col[i]);
        row_buf[static_cast<size_t>(i) >> 2] |= static_cast<unsigned char>(code << ((i & 3) * 2));
      }
      out.write(reinterpret_cast<const char*>(row_buf.data()), static_cast<std::streamsize>(bytes_per_snp));
    }
  }
  out.close();
}

// Zero-expansion out-of-core OpenMP 2-bit PLINK .bed Fisher-score ISIS screener.
// Streams SNPs in fixed-RAM chunks directly from packed 2-bit bytes without expanding
// to double, computing exact intercept-orthogonalised mean-imputed Fisher scores.
// [[Rcpp::export]]
List screen_plink_topk_cpp(const std::string& bed_path,
                           int n_bed, int p,
                           const NumericVector& R_work,
                           const NumericVector& W_work,
                           const IntegerVector& row_map,
                           const IntegerVector& exclude_snps,
                           bool nonnegative,
                           int top_k,
                           int ncores) {
  std::ifstream in(bed_path, std::ios::binary);
  if (!in) stop("Cannot open PLINK .bed file: " + bed_path);

  unsigned char magic[3];
  in.read(reinterpret_cast<char*>(magic), 3);
  if (in.gcount() != 3 || magic[0] != 0x6c || magic[1] != 0x1b || magic[2] != 0x01) {
    stop("Invalid or non-SNP-major PLINK .bed file: " + bed_path);
  }

  const int n_obs = R_work.size();
  const double* rp = REAL(R_work);
  const double* wp = REAL(W_work);
  const int* rmap = INTEGER(row_map); // length n_bed: -1 if excluded, else 0..n_obs-1

  bool identity_map = (n_bed == n_obs);
  if (identity_map) {
    for (int i = 0; i < n_bed; ++i) {
      if (rmap[i] != i) { identity_map = false; break; }
    }
  }

  // Build aligned r_bed and w_bed of length n_bed (0 for excluded individuals)
  std::vector<double> r_bed(n_bed, 0.0);
  std::vector<double> w_bed(n_bed, 0.0);
  std::vector<uint8_t> keep_bed(n_bed, 0u);
  double tot_r = 0.0, tot_w = 0.0;
  int n_keep = 0;
  for (int i = 0; i < n_bed; ++i) {
    int idx = rmap[i];
    if (idx >= 0 && idx < n_obs) {
      r_bed[i] = rp[idx];
      w_bed[i] = wp[idx];
      keep_bed[i] = 1u;
      tot_r += rp[idx];
      tot_w += wp[idx];
      ++n_keep;
    }
  }

  std::vector<uint8_t> excl(p, 0u);
  for (int k = 0; k < exclude_snps.size(); ++k) {
    int j = exclude_snps[k] - 1;
    if (j >= 0 && j < p) excl[j] = 1u;
  }

  const size_t bytes_per_snp = (static_cast<size_t>(n_bed) + 3u) / 4u;
  const int chunk_snps = std::max(1024, std::min(p, static_cast<int>((16u * 1024u * 1024u) / std::max<size_t>(1u, bytes_per_snp))));
  std::vector<unsigned char> chunk_buf(static_cast<size_t>(chunk_snps) * bytes_per_snp);
  std::vector<double> scores(p, 0.0);

  int nt = 1;
#ifdef _OPENMP
  nt = std::max(1, std::min(ncores, omp_get_max_threads()));
#endif

  for (int j0 = 0; j0 < p; j0 += chunk_snps) {
    const int n_chunk = std::min(chunk_snps, p - j0);
    const size_t n_bytes = static_cast<size_t>(n_chunk) * bytes_per_snp;
    in.read(reinterpret_cast<char*>(chunk_buf.data()), static_cast<std::streamsize>(n_bytes));
    if (static_cast<size_t>(in.gcount()) != n_bytes) {
      stop("Truncated PLINK .bed file during streaming GWAS screen.");
    }

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
    for (int cj = 0; cj < n_chunk; ++cj) {
      const int j = j0 + cj;
      if (excl[j]) continue;
      const unsigned char* row = chunk_buf.data() + static_cast<size_t>(cj) * bytes_per_snp;

      int n_miss = 0;
      double sum_g = 0.0;
      double sum_gr = 0.0;
      double sum_wg = 0.0;
      double sum_wg2 = 0.0;
      double sum_miss_r = 0.0;
      double sum_miss_w = 0.0;

      int i = 0;
      if (identity_map) {
        for (size_t b = 0; b < bytes_per_snp; ++b) {
          unsigned char byte = row[b];
          if (byte == 0xFFu && i + 4 <= n_bed) {
            i += 4;
            continue; // All 4 individuals are major-allele homozygotes (0)
          }
          for (int shift = 0; shift < 8 && i < n_bed; shift += 2, ++i) {
            unsigned char code = (byte >> shift) & 0x03u;
            if (code == 3u) continue; // g = 0
            if (code == 2u) {         // g = 1
              sum_g += 1.0;
              sum_gr += r_bed[i];
              sum_wg += w_bed[i];
              sum_wg2 += w_bed[i];
            } else if (code == 0u) {  // g = 2
              sum_g += 2.0;
              sum_gr += 2.0 * r_bed[i];
              sum_wg += 2.0 * w_bed[i];
              sum_wg2 += 4.0 * w_bed[i];
            } else {                  // code == 1 -> missing
              ++n_miss;
              sum_miss_r += r_bed[i];
              sum_miss_w += w_bed[i];
            }
          }
        }
      } else {
        for (size_t b = 0; b < bytes_per_snp; ++b) {
          unsigned char byte = row[b];
          if (byte == 0xFFu && i + 4 <= n_bed) {
            i += 4;
            continue;
          }
          for (int shift = 0; shift < 8 && i < n_bed; shift += 2, ++i) {
            if (!keep_bed[i]) continue;
            unsigned char code = (byte >> shift) & 0x03u;
            if (code == 3u) continue;
            if (code == 2u) {
              sum_g += 1.0;
              sum_gr += r_bed[i];
              sum_wg += w_bed[i];
              sum_wg2 += w_bed[i];
            } else if (code == 0u) {
              sum_g += 2.0;
              sum_gr += 2.0 * r_bed[i];
              sum_wg += 2.0 * w_bed[i];
              sum_wg2 += 4.0 * w_bed[i];
            } else {
              ++n_miss;
              sum_miss_r += r_bed[i];
              sum_miss_w += w_bed[i];
            }
          }
        }
      }

      const int n_valid = n_keep - n_miss;
      if (n_valid <= 1 || sum_g <= 0.0 || sum_g >= 2.0 * n_valid) continue;
      const double mean_g = sum_g / static_cast<double>(n_valid);
      const double sum_obs_r = tot_r - sum_miss_r;
      const double sum_obs_w = tot_w - sum_miss_w;
      const double num = sum_gr - mean_g * sum_obs_r;
      const double den = sum_wg2 - 2.0 * mean_g * sum_wg + mean_g * mean_g * sum_obs_w;
      if (den > 1e-12 && (!nonnegative || num > 0.0)) {
        scores[j] = (num * num) / den;
      }
    }
  }

  std::vector<int> idx;
  idx.reserve(p);
  for (int j = 0; j < p; ++j) {
    if (!excl[j] && scores[j] > 0.0) idx.push_back(j);
  }
  const int k_keep = std::min(top_k, static_cast<int>(idx.size()));
  if (k_keep > 0 && k_keep < static_cast<int>(idx.size())) {
    std::partial_sort(idx.begin(), idx.begin() + k_keep, idx.end(),
                      [&](int a, int b) { return scores[a] > scores[b]; });
  } else if (k_keep > 1) {
    std::sort(idx.begin(), idx.end(),
              [&](int a, int b) { return scores[a] > scores[b]; });
  }

  IntegerVector top_snps(k_keep);
  NumericVector top_sc(k_keep);
  for (int k = 0; k < k_keep; ++k) {
    top_snps[k] = idx[k] + 1;
    top_sc[k] = scores[idx[k]];
  }
  return List::create(Named("top_snps") = top_snps, Named("top_scores") = top_sc);
}

// Fast random-access extraction of a selected subset of SNP columns directly from a 2-bit .bed file,
// with per-SNP mean imputation for missing calls (only decodes the ~100-200 pooled SNPs!).
// [[Rcpp::export]]
NumericMatrix extract_plink_cols_cpp(const std::string& bed_path,
                                     int n_bed, int p,
                                     const IntegerVector& cols_1based,
                                     const IntegerVector& keep_rows_0based,
                                     bool impute_mean) {
  std::ifstream in(bed_path, std::ios::binary);
  if (!in) stop("Cannot open PLINK .bed file: " + bed_path);

  unsigned char magic[3];
  in.read(reinterpret_cast<char*>(magic), 3);
  if (in.gcount() != 3 || magic[0] != 0x6c || magic[1] != 0x1b || magic[2] != 0x01) {
    stop("Invalid or non-SNP-major PLINK .bed file: " + bed_path);
  }

  const int n_out = keep_rows_0based.size();
  const int k = cols_1based.size();
  NumericMatrix X_out(n_out, k);
  if (k == 0 || n_out == 0) return X_out;

  const size_t bytes_per_snp = (static_cast<size_t>(n_bed) + 3u) / 4u;
  std::vector<unsigned char> row_buf(bytes_per_snp);
  static const int8_t dec[4] = {2, -1, 1, 0};
  const int* krows = INTEGER(keep_rows_0based);
  double* xd = REAL(X_out);

  for (int c = 0; c < k; ++c) {
    int j = cols_1based[c] - 1;
    if (j < 0 || j >= p) stop("SNP column index out of range in extract_plink_cols_cpp.");
    std::streamoff offset = 3 + static_cast<std::streamoff>(j) * static_cast<std::streamoff>(bytes_per_snp);
    in.seekg(offset, std::ios::beg);
    in.read(reinterpret_cast<char*>(row_buf.data()), static_cast<std::streamsize>(bytes_per_snp));
    if (static_cast<size_t>(in.gcount()) != bytes_per_snp) {
      stop("Truncated PLINK .bed file in extract_plink_cols_cpp.");
    }

    double* col = xd + static_cast<size_t>(c) * n_out;
    double sum_g = 0.0;
    int n_obs = 0;
    int n_miss = 0;
    for (int r = 0; r < n_out; ++r) {
      int i = krows[r];
      unsigned char byte = row_buf[static_cast<size_t>(i) >> 2];
      int8_t g = dec[(byte >> ((i & 3) * 2)) & 0x03];
      if (g < 0) {
        col[r] = NA_REAL;
        ++n_miss;
      } else {
        col[r] = static_cast<double>(g);
        sum_g += static_cast<double>(g);
        ++n_obs;
      }
    }
    if (impute_mean && n_miss > 0) {
      double fill = (n_obs > 0) ? (sum_g / static_cast<double>(n_obs)) : 0.0;
      for (int r = 0; r < n_out; ++r) {
        if (!std::isfinite(col[r])) col[r] = fill;
      }
    }
  }
  return X_out;
}
