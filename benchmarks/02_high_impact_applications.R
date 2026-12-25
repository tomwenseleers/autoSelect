# High-Impact Multi-Disciplinary Applications & Calibration Benchmarks for autoSelect:
#   1. Predictive GWAS (n=600 x p=25,000 LD-block diploid SNPs: quantitative & binary traits)
#   2. Single-Cell RNA-seq Bulk Cell-Type Deconvolution (500 markers x 12 cell types x 40 bulk samples)
#   3. Real Cancer Genomics: TCGA breast subtypes & miRNA->mRNA (mixOmics::breast.TCGA),
#      SRBCT 4-class paediatric tumours (63 x 2,308), and high-dim Cox survival (n=400, p=2,000)
#   4. Real Ecology & Evolutionary Biology: vegan::mite multichannel NB2 (spatial always terms),
#      ape::carnivora Phylogenetic GLS (Pagel's lambda REML + exact selective inference),
#      and Clustered/Phylogenetic GEE with sandwich Wald inference
#   5. Rigorous Calibration & Selective Inference (200-rep FWER/FDR, exact selective ray, fission)

suppressPackageStartupMessages({
  library(autoSelect)
  library(Matrix)
})

res_dir <- "c:/Users/bherr/Documents/Github/autoSelect/benchmarks/results"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

f1_score <- function(sel, truth) {
  tp <- length(intersect(sel, truth))
  fp <- length(setdiff(sel, truth))
  fn <- length(setdiff(truth, sel))
  if (tp == 0L) return(c(TP = 0, FP = fp, FN = fn, F1 = 0))
  prec <- tp / (tp + fp); rec <- tp / (tp + fn)
  c(TP = tp, FP = fp, FN = fn, F1 = 2 * prec * rec / (prec + rec))
}

cat("=================================================================\n")
cat("APP 1: PREDICTIVE GWAS (n=600 x p=25,000 LD-BLOCK DIPLOID SNPs)\n")
cat("=================================================================\n")
set.seed(1001L)
n_tr <- 600L; n_te <- 300L; n_tot <- n_tr + n_te
n_blocks <- 5000L; blk_sz <- 5L; p_snp <- n_blocks * blk_sz # 25,000 SNPs in 5,000 LD blocks
# Simulate correlated diploid genotypes G in {0, 1, 2} with within-block LD r ~ 0.7
G_mat <- matrix(0, n_tot, p_snp)
maf <- runif(n_blocks, 0.10, 0.45)
z_base <- matrix(rnorm(n_tot * n_blocks), n_tot, n_blocks)
for (k in seq_len(blk_sz)) {
  cols <- seq(k, p_snp, by = blk_sz)
  if (k == 1L) {
    Z <- z_base
  } else {
    Z <- 0.72 * z_base + sqrt(1 - 0.72^2) * matrix(rnorm(n_tot * n_blocks), n_tot, n_blocks)
  }
  th1 <- qnorm((1 - maf)^2)
  th2 <- qnorm(1 - maf^2)
  G_mat[, cols] <- (sweep(Z, 2L, th1, ">") + sweep(Z, 2L, th2, ">"))
}
colnames(G_mat) <- paste0("snp", seq_len(p_snp))
ld_blocks <- rep(paste0("LD", seq_len(n_blocks)), each = blk_sz)
# 12 causal SNPs in 12 distinct LD blocks
causal_blks <- sort(sample.int(n_blocks, 12L))
causal_snps <- (causal_blks - 1L) * blk_sz + 1L
b_gwas <- numeric(p_snp)
b_gwas[causal_snps] <- sample(c(-1, 1), 12L, replace = TRUE) * runif(12L, 0.55, 0.90)
eta_gwas <- as.numeric(G_mat[, causal_snps] %*% b_gwas[causal_snps])
eta_gwas <- eta_gwas - mean(eta_gwas)
# Quantitative trait (h^2 ~ 0.65) and Case-Control binary trait (moderate genetic liability)
sd_e <- sqrt(var(eta_gwas) * (1 - 0.65) / 0.65)
y_qt <- eta_gwas + rnorm(n_tot, sd = sd_e)
y_cc <- rbinom(n_tot, 1L, plogis(1.85 * eta_gwas / sd(eta_gwas)))

tr <- seq_len(n_tr); te <- (n_tr + 1L):n_tot
gwas_rows <- list()

# Quantitative GWAS: autoSelect (prediction & support) vs glmnet CV LASSO
for (crit in c("prediction", "support", "fdr")) {
  t0 <- proc.time()[3L]
  fg <- gselect(G_mat[tr, ], y_qt[tr], family = gaussian(), ic = crit,
                max_groups = 40L, screen_k = 150L, pair_swaps = FALSE, ncores = 8L)
  el <- proc.time()[3L] - t0
  pr <- predict(fg, G_mat[te, ], shrink = (crit == "prediction"))
  r2 <- 1 - sum((y_qt[te] - pr)^2) / sum((y_qt[te] - mean(y_qt[tr]))^2)
  # Evaluate LD-block recovery (standard in GWAS: hit causal LD block!)
  sel_blks <- unique(ld_blocks[fg$support])
  m_blk <- f1_score(sel_blks, paste0("LD", causal_blks))
  cat(sprintf("GWAS-QT autoSelect %-10s | %.2fs | R2=%.3f | LD-blocks: TP=%2d FP=%2d F1=%.3f (k=%d)\n",
              crit, el, r2, m_blk["TP"], m_blk["FP"], m_blk["F1"], length(fg$support)))
  gwas_rows[[paste0("qt_", crit)]] <- data.frame(
    trait = "Quantitative (h2=0.65)", method = paste0("autoSelect (", crit, ")"),
    seconds = round(el, 3), metric_name = "Test R2", metric = round(r2, 4),
    n_sel = length(fg$support), block_TP = m_blk["TP"], block_FP = m_blk["FP"],
    block_F1 = round(m_blk["F1"], 4), stringsAsFactors = FALSE
  )
}
# glmnet 5-fold CV LASSO on Quantitative GWAS
t0 <- proc.time()[3L]
cv_qt <- glmnet::cv.glmnet(G_mat[tr, ], y_qt[tr], nfolds = 5L)
el_gl <- proc.time()[3L] - t0
pr_gl <- as.numeric(predict(cv_qt, G_mat[te, ], s = "lambda.min"))
r2_gl <- 1 - sum((y_qt[te] - pr_gl)^2) / sum((y_qt[te] - mean(y_qt[tr]))^2)
sel_gl <- which(as.numeric(coef(cv_qt, s = "lambda.min"))[-1L] != 0)
m_gl <- f1_score(unique(ld_blocks[sel_gl]), paste0("LD", causal_blks))
cat(sprintf("GWAS-QT glmnet (5-fold CV)   | %.2fs | R2=%.3f | LD-blocks: TP=%2d FP=%2d F1=%.3f (k=%d)\n",
            el_gl, r2_gl, m_gl["TP"], m_gl["FP"], m_gl["F1"], length(sel_gl)))
gwas_rows[["qt_glmnet"]] <- data.frame(
  trait = "Quantitative (h2=0.65)", method = "glmnet LASSO (5-fold CV)",
  seconds = round(el_gl, 3), metric_name = "Test R2", metric = round(r2_gl, 4),
  n_sel = length(sel_gl), block_TP = m_gl["TP"], block_FP = m_gl["FP"],
  block_F1 = round(m_gl["F1"], 4), stringsAsFactors = FALSE
)

# Case-Control Binary GWAS: autoSelect Binomial vs glmnet CV Logistic
auc_fn <- function(y, p) {
  r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
for (crit in c("prediction", "support")) {
  t0 <- proc.time()[3L]
  fc <- gselect(G_mat[tr, ], y_cc[tr], family = binomial(), ic = crit,
                max_groups = 30L, screen_k = 120L, pair_swaps = FALSE, ncores = 8L)
  el <- proc.time()[3L] - t0
  pr <- predict(fc, G_mat[te, ], type = "response")
  auc <- auc_fn(y_cc[te], pr)
  m_blk <- f1_score(unique(ld_blocks[fc$support]), paste0("LD", causal_blks))
  cat(sprintf("GWAS-CC autoSelect %-10s | %.2fs | AUC=%.3f | LD-blocks: TP=%2d FP=%2d F1=%.3f (k=%d)\n",
              crit, el, auc, m_blk["TP"], m_blk["FP"], m_blk["F1"], length(fc$support)))
  gwas_rows[[paste0("cc_", crit)]] <- data.frame(
    trait = "Case-Control (Binary)", method = paste0("autoSelect (", crit, ")"),
    seconds = round(el, 3), metric_name = "Test AUC", metric = round(auc, 4),
    n_sel = length(fc$support), block_TP = m_blk["TP"], block_FP = m_blk["FP"],
    block_F1 = round(m_blk["F1"], 4), stringsAsFactors = FALSE
  )
}
t0 <- proc.time()[3L]
cv_cc <- glmnet::cv.glmnet(G_mat[tr, ], y_cc[tr], family = "binomial", nfolds = 5L)
el_gc <- proc.time()[3L] - t0
pr_gc <- as.numeric(predict(cv_cc, G_mat[te, ], s = "lambda.min", type = "response"))
auc_gc <- auc_fn(y_cc[te], pr_gc)
sel_gc <- which(as.numeric(coef(cv_cc, s = "lambda.min"))[-1L] != 0)
m_gc <- f1_score(unique(ld_blocks[sel_gc]), paste0("LD", causal_blks))
cat(sprintf("GWAS-CC glmnet (5-fold CV)   | %.2fs | AUC=%.3f | LD-blocks: TP=%2d FP=%2d F1=%.3f (k=%d)\n",
            el_gc, auc_gc, m_gc["TP"], m_gc["FP"], m_gc["F1"], length(sel_gc)))
gwas_rows[["cc_glmnet"]] <- data.frame(
  trait = "Case-Control (Binary)", method = "glmnet Logistic (5-fold CV)",
  seconds = round(el_gc, 3), metric_name = "Test AUC", metric = round(auc_gc, 4),
  n_sel = length(sel_gc), block_TP = m_gc["TP"], block_FP = m_gc["FP"],
  block_F1 = round(m_gc["F1"], 4), stringsAsFactors = FALSE
)
rm(G_mat); gc(FALSE)
write.csv(do.call(rbind, gwas_rows), file.path(res_dir, "gwas_benchmark.csv"), row.names = FALSE)

cat("\n=================================================================\n")
cat("APP 2: scRNA-seq BULK CELL-TYPE DECONVOLUTION (500 genes x 14 cell types)\n")
cat("=================================================================\n")
set.seed(2002L)
n_genes <- 500L; K_types <- 14L; n_bulk <- 40L
cell_names <- c("CD4_Naive","CD4_Mem","CD8_Naive","CD8_Eff","Treg","NK",
                "B_Naive","B_Mem","Plasma","Mono_CD14","Mono_CD16","cDC","Macrophage","Fibroblast")
# Construct realistic nonnegative scRNA-seq signature matrix (shared lineage modules + specific markers)
Sig <- matrix(rexp(n_genes * K_types, rate = 2.0), n_genes, K_types,
              dimnames = list(paste0("Gene", seq_len(n_genes)), cell_names))
# Add correlated lineage blocks (T-cells share genes 1..60, Myeloid share 61..120, B-lineage 121..170)
t_shared <- rgamma(60, 4, 0.4); Sig[1:60, 1:5] <- Sig[1:60, 1:5] + t_shared
m_shared <- rgamma(60, 4, 0.4); Sig[61:120, 10:13] <- Sig[61:120, 10:13] + m_shared
b_shared <- rgamma(50, 4, 0.4); Sig[121:170, 7:9] <- Sig[121:170, 7:9] + b_shared
# Specific marker genes per cell type (~20 markers each)
for (k in seq_len(K_types)) {
  mk <- 170L + ((k - 1L) * 22L + seq_len(22L))
  mk <- mk[mk <= n_genes]
  Sig[mk, k] <- Sig[mk, k] + rgamma(length(mk), 6, 0.25)
}
# Normalise each cell-type signature column to sum to 10,000 CPM
Sig <- sweep(Sig, 2L, colSums(Sig) / 10000, "/")
# True bulk tissue has ONLY 6 active cell types present across 40 heterogeneous samples (sparse!)
present_types <- c(1L, 4L, 6L, 7L, 10L, 14L) # 6 present, 8 absent!
W_true <- matrix(0, K_types, n_bulk, dimnames = list(cell_names, paste0("Sample", seq_len(n_bulk))))
for (s in seq_len(n_bulk)) {
  pr <- rgamma(length(present_types), shape = c(2.5, 1.8, 1.2, 2.0, 3.0, 1.5), rate = 1)
  W_true[present_types, s] <- (pr / sum(pr)) * runif(1, 0.5, 2.5) # ~5k-25k reads across 500 markers
}
mu_bulk <- Sig %*% W_true
Y_bulk_pois <- matrix(rpois(n_genes * n_bulk, as.numeric(mu_bulk)), n_genes, n_bulk,
                      dimnames = dimnames(mu_bulk))
# True proportions (columns sum to 1)
P_true <- sweep(W_true, 2L, colSums(W_true), "/")

sc_rows <- list()
# (A) autoSelect Nonnegative Poisson Identity Grouped (exact count likelihood, shared present cell types!)
t0 <- proc.time()[3L]
f_sc_p <- gselect(Sig, Y_bulk_pois, family = poisson("identity"), intercept = FALSE,
                  nonnegative = TRUE, grouped = TRUE, ic = "support", ncores = 4L)
el_p <- proc.time()[3L] - t0
W_hat_p <- as.matrix(coef(f_sc_p))
P_hat_p <- sweep(W_hat_p, 2L, pmax(1e-12, colSums(W_hat_p)), "/")
m_p <- f1_score(f_sc_p$support, present_types)
sc_rows[["pois_sup"]] <- data.frame(
  method = "autoSelect Nonneg. Poisson (grouped, support)",
  seconds = round(el_p, 3), TP = m_p["TP"], FP = m_p["FP"], F1 = round(m_p["F1"], 4),
  prop_r = round(cor(as.numeric(P_hat_p), as.numeric(P_true)), 4),
  prop_rmse = round(sqrt(mean((P_hat_p - P_true)^2)), 4), stringsAsFactors = FALSE
)
# (B) autoSelect Nonnegative Gaussian Grouped (log/raw scale comparison)
t0 <- proc.time()[3L]
f_sc_g <- gselect(Sig, Y_bulk_pois, family = gaussian(), intercept = FALSE,
                  nonnegative = TRUE, grouped = TRUE, ic = "support", ncores = 4L)
el_g <- proc.time()[3L] - t0
W_hat_g <- as.matrix(coef(f_sc_g))
P_hat_g <- sweep(W_hat_g, 2L, pmax(1e-12, colSums(W_hat_g)), "/")
m_g <- f1_score(f_sc_g$support, present_types)
sc_rows[["gaus_sup"]] <- data.frame(
  method = "autoSelect Nonneg. Gaussian (grouped, support)",
  seconds = round(el_g, 3), TP = m_g["TP"], FP = m_g["FP"], F1 = round(m_g["F1"], 4),
  prop_r = round(cor(as.numeric(P_hat_g), as.numeric(P_true)), 4),
  prop_rmse = round(sqrt(mean((P_hat_g - P_true)^2)), 4), stringsAsFactors = FALSE
)
# (C) Unpenalised NNLS baseline (CIBERSORT-style dense nonnegative least squares, per sample)
t0 <- proc.time()[3L]
W_nnls <- matrix(0, K_types, n_bulk)
for (s in seq_len(n_bulk)) {
  # Fit all K_types nonnegative without L0 selection via glmnet(lambda=0, lower.limits=0)
  gn <- glmnet::glmnet(Sig, Y_bulk_pois[, s], lambda = 0, intercept = FALSE, lower.limits = 0)
  W_nnls[, s] <- as.numeric(coef(gn))[-1L]
}
el_nn <- proc.time()[3L] - t0
P_nnls <- sweep(W_nnls, 2L, pmax(1e-12, colSums(W_nnls)), "/")
nn_sel <- which(rowMeans(P_nnls) > 0.005)
m_nn <- f1_score(nn_sel, present_types)
sc_rows[["nnls"]] <- data.frame(
  method = "Dense NNLS (unpenalised, per sample)",
  seconds = round(el_nn, 3), TP = m_nn["TP"], FP = m_nn["FP"], F1 = round(m_nn["F1"], 4),
  prop_r = round(cor(as.numeric(P_nnls), as.numeric(P_true)), 4),
  prop_rmse = round(sqrt(mean((P_nnls - P_true)^2)), 4), stringsAsFactors = FALSE
)
# (D) Exact Poisson Count-Thinning Confirmation on the bulk matrix!
t0 <- proc.time()[3L]
ct_sc <- confirm_thinning(Sig, Y_bulk_pois, train_frac = 0.5, family = poisson("identity"),
                          intercept = FALSE, nonnegative = TRUE, grouped = TRUE,
                          ic = "support", control = "FWER", ncores = 4L)
el_ct <- proc.time()[3L] - t0
m_ct <- f1_score(match(ct_sc$confirmed, cell_names), present_types)
sc_rows[["thinning"]] <- data.frame(
  method = "autoSelect Poisson Thinning (FWER 5%)",
  seconds = round(el_ct, 3), TP = m_ct["TP"], FP = m_ct["FP"], F1 = round(m_ct["F1"], 4),
  prop_r = NA_real_, prop_rmse = NA_real_, stringsAsFactors = FALSE
)
sc_df <- do.call(rbind, sc_rows)
print(sc_df)
write.csv(sc_df, file.path(res_dir, "scrna_deconv.csv"), row.names = FALSE)
# Save per-sample proportions for plotting Figure 2
prop_df <- data.frame(
  cell_type = rep(cell_names, times = n_bulk),
  sample = rep(colnames(W_true), each = K_types),
  is_present = rep(seq_len(K_types) %in% present_types, times = n_bulk),
  P_true = as.numeric(P_true),
  P_autoSelect = as.numeric(P_hat_p),
  P_nnls = as.numeric(P_nnls),
  stringsAsFactors = FALSE
)
write.csv(prop_df, file.path(res_dir, "scrna_proportions.csv"), row.names = FALSE)

cat("\n=================================================================\n")
cat("APP 3: CANCER BIOMARKERS (TCGA, SRBCT) & HIGH-DIM COX SURVIVAL\n")
cat("=================================================================\n")
cancer_rows <- list()

# 3A: Real TCGA breast cancer 3-subtype classification (150/70 x 200 mRNAs)
data(breast.TCGA, package = "mixOmics")
Xtr_tc <- scale(as.matrix(breast.TCGA$data.train$mrna))
Xte_tc <- scale(as.matrix(breast.TCGA$data.test$mrna),
                center = attr(Xtr_tc, "scaled:center"),
                scale  = attr(Xtr_tc, "scaled:scale"))
ytr_tc <- factor(breast.TCGA$data.train$subtype)
yte_tc <- factor(breast.TCGA$data.test$subtype, levels = levels(ytr_tc))

for (crit in c("prediction", "support")) {
  t0 <- proc.time()[3L]
  fm <- gselect(Xtr_tc, ytr_tc, family = select_multinom(), ic = crit,
                max_groups = 15L, screen_k = 60L, ncores = 4L)
  el <- proc.time()[3L] - t0
  pred_cls <- predict(fm, Xte_tc, type = "class")
  pred_pr  <- predict(fm, Xte_tc, type = "response")
  acc <- mean(pred_cls == as.character(yte_tc)) * 100
  ll  <- -mean(log(pmax(1e-12, pred_pr[cbind(seq_along(yte_tc), as.integer(yte_tc))])))
  cat(sprintf("TCGA Subtypes autoSelect %-10s | %.2fs | genes=%2d | Acc=%.1f%% | LogLoss=%.3f\n",
              crit, el, length(fm$support), acc, ll))
  cancer_rows[[paste0("tcga_", crit)]] <- data.frame(
    dataset = "TCGA Breast Subtypes (150/70 x 200)",
    method = paste0("autoSelect Multinomial CLR (", crit, ")"),
    seconds = round(el, 3), n_features = length(fm$support),
    primary_metric = sprintf("%.1f%% acc", acc), secondary_metric = sprintf("LL=%.3f", ll),
    stringsAsFactors = FALSE
  )
}
t0 <- proc.time()[3L]
cv_tc <- glmnet::cv.glmnet(Xtr_tc, ytr_tc, family = "multinomial", nfolds = 5L)
el_g <- proc.time()[3L] - t0
p_g <- predict(cv_tc, Xte_tc, s = "lambda.min", type = "response")[, , 1]
acc_g <- mean(colnames(p_g)[max.col(p_g)] == as.character(yte_tc)) * 100
ll_g  <- -mean(log(pmax(1e-12, p_g[cbind(seq_along(yte_tc), as.integer(yte_tc))])))
nz_g  <- length(unique(unlist(lapply(coef(cv_tc, s = "lambda.min"), function(v) which(as.numeric(v)[-1L] != 0)))))
cat(sprintf("TCGA Subtypes glmnet (5-fold CV)   | %.2fs | genes=%2d | Acc=%.1f%% | LogLoss=%.3f\n",
            el_g, nz_g, acc_g, ll_g))
cancer_rows[["tcga_glmnet"]] <- data.frame(
  dataset = "TCGA Breast Subtypes (150/70 x 200)",
  method = "glmnet Multinomial (5-fold CV)",
  seconds = round(el_g, 3), n_features = nz_g,
  primary_metric = sprintf("%.1f%% acc", acc_g), secondary_metric = sprintf("LL=%.3f", ll_g),
  stringsAsFactors = FALSE
)

# 3B: Real SRBCT 4-class paediatric tumours (63 x 2,308 genes, 5-fold CV)
data(srbct, package = "mixOmics")
X_sr <- scale(as.matrix(srbct$gene))
y_sr <- factor(srbct$class)
set.seed(3003L)
folds_sr <- integer(length(y_sr))
for (lv in levels(y_sr)) {
  idx <- which(y_sr == lv)
  folds_sr[idx] <- sample(rep(1:5, length.out = length(idx)))
}
acc_as <- acc_gl <- numeric(5L); k_as <- k_gl <- numeric(5L); t_as <- t_gl <- 0
for (f in 1:5) {
  tr_f <- which(folds_sr != f); te_f <- which(folds_sr == f)
  t0 <- proc.time()[3L]
  fsr <- gselect(X_sr[tr_f, ], y_sr[tr_f], family = select_multinom(), ic = "prediction",
                 max_groups = 10L, screen_k = 50L, pair_swaps = FALSE, ncores = 4L)
  t_as <- t_as + (proc.time()[3L] - t0)
  acc_as[f] <- mean(predict(fsr, X_sr[te_f, ], type = "class") == as.character(y_sr[te_f])) * 100
  k_as[f] <- length(fsr$support)

  t0 <- proc.time()[3L]
  gsr <- glmnet::cv.glmnet(X_sr[tr_f, ], y_sr[tr_f], family = "multinomial", nfolds = 5L)
  t_gl <- t_gl + (proc.time()[3L] - t0)
  pg <- predict(gsr, X_sr[te_f, ], s = "lambda.min", type = "response")[, , 1]
  acc_gl[f] <- mean(colnames(pg)[max.col(pg)] == as.character(y_sr[te_f])) * 100
  k_gl[f] <- length(unique(unlist(lapply(coef(gsr, s = "lambda.min"), function(v) which(as.numeric(v)[-1L] != 0)))))
}
cat(sprintf("SRBCT 5-fold CV autoSelect         | %.2fs | mean genes=%.1f | Acc=%.1f%%\n", t_as/5, mean(k_as), mean(acc_as)))
cat(sprintf("SRBCT 5-fold CV glmnet             | %.2fs | mean genes=%.1f | Acc=%.1f%%\n", t_gl/5, mean(k_gl), mean(acc_gl)))
cancer_rows[["srbct_as"]] <- data.frame(
  dataset = "SRBCT Paediatric Tumours (63 x 2,308, 5-fold)",
  method = "autoSelect Multinomial CLR (prediction)",
  seconds = round(t_as / 5, 3), n_features = round(mean(k_as), 1),
  primary_metric = sprintf("%.1f%% CV acc", mean(acc_as)), secondary_metric = "4 classes",
  stringsAsFactors = FALSE
)
cancer_rows[["srbct_gl"]] <- data.frame(
  dataset = "SRBCT Paediatric Tumours (63 x 2,308, 5-fold)",
  method = "glmnet Multinomial (5-fold CV)",
  seconds = round(t_gl / 5, 3), n_features = round(mean(k_gl), 1),
  primary_metric = sprintf("%.1f%% CV acc", mean(acc_gl)), secondary_metric = "4 classes",
  stringsAsFactors = FALSE
)

# 3C: High-dimensional Cox survival biomarker selection (n=400, p=2,000, s=6 true genes)
scox <- sim_select(n = 600L, p = 2000L, s = 6L, family = select_cox(), rho = 0.4, signal = 0.75, seed = 3004L)
tr_c <- 1:400; te_c <- 401:600
cindex_fn <- function(time, status, risk) {
  # Harrell's C-index
  conc <- 0; comp <- 0
  for (i in which(status == 1)) {
    j <- which(time > time[i])
    if (!length(j)) next
    comp <- comp + length(j)
    conc <- conc + sum(risk[i] > risk[j]) + 0.5 * sum(risk[i] == risk[j])
  }
  conc / max(1, comp)
}
for (crit in c("prediction", "support")) {
  t0 <- proc.time()[3L]
  fcox <- gselect(scox$X[tr_c, ], scox$y[tr_c, ], family = select_cox(), ic = crit,
                  max_groups = 20L, screen_k = 100L, pair_swaps = FALSE, ncores = 8L)
  el <- proc.time()[3L] - t0
  ci <- cindex_fn(scox$y[te_c, 1L], scox$y[te_c, 2L], predict(fcox, scox$X[te_c, ]))
  mc <- f1_score(fcox$selected, scox$active_groups)
  cat(sprintf("Cox 2000-gene autoSelect %-10s | %.2fs | C-idx=%.3f | TP=%d FP=%d F1=%.3f\n",
              crit, el, ci, mc["TP"], mc["FP"], mc["F1"]))
  cancer_rows[[paste0("cox_", crit)]] <- data.frame(
    dataset = "High-Dim Survival Cox (400/200 x 2,000)",
    method = paste0("autoSelect Cox PH (", crit, ")"),
    seconds = round(el, 3), n_features = length(fcox$support),
    primary_metric = sprintf("C-index=%.3f", ci),
    secondary_metric = sprintf("F1=%.3f (TP=%d, FP=%d)", mc["F1"], mc["TP"], mc["FP"]),
    stringsAsFactors = FALSE
  )
}
t0 <- proc.time()[3L]
cv_cox <- glmnet::cv.glmnet(scox$X[tr_c, ], survival::Surv(scox$y[tr_c, 1L], scox$y[tr_c, 2L]),
                            family = "cox", nfolds = 5L)
el_cg <- proc.time()[3L] - t0
ci_g <- cindex_fn(scox$y[te_c, 1L], scox$y[te_c, 2L],
                  as.numeric(predict(cv_cox, scox$X[te_c, ], s = "lambda.min", type = "response")))
sel_cg <- colnames(scox$X)[which(as.numeric(coef(cv_cox, s = "lambda.min")) != 0)]
mc_g <- f1_score(sel_cg, scox$active_groups)
cat(sprintf("Cox 2000-gene glmnet (5-fold CV)   | %.2fs | C-idx=%.3f | TP=%d FP=%d F1=%.3f (k=%d)\n",
            el_cg, ci_g, mc_g["TP"], mc_g["FP"], mc_g["F1"], length(sel_cg)))
cancer_rows[["cox_glmnet"]] <- data.frame(
  dataset = "High-Dim Survival Cox (400/200 x 2,000)",
  method = "glmnet Cox (5-fold CV)",
  seconds = round(el_cg, 3), n_features = length(sel_cg),
  primary_metric = sprintf("C-index=%.3f", ci_g),
  secondary_metric = sprintf("F1=%.3f (TP=%d, FP=%d)", mc_g["F1"], mc_g["TP"], mc_g["FP"]),
  stringsAsFactors = FALSE
)
write.csv(do.call(rbind, cancer_rows), file.path(res_dir, "cancer_survival.csv"), row.names = FALSE)

cat("\n=================================================================\n")
cat("APP 4: REAL ECOLOGY (vegan::mite) & PHYLOGENETIC GLS/GEE (ape::carnivora)\n")
cat("=================================================================\n")
eco_rows <- list()

# 4A: Real vegan::mite multichannel NB2 (35 species counts, spatial PCNM forced in always!)
data(mite, mite.env, mite.pcnm, package = "vegan")
Y_mite <- as.matrix(mite)
X_env <- model.matrix(~ SubsDens + WatrCont + Substrate + Shrub + Topo - 1, data = mite.env)
env_grp <- c("SubsDens", "WatrCont",
             rep("Substrate", sum(grepl("^Substrate", colnames(X_env)))),
             rep("Shrub", sum(grepl("^Shrub", colnames(X_env)))),
             rep("Topo", sum(grepl("^Topo", colnames(X_env)))))
W_sp <- as.matrix(mite.pcnm[, 1:4])
X_mite <- cbind(X_env, W_sp)
grp_mite <- c(env_grp, colnames(W_sp))

t0 <- proc.time()[3L]
f_mite_nb <- gselect(X_mite, Y_mite, family = select_nb(), group = grp_mite,
                     always = colnames(W_sp), grouped = TRUE, ic = "support", ncores = 4L)
el_mn <- proc.time()[3L] - t0
cat("vegan::mite NB2 (spatial PCNM always): selected =", paste(f_mite_nb$selected, collapse = ", "),
    sprintf("| %.2fs\n", el_mn))
eco_rows[["mite_nb"]] <- data.frame(
  dataset = "vegan::mite (70 cores x 35 species)",
  model = "Grouped NB2 + Spatial PCNM (always)",
  selected = paste(f_mite_nb$selected, collapse = ", "),
  extra = sprintf("median theta=%.2f", median(f_mite_nb$theta)),
  seconds = round(el_mn, 3), stringsAsFactors = FALSE
)

# 4B: Real ape::carnivora Phylogenetic GLS (Pagel's lambda REML) + Exact Selective Inference!
# Predict log(Gestation Length GL) across n = 91 complete carnivore species from body/brain mass & litter size
data(carnivora, package = "ape")
keep_cols <- c("SuperFamily", "Family", "Genus", "Species",
               "FW", "SW", "FB", "SB", "LS", "GL")
dc <- carnivora[complete.cases(carnivora[, keep_cols]), keep_cols]
for (cl in c("SuperFamily", "Family", "Genus", "Species")) dc[[cl]] <- droplevels(dc[[cl]])
tr_c <- ape::as.phylo(~ SuperFamily / Family / Genus / Species, data = dc)
tr_c <- ape::compute.brlen(tr_c, method = "Grafen")
ord_tip <- match(tr_c$tip.label, as.character(dc$Species))
dc <- dc[ord_tip, ]
X_carn <- cbind(
  log_FW = log(dc$FW), log_SW = log(dc$SW),
  log_FB = log(dc$FB), log_SB = log(dc$SB),
  log_LS = log(dc$LS)
)
y_carn <- log(dc$GL)

f_ols  <- gselect(X_carn, y_carn, exact = TRUE, ic = "support", keep_data = TRUE)
f_pgls <- gselect(X_carn, y_carn, phylo = tr_c, phylo_model = "lambda",
                  exact = TRUE, ic = "support", keep_data = TRUE)
sel_pgls <- selective_inference(f_pgls, target = "selected", control = "FWER")
sel_ols  <- selective_inference(f_ols,  target = "selected", control = "FWER")
cat("ape::carnivora (n=", nrow(dc), ", log GL) OLS selected :", paste(f_ols$selected, collapse = ", "), "\n")
cat(sprintf("ape::carnivora PGLS (lambda=%.3f) selected: %s\n",
            f_pgls$phylo_lambda, paste(f_pgls$selected, collapse = ", ")))
print(sel_pgls)

carn_coefs <- data.frame(
  trait = rownames(coef(f_ols))[-1L],
  OLS_coef = as.numeric(coef(f_ols))[-1L],
  PGLS_coef = as.numeric(coef(f_pgls))[-1L],
  OLS_sel_p = vapply(rownames(coef(f_ols))[-1L], function(nm) {
    idx <- match(nm, sel_ols$group); if (is.na(idx)) NA_real_ else sel_ols$p_value[idx]
  }, 0.0),
  PGLS_sel_p = vapply(rownames(coef(f_pgls))[-1L], function(nm) {
    idx <- match(nm, sel_pgls$group); if (is.na(idx)) NA_real_ else sel_pgls$p_value[idx]
  }, 0.0),
  phylo_lambda = round(f_pgls$phylo_lambda, 4),
  stringsAsFactors = FALSE
)
write.csv(carn_coefs, file.path(res_dir, "carnivora_coefs.csv"), row.names = FALSE)

eco_rows[["carn_ols"]] <- data.frame(
  dataset = sprintf("ape::carnivora (n=%d species, log GL)", nrow(dc)),
  model = "Ordinary OLS Best Subset (exact)",
  selected = paste(f_ols$selected, collapse = ", "),
  extra = sprintf("R2=%.3f", 1 - f_ols$deviance * f_ols$dispersion / sum((y_carn - mean(y_carn))^2)),
  seconds = round(f_ols$elapsed, 3), stringsAsFactors = FALSE
)
eco_rows[["carn_pgls"]] <- data.frame(
  dataset = sprintf("ape::carnivora (n=%d species, log GL)", nrow(dc)),
  model = "Phylogenetic GLS (REML Pagel lambda + exact selective)",
  selected = paste(f_pgls$selected, collapse = ", "),
  extra = sprintf("lambda=%.3f; selective confirmed: %s (p=%.2e)",
                  f_pgls$phylo_lambda, paste(sel_pgls$group[sel_pgls$confirmed], collapse = ", "),
                  min(sel_pgls$p_value)),
  seconds = round(f_pgls$elapsed, 3), stringsAsFactors = FALSE
)
write.csv(do.call(rbind, eco_rows), file.path(res_dir, "ecology_phylo.csv"), row.names = FALSE)
write.csv(sel_pgls, file.path(res_dir, "carnivora_selective.csv"), row.names = FALSE)

cat("\n=================================================================\n")
cat("APP 5: RIGOROUS CALIBRATION CHECK (200 REPS: FWER, FDR & SELECTIVE)\n")
cat("=================================================================\n")
set.seed(5005L)
n_cal <- 120L; p_cal <- 10L; R_cal <- 200L
fp_sup_known <- fp_sup_unk <- fp_gee_naive <- fp_gee_adj <- 0L
sel_null_p <- numeric(0)
split_fwer_fp <- 0L
fiss_fwer_fp <- 0L

for (r in seq_len(R_cal)) {
  Xc <- matrix(rnorm(n_cal * p_cal), n_cal, p_cal, dimnames = list(NULL, paste0("x", 1:p_cal)))
  yc <- rnorm(n_cal)
  # 1. Pure-null FWER (known & Studentized unknown variance)
  f1 <- gselect(Xc, yc, dispersion = 1, ic = "support", exact = TRUE, keep_data = TRUE)
  if (length(f1$support) > 0L) fp_sup_known <- fp_sup_known + 1L
  f2 <- gselect(Xc, yc, ic = "support", exact = TRUE, keep_data = TRUE)
  if (length(f2$support) > 0L) fp_sup_unk <- fp_sup_unk + 1L

  # 2. Pure-null Clustered GEE (30 clusters of size 4, strong ICC = 0.6)
  cl_c <- rep(1:30, each = 4)
  xc_cl <- Xc
  # Cluster-level covariates (where ignoring clustering causes massive false positives!)
  xc_cl[, 1:5] <- xc_cl[rep(seq(1, n_cal, by = 4), each = 4), 1:5]
  yc_cl <- rnorm(30, sd = sqrt(0.6))[cl_c] + rnorm(n_cal, sd = sqrt(0.4))
  fn_g <- gselect(xc_cl, yc_cl, ic = "support", exact = FALSE)
  fa_g <- gselect(xc_cl, yc_cl, cluster = cl_c, corstr = "exchangeable",
                  cluster_adjust = TRUE, ic = "support", exact = FALSE)
  if (length(fn_g$support) > 0L) fp_gee_naive <- fp_gee_naive + 1L
  if (length(fa_g$support) > 0L) fp_gee_adj <- fp_gee_adj + 1L

  # 3. Exact conditional selective p-values on signal + null (verify null p-value <= 0.05 rate!)
  if (r <= 120L) {
    ys <- 1.2 * Xc[, 1] + rnorm(n_cal)
    # Use relaxed threshold (aic) so null noise predictors enter frequently -> test exact selective calibration!
    fs <- gselect(Xc[, 1:6], ys, dispersion = 1, ic = "aic", exact = TRUE, keep_data = TRUE)
    if (length(fs$support) > 0L) {
      si <- selective_inference(fs, target = "full", control = "FWER")
      null_rows <- si[si$group != "x1", , drop = FALSE]
      if (nrow(null_rows) > 0L) sel_null_p <- c(sel_null_p, null_rows$p_value)
    }
    # Split-sample universal inference FWER on null variables
    Xv <- matrix(rnorm(n_cal * p_cal), n_cal, p_cal, dimnames = list(NULL, paste0("x", 1:p_cal)))
    yv <- 1.2 * Xv[, 1] + rnorm(n_cal)
    f_aic <- gselect(Xc, ys, dispersion = 1, ic = "aic", exact = FALSE)
    if (length(f_aic$support) > 0L) {
      vg <- validate_groups(f_aic, Xv, yv, null = "subspace", control = "FWER", alpha = 0.05)
      if (any(vg$confirmed[vg$group != "x1"])) split_fwer_fp <- split_fwer_fp + 1L
    }
    # Data fission FWER on pure null
    fi <- select_fission(Xc, yc, dispersion = 1, gamma = 1, seed = 9000L + r,
                         ic = "aic", control = "FWER", alpha = 0.05)
    if (length(fi$confirmed) > 0L) fiss_fwer_fp <- fiss_fwer_fp + 1L
  }
}

cal_df <- data.frame(
  check = c(
    "Support FWER (Gaussian, known variance)",
    "Support FWER (Gaussian, Studentized unknown variance)",
    "Clustered null (naive OLS, ignoring ICC=0.6)",
    "Clustered null (autoSelect GEE + sandwich inflation)",
    "Exact conditional selective p <= 0.05 on selected nulls",
    "Split-sample universal inference FWER (null vars after AIC)",
    "Gaussian data fission FWER (pure null after AIC)"
  ),
  nominal = 0.05,
  empirical = round(c(
    fp_sup_known / R_cal,
    fp_sup_unk / R_cal,
    fp_gee_naive / R_cal,
    fp_gee_adj / R_cal,
    if (length(sel_null_p) > 0L) mean(sel_null_p <= 0.05) else NA_real_,
    split_fwer_fp / 120,
    fiss_fwer_fp / 120
  ), 4),
  replicates = c(R_cal, R_cal, R_cal, R_cal, length(sel_null_p), 120L, 120L),
  stringsAsFactors = FALSE
)
print(cal_df)
write.csv(cal_df, file.path(res_dir, "calibration_summary.csv"), row.names = FALSE)
cat("ALL HIGH-IMPACT APPLICATIONS & CALIBRATION CHECKS COMPLETE!\n")
