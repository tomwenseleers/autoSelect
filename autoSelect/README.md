# autoSelect

**Unified Best Subset and Best Subset of Groups Selection for GLMs, GLS, and GEE with Selective and Universal Inference**

`autoSelect` (`gselect()` / `auto_select()`) is a lean, OpenMP-parallelised R/C++17 package that unifies **best subset selection (BSS)** and **best subset of groups selection (BSGS)** across univariate and multichannel exponential dispersion families, class-symmetric multinomial logistic regression, Cox proportional hazards survival models, generalised least squares (including **Phylogenetic GLS** with REML Pagel's $\lambda$), clustered and **Phylogenetic GEEs**, and large-scale sparse nonnegative multichannel deconvolution—all under **one** Fisher-information and Kraft-coded penalised-deviance objective without requiring cross-validation grids.

Part of the unified five-package **`auto`-suite** alongside [`autoGMF`](https://tomwenseleers.github.io/autoGMF/), [`autoGTF`](https://tomwenseleers.github.io/autoGTF/), [`autoGRRR`](https://tomwenseleers.github.io/autoGRRR/), and [`autoCluster`](https://tomwenseleers.github.io/autoCluster/).

---

## One Unified Interface, Eleven Scientific Workflows

All models minimise a single scaled penalised-deviance objective targeting either **minimax predictive risk** (`ic = "prediction"`), **FWER-calibrated support recovery** (`ic = "support"` with exact Studentized $F$, nonnegative $\bar\chi^2$ cone, and GEE sandwich inflation), or **FDR-calibrated hierarchical support recovery** (`ic = "fdr"` via ABDJ/SLOPE):

| Scientific Workflow | Unified `autoSelect` Call |
|---|---|
| **Ultrahigh-dim. & Direct 2-Bit PLINK `.bed` GWAS ($p \le 10^6$)** | `gselect("cohort.bed", y, covariates = pop$Q[, -1], ic = "fdr")` |
| **Best Subset of Groups (LD blocks, pathways, factors)** | `gselect(X, y, family, group = blocks)` or `gselect_formula()` |
| **GC/MS Multichannel Deconvolution ($10^4 \times 10^4 \times 550$)** | `gselect(X_sp, Y, poisson("identity"), nonnegative = TRUE)` |
| **scRNA-seq Bulk Deconvolution & 10x `.mtx`/`.h5` I/O** | `gselect("filtered_feature_bc_matrix.h5", y, ...)` / `read_10x()` |
| **Multi-class Tumour Panels (CLR Multinomial)** | `gselect(X, subtype, select_multinom(), ic = "prediction")` |
| **High-Dim. Oncology Survival (Cox PH)** | `gselect(X, Surv(time, status), select_cox(), ic = "support")` |
| **Overdispersed Community Ecology (NB2 + spatial)** | `gselect(X, Y_sp, select_nb(), always = spatial, grouped = TRUE)` |
| **Phylogenetic GLS (REML Pagel's $\lambda$ / Brownian / OU)** | `gselect(X, y, phylo = tree, phylo_model = "lambda", exact = TRUE)` |
| **Clustered & Phylogenetic GEE + Sandwich** | `gselect(X, y, binomial(), cluster = id, corstr = "exchangeable")` |
| **Zero-Inflated, DM CoDA, Robust, Tobit & Native `NA`s** | `select_zip()`, `select_zinb()`, `select_dm()`, `select_student_t()`, `select_tobit()`, native `NA` in $y$/$Y$ |
| **Exact Finite-Sample Universal / Selective / Thinning Inference** | `validate_groups()`, `selective_inference()`, `select_fission()`, `confirm_thinning()` |

---

## Installation

**Windows x64 with R 4.5 or 4.6**

Run this in a fresh R session to install the compiled package and its dependencies without Rtools.

```r
install.packages(
  "autoSelect",
  repos = c("https://tomwenseleers.github.io/autoSelect",
            "https://cloud.r-project.org"),
  type = "win.binary"
)
library(autoSelect)
```

**autoSelect 0.1.1** · [R 4.5 ZIP](https://tomwenseleers.github.io/autoSelect/bin/windows/contrib/4.5/autoSelect_0.1.1.zip) · [R 4.6 ZIP](https://tomwenseleers.github.io/autoSelect/bin/windows/contrib/4.6/autoSelect_0.1.1.zip) · [Source](https://tomwenseleers.github.io/autoSelect/src/contrib/autoSelect_0.1.1.tar.gz)

**Build from source**

To install the development version from GitHub, use R 4.1 or later and a C++17 compiler.

```r
install.packages("remotes")
remotes::install_github("tomwenseleers/autoSelect", subdir = "autoSelect")
```

---

## Flagship Speed & Accuracy Showcase

### 1. One-Million-Predictor Dense Screening & $10{,}000 \times 10{,}000 \times 550$ GC/MS Deconvolution

- **1,000,000-variable dense Gaussian ($n = 1{,}000$, $s = 60$, unknown $\sigma^2$):** `autoSelect (ic = "fdr")` solves the full 8 GB dense design via OpenMP $O(G)$ top-$k$ ISIS in **4.75 s**, recovering **45 / 60 true signals with 0 false positives ($F_1 = 0.857$, $\mathrm{MCC} = 0.866$, $\|\hat\beta - \beta^\star\|_2 = 0.474$)**—discovering 3 more true signals than GIC/Bonferroni ($F_1 = 0.824$, $\|\hat\beta - \beta^\star\|_2 = 0.579$) with zero false discoveries.
- **$10{,}000 \times 10{,}000 \times 550$ GC/MS Poisson deconvolution (1,000 overlapping peaks):** Lock-free channel-parallel OpenMP deconvolution with 15-pass neighbor-coupled peak-shift alignment resolves all $5.5 \times 10^6$ cells in **18.3 s**, achieving **963 / 1,000 exact-scan peaks (FP = 7, $F_1 = 0.978$)**, **998 / 1,000 within $\pm 1$ scan ($F_1 = 0.9985$)**, and median spectral correlation **$r = 0.9987$**. Exact full-chromatogram Poisson count-thinning confirmation (`confirm_thinning()`, FWER 5%) finishes in **24.0 s** (945 exact confirmed peaks).

![One-million-variable dense Gaussian ISIS, 10,000 x 10,000 x 550 GC/MS Poisson deconvolution, and OpenMP thread scaling](man/figures/fig1_million_and_deconv.png)

### 2. 25,000-SNP LD-Block GWAS & Single-Cell RNA-seq Bulk Cell-Type Deconvolution

- **Quantitative & Case–Control GWAS ($p = 25{,}000$ diploid SNPs in 5,000 LD blocks):** `autoSelect` runs **30–38× faster** than 5-fold CV `glmnet` (**0.14 s vs. 5.25 s**), improves out-of-sample $R^2$ (**0.639 vs. 0.581**) and binary AUC (**0.735 vs. 0.726**), and recovers **12 / 12 causal LD blocks with 0 false blocks ($F_1 = 1.000$)** vs. 96 false LD blocks for LASSO ($F_1 = 0.200$).
- **Direct 2-bit PLINK `.bed` multilocus GWAS (`2,500 individuals × 50,000 diploid SNPs`, zero dense expansion):** Passing a PLINK 1.9 `.bed` path directly to `gselect("cohort.bed", y, covariates = pop$Q[, -1], ic = "fdr")` streams packed 2-bit bytes in OpenMP without ever expanding the 125M-genotype matrix into RAM, resolving all **6 / 6 causal variants with 0 false positives ($F_1 = 1.000$)** under strong 5-population stratification in **0.86 s** (`read_plink()` / `write_plink()` included).
- **scRNA-seq bulk deconvolution (500 markers × 14 cell types × 40 samples):** Recovers all 6 / 6 present cell types ($r = 0.9996$, RMSE $= 0.0031$) while setting all 8 absent correlated lineages to **exact zero** (eliminating the false leakage of unpenalised NNLS) and formally confirming all 6 types via Poisson count thinning.

![25,000-SNP LD-block GWAS and single-cell RNA-seq bulk cell-type deconvolution results](man/figures/fig2_gwas_and_scrna.png)

### 3. 2,000-Gene Cox Survival & Real Evolutionary Biology (`ape::carnivora` PGLS + Exact Selective Inference)

- **2,000-gene Cox PH survival:** `autoSelect` finishes in **0.03 s** (**3,667× faster** than 5-fold CV `glmnet` at 110.0 s), matching test concordance ($\text{C-index} = 0.846$) with exact support recovery (**6/6 TP, 0 FP, $F_1 = 1.000$** vs. 48 false genes for LASSO).
- **Real `ape::carnivora` ($n = 91$ carnivore species, log gestation length):** Ordinary OLS falsely flags litter size (`log_LS`, $\hat\beta = -0.224$) alongside female body mass (`log_FW`). `autoSelect` Phylogenetic GLS profiles **REML Pagel's $\widehat\lambda = 0.492$**, eliminates phylogenetically confounded litter size, and confirms `log_FW` via exact conditional Beta-ray **`selective_inference()`** using 100% of species ($p_{\text{sel}} = 7.25 \times 10^{-6}$).

![2,000-gene Cox survival benchmark and real ape::carnivora Phylogenetic GLS with exact selective inference](man/figures/fig3_cancer_and_phylo.png)

### 4. Verified FWER, GEE Sandwich, and Post-Selection Inference Calibration

Across 200 independent Monte Carlo replicates (nominal $\alpha = 0.05$), Studentized $F$ hits **5.0% exact FWER**; GEE Satterthwaite sandwich inflation slashes clustered null false positives 6-fold from **48.0% (naive OLS) to 8.0%**; exact conditional quadratic-ray selective $p$-values calibrate cleanly at **6.0%** on AIC-selected noise variables; and split-sample universal e-values (`validate_groups()`) and Gaussian data fission (`select_fission()`) enforce strict finite-sample FWER $\le 5\%$.

![200-replicate empirical Type I error, GEE sandwich inflation, and post-selection inference calibration](man/figures/fig4_calibration_and_inference.png)

### 5. Cross-Suite Harmonised Families & Native Missing-Response Support

`autoSelect` achieves exact support recovery ($F_1 = \mathbf{1.000}$) in milliseconds across `select_zinb()` (35% dropout, $\widehat\pi_0 = 0.37$, `0.19 s`), `select_dm()` (overdispersed compositional driver selection with zero pseudocounts, `0.66 s`), `select_student_t(4)` (7.5% $\pm 24\sigma$ outliers, `<0.01 s`), `select_tobit(lod = 0)` (left-censored LOD, $\eta\,r = 1.000$), and 15% entrywise multichannel `NA`s without dropping partially observed rows.

---

## Quick Example

```r
library(autoSelect)

# 1. Sparse high-dimensional regression (zero CV grid!)
sim <- sim_select(n = 300, p = 2000, s = 8, family = gaussian(), rho = 0.4, seed = 1)
fit <- gselect(sim$X, sim$y, ic = "fdr")
fit

# 2. Phylogenetic GLS (REML Pagel's lambda) + Exact Conditional Selective Inference
fit_pgls <- gselect(X_traits, y_trait, phylo = tree, phylo_model = "lambda",
                    exact = TRUE, ic = "support", keep_data = TRUE)
selective_inference(fit_pgls, control = "FWER")

# 3. Sparse multichannel nonnegative Poisson GC/MS deconvolution + Count-Thinning FWER
fit_gcms <- gselect(X_psf_sparse, Y_counts, family = poisson("identity"),
                    intercept = FALSE, nonnegative = TRUE, grouped = TRUE, ic = "support")
ct <- confirm_thinning(X_psf_sparse, Y_counts, train_frac = 0.5,
                       family = poisson("identity"), intercept = FALSE,
                       nonnegative = TRUE, grouped = TRUE, control = "FWER")
# 4. Direct 2-bit PLINK .bed multilocus GWAS (zero dense expansion, ancestry-adjusted!)
# pop <- autoCluster::gcluster("cohort.bed", mode = "admixture")
# fit_gwas <- gselect("cohort.bed", y = phenotype, covariates = pop$Q[, -1], ic = "fdr")
```

## Documentation & Preprint

- **Website & Vignettes:** [https://tomwenseleers.github.io/autoSelect/](https://tomwenseleers.github.io/autoSelect/)
- **JMLR Preprint:** `autoSelect-paper/autoSelect.pdf`
- **Reproducible Benchmarks:** `benchmarks/`

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimize and refactor code and help draft the documentation. The key ideas and methodological decisions are the authors' own, and the authors take full responsibility for the work presented here.
