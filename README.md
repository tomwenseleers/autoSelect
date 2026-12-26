# autoSelect

**Unified Best Subset and Best Subset of Groups Selection for GLMs, GLS, and GEE with Selective and Universal Inference**

This repository contains the R/C++17 package (`autoSelect/`), the JMLR preprint and LaTeX source (`autoSelect-paper/`), complete reproducible benchmark scripts (`benchmarks/`), and the `pkgdown` documentation website (`docs/`).

## Highlights

- **One lean, unified objective (`gselect()` / `auto_select()`):** Unifies best subset selection (BSS) and best subset of groups selection (BSGS) across Gaussian, Poisson, binomial, NB2 (`select_nb()`), Gamma, inverse Gaussian, quasi-likelihood, **Zero-Inflated Poisson (`select_zip()`) & NB2 (`select_zinb()`)**, **overdispersed Dirichlet–Multinomial (`select_dm()`)**, **outlier-robust Student-$t$ (`select_student_t()`)**, **left-censored Tobit (`select_tobit()`)**, **native `NA` responses** (univariate & multichannel without dropping partial rows), **direct zero-expansion 2-bit PLINK `.bed` multilocus GWAS** (`read_plink()` / `write_plink()` / `gselect("cohort.bed", y, covariates = Q)`), **direct 10x Genomics `.mtx`/`.mtx.gz`/`.h5` & AnnData `.h5ad` sparse scRNA-seq I/O** (`read_10x()` / `write_10x()`), class-symmetric CLR multinomial (`select_multinom()`), Breslow Cox survival (`select_cox()`), GLS / Phylogenetic GLS (REML Pagel's $\lambda$, Brownian, OU), clustered & phylogenetic GEEs, and sparse nonnegative multichannel deconvolution—compiled in just **5 C++17/OpenMP files**.
- **CV-free statistical calibration:** Choose `ic = "prediction"` (minimax risk / Mallows $C_p$ + Kraft complexity), `ic = "support"` (FWER with exact Studentized $F$, nonnegative $\bar\chi^2$ cone, and GEE sandwich inflation), or `ic = "fdr"` (hierarchical ABDJ / SLOPE).
- **Flagship scalability:**
  - **1,000,000-variable dense Gaussian ($n = 1{,}000, s = 60$):** `4.75 s`, **TP = 45, FP = 0, $F_1 = 0.857$, $\|\hat\beta - \beta^\star\|_2 = 0.474$** (discovering 3 additional weaker signals over GIC/FWER with zero false positives).
  - **$10{,}000 \times 10{,}000 \times 550$ GC/MS Poisson deconvolution (1,000 overlapping peaks):** `18.3 s`, **Exact TP = 963, FP = 7 ($F_1 = 0.978$), $\pm 1$-scan TP = 998 ($F_1 = 0.9985$), spectral $r = 0.9987$**; full-chromatogram Poisson count-thinning FWER confirmation in `24.0 s`.
  - **25,000-SNP LD-block GWAS & 50,000-SNP direct 2-bit PLINK `.bed` GWAS:** `0.14 s` (**37.5× faster** than 5-fold CV `glmnet`), **Test $R^2 = 0.639$**, **12/12 causal LD blocks, 0 FP ($F_1 = 1.000$)** vs. 96 FP for LASSO; plus direct out-of-core 2-bit PLINK streaming (`gselect("cohort.bed", y, covariates = pop$Q[, -1], ic = "fdr")`) on `2,500 × 50,000` SNPs in **0.86 s** (**6/6 TP, 0 FP, $F_1 = 1.000$**) without expanding the genotype matrix into RAM.
  - **2,000-gene Cox PH survival:** `0.03 s` (**3,667× faster** than 5-fold CV `glmnet`), **C-index = 0.846**, **6/6 TP, 0 FP ($F_1 = 1.000$)**.
  - **Harmonised extended families & native `NA`s:** Exact support recovery ($F_1 = \mathbf{1.000}$) across `select_zinb()` ($\widehat\pi_0 = 0.37$ vs. true $0.35$), `select_dm()` (zero pseudocounts), `select_student_t()` (7.5% spikes), `select_tobit()` (LOD = 0, $\eta\,r = 1.000$), and 15% multichannel `NA`s without dropping partially observed rows.
- **Harmonised FWER & FDR post-selection inference:** `validate_groups()` (split-sample universal e-values), `selective_inference()` (exact quadratic-ray $\chi$/Beta conditioning), `select_fission()` (arbitrary-dimension Gaussian data fission), `confirm_thinning()` (single & pooled Poisson count thinning), and `sandwich_inference()` (cluster-robust Liang–Zeger Wald CIs).

![Flagship 1M-Variable Dense ISIS and 10k x 10k x 550 GC/MS Deconvolution](autoSelect/man/figures/fig1_million_and_deconv.png)

![25,000-SNP LD-Block GWAS and scRNA-seq Bulk Cell-Type Deconvolution](autoSelect/man/figures/fig2_gwas_and_scrna.png)

![2,000-Gene Cox Survival and Real ape::carnivora Phylogenetic GLS + Selective Inference](autoSelect/man/figures/fig3_cancer_and_phylo.png)

![200-Replicate Type I Error, GEE Sandwich, and Post-Selection Inference Calibration](autoSelect/man/figures/fig4_calibration_and_inference.png)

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

**autoSelect 0.1.0** · [R 4.5 ZIP](https://tomwenseleers.github.io/autoSelect/bin/windows/contrib/4.5/autoSelect_0.1.0.zip) · [R 4.6 ZIP](https://tomwenseleers.github.io/autoSelect/bin/windows/contrib/4.6/autoSelect_0.1.0.zip) · [Source](https://tomwenseleers.github.io/autoSelect/src/contrib/autoSelect_0.1.0.tar.gz)

**Build from source**

To install the development version from GitHub, use R 4.1 or later and a C++17 compiler.

```r
install.packages("remotes")
remotes::install_github("tomwenseleers/autoSelect", subdir = "autoSelect")
```

## Repository Structure

- `autoSelect/` — R/C++17 package source, tests, vignettes, and `_pkgdown.yml`
- `autoSelect-paper/` — Compiled JMLR manuscript (`autoSelect.pdf`), LaTeX source (`source/`), and submission archive (`autoSelect-LaTeX.zip`)
- `benchmarks/` — Reproducible scripts for the 1M-variable, $10^4 \times 10^4 \times 550$ GC/MS, GWAS, scRNA-seq, TCGA/SRBCT/Cox, `vegan::mite`, `ape::carnivora`, OpenMP scaling, and 200-replicate calibration benchmarks
- `docs/` — Built `pkgdown` documentation site
- `tools/build_site.R` — Site build script

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimize and refactor code and help draft the documentation. The key ideas and methodological decisions are the authors' own, and the authors take full responsibility for the work presented here.
