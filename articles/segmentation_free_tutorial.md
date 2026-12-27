# Segmentation-free co-localization analysis of transcript coordinates (experimental)

This article is a rendered copy of the Jupyter notebook
[`vignettes/segmentation_free_tutorial.ipynb`](https://github.com/juninamo/cohalu/blob/master/vignettes/segmentation_free_tutorial.ipynb);
download it to run the code yourself.

**Author:** Jun Inamo (<juninamo@keio.jp>)

Imaging-based platforms such as Xenium record the coordinates of every
transcript. Cell-level analyses
([`nhood_enrichment()`](https://juninamo.github.io/cohalu/reference/nhood_enrichment.md),
[`cooccur_local()`](https://juninamo.github.io/cohalu/reference/cooccur_local.md))
depend on cell segmentation and on assigning each cell a type, and
errors in either step propagate into the co-localization estimate. This
tutorial works on the **transcripts directly**, without segmentation.

**The idea**

- Transcripts of each gene form a point pattern. The **cross pair
  correlation** $`g_{AB}(r)`$ between gene sets A and B (e.g. marker
  genes of two cell types) is the ratio of the number of A–B transcript
  pairs found at distance $`r`$ to the number expected if the two
  patterns were independent. $`\log g_{AB}(r) > 0`$ means
  co-localization at that distance.
- The **relative** version divides by the pair correlation of a
  reference panel (all binned genes by default). When all transcripts
  form the reference, this approximates observed / expected under random
  labelling in large samples. The log ratio uses natural logs, with zero
  at agreement with the reference.
- A **model-based** version fits a log-Gaussian Cox process in which
  each gene’s log-intensity is a mixture of a shared *cellularity* field
  and $`K`$ spatial factors. Each factor is a Gaussian process
  approximated with **random Fourier features**, following the random
  feature latent variable model of Gundersen, Zhang & Engelhardt
  (AISTATS 2021), with the spatial coordinates as inputs. The model
  provides a **composition** pair correlation, which removes the
  cellularity field, and fitted kernel parameters that require separate
  validation.

These interfaces are experimental. Start with empirical curves for whole
sections and fit the more expensive model on regions of interest.

**Contents**

1.  Setup
2.  A simulated tissue with known truth
3.  The random-feature model
4.  Case-control comparison
5.  Real data: Xenium mouse brain
6.  Practical guidance
7.  Co-localized transcript modules

**How this module fits with related tools**

Segmentation-free analysis already has powerful discovery tools.
[FICTURE](https://github.com/seqscope/ficture) (Si *et al.*, *Nat
Methods* 2024) and its scalable implementation
[punkst](https://github.com/Yichen-Si/punkst) infer spatial factors at
submicron, pixel-level resolution;
[MultiScale_ComplementMacrophage](https://github.com/fanzhanglab/MultiScale_ComplementMacrophage)
(Guo *et al.*, in submission) models gene-level spatial neighbourhood
associations to define cellular niches. This module is designed to
complement them, with a focus on **quantifying and comparing
co-localization**:

- **Reference normalization.** Comparing pairs to the same reference
  panel helps account for differences in cellularity between samples
  (Section 4).
- **Distance as an explicit axis.**
  [`pcf_matrix()`](https://juninamo.github.io/cohalu/reference/pcf_matrix.md)
  gives a co-localization curve over distance for every pair at once
  (FFT).
- **Patient-level case-control and paired designs.**
  [`colocalization_per_sample()`](https://juninamo.github.io/cohalu/reference/colocalization_per_sample.md)
  feeds
  [`compare_groups()`](https://juninamo.github.io/cohalu/reference/compare_groups.md).
- **A generative model when needed.**
  [`fit_spatial_rff()`](https://juninamo.github.io/cohalu/reference/fit_spatial_rff.md)
  models cellularity and composition separately.
- **Any labelled points as input.** Marker transcripts, or pixel-level
  factors, for example from FICTURE / punkst:

``` r

## px: pixel-level factor output with coordinates and the top factor
b <- bin_transcripts(px, bin_size = 4, x_col = "X", y_col = "Y", gene_col = "K1")
pcf_matrix(b, list(F1 = "1", F2 = "2", F3 = "3"), r_max = 100)
```

### 1. Setup

``` r

suppressPackageStartupMessages(suppressWarnings({
  if (file.exists("../DESCRIPTION")) {
    devtools::load_all("..", quiet = TRUE)
  } else {
    library(cohalu)
  }
  library(ggplot2)
  library(patchwork)
}))
options(repr.plot.width = 10, repr.plot.height = 5, repr.plot.res = 130)
n_cores <- max(1, min(8, parallel::detectCores() - 1))

group_cols <- c(control = "#2a78d6", case = "#eb6834")
series_cols <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100")
theme_tut <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"),
        plot.title.position = "plot")
```

### 2. A simulated tissue with known truth

[`simulate_transcripts()`](https://juninamo.github.io/cohalu/reference/simulate_transcripts.md)
draws transcripts from a multivariate log-Gaussian Cox process. There
are three gene sets (A, B, C; five genes each). Each set has its own
“territory” field, all genes share a slowly varying cellularity field,
and sets **A and B share a niche field** (length scale 20 µm), so they
co-localize. The fields are generated exactly by FFT, *not* with random
features, so the model below is not tested on data from its own
approximation.

``` r

tx <- simulate_transcripts(size = 400, rate = 0.02, coloc = c(A = 0.8, B = 0.8), seed = 101)
truth <- attr(tx, "truth")
sets <- split(truth$genes, truth$set_of)
nrow(tx)

options(repr.plot.width = 11, repr.plot.height = 4)
ggplot(subset(tx, x < 200 & y < 200), aes(x, y)) +
  geom_point(size = 0.15, color = "#2a78d6", alpha = 0.6) +
  facet_wrap(~ gene_set, labeller = labeller(gene_set = function(s) paste("gene set", s))) +
  coord_equal() +
  labs(title = "Simulated transcripts (200 x 200 µm window)",
       subtitle = "A and B share a niche field; C does not", x = "µm", y = "µm") +
  theme_tut
```

109557

![](figures/segmentation_free_tutorial/fig-01.png)

The simulated tissue fills a square, so we keep every 4 µm bin with
`tissue_radius = Inf`. In real tissue the default mask includes bins
within two bins of a transcript.
[`pcf_cross()`](https://juninamo.github.io/cohalu/reference/pcf_cross.md)
uses the overlap of this mask at each grid displacement to correct for
edges. With `relative = TRUE`, its `log_g` column holds the natural log
relative curve. Compare it with the known simulation truth.

``` r

b <- bin_transcripts(tx, bin_size = 4, tissue_radius = Inf)
b

r_grid <- seq(4, 60, by = 4)
curves <- do.call(rbind, lapply(list(c("A", "B"), c("A", "C")), function(p) {
  e <- pcf_cross(b, sets[[p[1]]], sets[[p[2]]], r_max = 60, relative = TRUE)
  rbind(data.frame(pair = paste(p, collapse = "-"), r = e$r, log_g = e$log_g, source = "empirical (pcf_cross)"),
        data.frame(pair = paste(p, collapse = "-"), r = r_grid, source = "truth",
                   log_g = lgcp_true_pair_correlation(truth, p[1], p[2], r_grid, "relative")$log_g))
}))

options(repr.plot.width = 9, repr.plot.height = 3.8)
ggplot(curves, aes(r, log_g, color = source, linetype = source)) +
  geom_hline(yintercept = 0, color = "grey60") +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ pair) +
  scale_color_manual(values = c("empirical (pcf_cross)" = "#2a78d6", truth = "grey20")) +
  labs(title = "Relative cross pair correlation: estimate vs truth",
       subtitle = "one simulated tissue; the truth is the ensemble average",
       x = "distance r (µm)", y = "relative log g(r)", color = NULL, linetype = NULL) +
  theme_tut + theme(legend.position = "top")
```

``` output
<binned_transcripts> 100 x 100 bins of 4 (10000 in tissue), 15 genes, 109557 transcripts
```

![](figures/segmentation_free_tutorial/fig-02.png)

The estimate follows the truth. A single tissue fluctuates around the
ensemble value, because territories are only realized a few dozen times
in a 400 µm window. In a group comparison, this fluctuation becomes
between-sample variance.

A–B is negative at short range even though A and B *co-localize*. The
relative pair correlation compares A–B pairs with **all** transcript
pairs, and here each gene set clusters much more strongly with itself
than with the other sets. The same happens with `log2_oe` when every
cell type is spatially clustered. What matters for a case-control study
is how this value **changes** between groups (section 4).

#### Inspecting support and plotting several pairs

Use
[`pcf_matrix()`](https://juninamo.github.io/cohalu/reference/pcf_matrix.md)
to compute all pairs, including each set with itself. It reuses each
set’s FFT. The default plot shows `log_g_rel`. For the full curve pass
`value = "log_g"`. Pair labels follow the order of the named list.

``` r

pcf <- pcf_matrix(b, sets, r_max = 60)
head(subset(pcf, cluster_i == "A" & cluster_j == "B",
            select = c(r, log_g_rel, observed_pairs, expected_pairs,
                       reference_observed_pairs, n_lags)))
plot_pcf(pcf, pairs = c("A x B", "A x C"), min_expected = 30)
```

Each row summarizes a distance interval (annulus) by its midpoint.
`observed_pairs` counts ordered transcript pairs excluding self-pairs.
`expected_pairs` uses homogeneous intensities over the mask. `n_lags`
counts grid displacements with tissue overlap. Inspect sparse intervals
and ensure the reference contains observed pairs. The example threshold
of 30 filters the display by expected count only. It has no significance
level.

### 3. The random-feature model

[`fit_spatial_rff()`](https://juninamo.github.io/cohalu/reference/fit_spatial_rff.md)
fits

``` math
\log\mu_{bj} = \log a + \alpha_j + \sigma_0 f_0(u_b) + \sum_{k=1}^K L_{jk} f_k(u_b), \qquad f_k(u) = \phi_{\ell_k}(u)^\top\gamma_k,
```

with negative-binomial counts $`y_{bj}`$ in bin $`b`$ for gene $`j`$.
Here $`f_0`$ is the cellularity field, and
$`\phi_\ell(u) = M^{-1/2}[\cos(\Omega u/\ell), \sin(\Omega u/\ell)]`$
are random Fourier features of an RBF kernel with length scale $`\ell`$.
Because the length scale enters through $`\Omega u/\ell`$, all
parameters, including the $`\ell_k`$, have closed-form gradients.

A fitted kernel length scale can remain close to its starting value or
shrink towards the bin size. Section 6 shows how to check whether a
particular program’s scale is identifiable.

``` r

t0 <- Sys.time()
fit <- fit_spatial_rff(b, n_factors = 4, lengthscales = c(10, 15, 25, 50),
                       n_features = 64, max_iter = 300)
Sys.time() - t0
fit
round(fit$L, 2)[c("A_1", "B_1", "C_1"), ]
```

``` output
Time difference of 3.240163 mins
```

``` output
<spatial_rff_fit> nb model, 15 genes, 10000 bins, 4 factors
  factor length scales: 10.6, 14.5, 23.2, 58.2 
  cellularity field: sd 0.18, length scale 92.3
  convergence: 1 (NEW_X)
```

|     | factor1 | factor2 | factor3 | factor4 |
|-----|---------|---------|---------|---------|
| A_1 | -0.79   | 0.18    | 1.29    | 0.92    |
| B_1 | -0.87   | -0.80   | 0.49    | 0.56    |
| C_1 | 0.34    | 0.04    | -0.36   | 0.32    |

A matrix: 3 × 4 of type dbl {.table .dataframe}

[`rff_pair_correlation()`](https://juninamo.github.io/cohalu/reference/rff_pair_correlation.md)
turns the fit into pair correlations. `type = "composition"` removes the
cellularity field. `method = "intensity"` (the default) applies the same
FFT estimator to the fitted intensity surfaces, a denoised empirical
estimate with no Gaussian assumption. `method = "gaussian"` uses the
closed form $`\exp(C_{AB}(r))`$, which is exact only if the
log-intensities really are Gaussian. The truth here *is* Gaussian, so
both can be checked:

``` r

comp <- do.call(rbind, lapply(list(c("A", "B"), c("A", "C")), function(p) {
  f <- function(m) rff_pair_correlation(fit, sets[[p[1]]], sets[[p[2]]], r_grid, "composition", method = m)$log_g
  rbind(data.frame(pair = paste(p, collapse = "-"), r = r_grid, source = "model, intensity", log_g = f("intensity")),
        data.frame(pair = paste(p, collapse = "-"), r = r_grid, source = "model, gaussian", log_g = f("gaussian")),
        data.frame(pair = paste(p, collapse = "-"), r = r_grid, source = "truth",
                   log_g = lgcp_true_pair_correlation(truth, p[1], p[2], r_grid, "composition")$log_g))
}))

ggplot(comp, aes(r, log_g, color = source)) +
  geom_hline(yintercept = 0, color = "grey60") +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ pair) +
  scale_color_manual(values = c("model, intensity" = "#2a78d6", "model, gaussian" = "#eb6834", truth = "grey20")) +
  labs(title = "Composition pair correlation from the fitted model",
       subtitle = "cellularity removed; A-B share a niche, A-C do not",
       x = "distance r (µm)", y = "composition log g(r)", color = NULL) +
  theme_tut + theme(legend.position = "top")
```

![](figures/segmentation_free_tutorial/fig-03.png)

Both methods find the A–B co-localization. For A–C (true value 0), this
single tissue gives slightly negative values. Across repeated
simulations the A–C estimate averages about 0 (−0.03 ± 0.25 at 4 µm over
4 seeds), so this is sample-to-sample variation. The intensity method is
shrunk towards 0 at short range, because the MAP fields are smoother
than the truth, so it is conservative. The Gaussian method slightly
overshoots here, and on real tissue (section 5) it is badly
miscalibrated. `"intensity"` is therefore the default.

### 4. Case-control comparison

[`simulate_transcripts_groups()`](https://juninamo.github.io/cohalu/reference/simulate_transcripts_groups.md)
simulates 6 control and 6 case samples with **8 gene sets** (closer to a
real panel with many cell types). The niche loading of A and B is 0.3 in
controls and 0.9 in cases, so A–B co-localize more strongly in cases.
[`colocalization_per_sample()`](https://juninamo.github.io/cohalu/reference/colocalization_per_sample.md)
returns one row per sample × pair × distance, ready for
[`compare_groups()`](https://juninamo.github.io/cohalu/reference/compare_groups.md)
with `pair_keys = c("cluster_i", "cluster_j", "r")`.

``` r

gs8 <- LETTERS[1:8]
cc <- simulate_transcripts_groups(6, group_coloc = list(control = 0.3, case = 0.9),
                                  gene_sets = gs8, n_genes_per_set = 3,
                                  size = 300, rate = 0.03, seed = 7)
sets8 <- with(unique(cc[, c("gene", "gene_set")]), split(gene, gene_set))
pairs <- list(c("A", "B"), c("A", "C"))
r_test <- c(8, 16, 32)

t0 <- Sys.time()
emp_cc <- colocalization_per_sample(cc, "sample_id", "group", "patient", sets8, pairs, r_test,
                                    method = "empirical", relative = TRUE, tissue_radius = Inf)
mod_cc <- colocalization_per_sample(cc, "sample_id", "group", "patient", sets8, pairs, r_test,
                                    method = "model", model_type = "composition", n_cores = n_cores,
                                    tissue_radius = Inf, n_factors = 5,
                                    lengthscales = c(10, 15, 25, 50, 100), max_iter = 300)
Sys.time() - t0

test_all <- function(d, label) {
  res <- compare_groups(d, value = "log_g", method = "wilcox", ref_group = "control",
                        pair_keys = c("cluster_i", "cluster_j", "r"))
  data.frame(score = label, pair = paste(res$cluster_i, res$cluster_j, sep = "-"), r = res$r,
             effect = round(res$effect, 2), p = signif(res$p, 2), padj = signif(res$padj, 2))
}
cc_res <- rbind(test_all(emp_cc, "relative (empirical)"), test_all(mod_cc, "composition (model)"))
cc_res[order(cc_res$score, cc_res$pair, cc_res$r), ]
```

``` output
Time difference of 6.687315 mins
```

|     | score                | pair    | r       | effect  | p       | padj    |
|-----|----------------------|---------|---------|---------|---------|---------|
|     | \<chr\>              | \<chr\> | \<dbl\> | \<dbl\> | \<dbl\> | \<dbl\> |
| 7   | composition (model)  | A-B     | 8       | 0.90    | 0.0022  | 0.0065  |
| 8   | composition (model)  | A-B     | 16      | 0.76    | 0.0022  | 0.0065  |
| 9   | composition (model)  | A-B     | 32      | 0.33    | 0.0260  | 0.0520  |
| 11  | composition (model)  | A-C     | 8       | 0.00    | 0.9400  | 1.0000  |
| 12  | composition (model)  | A-C     | 16      | 0.01    | 1.0000  | 1.0000  |
| 10  | composition (model)  | A-C     | 32      | 0.04    | 0.5900  | 0.8800  |
| 1   | relative (empirical) | A-B     | 8       | 0.46    | 0.0022  | 0.0065  |
| 2   | relative (empirical) | A-B     | 16      | 0.41    | 0.0022  | 0.0065  |
| 4   | relative (empirical) | A-B     | 32      | 0.19    | 0.0650  | 0.0780  |
| 3   | relative (empirical) | A-C     | 8       | -0.34   | 0.0260  | 0.0520  |
| 5   | relative (empirical) | A-C     | 16      | -0.25   | 0.0650  | 0.0780  |
| 6   | relative (empirical) | A-C     | 32      | -0.04   | 0.8200  | 0.8200  |

A data.frame: 12 × 6 {.table .dataframe}

``` r

plot_df <- rbind(data.frame(emp_cc, score = "relative (empirical)"),
                 data.frame(mod_cc, score = "composition (model)"))
plot_df <- subset(plot_df, r == 16)
plot_df$group <- factor(plot_df$group, levels = c("control", "case"))
plot_df$pair <- paste(plot_df$cluster_i, plot_df$cluster_j, sep = "-")

options(repr.plot.width = 9, repr.plot.height = 4.2)
ggplot(plot_df, aes(group, log_g, color = group)) +
  geom_hline(yintercept = 0, color = "grey70") +
  geom_boxplot(outlier.shape = NA, width = 0.5, color = "grey45") +
  geom_point(position = position_jitter(width = 0.1, seed = 1), size = 2.4) +
  facet_grid(score ~ pair, scales = "free_y") +
  scale_color_manual(values = group_cols, guide = "none") +
  labs(title = "Case-control comparison at r = 16 µm (one point per sample)",
       subtitle = "planted: stronger A-B co-localization in cases; A-C unchanged",
       x = NULL, y = "log g(16 µm)") +
  theme_tut
```

![](figures/segmentation_free_tutorial/fig-04.png)

Both scores detect the planted A–B change. The relative score also shows
a small A–C *decrease*: when A pairs more with B, it pairs relatively
less with everything else. As with `log2_oe`, read such depletion as a
consequence of the main change.

#### Robustness to differences in cellularity

Tissue from cases is often more cellular or more heterogeneous. In the
next simulation **co-localization is identical** in both groups, but
cellularity varies more in cases (`density_sd` 0.8 vs 0.3). A good score
must not call a difference here.

``` r

a <- simulate_transcripts_groups(6, group_coloc = list(control = 0.6), gene_sets = gs8, n_genes_per_set = 3,
                                 size = 300, rate = 0.03, density_sd = 0.3, seed = 8)
b2 <- simulate_transcripts_groups(6, group_coloc = list(case = 0.6), gene_sets = gs8, n_genes_per_set = 3,
                                  size = 300, rate = 0.03, density_sd = 0.8, seed = 9)
null_cc <- rbind(a, b2)

null_scores <- list(
  "full (empirical)" = colocalization_per_sample(null_cc, "sample_id", "group", "patient", sets8, pairs, r_test,
                                                 relative = FALSE, tissue_radius = Inf),
  "relative (empirical)" = colocalization_per_sample(null_cc, "sample_id", "group", "patient", sets8, pairs, r_test,
                                                     relative = TRUE, tissue_radius = Inf),
  "composition (model)" = colocalization_per_sample(null_cc, "sample_id", "group", "patient", sets8, pairs, r_test,
                                                    method = "model", n_cores = n_cores, tissue_radius = Inf,
                                                    n_factors = 5, lengthscales = c(10, 15, 25, 50, 100),
                                                    max_iter = 300))
null_res <- do.call(rbind, lapply(names(null_scores), function(s) test_all(null_scores[[s]], s)))
null_res$score <- factor(null_res$score, levels = names(null_scores))

options(repr.plot.width = 9, repr.plot.height = 3.6)
ggplot(null_res, aes(factor(r), -log10(p), fill = score)) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  facet_wrap(~ pair) +
  scale_fill_manual(values = setNames(series_cols[1:3], names(null_scores))) +
  labs(title = "No true difference, but cases have more heterogeneous cellularity",
       subtitle = "bars above the dashed line (p < 0.05) are false positives",
       x = "distance r (µm)", y = "-log10 p (Wilcoxon)", fill = NULL) +
  theme_tut + theme(legend.position = "top")
```

![](figures/segmentation_free_tutorial/fig-05.png)

The **full** pair correlation calls differences that are only
cellularity. The **relative** and **composition** scores stay
calibrated. This is the continuous counterpart of the lesson from the
case-control tutorial, where z-scores tracked image size while `log2_oe`
did not.

> With very few cell types (e.g. 3 gene sets, two of which co-localize)
> the shared niche is hard to tell apart from the cellularity field, and
> `composition` can still give false positives. In that case, fit with
> `offset = "smoothed_total"` and `offset_genes` set to broadly
> expressed reference genes that are not part of the tested pair.

### 5. Real data: Xenium mouse brain

We use the public 10x Genomics dataset *Xenium FF Mouse Brain Coronal
Subset (CTX + HP)* (248-gene panel). Only the transcript table is needed
(183 MB). It is downloaded once into the user cache directory.
[`read_xenium_transcripts()`](https://juninamo.github.io/cohalu/reference/read_xenium_transcripts.md)
handles older outputs that store gene names as binary, filters on
`qv >= 20`, and drops control probes.

Install the R package `arrow` for Parquet input. The saved Xenium
outputs and figures come from an earlier run. The code below now batches
the empirical pair calculations with
[`pcf_matrix()`](https://juninamo.github.io/cohalu/reference/pcf_matrix.md).
Recorded timings apply only to the original run.

``` r

cache <- tools::R_user_dir("COHALU", "cache")
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
pq <- file.path(cache, "Xenium_V1_FF_Mouse_Brain_Coronal_Subset_CTX_HP_transcripts.parquet")
if (!file.exists(pq)) {
  options(timeout = 3600)
  download.file(paste0("https://cf.10xgenomics.com/samples/xenium/1.0.2/",
                       "Xenium_V1_FF_Mouse_Brain_Coronal_Subset_CTX_HP/",
                       "Xenium_V1_FF_Mouse_Brain_Coronal_Subset_CTX_HP_transcripts.parquet"),
                pq, mode = "wb")
}
xtx <- read_xenium_transcripts(pq)
dim(xtx)
length(unique(xtx$gene))
```

1.  9447344
2.  7

248

Marker gene sets for nine brain cell types, all in the panel:

``` r

brain_sets <- list(
  Endothelial = c("Cldn5", "Pecam1", "Kdr", "Emcn", "Adgrl4", "Fgd5", "Cd93", "Nostrin"),
  Astrocyte   = c("Aqp4", "Gfap", "Slc39a12", "Acsbg1", "Ntsr2"),
  Oligo       = c("Opalin", "Gjc3", "Sox10"),
  OPC         = c("Pdgfra", "Gpr17"),
  Microglia   = c("Siglech", "Trem2", "Laptm5", "Cd53", "Ikzf1"),
  SMC         = c("Acta2", "Carmn"),
  VLMC        = c("Dcn", "Col1a1", "Col6a1", "Fmod"),
  Excitatory  = c("Slc17a7", "Neurod6", "Satb2"),
  Inhibitory  = c("Gad1", "Gad2", "Sst", "Pvalb", "Vip", "Lamp5"))
set_of <- setNames(rep(names(brain_sets), lengths(brain_sets)), unlist(brain_sets))

set.seed(1)
mk <- xtx[xtx$gene %in% names(set_of), ]
mk <- mk[sample(nrow(mk), 250000), ]
mk$cell_type <- factor(set_of[mk$gene], levels = names(brain_sets))

options(repr.plot.width = 12, repr.plot.height = 7)
ggplot(mk, aes(x, y)) +
  geom_point(size = 0.03, color = "#2a78d6", alpha = 0.35) +
  facet_wrap(~ cell_type, ncol = 3) +
  coord_equal() + scale_y_reverse() +
  labs(title = "Marker transcripts of nine cell types (subsample)",
       x = "µm", y = "µm") +
  theme_tut + theme(axis.text = element_blank())
```

![](figures/segmentation_free_tutorial/fig-06.png)

Bin the whole section once, retaining all genes for the reference and
the module analysis in Section 7. Compute all 45 pairs of marker sets in
one call. The 4 µm intervals have midpoints at 2, 6, 10, 14, … µm, so
the heatmap at 12 µm interpolates between neighbouring log ratios.

``` r

xb <- bin_transcripts(xtx, bin_size = 4)
xb
nm <- names(brain_sets)
xres <- pcf_matrix(xb, brain_sets, r_max = 90)
xres12 <- do.call(rbind, lapply(split(xres, paste(xres$cluster_i, xres$cluster_j)), function(d)
  data.frame(a = d$cluster_i[1], b = d$cluster_j[1], r = 12,
             log_g_rel = approx(d$r, d$log_g_rel, xout = 12)$y)))
```

``` output
<binned_transcripts> 1361 x 882 bins of 4 (922805 in tissue), 248 genes, 9447344 transcripts
```

``` r

show <- rbind(
  data.frame(pair = "Endothelial-SMC",  subset(xres, cluster_i == "Endothelial" & cluster_j == "SMC")),
  data.frame(pair = "Oligo-OPC",        subset(xres, cluster_i == "Oligo" & cluster_j == "OPC")),
  data.frame(pair = "Endothelial-Microglia", subset(xres, cluster_i == "Endothelial" & cluster_j == "Microglia")),
  data.frame(pair = "Oligo-Excitatory", subset(xres, cluster_i == "Oligo" & cluster_j == "Excitatory")))
show <- show[is.finite(show$log_g_rel), ]
show$pair <- factor(show$pair, levels = unique(show$pair))

options(repr.plot.width = 9, repr.plot.height = 4.2)
ggplot(show, aes(r, log_g_rel, color = pair)) +
  geom_hline(yintercept = 0, color = "grey60") +
  geom_line(linewidth = 1) +
  scale_color_manual(values = setNames(series_cols, levels(show$pair))) +
  labs(title = "Relative cross pair correlation in mouse brain",
       subtitle = "segmentation-free, whole section",
       x = "distance r (µm)", y = "relative log g(r)", color = NULL) +
  theme_tut + theme(legend.position = "right")
```

![](figures/segmentation_free_tutorial/fig-07.png)

The curves match known anatomy: vascular smooth muscle sits on
endothelium, OPCs sit among oligodendrocytes, and oligodendrocytes
(white matter) are segregated from excitatory neurons (grey matter) out
to more than 80 µm. The heatmap shows all pairs at r = 12 µm, about one
cell-to-cell distance:

``` r

h12 <- xres12
h12 <- rbind(h12, transform(h12[h12$a != h12$b, ], a = b, b = a))
h12$a <- factor(h12$a, levels = nm); h12$b <- factor(h12$b, levels = nm)
lim <- max(abs(h12$log_g_rel))

options(repr.plot.width = 7.5, repr.plot.height = 6)
ggplot(h12, aes(a, b, fill = log_g_rel)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f", log_g_rel)), size = 2.8, color = "grey15") +
  scale_fill_gradient2(low = "#2166AC", mid = "grey97", high = "#B2182B", midpoint = 0,
                       limits = c(-lim, lim), name = "relative\nlog g") +
  coord_equal() +
  labs(title = "Segmentation-free co-localization at r = 12 µm", x = NULL, y = NULL) +
  theme_tut + theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
```

![](figures/segmentation_free_tutorial/fig-08.png)

#### Agreement with the segmentation-based analysis

The same dataset comes with Xenium’s cell segmentation (`cell_id`). We
assign each cell the cell type whose markers dominate its transcripts,
run
[`nhood_enrichment()`](https://juninamo.github.io/cohalu/reference/nhood_enrichment.md)
on the cell centroids, and compare its `log2_oe` with the
segmentation-free relative log g for every pair.

``` r

seg <- xtx[xtx$cell_id != -1, ]
cent <- aggregate(cbind(x, y) ~ cell_id, data = seg, FUN = mean)
mk_all <- seg[seg$gene %in% names(set_of), ]
tab <- as.matrix(table(mk_all$cell_id, factor(set_of[mk_all$gene], levels = nm)))
score <- sweep(tab, 2, lengths(brain_sets)[colnames(tab)], "/")
top <- colnames(score)[max.col(score, ties.method = "first")]
clear <- rowSums(tab) >= 3 & apply(score, 1, function(v) { s <- sort(v, TRUE); s[1] >= 2 * s[2] })
ct <- setNames(ifelse(clear, top, "Other"), rownames(tab))
cells <- cent[as.character(cent$cell_id) %in% names(ct), ]
cells$cell_type <- factor(ct[as.character(cells$cell_id)], levels = c(nm, "Other"))
rownames(cells) <- paste0("c", cells$cell_id)
table(cells$cell_type)

ne <- nhood_enrichment(cells, cluster_key = "cell_type", neighbors.k = 10, n_perms = 200, n_jobs = 1, seed = 1)
lo <- ne$log2_oe; dimnames(lo) <- lapply(dimnames(lo), function(v) sub("^Cluster", "", v))
h12u <- xres12
h12u$log2_oe <- mapply(function(a, b) (lo[a, b] + lo[b, a]) / 2, h12u$a, h12u$b)
h12u$kind <- ifelse(h12u$a == h12u$b, "same type", "different types")
rho <- cor(h12u$log_g_rel, h12u$log2_oe, method = "spearman")
rho
```

``` output

Endothelial   Astrocyte       Oligo         OPC   Microglia         SMC 
        623        4353        2827         688         523         288 
       VLMC  Excitatory  Inhibitory       Other 
        437       13935        1656       11098 
```

0.775230566534914

``` r

lab <- subset(h12u, kind == "different types")
lab <- lab[order(-abs(lab$log2_oe)), ][1:6, ]

options(repr.plot.width = 7.5, repr.plot.height = 5.5)
ggplot(h12u, aes(log_g_rel, log2_oe, color = kind)) +
  geom_hline(yintercept = 0, color = "grey75") + geom_vline(xintercept = 0, color = "grey75") +
  geom_point(size = 2.6) +
  ggrepel::geom_text_repel(data = lab, aes(label = paste(a, b, sep = "-")), size = 3, color = "grey25",
                           show.legend = FALSE, min.segment.length = 0) +
  scale_color_manual(values = c("different types" = "#2a78d6", "same type" = "#eb6834")) +
  labs(title = "Segmentation-free vs segmentation-based co-localization",
       subtitle = sprintf("45 cell-type pairs; Spearman rho = %.2f", rho),
       x = "relative log g(12 µm), transcripts", y = "log2_oe, nhood_enrichment on cells", color = NULL) +
  theme_tut + theme(legend.position = "top")
```

![](figures/segmentation_free_tutorial/fig-09.png)

The two approaches rank the pairs similarly. The strongest cross-type
signals agree: vascular SMC–VLMC and endothelial–SMC contacts, and the
segregation of VLMC and oligodendrocytes from neurons. Same-type pairs
sit to the right: at distances below one cell diameter, the
segmentation-free pair correlation also counts transcripts of the
**same** cell, which cell-level analyses exclude. Read cross-type
co-localization at $`r \gtrsim`$ one cell diameter (here about 10–20
µm).

#### The random-feature model on a region

The model is fitted to an 800 × 800 µm region spanning deep cortex,
white matter and hippocampus (8 µm bins, marker genes only). To
reproduce the saved example, the next cell selects markers before
binning. This makes both the mask and the reference marker-dependent.
For a new analysis, pass the full quality-filtered table to
[`bin_transcripts()`](https://juninamo.github.io/cohalu/reference/bin_transcripts.md)
and select the genes there. The following alternative keeps the same
marker panel for counts and uses all transcripts inside the inclusive
crop for the mask.

``` r

cb_full_mask <- bin_transcripts(xtx, bin_size = 8, bbox = c(2600, 3400, 1700, 2500),
                                genes = names(set_of))
```

For an all-gene reference, also omit `genes`. Keep the reference
consistent when comparing samples. The factor labels in the saved figure
give fitted kernel parameters for this run. They cannot establish a
physical interaction range.

``` r

crop <- xtx[xtx$x >= 2600 & xtx$x < 3400 & xtx$y >= 1700 & xtx$y < 2500 & xtx$gene %in% names(set_of), ]
cb <- bin_transcripts(crop, bin_size = 8)
t0 <- Sys.time()
cfit <- fit_spatial_rff(cb, n_factors = 6, lengthscales = c(8, 12, 20, 40, 80, 160),
                        n_features = 64, max_iter = 400)
Sys.time() - t0
cfit
```

``` output
Time difference of 2.077509 mins
```

``` output
<spatial_rff_fit> nb model, 38 genes, 10000 bins, 6 factors
  factor length scales: 8.05, 12.1, 17.6, 36, 80.8, 96.2 
  cellularity field: sd 0.03, length scale 35.4
  convergence: 1 (NEW_X)
```

``` r

ord <- order(cfit$lengthscales)
fields <- do.call(rbind, lapply(ord, function(k) {
  data.frame(cb$coords[, c("x", "y")], value = cfit$field_grid[, paste0("factor", k)],
             factor = sprintf("factor %d (length scale %.0f µm)", k, cfit$lengthscales[k]))
}))
fields$factor <- factor(fields$factor, levels = unique(fields$factor))
top_genes <- vapply(ord, function(k) {
  l <- cfit$L[, k]; paste(names(sort(l, decreasing = TRUE))[1:3], collapse = ", ")
}, "")
top_genes

options(repr.plot.width = 12, repr.plot.height = 7.5)
ggplot(fields, aes(x, y, fill = value)) +
  geom_raster() +
  facet_wrap(~ factor, ncol = 3) +
  scale_fill_gradient2(low = "#2166AC", mid = "grey97", high = "#B2182B", midpoint = 0, name = "field") +
  coord_equal() + scale_y_reverse() +
  labs(title = "Fitted spatial factors, ordered by length scale",
       subtitle = "12-18 µm factors load on vascular genes; 80-96 µm factors follow the grey / white matter boundary",
       x = "µm", y = "µm") +
  theme_tut + theme(axis.text = element_blank())
```

1.  ‘Satb2, Lamp5, Col6a1’
2.  ‘Sst, Cldn5, Ikzf1’
3.  ‘Acta2, Cd93, Cldn5’
4.  ‘Sst, Pvalb, Gad2’
5.  ‘Neurod6, Pvalb, Slc17a7’
6.  ‘Col6a1, Neurod6, Satb2’

![](figures/segmentation_free_tutorial/fig-10.png)

``` r

crop_pcf <- pcf_matrix(cb, brain_sets, r_max = 50, r_step = 8)
agree <- with(subset(crop_pcf, r == 20),
              data.frame(a = cluster_i, b = cluster_j, empirical = log_g_rel))
model_at_20 <- function(method) {
  mapply(function(a, b) {
    rff_pair_correlation(cfit, brain_sets[[a]], brain_sets[[b]], 20,
                         type = "relative", method = method)$log_g
  }, agree$a, agree$b)
}
agree$intensity <- model_at_20("intensity")
agree$gaussian <- model_at_20("gaussian")
agree_long <- rbind(data.frame(agree[, 1:3], model = agree$intensity, method = "intensity (default)"),
                    data.frame(agree[, 1:3], model = agree$gaussian, method = "gaussian"))
aggregate(abs(empirical - model) ~ method, data = agree_long, FUN = mean)

options(repr.plot.width = 9, repr.plot.height = 4.3)
ggplot(agree_long, aes(empirical, model)) +
  geom_abline(slope = 1, intercept = 0, color = "grey60", linetype = "dashed") +
  geom_point(size = 2.2, color = "#2a78d6") +
  facet_wrap(~ method) +
  labs(title = "Model vs empirical relative log g at 20 µm (45 pairs)",
       subtitle = "dashed line = identity", x = "empirical (pcf_matrix)", y = "model (rff_pair_correlation)") +
  theme_tut
```

| method              | abs(empirical - model) |
|---------------------|------------------------|
| \<chr\>             | \<dbl\>                |
| gaussian            | 1.33867127             |
| intensity (default) | 0.06571323             |

A data.frame: 2 × 2 {.table .dataframe}

![](figures/segmentation_free_tutorial/fig-11.png)

With `method = "intensity"` the model reproduces the empirical estimate.
The closed-form Gaussian value is far off on real tissue: vessels and
meninges are sparse, line-like structures whose log-intensity is not
Gaussian.

### 6. Practical guidance

1.  **Start model-free.** Use `pcf_cross(relative = TRUE)` for a single
    pair,
    [`pcf_matrix()`](https://juninamo.github.io/cohalu/reference/pcf_matrix.md)
    for many pairs and `colocalization_per_sample(method = "empirical")`
    for multiple samples. Check pair counts, the tissue mask and the
    reference panel before comparing curves.
2.  **Read cross-type co-localization at $`r \gtrsim`$ one cell
    diameter.** At shorter distances, transcripts of the same cell
    dominate.
3.  **Compare groups at the patient level.** Use
    `compare_groups(..., pair_keys = c("cluster_i", "cluster_j", "r"))`.
    With several sections per patient, apply
    [`summarize_by_patient()`](https://juninamo.github.io/cohalu/reference/summarize_by_patient.md)
    or use `method = "lmm"` with `patient_key`, as in the case-control
    tutorial.
4.  **Use the model for composition.**
    `rff_pair_correlation(type = "composition")` removes the fitted
    cellularity field. With few cell types, consider
    `offset = "smoothed_total"` with independent reference genes for
    composition analysis.
5.  **Check scale estimates separately.** Profile a factor by held-out
    likelihood on a fit with the default area offset, such as `fit` from
    Section 3. Profiling can take several refits.

``` r

pr <- rff_lengthscale_profile(fit, b, factors = 1, ls_grid = c(5, 10, 20, 40, 80))
pr$summary[, c("factor", "lengthscale", "lower", "upper", "identifiable", "reach")]
```

Read estimates with `identifiable = FALSE` as bounds. Check uncertainty
and repeat the fit and profile at several bin sizes. The `reach` column
uses
[`rff_reach()`](https://juninamo.github.io/cohalu/reference/rff_reach.md)
with an assumed decay kernel. Use it to rank well-resolved spatial
scales and validate any proposed physical distances independently.

### 7. Without gene sets: co-localized transcript modules

The analyses above need gene sets, and assume that every gene in a set
marks that population.
[`colocalization_gene_matrix()`](https://juninamo.github.io/cohalu/reference/colocalization_gene_matrix.md)
works gene by gene: for every pair of genes it counts transcript pairs
within `radius` and divides by the number expected if gene labels were
shuffled over the fixed transcript positions (log2 O/E; cellularity
cancels).
[`colocalization_modules()`](https://juninamo.github.io/cohalu/reference/colocalization_modules.md)
clusters genes that co-localize with one another, and
[`module_enrichment()`](https://juninamo.github.io/cohalu/reference/module_enrichment.md)
interprets each module with any gene sets (pathways or cell-type
markers; hypergeometric test, BH).
[`module_enrichr()`](https://juninamo.github.io/cohalu/reference/module_enrichr.md)
sends module gene names to the Enrichr web service (needs the enrichR
package and internet access).

First the simulated tissue from section 2, where the three gene sets are
known:

``` r

Msim <- colocalization_gene_matrix(b, radius = 12)
mods_sim <- colocalization_modules(Msim, n_modules = 3)
mods_sim$summary
module_enrichment(mods_sim, sets)
```

| module  | size    | mean_oe   | top_genes               |
|---------|---------|-----------|-------------------------|
| \<chr\> | \<int\> | \<dbl\>   | \<chr\>                 |
| M1      | 5       | 0.9272278 | A_3, A_5, A_1, A_2, A_4 |
| M2      | 5       | 0.8726565 | B_2, B_5, B_4, B_3, B_1 |
| M3      | 5       | 0.4027856 | C_3, C_4, C_1, C_2, C_5 |

A data.frame: 3 × 4 {.table .dataframe}

|  | module | gene_set | overlap | module_size | set_size | odds_ratio | p | padj | genes |
|----|----|----|----|----|----|----|----|----|----|
|  | \<chr\> | \<chr\> | \<int\> | \<int\> | \<int\> | \<dbl\> | \<dbl\> | \<dbl\> | \<chr\> |
| 1 | M1 | A | 5 | 5 | 5 | 231 | 0.0003330003 | 0.000999001 | A_3, A_5, A_1, A_2, A_4 |
| 5 | M2 | B | 5 | 5 | 5 | 231 | 0.0003330003 | 0.000999001 | B_2, B_5, B_4, B_3, B_1 |
| 9 | M3 | C | 5 | 5 | 5 | 231 | 0.0003330003 | 0.000999001 | C_3, C_4, C_1, C_2, C_5 |

A data.frame: 3 × 9 {.table .dataframe}

Then all 248 genes of the mouse brain section (4 µm bins from section
5). The marker gene sets are used only to interpret the modules, not to
find them.

``` r

t0 <- Sys.time()
Mb <- colocalization_gene_matrix(xb, radius = 20, min_count = 200)
difftime(Sys.time(), t0, units = "secs")
mods_b <- colocalization_modules(Mb, n_modules = 14, min_size = 3)
mods_b$summary
en_b <- module_enrichment(mods_b, brain_sets)
subset(en_b, padj < 0.05)[, c("module", "gene_set", "overlap", "module_size", "padj", "genes")]
```

``` output
Time difference of 36.92203 secs
```

| module | size | mean_oe | top_genes |
|----|----|----|----|
| \<chr\> | \<int\> | \<dbl\> | \<chr\> |
| M1 | 48 | 1.0020395 | Igf2, Slc13a4, Dcn, Cyp1b1, Col1a1, Fmod, Aldh1a2, Acta2 |
| M2 | 43 | 0.9106521 | Ndst4, Npy2r, Slc44a5, Pip5k1b, Trpc4, Cpne6, Rasl10a, Dpyd |
| M3 | 42 | 0.4737585 | Nxph3, Gadd45a, Arhgap25, Rspo2, Rprm, Trbc2, Myl4, Rxfp1 |
| M4 | 28 | 1.2089635 | Chat, Tacr1, Sncg, Nwd2, Kctd8, Necab2, Calb2, Nrp2 |
| M5 | 24 | 0.4540791 | Rspo1, Kcnh5, Cbln4, Myo16, Tmem132d, Pdzrn3, Prr16, Lamp5 |
| M6 | 24 | 0.6625122 | Cort, Sst, Gad2, Gad1, Rab3b, Pvalb, Pthlh, Kcnmb2 |
| M7 | 16 | 0.4964736 | Sox10, Opalin, Gjc3, Gpr17, Adamtsl1, Sema3d, Vwc2l, Sema6a |
| M8 | 8 | 1.7045032 | Cd300c2, Ikzf1, Spi1, Cd53, Trem2, Siglech, Laptm5, Cd68 |
| M9 | 8 | 0.9186085 | Nts, Pdyn, Penk, Ppp1r1b, Pde7b, Meis2, Mapk4, Unc13c |
| M10 | 3 | 0.1577920 | Ntsr2, Acsbg1, Gli3 |

A data.frame: 10 × 4 {.table .dataframe}

|  | module | gene_set | overlap | module_size | padj | genes |
|----|----|----|----|----|----|----|
|  | \<chr\> | \<chr\> | \<int\> | \<int\> | \<dbl\> | \<chr\> |
| 77 | M8 | Microglia | 5 | 8 | 6.713858e-07 | Ikzf1, Cd53, Trem2, Siglech, Laptm5 |
| 1 | M1 | Endothelial | 8 | 48 | 5.362878e-05 | Cd93, Kdr, Pecam1, Fgd5, Emcn, Cldn5, Adgrl4, Nostrin |
| 63 | M6 | Inhibitory | 5 | 24 | 9.527572e-04 | Sst, Gad2, Gad1, Pvalb, Vip |
| 66 | M7 | Oligo | 3 | 16 | 5.016930e-03 | Sox10, Opalin, Gjc3 |
| 11 | M10 | Astrocyte | 2 | 3 | 1.748759e-02 | Ntsr2, Acsbg1 |

A data.frame: 5 × 6 {.table .dataframe}

``` r

ord <- mods_b$tree$order; gn <- rownames(Mb)[ord]
hm <- expand.grid(i = factor(gn, levels = rev(gn)), j = factor(gn, levels = gn))
hm$v <- Mb[cbind(as.character(hm$i), as.character(hm$j))]
options(repr.plot.width = 7, repr.plot.height = 7)
ggplot(hm, aes(j, i, fill = pmax(pmin(v, 2), -2))) + geom_raster() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "log2 O/E") +
  coord_equal() + labs(title = "Mouse brain: 248 genes clustered without gene sets", x = NULL, y = NULL) +
  theme_minimal() + theme(axis.text = element_blank(), panel.grid = element_blank())
```

![](figures/segmentation_free_tutorial/fig-12.png)

``` r

sessionInfo()
```

``` output
R version 4.3.2 (2023-10-31)
Platform: aarch64-apple-darwin20 (64-bit)
Running under: macOS 26.3.1

Matrix products: default
BLAS:   /Library/Frameworks/R.framework/Versions/4.3-arm64/Resources/lib/libRblas.0.dylib 
LAPACK: /Library/Frameworks/R.framework/Versions/4.3-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.11.0

locale:
[1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8

time zone: Asia/Tokyo
tzcode source: internal

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
[1] patchwork_1.1.3       ggplot2_3.4.4         cohalu_0.99.3
[4] testthat_3.2.1       

loaded via a namespace (and not attached):
  [1] RColorBrewer_1.1-3     rstudioapi_0.15.0      jsonlite_2.0.0        
  [4] magrittr_2.0.3         spatstat.utils_3.1-2   farver_2.1.1          
  [7] fs_1.6.3               vctrs_0.6.5            ROCR_1.0-11           
 [10] Cairo_1.6-2            memoise_2.0.1          spatstat.explore_3.3-4
 [13] base64enc_0.1-3        htmltools_0.5.7        usethis_2.2.2         
 [16] sctransform_0.4.1      parallelly_1.36.0      KernSmooth_2.23-22    
 [19] htmlwidgets_1.6.4      desc_1.4.3             ica_1.0-3             
 [22] plyr_1.8.9             plotly_4.10.3          zoo_1.8-12            
 [25] cachem_1.0.8           uuid_1.1-1             igraph_1.6.0          
 [28] mime_0.12              lifecycle_1.0.4        pkgconfig_2.0.3       
 [31] Matrix_1.6-5           R6_2.5.1               fastmap_1.1.1         
 [34] fitdistrplus_1.1-11    future_1.33.1          shiny_1.8.0           
 [37] digest_0.6.33          colorspace_2.1-0       rprojroot_2.0.4       
 [40] Seurat_5.2.1           tensor_1.5             RSpectra_0.16-1       
 [43] irlba_2.3.5.1          pkgload_1.3.3          labeling_0.4.3        
 [46] progressr_0.14.0       spatstat.sparse_3.1-0  httr_1.4.7            
 [49] polyclip_1.10-6        abind_1.4-5            compiler_4.3.2        
 [52] remotes_2.4.2.1        bit64_4.0.5            withr_2.5.2           
 [55] fastDummies_1.7.3      pkgbuild_1.4.3         MASS_7.3-60           
 [58] sessioninfo_1.2.2      tools_4.3.2            lmtest_0.9-40         
 [61] httpuv_1.6.13          future.apply_1.11.1    goftest_1.2-3         
 [64] glue_1.6.2             nlme_3.1-163           promises_1.2.1        
 [67] grid_4.3.2             pbdZMQ_0.3-10          Rtsne_0.17            
 [70] cluster_2.1.4          reshape2_1.4.4         generics_0.1.3        
 [73] gtable_0.3.4           spatstat.data_3.1-4    tidyr_1.3.0           
 [76] data.table_1.16.0      sp_2.1-2               spatstat.geom_3.3-5   
 [79] RcppAnnoy_0.0.21       ggrepel_0.9.4          RANN_2.6.1            
 [82] pillar_1.11.0          stringr_1.5.1          spam_2.10-0           
 [85] IRdisplay_1.1          RcppHNSW_0.5.0         later_1.3.2           
 [88] splines_4.3.2          dplyr_1.1.4            moments_0.14.1        
 [91] lattice_0.21-9         bit_4.0.5              survival_3.5-7        
 [94] deldir_2.0-2           tidyselect_1.2.0       miniUI_0.1.1.1        
 [97] pbapply_1.7-2          gridExtra_2.3          scattermore_1.2       
[100] brio_1.1.4             devtools_2.4.5         matrixStats_1.2.0     
[103] stringi_1.8.3          lazyeval_0.2.2         evaluate_0.23         
[106] codetools_0.2-19       tibble_3.2.1           cli_3.6.2             
[109] uwot_0.1.16            IRkernel_1.3.2         arrow_17.0.0.1        
[112] xtable_1.8-4           reticulate_1.35.0      repr_1.1.6            
[115] munsell_0.5.0          Rcpp_1.0.11            globals_0.16.2        
[118] spatstat.random_3.3-2  png_0.1-8              spatstat.univar_3.1-2 
[121] parallel_4.3.2         ellipsis_0.3.2         assertthat_0.2.1      
[124] dotCall64_1.1-1        profvis_0.3.8          urlchecker_1.0.1      
[127] listenv_0.9.0          viridisLite_0.4.2      scales_1.3.0          
[130] ggridges_0.5.5         SeuratObject_5.0.2     purrr_1.0.2           
[133] crayon_1.5.2           rlang_1.1.2            cowplot_1.1.2         
```
