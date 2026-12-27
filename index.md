# COHALU

**CO-localization, Hotspots And sample-Level Units** (read *koharu*,
小春).

> COHALU is the updated version of **spatialCooccur**, renamed in
> v0.99.3. Function names and arguments are unchanged: replace
> [`library(spatialCooccur)`](https://rdrr.io/r/base/library.html) with
> [`library(cohalu)`](https://juninamo.github.io/cohalu/).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.17498341.svg)](https://doi.org/10.5281/zenodo.17498341)
[![Website](https://img.shields.io/badge/docs-juninamo.github.io%2Fcohalu-4a3aa7)](https://juninamo.github.io/cohalu/)

COHALU is an R package for analyzing spatial co-occurrence and
neighborhood interactions in spatial transcriptomics data. It quantifies
whether cell types sit together more (or less) often than expected by
chance, maps where they meet, **compares these scores between patient
groups** with statistics that treat the patient as the unit of analysis,
and (experimentally) measures co-localization **directly from transcript
coordinates** without cell segmentation.

**Documentation, tutorials and function reference:
<https://juninamo.github.io/cohalu/>**

## Installation

``` r

# install.packages("devtools")
devtools::install_github("juninamo/cohalu")
```

## Tutorials

| Tutorial | What it covers |
|----|----|
| [Simulation data: SNA & sCLS](https://juninamo.github.io/cohalu/articles/SNA_tutorial_simulation.html) | Neighborhood enrichment and the local co-localization score on simulated tissue |
| [10x Xenium data: SNA & sCLS](https://juninamo.github.io/cohalu/articles/SNA_tutorial_10Xdata.html) | The same analyses on public Xenium human breast and mouse brain data |
| [Case-control comparison](https://juninamo.github.io/cohalu/articles/case_control_tutorial.html) | Several images per patient: choosing the score, patient-level tests (Wilcoxon / LMM / blocked permutation), pseudoreplication, covariates, power |
| [Segmentation-free co-localization](https://juninamo.github.io/cohalu/articles/segmentation_free_tutorial.html) (experimental) | Cross pair correlation of marker transcripts, a random-feature log-Gaussian Cox process model, case-control testing, Xenium mouse brain |
| [Algorithm reference](https://juninamo.github.io/cohalu/articles/algorithms.html) | The mathematics behind every core function |

The notebooks behind these pages are in
[`vignettes/`](https://juninamo.github.io/cohalu/vignettes/).

## Features

**Single-sample analysis**

- Simulate spatial layouts with a planted interaction:
  [`generate_sim()`](https://juninamo.github.io/cohalu/reference/generate_sim.md)
- Neighborhood enrichment with a label-permutation null:
  [`nhood_enrichment()`](https://juninamo.github.io/cohalu/reference/nhood_enrichment.md)
  returns `log2_oe` = log2(observed / expected), centred on the shuffles
  (effect size, 0 without interaction for any cell number), and a
  within-sample test per pair with max-T family-wise adjustment
  (`padj`);
  [`plot_nhood_heatmap()`](https://juninamo.github.io/cohalu/reference/plot_nhood_heatmap.md)
  shows both. Directional statistics (`contact`, `dominance`; row =
  centre cell type) tell “A is surrounded by B” apart from “B is
  surrounded by A”, which the symmetric pair-level O/E cannot
- Radius-based co-occurrence ratio:
  [`calc_co_occurrence_for_radius()`](https://juninamo.github.io/cohalu/reference/calc_co_occurrence_for_radius.md)
  /
  [`compute_co_occurrence_ratio()`](https://juninamo.github.io/cohalu/reference/compute_co_occurrence_ratio.md)
- Local co-localization:
  [`cooccur_local_oe()`](https://juninamo.github.io/cohalu/reference/cooccur_local_oe.md)
  counts A-B pairs around each cell, divides by their exact expectation
  under label permutation and smooths with a Gaussian kernel
  (abundance-adjusted local log2 O/E, optional permutation hotspots, O(n
  k)); the original diffusion sCLS is kept as
  [`cooccur_local()`](https://juninamo.github.io/cohalu/reference/cooccur_local.md)
- Connected interaction spots:
  [`search_interaction_spot()`](https://juninamo.github.io/cohalu/reference/search_interaction_spot.md)

**Multi-sample / disease-group comparison**

- Per-image scores for Seurat objects, lists of Seurat objects or plain
  tables:
  [`nhood_enrichment_per_sample()`](https://juninamo.github.io/cohalu/reference/nhood_enrichment_per_sample.md),
  [`cooccur_ratio_per_sample()`](https://juninamo.github.io/cohalu/reference/cooccur_ratio_per_sample.md),
  [`cooccur_local_per_sample()`](https://juninamo.github.io/cohalu/reference/cooccur_local_per_sample.md),
  [`interaction_spot_per_sample()`](https://juninamo.github.io/cohalu/reference/interaction_spot_per_sample.md);
  [`summarize_by_patient()`](https://juninamo.github.io/cohalu/reference/summarize_by_patient.md)
  averages images within patients
- [`compare_groups()`](https://juninamo.github.io/cohalu/reference/compare_groups.md):
  Wilcoxon (exact for small samples), Welch’s *t*, linear mixed model
  with the patient as a random intercept
  (`value ~ group + covariates + (1 | patient)`; `lme4`, Satterthwaite
  df via `lmerTest`), patient-blocked permutation, and paired designs
  such as pre- vs post-treatment (`method = "signrank"`, within-patient
  permutation); warns on pseudoreplication
- [`associate_continuous()`](https://juninamo.github.io/cohalu/reference/associate_continuous.md):
  association with a continuous clinical variable (CRP, disease
  activity, age) with the patient as the unit (Spearman, linear model
  with covariates, linear mixed model with a random patient intercept,
  permutation)
- Plots:
  [`plot_group_delta_heatmap()`](https://juninamo.github.io/cohalu/reference/plot_group_delta_heatmap.md),
  [`plot_pair_boxplot()`](https://juninamo.github.io/cohalu/reference/plot_pair_boxplot.md),
  [`plot_volcano_groups()`](https://juninamo.github.io/cohalu/reference/plot_volcano_groups.md)

**Segmentation-free analysis of transcript coordinates (experimental)**

- [`read_xenium_transcripts()`](https://juninamo.github.io/cohalu/reference/read_xenium_transcripts.md),
  [`bin_transcripts()`](https://juninamo.github.io/cohalu/reference/bin_transcripts.md)
- Model-free cross pair correlation of gene sets:
  [`pcf_cross()`](https://juninamo.github.io/cohalu/reference/pcf_cross.md),
  [`pcf_matrix()`](https://juninamo.github.io/cohalu/reference/pcf_matrix.md);
  the relative version is the transcript-level counterpart of `log2_oe`;
  [`plot_pcf()`](https://juninamo.github.io/cohalu/reference/plot_pcf.md)
  visualizes distance-dependent curves and can hide annuli with too few
  expected pairs
- Random-feature log-Gaussian Cox process factor model after Gundersen,
  Zhang & Engelhardt (AISTATS 2021):
  [`fit_spatial_rff()`](https://juninamo.github.io/cohalu/reference/fit_spatial_rff.md),
  [`rff_pair_correlation()`](https://juninamo.github.io/cohalu/reference/rff_pair_correlation.md);
  [`rff_fields()`](https://juninamo.github.io/cohalu/reference/rff_fields.md)
  returns the fitted latent fields (cellularity and factors) per cell,
  transcript or any point; residual factors beyond known structure with
  [`rff_offset()`](https://juninamo.github.io/cohalu/reference/rff_offset.md) +
  `fit_spatial_rff(offset = , ard = )`, tested by
  [`rff_factor_test()`](https://juninamo.github.io/cohalu/reference/rff_factor_test.md)
- [`colocalization_per_sample()`](https://juninamo.github.io/cohalu/reference/colocalization_per_sample.md)
  feeds
  [`compare_groups()`](https://juninamo.github.io/cohalu/reference/compare_groups.md)
- Unsupervised, gene-level:
  [`colocalization_gene_matrix()`](https://juninamo.github.io/cohalu/reference/colocalization_gene_matrix.md)
  (gene x gene log2 O/E of transcript pairs within a radius),
  [`colocalization_modules()`](https://juninamo.github.io/cohalu/reference/colocalization_modules.md)
  (co-localizing gene modules; `method = "profile"` groups genes by
  co-localization profile),
  [`colocalization_submodules()`](https://juninamo.github.io/cohalu/reference/colocalization_submodules.md)
  (split a large module into sub-populations),
  [`module_enrichment()`](https://juninamo.github.io/cohalu/reference/module_enrichment.md)
  (any pathways or marker lists) and
  [`module_enrichr()`](https://juninamo.github.io/cohalu/reference/module_enrichr.md)
  (enrichR)

*When to use the residual RFLVM.* It is a discovery-and-transfer tool:
use
[`rff_programs()`](https://juninamo.github.io/cohalu/reference/rff_programs.md)
to find multi-gene spatial programs beyond known structure without
pre-specifying genes or structures, calibrate every call against
negative-control regions of the same tissue
([`rff_control_reference()`](https://juninamo.github.io/cohalu/reference/rff_control_reference.md);
the gene-shift test alone calls almost everything on real data), and
validate programs by
[`rff_transfer_test()`](https://juninamo.github.io/cohalu/reference/rff_transfer_test.md)
on held-out patients or cohorts. Expect cell-type / sub-lineage
residuals unless the offset is rich (inspect with
[`rff_report()`](https://juninamo.github.io/cohalu/reference/rff_report.md)),
report reach only as ranks
([`rff_reach()`](https://juninamo.github.io/cohalu/reference/rff_reach.md)),
and prefer supervised tools (per-gene GLM on distance, C-SIDE,
[`pcf_cross()`](https://juninamo.github.io/cohalu/reference/pcf_cross.md))
for known questions. See the article [When to use the residual
RFLVM](https://juninamo.github.io/cohalu/articles/rflvm_when_to_use.html).

## How COHALU fits with related tools

Spatial transcriptomics now has excellent tools for discovering
structure directly from the data. COHALU is designed to sit next to them
and focuses on one question: **how strongly do two defined cell
populations or gene programmes co-localize, at which distance, and does
this differ between groups of patients?**

| Tool | Primary focus |
|----|----|
| [FICTURE](https://github.com/seqscope/ficture) (Si *et al.*, *Nat Methods* 2024) | Segmentation-free inference of spatial factors at submicron, pixel-level resolution with a multilayer Dirichlet model; scales to billions of transcripts |
| [punkst](https://github.com/Yichen-Si/punkst) | Scalable toolkit implementing the FICTURE pixel-level factor pipeline and preparing results for visualization |
| [MultiScale_ComplementMacrophage](https://github.com/fanzhanglab/MultiScale_ComplementMacrophage) (Guo *et al.*, in submission) | Spatial neighbourhood-based regression of gene-level associations (Gaussian-kernel neighbourhood exposure, adjusted for self expression and cell density) to define complement-associated niches in RA synovium |
| **COHALU** | Calibrated co-localization between labelled populations (cells, transcripts or factors) and **patient-level comparison across groups** |

What COHALU adds:

- **Interpretable effect sizes.** Cell neighbourhood enrichment uses
  label permutations at fixed positions. Relative transcript pair
  correlation approximates observed / expected under random labelling in
  large samples when the reference includes all transcripts.

- **Distance as an explicit axis.**
  [`pcf_matrix()`](https://juninamo.github.io/cohalu/reference/pcf_matrix.md)
  reuses each gene set’s FFT across pairs to show how co-localization
  changes with distance.

- **Where, not only whether.**
  [`cooccur_local_oe()`](https://juninamo.github.io/cohalu/reference/cooccur_local_oe.md)
  maps local O/E and permutation hotspots for any pair.

- **Case-control and paired designs.**
  [`compare_groups()`](https://juninamo.github.io/cohalu/reference/compare_groups.md)
  treats the patient as the unit (exact Wilcoxon, mixed models, blocked
  permutation, signed-rank and sign-flip for pre / post treatment), with
  power guidance and a pseudoreplication warning.

- **Cells, transcripts or factors as input.** The same statistics run on
  segmented cell types, on marker transcripts without segmentation, or
  on any labelled points, for example pixel-level factors from FICTURE /
  punkst:

  ``` r

  # px: pixel-level factor output with coordinates and the top factor
  b <- bin_transcripts(px, bin_size = 4, x_col = "X", y_col = "Y", gene_col = "K1")
  pcf_matrix(b, list(F1 = "1", F2 = "2", F3 = "3"), r_max = 100)
  ```

- **A generative model when needed.**
  [`fit_spatial_rff()`](https://juninamo.github.io/cohalu/reference/fit_spatial_rff.md)
  fits a random-feature log-Gaussian Cox process (Gundersen, Zhang &
  Engelhardt, AISTATS 2021) that separates cellularity from composition
  and, with an offset of known structure, finds residual gene programs
  to validate by transfer to new data. Fitted length scales can stay
  close to their starting values. Use
  [`rff_lengthscale_profile()`](https://juninamo.github.io/cohalu/reference/rff_lengthscale_profile.md)
  to check which scales the data can resolve.

## Validation

Every module is checked on simulated positive controls (a planted
interaction or group difference) and negative controls (nothing
planted), repeated over many tissues or studies.

![](reference/figures/validation_calibration.png)

*Neighbourhood enrichment on 500 random tissues (100 per number of cell
types): log2 O/E stays at 0 (grey: before centring on the shuffles),
each pair gives 5% false positives, and the max-T adjusted `padj` keeps
the chance of any false pair at or below 5% for 3 to 25 cell types (mean
and 95% CI).*

| Check | Setting | Result |
|----|----|----|
| Neighbourhood enrichment, negative control | random tissues, 3–25 cell types (even or 1–30% abundance) | log2 O/E 95% CI includes 0; per-pair false positives ≈ 5%; any pair with `padj` \< 0.05 in ≤ 6% of tissues (BH: up to 12%) |
| Neighbourhood enrichment, directional (`contact`, `dominance`), negative control | random tissues, 3–10 cell types (3–30% abundance), 100–400 tissues | per ordered pair 3.6–5.1% false positives; any ordered pair with `*_padj` \< 0.05 in 3–6% of tissues (95% CI includes 5%) |
| Neighbourhood enrichment, positive control | B placed 5–100 µm from A, 20 tissues per distance | planted pair log2 O/E ≈ 0.3–0.4 up to 20 µm and `padj` \< 0.05 in 90–100% of tissues; 95% CI includes 0 from 40 µm |
| Local O/E, negative control | only the abundance of A and B changes (3–24%) | section O/E 95% CI includes 0; ≤ 5% of cells with p \< 0.05; no FDR hits in 80 tissues |
| Local O/E, positive control | ring of B around a disc of A | 74% of ring cells are hotspots, 0% far away |
| Group comparison, negative controls | 200 studies each: no difference, or 4× larger images | 3–4.5% false positives (mixed model, patient-level Wilcoxon) |
| Pseudoreplication | images treated as independent | 13.8% false positives vs ≈ 5% with patient-aware tests |
| Segmentation-free | shared niche field / cellularity-only difference | relative g follows the truth; calibrated when only cellularity differs |

**Compute cost** (one core of an Apple M3 Max, R 4.3.2; RA synovium,
Xenium 5K):

| Task | Size | Time | Peak memory |
|----|----|----|----|
| [`nhood_enrichment()`](https://juninamo.github.io/cohalu/reference/nhood_enrichment.md), 100 shuffles | 18k / 63k / 100k / 140k cells | 3 / 11 / 17 / 24 s | 0.7–1.4 GB |
| [`cooccur_local_oe()`](https://juninamo.github.io/cohalu/reference/cooccur_local_oe.md), no / 99 shuffles | 140k cells | 1.4 s / 15 s | 1.6 GB |
| [`compare_groups()`](https://juninamo.github.io/cohalu/reference/compare_groups.md) | 34 sections × 105 pairs | 0.2 s (signed-rank), 1.7 s (mixed model) | \< 0.6 GB |
| [`read_xenium_transcripts()`](https://juninamo.github.io/cohalu/reference/read_xenium_transcripts.md) + [`pcf_matrix()`](https://juninamo.github.io/cohalu/reference/pcf_matrix.md) | 1 section, 8 marker sets, 1.8M transcripts | 40 s | 5.5 GB (reading the 5K parquet) |
| [`fit_spatial_rff()`](https://juninamo.github.io/cohalu/reference/fit_spatial_rff.md), 6 factors | 1 mm × 1 mm | 2.9 min | 5.5 GB |

> **Note for users of versions \<= 0.99.1.** Version 0.99.2 fixes the
> permutation null of
> [`nhood_enrichment()`](https://juninamo.github.io/cohalu/reference/nhood_enrichment.md)
> (same-type z-scores were inflated) and the diffusion of
> [`cooccur_local()`](https://juninamo.github.io/cohalu/reference/cooccur_local.md)
> for `maxnsteps > 1`. Results from earlier versions are not directly
> comparable; see [NEWS](https://juninamo.github.io/cohalu/NEWS.md).

## Quick start

### 1. Spatial Neighborhood Analysis (SNA)

``` r

library(cohalu)
df <- generate_sim(close_ratio = 0.9, n_types = 6, max_loc = 450, n_cells = 1500,
                   test_type = "distribute", distance_param = 10, seed = 1)
df$label <- sub("cell_type_", "Type ", df$cell_type)

res <- nhood_enrichment(df, cluster_key = "label", neighbors.k = 6,
                        n_perms = 199, seed = 1, n_jobs = 1)
res$log2_oe   # effect size for comparing samples
res$padj      # within-sample significance, max-T adjusted over all pairs
plot_nhood_heatmap(res)
plot_nhood_heatmap(res, value = "contact")
```

![Simulated Type 1 and Type 2 cells show enrichment and high contact in
both directions.](reference/figures/nhood_heatmaps.png)

In this simulation the Type 1–Type 2 pair has a log2 O/E of 0.74. Read
the contact plot by row. Of Type 1 cells, 80.1% have a Type 2 neighbour.
In the reverse direction the share is 89.1%. Stars mark max-T adjusted
p-values. With more than 15 types, use `show_values = TRUE` to display
numbers alongside the stars.

### 2. Local co-localization (where do A and B meet?)

``` r

rownames(df) <- paste0("cell", seq_len(nrow(df)))
lo <- cooccur_local_oe(df, cluster_x = "cell_type_1", cluster_y = "cell_type_2",
                       radius = 30, n_perms = 99)
attr(lo, "section_log2_oe")   # whole-section effect size
head(lo)                       # per-cell local_log2_oe, p, padj (hotspots)
```

### 3. Comparing patient groups

``` r

df_groups <- generate_sim_groups(
  n_samples_per_group = 6, n_images_per_patient = 3,
  group_close_ratio = list(case = 0.8, control = 0.2),
  n_types = 5, n_cells = 400, test_type = "distribute", distance_param = 15
)
per_image <- nhood_enrichment_per_sample(
  df_groups, sample_key = "sample_id", group_key = "group",
  cluster_key = "cell_type", patient_key = "patient",
  neighbors.k = 20, n_perms = 100, n_jobs = 1
)

# images are nested in patients: use a mixed model (or aggregate first
# with summarize_by_patient() and use method = "wilcox")
res <- compare_groups(per_image, value = "log2_oe", method = "lmm",
                      patient_key = "patient", ref_group = "control",
                      symmetric = TRUE)
head(res)
plot_volcano_groups(res, label_top = 5)
```

### 4. Segmentation-free co-localization (experimental)

Try the complete workflow on a simulated square tissue with a shared
niche for A and B.

``` r

library(cohalu)
tx <- simulate_transcripts(size = 400, rate = 0.02, coloc = c(A = 0.8, B = 0.8), seed = 101)
truth <- attr(tx, "truth")
sets <- split(truth$genes, truth$set_of)
b <- bin_transcripts(tx, bin_size = 4, tissue_radius = Inf)
pcf <- pcf_matrix(b, sets, r_max = 60)
plot_pcf(pcf, pairs = c("A x B", "A x C"), min_expected = 30)
```

![Relative log pair correlation for A–B and A–C over distance in
micrometres](reference/figures/pcf_example.png)

Relative log pair correlation for A–B and A–C over distance in
micrometres

The default `log_g_rel` is a natural log ratio. Zero means the pair
follows the reference at that distance. Here A–B exceeds A–C at short
range but falls below zero because strong within-set clustering raises
the all-gene reference. Use `value = "log_g"` for the full curve.
Inspect `observed_pairs`, `expected_pairs` and `n_lags` for sparse
annuli. The example threshold of 30 filters the display by expected pair
count and has no significance level.

For Xenium, install **arrow** for Parquet input. Choose markers present
in your panel. This example uses mouse brain genes.

``` r

marker_sets <- list(Endothelial = c("Cldn5", "Pecam1"), SMC = c("Acta2", "Carmn"))
xtx <- read_xenium_transcripts("path/to/xenium_outs", extra_columns = FALSE)
xb <- bin_transcripts(xtx, bin_size = 4)
xpcf <- pcf_matrix(xb, marker_sets, r_max = 100)
plot_pcf(xpcf, pairs = "Endothelial x SMC")

# Discover modules across the full panel
M    <- colocalization_gene_matrix(xb, radius = 20, top_n = 300)
mods <- colocalization_modules(M, n_modules = 15)
module_enrichment(mods, marker_sets)
```

By default, all binned genes define the reference. For a marker-only
reference, set `reference = unlist(marker_sets)` in
[`pcf_matrix()`](https://juninamo.github.io/cohalu/reference/pcf_matrix.md).
If you only need marker counts, passing `genes = unlist(marker_sets)` to
[`bin_transcripts()`](https://juninamo.github.io/cohalu/reference/bin_transcripts.md)
retains the tissue mask from all quality-filtered transcripts in the
crop. Filtering genes at read time also restricts the mask. For large
sections, use `bbox = c(xmin, xmax, ymin, ymax)` at read time to limit
memory while retaining all genes in the region.

## How the methods work

- Neighbourhood enrichment
  ([`nhood_enrichment()`](https://juninamo.github.io/cohalu/reference/nhood_enrichment.md))

![](reference/figures/method_nhood.png)

  

- Local co-localization and hotspots
  ([`cooccur_local_oe()`](https://juninamo.github.io/cohalu/reference/cooccur_local_oe.md))

![](reference/figures/method_local.png)

  

The JCI Insight paper below used an earlier version of these methods
(neighbourhood enrichment reported as z-scores, and a random-walk
co-localization score). Since 0.99.3 the package reports log2 O/E with
permutation-based multiple-testing correction and the local O/E; see
[NEWS](https://juninamo.github.io/cohalu/news/index.html).

## 📝 Citation

Jun Inamo, Roselyn Fierkens, Michael R. Clay, Anna Helena Jonsson, Clara
Lin, Kari Hayes, Nathan Rogers, Heather Leach, Kentaro Yomogida.
**Spatial transcriptomics reveals immune–stromal crosstalk within the
synovium of patients with juvenile idiopathic arthritis**. [*JCI
Insight*
2026;11(1):e198074](https://doi.org/10.1172/jci.insight.198074).
<doi:%5B10.1172/jci.insight.198074>\](<https://doi.org/10.1172/jci.insight.198074>)
Jun Inamo, Kazuoto Hiramoto, Hajime Inokuchi, Masatoshi Kawai, Kazuyuki
Tsunoda, Satoshi Usuda, Junko Kuramoto, Yae Kanai, Tsutomu Takeuchi,
Kazuyoshi Ishigaki, Masaru Takeshita, Yuko Kaneko. **Spatial
deconstruction of salivary glands and kidneys in Sjögren’s disease
reveals shared immune–stromal niches and an anti-ARS-associated
glandular interferon-γ response.** *in preparation*

## Contact

For questions or issues, please open a GitHub issue or contact:

**Name:** Jun Inamo  
**Email:** <juninamo@keio.jp>  
**Affiliation:** Department of Microbiology and Immunology, Keio
University School of Medicine

  

## License

This repository is provided under the MIT License.
