# Cross pair correlation for every pair of gene sets

**Experimental.** Compute
[`pcf_cross()`](https://juninamo.github.io/cohalu/reference/pcf_cross.md)
for all pairs of gene sets at once. The FFT of each set is computed a
single time, which makes whole 5K-panel Xenium sections with dozens of
pairs practical.

## Usage

``` r
pcf_matrix(
  binned,
  gene_sets,
  r_max = 100,
  r_step = binned$grid$bin_size,
  reference = binned$genes
)
```

## Arguments

- binned:

  A `binned_transcripts` object.

- gene_sets:

  Named list of gene vectors.

- r_max, r_step:

  Distance range and annulus width.

- reference:

  Genes defining the reference pattern for the relative pair
  correlation. Defaults to all binned genes, so binning only markers
  gives a marker-only reference even with a full tissue mask.

## Value

A data.frame with `cluster_i`, `cluster_j` (unordered, i \<= j in the
order of `gene_sets`), `r`, `g` / `log_g` (full), `g_rel` / `log_g_rel`
(relative to the reference). Logs are natural. Support includes
`observed_pairs`, `expected_pairs` and `n_lags` as in
[`pcf_cross()`](https://juninamo.github.io/cohalu/reference/pcf_cross.md),
`reference_observed_pairs`, `reference_expected_pairs` and transcript
totals `n_i`, `n_j`. Check that the reference has observed pairs before
interpreting a relative value.

## Examples

``` r
tx <- simulate_transcripts(size = 150, rate = 0.01)
b <- bin_transcripts(tx, bin_size = 5)
sets <- split(attr(tx, "truth")$genes, attr(tx, "truth")$set_of)
head(pcf_matrix(b, sets, r_max = 30))
#>   cluster_i cluster_j    r         g       log_g     g_rel   log_g_rel
#> 1         A         A  2.5 2.3585775  0.85805868 1.4438840  0.36733670
#> 2         A         A  7.5 2.0683212  0.72673726 1.3526753  0.30208432
#> 3         A         A 12.5 1.6416017  0.49567244 1.2152307  0.19493390
#> 4         A         A 17.5 1.2690104  0.23823740 1.0645094  0.06251405
#> 5         A         A 22.5 0.9734183 -0.02694136 0.9255661 -0.07734969
#> 6         A         A 27.5 0.7543509 -0.28189769 0.8232925 -0.19444367
#>   observed_pairs expected_pairs reference_observed_pairs
#> 1           8576        3636.09                    44832
#> 2          57190       27650.44                   319126
#> 3          86166       52488.98                   535196
#> 4          79734       62831.64                   565366
#> 5          70364       72285.47                   573824
#> 6          85700      113607.61                   785710
#>   reference_expected_pairs n_lags  n_i  n_j
#> 1                 27445.44      1 1809 1809
#> 2                208707.36      8 1809 1809
#> 3                396190.24     16 1809 1809
#> 4                474257.28     20 1809 1809
#> 5                545615.44     24 1809 1809
#> 6                857517.66     40 1809 1809
```
