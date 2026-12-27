# Empirical cross pair correlation of two gene sets (segmentation-free)

**Experimental.** Estimate the cross pair correlation function
\\g\_{AB}(r)\\ between the transcripts of gene set A and gene set B from
binned counts, with FFT-based edge correction over the in-tissue bins.
\\g\_{AB}(r) \> 1\\ means B transcripts are found at distance `r` from A
transcripts more often than under independence (the continuous analogue
of the neighborhood enrichment `log2_oe`).

## Usage

``` r
pcf_cross(
  binned,
  set_a,
  set_b = set_a,
  r_max = 100,
  r_step = binned$grid$bin_size,
  relative = FALSE
)
```

## Arguments

- binned:

  A `binned_transcripts` object from
  [`bin_transcripts()`](https://juninamo.github.io/cohalu/reference/bin_transcripts.md).

- set_a, set_b:

  Character vectors of genes (B defaults to A, giving the auto pair
  correlation).

- r_max:

  Largest annulus midpoint to report.

- r_step:

  Width of the distance annuli (default: the bin size).

- relative:

  If `TRUE`, divide by the pair correlation of all binned transcripts.
  Where the reference is positive, this approximates the observed /
  expected ratio under random labelling in large samples. Use the same
  reference panel across samples.

## Value

A data.frame with `r` (annulus midpoint), `g`, `log_g` (natural log),
`observed_pairs` (ordered pairs excluding self-pairs), `expected_pairs`
(homogeneous expectation over the mask) and `n_lags` (grid displacements
with mask overlap). These counts stay on the original scale even when
`relative = TRUE`.

## Examples

``` r
tx <- simulate_transcripts(size = 150, rate = 0.01, coloc = c(A = 1, B = 1))
b <- bin_transcripts(tx, bin_size = 3)
genes_a <- unique(tx$gene[tx$gene_set == "A"])
genes_b <- unique(tx$gene[tx$gene_set == "B"])
head(pcf_cross(b, genes_a, genes_b, r_max = 30))
#>      r        g      log_g observed_pairs expected_pairs n_lags
#> 1  1.5 1.677433 0.51726487           2155       1284.701      1
#> 2  4.5 1.550645 0.43867105          15462       9971.334      8
#> 3  7.5 1.408187 0.34230288          27232      19338.344     16
#> 4 10.5 1.249410 0.22267179          29452      23572.718     20
#> 5 13.5 1.159685 0.14814809          32021      27611.817     24
#> 6 16.5 1.040379 0.03958543          46299      44502.036     40
```
