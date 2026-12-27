# Plot segmentation-free pair-correlation curves

Plot the distance-dependent output of
[`pcf_cross()`](https://juninamo.github.io/cohalu/reference/pcf_cross.md)
or
[`pcf_matrix()`](https://juninamo.github.io/cohalu/reference/pcf_matrix.md).
On the natural log scale, zero means agreement with the homogeneous
expectation for a full curve or with the reference for a relative curve.
Annuli with too few expected pairs can be removed to avoid visually
over-interpreting unstable long-distance estimates.

## Usage

``` r
plot_pcf(x, value = NULL, pairs = NULL, min_expected = 0, facet = TRUE)
```

## Arguments

- x:

  A data frame returned by
  [`pcf_cross()`](https://juninamo.github.io/cohalu/reference/pcf_cross.md)
  or
  [`pcf_matrix()`](https://juninamo.github.io/cohalu/reference/pcf_matrix.md).

- value:

  Curve to draw. By default, use `log_g_rel` when available and
  otherwise `log_g`.

- pairs:

  Optional character vector of pair labels such as `"A x B"`. Pair
  labels are available when `x` comes from
  [`pcf_matrix()`](https://juninamo.github.io/cohalu/reference/pcf_matrix.md).

- min_expected:

  Drop annuli with fewer than this many expected pairs
  (`expected_pairs`). This display filter does not test significance.

- facet:

  If `TRUE`, show each pair in a separate panel.

## Value

A ggplot object.

## Examples

``` r
if (requireNamespace("ggplot2", quietly = TRUE)) {
  tx <- simulate_transcripts(size = 80, rate = 0.02)
  b <- bin_transcripts(tx, bin_size = 5)
  sets <- split(attr(tx, "truth")$genes, attr(tx, "truth")$set_of)
  plot_pcf(pcf_matrix(b, sets, r_max = 20))
}
```
