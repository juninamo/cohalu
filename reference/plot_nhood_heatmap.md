# Heatmap of a single-sample neighbourhood enrichment with significance

Plot results from \[nhood_enrichment()\]. By default stars indicate
Westfall-Young max-T adjusted p-values over unordered pairs or, for
directional statistics, ordered pairs. Pair-level values are averaged
over both directions and shown once. Contact and dominance proportions
are displayed as percentages.

## Usage

``` r
plot_nhood_heatmap(
  res,
  value = c("log2_oe", "log2_oe_raw", "contact_log2_oe", "dominance_log2_oe", "contact",
    "dominance"),
  significance = NULL,
  breaks = c(0.05, 0.01, 0.001),
  limits = NULL,
  show_values = NULL,
  triangle = c("auto", "lower", "full")
)
```

## Arguments

- res:

  Output of \[nhood_enrichment()\] (or the list stored by
  \[nhood_enrichment.Seurat()\] in \`misc\`).

- value:

  Matrix to plot: \`"log2_oe"\` (default) or \`"log2_oe_raw"\`
  (pair-level, shown averaged over the two directions, so the heatmap is
  symmetric), or the directional \`"contact_log2_oe"\`,
  \`"dominance_log2_oe"\`, \`"contact"\`, \`"dominance"\` (row = centre
  cell type, column = neighbour cell type; shown as computed, not
  symmetric).

- significance:

  Matrix of p-values to mark. Defaults to \`"padj"\` for pair-level
  values and \`"contact_padj"\` / \`"dominance_padj"\` for directional
  ones; \`NULL\` for no markers.

- breaks:

  One to three p-value thresholds for \`\*\`, \`\*\*\`, \`\*\*\*\`,
  sorted from largest to smallest. The caption shows thresholds through
  the strongest marker displayed.

- limits:

  Fill limits on the original scale. Values outside are clipped for
  colour only. Defaults to 0 to 1 for proportions and a symmetric range
  around 0 for log ratios.

- show_values:

  Print numbers in each tile. By default (\`NULL\`), only stars are
  shown for more than 15 cell types.

- triangle:

  \`"auto"\` (default): pair-level values, which are symmetric, are
  shown once (lower triangle with the diagonal); directional values are
  shown in full. \`"lower"\` or \`"full"\` force one layout (\`"lower"\`
  is ignored for directional values, whose two triangles differ).

## Value

A ggplot object.

## Examples

``` r
if (requireNamespace("ggplot2", quietly = TRUE)) {
  df <- generate_sim(close_ratio = 0.8, n_types = 5, n_cells = 800,
                     max_loc = 450, test_type = "distribute",
                     distance_param = 10, seed = 1)
  rownames(df) <- paste0("cell", seq_len(nrow(df)))
  res <- nhood_enrichment(df, cluster_key = "cell_type", neighbors.k = 10,
                          n_perms = 100, seed = 1, n_jobs = 1)
  plot_nhood_heatmap(res)
  plot_nhood_heatmap(res, value = "dominance_log2_oe")  # directional
}
```
