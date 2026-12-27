# ---- Disease / condition group comparison plots ----
#
# Lightweight ggplot2 helpers for visualizing the output of compare_groups()
# and the per-sample tidy data.frames. ggplot2 is a Suggests dependency:
# each function checks for availability and errors out with a helpful
# message if it is missing.

utils::globalVariables(c(
  "effect", "padj", "neg_log10_p", "sig", "score", ".pair"
))

#' @importFrom dplyr .data
NULL

.require_ggplot2 <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("This function requires the 'ggplot2' package. Install it with install.packages('ggplot2').")
  }
}

#' Plot segmentation-free pair-correlation curves
#'
#' Plot the distance-dependent output of [pcf_cross()] or [pcf_matrix()].
#' On the natural log scale, zero means agreement with the homogeneous
#' expectation for a full curve or with the reference for a relative curve.
#' Annuli with too few expected pairs can be removed to avoid visually
#' over-interpreting unstable long-distance estimates.
#'
#' @md
#' @param x A data frame returned by [pcf_cross()] or [pcf_matrix()].
#' @param value Curve to draw. By default, use `log_g_rel` when available and
#'   otherwise `log_g`.
#' @param pairs Optional character vector of pair labels such as `"A x B"`.
#'   Pair labels are available when `x` comes from [pcf_matrix()].
#' @param min_expected Drop annuli with fewer than this many expected pairs
#'   (`expected_pairs`). This display filter does not test significance.
#' @param facet If `TRUE`, show each pair in a separate panel.
#'
#' @return A ggplot object.
#' @export
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   tx <- simulate_transcripts(size = 80, rate = 0.02)
#'   b <- bin_transcripts(tx, bin_size = 5)
#'   sets <- split(attr(tx, "truth")$genes, attr(tx, "truth")$set_of)
#'   plot_pcf(pcf_matrix(b, sets, r_max = 20))
#' }
plot_pcf <- function(x, value = NULL, pairs = NULL, min_expected = 0, facet = TRUE) {
  .require_ggplot2()
  if (!is.data.frame(x) || !"r" %in% names(x))
    stop("`x` must be a data frame returned by pcf_cross() or pcf_matrix().")
  if (is.null(value)) value <- if ("log_g_rel" %in% names(x)) "log_g_rel" else "log_g"
  if (length(value) != 1L || !value %in% names(x))
    stop("`value` must name a column in `x`.")
  if (length(min_expected) != 1L || !is.finite(min_expected) || min_expected < 0)
    stop("`min_expected` must be one non-negative finite number.")
  df <- x
  has_pairs <- all(c("cluster_i", "cluster_j") %in% names(df))
  df$.pair <- if (has_pairs) paste(df$cluster_i, df$cluster_j, sep = " x ") else "pair correlation"
  if (!is.null(pairs)) {
    if (!has_pairs) stop("`pairs` can only be used with pcf_matrix() output.")
    df <- df[df$.pair %in% pairs, , drop = FALSE]
  }
  if (min_expected > 0) {
    if (!"expected_pairs" %in% names(df))
      stop("`min_expected` requires output containing `expected_pairs`.")
    df <- df[is.finite(df$expected_pairs) & df$expected_pairs >= min_expected, , drop = FALSE]
  }
  df$.value <- df[[value]]
  df <- df[is.finite(df$r) & is.finite(df$.value), , drop = FALSE]
  if (!nrow(df)) stop("No finite annuli remain after filtering.")
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$r, y = .data$.value,
                                        color = .data$.pair, group = .data$.pair)) +
    ggplot2::geom_hline(yintercept = 0, color = "grey55", linetype = "dashed") +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::geom_point(size = 1.1, alpha = 0.8) +
    ggplot2::labs(x = "Distance", y = value, color = "Pair",
                  title = "Segmentation-free pair correlation") +
    ggplot2::theme_minimal()
  if (isTRUE(facet) && length(unique(df$.pair)) > 1L) {
    p <- p + ggplot2::facet_wrap(~ .pair) + ggplot2::guides(color = "none")
  }
  p
}

#' Heatmap of the disease-group effect for every cluster pair
#'
#' Plot `effect` (or another column from a [compare_groups()] result) as a
#' cluster_i x cluster_j heatmap, with optional significance markers.
#'
#' @param compare_df Output of [compare_groups()].
#' @param value Column to map to fill. Defaults to "effect".
#' @param significance Column name carrying p-values to overlay as labels
#'   (set to NULL to skip).
#' @param sig_threshold Adjusted p-value threshold for the asterisk marker.
#' @param pair_keys Two column names identifying the cluster pair on the
#'   x and y axes. Defaults to `c("cluster_i", "cluster_j")`.
#' @param palette One of "RdBu" (diverging, default) or "viridis".
#' @param limits Optional length-2 numeric vector for the fill scale limits.
#'   If NULL, symmetric limits around 0 are used for diverging palettes.
#'
#' @return A ggplot object.
#' @export
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   df <- generate_sim_groups(n_samples_per_group = 3,
#'                             group_close_ratio = list(case = 0.8, control = 0.2),
#'                             n_types = 4, n_cells = 200, max_loc = 250,
#'                             test_type = "distribute", distance_param = 8,
#'                             seed = 1)
#'   ps <- nhood_enrichment_per_sample(df, sample_key = "sample_id",
#'                                     group_key = "group",
#'                                     cluster_key = "cell_type",
#'                                     patient_key = "patient",
#'                                     neighbors.k = 8, n_perms = 20, n_jobs = 1)
#'   cmp <- compare_groups(ps, value = "log2_oe", method = "wilcox",
#'                         ref_group = "control", symmetric = TRUE)
#'   plot_group_delta_heatmap(cmp)
#' }
plot_group_delta_heatmap <- function(compare_df,
                                     value = "effect",
                                     significance = "padj",
                                     sig_threshold = 0.05,
                                     pair_keys = c("cluster_i", "cluster_j"),
                                     palette = c("RdBu", "viridis"),
                                     limits = NULL) {
  .require_ggplot2()
  palette <- match.arg(palette)
  if (!all(pair_keys %in% colnames(compare_df))) {
    stop("pair_keys not all present in compare_df.")
  }
  if (!value %in% colnames(compare_df)) {
    stop(sprintf("value '%s' not in compare_df.", value))
  }

  df <- as.data.frame(compare_df)
  df$.x <- df[[pair_keys[1]]]
  df$.y <- df[[pair_keys[2]]]
  df$.v <- df[[value]]

  groups <- attr(compare_df, "groups")
  subtitle <- if (!is.null(groups)) {
    sprintf("%s: %s vs %s (ref)", value, groups[2], groups[1])
  } else {
    value
  }

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$.x, y = .data$.y, fill = .data$.v)) +
    ggplot2::geom_tile(color = "grey90", linewidth = 0.2) +
    ggplot2::coord_equal() +
    ggplot2::labs(x = pair_keys[1], y = pair_keys[2], fill = value,
                  title = "Disease-group effect heatmap",
                  subtitle = subtitle) +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  if (palette == "RdBu") {
    lim <- if (!is.null(limits)) limits else {
      mx <- max(abs(df$.v), na.rm = TRUE)
      if (!is.finite(mx) || mx == 0) c(-1, 1) else c(-mx, mx)
    }
    p <- p + ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white",
                                           high = "#B2182B", midpoint = 0,
                                           limits = lim)
  } else {
    if (requireNamespace("viridisLite", quietly = TRUE)) {
      p <- p + ggplot2::scale_fill_viridis_c(limits = limits)
    } else {
      p <- p + ggplot2::scale_fill_gradient(low = "#FDE725", high = "#440154",
                                            limits = limits)
    }
  }

  if (!is.null(significance) && significance %in% colnames(df)) {
    df$.sig <- ifelse(!is.na(df[[significance]]) & df[[significance]] < sig_threshold, "*", "")
    p <- p + ggplot2::geom_text(data = df, ggplot2::aes(label = .data$.sig),
                                size = 5, vjust = 0.75)
  }
  p
}

#' Per-sample boxplot of one (or several) cluster pair(s) across groups
#'
#' @param per_sample_df Tidy per-sample data.frame from a `*_per_sample()`
#'   helper.
#' @param value Numeric column to plot. Defaults to "zscore".
#' @param group_key Column with disease group. Defaults to "group".
#' @param pair_keys Column names identifying the cluster pair.
#' @param pairs Optional data.frame (or list of length-2 vectors) selecting
#'   which cluster pairs to plot. If NULL, plots all pairs as a facetted
#'   grid (use sparingly for many pairs).
#' @param point Logical, overlay individual sample points.
#' @param add_p Logical, overlay a Wilcoxon p-value on each panel.
#' @param ref_group Optional ref group for the displayed p-value sign /
#'   ordering. Passed to [compare_groups()] when computing p-values.
#'
#' @return A ggplot object.
#' @export
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   df <- generate_sim_groups(n_samples_per_group = 3,
#'                             group_close_ratio = list(case = 0.8, control = 0.2),
#'                             n_types = 4, n_cells = 200, max_loc = 250,
#'                             test_type = "distribute", distance_param = 8,
#'                             seed = 1)
#'   ps <- nhood_enrichment_per_sample(df, sample_key = "sample_id",
#'                                     group_key = "group",
#'                                     cluster_key = "cell_type",
#'                                     patient_key = "patient",
#'                                     neighbors.k = 8, n_perms = 20, n_jobs = 1)
#'   plot_pair_boxplot(ps, value = "log2_oe",
#'                     pairs = data.frame(cluster_i = "cell_type_1",
#'                                        cluster_j = "cell_type_2"))
#' }
plot_pair_boxplot <- function(per_sample_df,
                              value = "zscore",
                              group_key = "group",
                              pair_keys = c("cluster_i", "cluster_j"),
                              pairs = NULL,
                              point = TRUE,
                              add_p = FALSE,
                              ref_group = NULL) {
  .require_ggplot2()
  df <- as.data.frame(per_sample_df)
  if (!value %in% colnames(df)) stop(sprintf("value '%s' not in data.frame.", value))
  if (!group_key %in% colnames(df)) stop(sprintf("group_key '%s' not in data.frame.", group_key))
  if (!all(pair_keys %in% colnames(df))) stop("pair_keys not all present.")

  if (!is.null(pairs)) {
    if (is.list(pairs) && !is.data.frame(pairs)) {
      pairs <- do.call(rbind, lapply(pairs, function(p) {
        setNames(as.data.frame(t(p), stringsAsFactors = FALSE), pair_keys)
      }))
    }
    df <- merge(df, pairs, by = pair_keys)
    if (nrow(df) == 0L) stop("No rows match the requested cluster pairs.")
  }

  df$.pair <- if (length(pair_keys) == 1L) {
    as.character(df[[pair_keys]])
  } else {
    paste(df[[pair_keys[1]]], df[[pair_keys[2]]], sep = " - ")
  }
  df$.score <- df[[value]]
  df$.group <- factor(df[[group_key]])

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$.group, y = .data$.score, fill = .data$.group)) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.5) +
    ggplot2::labs(x = group_key, y = value, fill = group_key) +
    ggplot2::theme_minimal()
  if (point) {
    p <- p + ggplot2::geom_jitter(width = 0.15, alpha = 0.7, size = 1.4)
  }
  if (length(unique(df$.pair)) > 1L) {
    p <- p + ggplot2::facet_wrap(~ .pair, scales = "free_y")
  } else {
    p <- p + ggplot2::ggtitle(unique(df$.pair))
  }

  if (add_p) {
    cmp <- tryCatch(
      compare_groups(df, value = value, group_key = group_key,
                     method = "wilcox", adjust = "none",
                     pair_keys = pair_keys, ref_group = ref_group),
      error = function(e) NULL
    )
    if (!is.null(cmp) && nrow(cmp) > 0L) {
      cmp$.pair <- if (length(pair_keys) == 1L) {
        as.character(cmp[[pair_keys]])
      } else {
        paste(cmp[[pair_keys[1]]], cmp[[pair_keys[2]]], sep = " - ")
      }
      cmp$.lab <- sprintf("p = %.2g", cmp$p)
      anno <- merge(
        aggregate(.score ~ .pair, data = df, FUN = function(x) max(x, na.rm = TRUE)),
        cmp[, c(".pair", ".lab")], by = ".pair"
      )
      anno$.group <- factor(levels(df$.group)[1], levels = levels(df$.group))
      p <- p + ggplot2::geom_text(data = anno,
                                  ggplot2::aes(x = .data$.group, y = .data$.score,
                                               label = .data$.lab),
                                  hjust = 0, vjust = -0.2, size = 3, inherit.aes = FALSE)
    }
  }
  p
}

#' Volcano plot of a compare_groups result
#'
#' @param compare_df Output of [compare_groups()].
#' @param effect_col Column for the x axis. Defaults to "effect".
#' @param p_col Column for the y axis (will be -log10 transformed).
#'   Defaults to "padj".
#' @param sig_threshold Adjusted p-value threshold for highlighting.
#' @param label_top Integer, number of top pairs to label by p-value.
#'   Set to 0 to skip labels.
#' @param pair_keys Columns identifying the cluster pair (used for labels).
#'
#' @return A ggplot object.
#' @export
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   df <- generate_sim_groups(n_samples_per_group = 3,
#'                             group_close_ratio = list(case = 0.8, control = 0.2),
#'                             n_types = 4, n_cells = 200, max_loc = 250,
#'                             test_type = "distribute", distance_param = 8,
#'                             seed = 1)
#'   ps <- nhood_enrichment_per_sample(df, sample_key = "sample_id",
#'                                     group_key = "group",
#'                                     cluster_key = "cell_type",
#'                                     patient_key = "patient",
#'                                     neighbors.k = 8, n_perms = 20, n_jobs = 1)
#'   cmp <- compare_groups(ps, value = "log2_oe", method = "wilcox",
#'                         ref_group = "control", symmetric = TRUE)
#'   plot_volcano_groups(cmp, label_top = 3)
#' }
plot_volcano_groups <- function(compare_df,
                                effect_col = "effect",
                                p_col = "padj",
                                sig_threshold = 0.05,
                                label_top = 10,
                                pair_keys = c("cluster_i", "cluster_j")) {
  .require_ggplot2()
  if (!effect_col %in% colnames(compare_df)) {
    stop(sprintf("effect_col '%s' not in compare_df.", effect_col))
  }
  if (!p_col %in% colnames(compare_df)) {
    stop(sprintf("p_col '%s' not in compare_df.", p_col))
  }
  df <- as.data.frame(compare_df)
  df$.effect <- df[[effect_col]]
  df$.p <- df[[p_col]]
  df$.neg_log10 <- -log10(pmax(df$.p, .Machine$double.eps))
  df$.sig <- factor(
    ifelse(is.na(df$.p), "NA",
           ifelse(df$.p < sig_threshold,
                  ifelse(df$.effect > 0, "up", "down"),
                  "ns")),
    levels = c("up", "down", "ns", "NA")
  )

  cols <- c(up = "#B2182B", down = "#2166AC", ns = "grey70", `NA` = "grey90")

  groups <- attr(compare_df, "groups")
  subtitle <- if (!is.null(groups)) {
    sprintf("effect = mean(%s) - mean(%s)", groups[2], groups[1])
  } else {
    NULL
  }

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$.effect, y = .data$.neg_log10, color = .data$.sig)) +
    ggplot2::geom_point(alpha = 0.85, size = 1.6) +
    ggplot2::geom_hline(yintercept = -log10(sig_threshold), linetype = "dashed", color = "grey50") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    ggplot2::scale_color_manual(values = cols, drop = FALSE) +
    ggplot2::labs(x = effect_col, y = sprintf("-log10(%s)", p_col),
                  color = sprintf("%s < %.2g", p_col, sig_threshold),
                  title = "Disease-group volcano plot",
                  subtitle = subtitle) +
    ggplot2::theme_minimal()

  if (label_top > 0L && all(pair_keys %in% colnames(df))) {
    df$.label <- if (length(pair_keys) == 1L) {
      as.character(df[[pair_keys]])
    } else {
      paste(df[[pair_keys[1]]], df[[pair_keys[2]]], sep = " - ")
    }
    top <- head(df[order(df$.p, na.last = TRUE), ], label_top)
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggrepel::geom_text_repel(data = top,
                                        ggplot2::aes(label = .data$.label),
                                        size = 3, max.overlaps = Inf,
                                        show.legend = FALSE)
    } else {
      p <- p + ggplot2::geom_text(data = top,
                                  ggplot2::aes(label = .data$.label),
                                  size = 3, hjust = -0.1, vjust = -0.1,
                                  show.legend = FALSE)
    }
  }
  p
}

# Choose black or white text using the relative luminance of the actual fill.
.tile_ink <- function(fill) {
  rgb <- grDevices::col2rgb(fill) / 255
  linear <- ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
  luminance <- colSums(linear * c(0.2126, 0.7152, 0.0722))
  ifelse(luminance < 0.179, "white", "black")
}

#' Heatmap of a single-sample neighbourhood enrichment with significance
#'
#' Plot results from [nhood_enrichment()]. By default stars indicate
#' Westfall-Young max-T adjusted p-values over unordered pairs or, for
#' directional statistics, ordered pairs. Pair-level values are averaged
#' over both directions and shown once. Contact and dominance proportions
#' are displayed as percentages.
#'
#' @param res Output of [nhood_enrichment()] (or the list stored by
#'   [nhood_enrichment.Seurat()] in `misc`).
#' @param value Matrix to plot: `"log2_oe"` (default) or `"log2_oe_raw"`
#'   (pair-level, shown averaged over the two directions, so the heatmap is
#'   symmetric), or the directional `"contact_log2_oe"`, `"dominance_log2_oe"`,
#'   `"contact"`, `"dominance"` (row = centre cell type, column = neighbour
#'   cell type; shown as computed, not symmetric).
#' @param significance Matrix of p-values to mark. Defaults to `"padj"` for
#'   pair-level values and `"contact_padj"` / `"dominance_padj"` for
#'   directional ones;
#'   `NULL` for no markers.
#' @param breaks One to three p-value thresholds for `*`, `**`, `***`,
#'   sorted from largest to smallest. The caption shows thresholds through
#'   the strongest marker displayed.
#' @param limits Fill limits on the original scale. Values outside are
#'   clipped for colour only. Defaults to 0 to 1 for proportions and a
#'   symmetric range around 0 for log ratios.
#' @param show_values Print numbers in each tile. By default (`NULL`),
#'   only stars are shown for more than 15 cell types.
#' @param triangle `"auto"` (default): pair-level values, which are symmetric,
#'   are shown once (lower triangle with the diagonal); directional values are
#'   shown in full. `"lower"` or `"full"` force one layout (`"lower"` is
#'   ignored for directional values, whose two triangles differ).
#'
#' @return A ggplot object.
#' @export
#' @examples
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   df <- generate_sim(close_ratio = 0.8, n_types = 5, n_cells = 800,
#'                      max_loc = 450, test_type = "distribute",
#'                      distance_param = 10, seed = 1)
#'   rownames(df) <- paste0("cell", seq_len(nrow(df)))
#'   res <- nhood_enrichment(df, cluster_key = "cell_type", neighbors.k = 10,
#'                           n_perms = 100, seed = 1, n_jobs = 1)
#'   plot_nhood_heatmap(res)
#'   plot_nhood_heatmap(res, value = "dominance_log2_oe")  # directional
#' }
plot_nhood_heatmap <- function(res,
                               value = c("log2_oe", "log2_oe_raw", "contact_log2_oe", "dominance_log2_oe", "contact", "dominance"),
                               significance = NULL,
                               breaks = c(0.05, 0.01, 0.001),
                               limits = NULL,
                               show_values = NULL,
                               triangle = c("auto", "lower", "full")) {
  .require_ggplot2()
  value <- match.arg(value)
  triangle <- match.arg(triangle)
  directional <- grepl("^(contact|dominance)", value)
  if (missing(significance)) significance <- if (directional) paste0(sub("_.*$", "", value), "_padj") else "padj"
  M <- res[[value]]
  if (is.null(M)) stop("`res` has no '", value, "' matrix; re-run nhood_enrichment() with a current cohalu.")
  if (!directional) M <- (M + t(M)) / 2
  lab <- sub("^Cluster", "", rownames(M))
  n <- length(lab)
  g <- data.frame(i = rep(seq_len(n), n), j = rep(seq_len(n), each = n), v = as.vector(M))
  if (triangle != "full" && !directional) g <- g[g$i >= g$j, ]
  g$x <- factor(lab[g$j], levels = lab)
  g$y <- factor(lab[g$i], levels = rev(lab))
  g$star <- ""
  sig_lab <- NULL
  if (!is.null(significance)) {
    P <- res[[significance]]
    if (!is.matrix(P) || !identical(dim(P), dim(M))) {
      stop("`res` needs a matching '", significance, "' matrix.")
    }
    if (!is.numeric(breaks) || !length(breaks) || length(breaks) > 3L ||
        any(!is.finite(breaks) | breaks <= 0 | breaks > 1) || anyDuplicated(breaks)) {
      stop("`breaks` must contain one to three distinct thresholds in (0, 1].")
    }
    p <- P[cbind(g$i, g$j)]
    breaks <- sort(breaks, decreasing = TRUE)
    valid <- is.finite(p) & is.finite(g$v)
    if (any(valid)) {
      stars <- vapply(p[valid], function(v) sum(v < breaks), 0L)
      g$star[valid] <- strrep("*", stars)
      label <- switch(significance, padj = , contact_padj = , dominance_padj = "max-T adjusted p",
                      padj_bh = "BH adjusted p", significance)
      shown <- seq_len(max(1L, stars))
      sig_lab <- paste(label, paste(strrep("*", shown), "<", breaks[shown], collapse = "    "),
                       sep = "    ")
    }
  }

  proportion <- value %in% c("contact", "dominance")
  if (is.null(limits)) {
    extent <- max(c(0, abs(g$v[is.finite(g$v)])))
    if (extent == 0) extent <- 1
    limits <- if (proportion) c(0, 1) else c(-extent, extent)
  }
  if (!is.numeric(limits) || length(limits) != 2L || any(!is.finite(limits)) ||
      limits[1] >= limits[2]) stop("`limits` must be two increasing finite numbers.")
  g$fill <- pmin(pmax(g$v, limits[1]), limits[2])
  if (is.null(show_values)) show_values <- n <= 15L
  g$txt <- g$star
  if (show_values) {
    number <- if (proportion) sprintf("%.1f%%", g$v * 100) else sprintf("%.2f", g$v)
    number[number == "-0.00"] <- "0.00"
    marker <- ifelse(g$star == "", "", paste0("\n", g$star))
    g$txt <- ifelse(is.na(g$v), "n/a", paste0(number, marker))
  }

  title <- switch(value, log2_oe = "log2 O/E", log2_oe_raw = "Raw log2 O/E",
                  contact_log2_oe = "Contact\nlog2 O/E", dominance_log2_oe = "Dominance\nlog2 O/E",
                  contact = "Contact", dominance = "Dominance")
  fill_scale <- if (proportion) {
    ggplot2::scale_fill_gradient(low = "#F1F7FC", high = "#08466E", limits = limits,
                                 labels = function(x) paste0(100 * x, "%"),
                                 name = title, na.value = "grey85")
  } else {
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                                  midpoint = 0, limits = limits, name = title, na.value = "grey85")
  }
  ggplot2::ggplot(g, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$fill)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.4) +
    ggplot2::geom_text(ggplot2::aes(label = .data$txt,
                                    colour = ggplot2::after_scale(.tile_ink(.data$fill))),
                       size = 3, lineheight = 0.85) +
    fill_scale +
    ggplot2::coord_equal() +
    ggplot2::labs(x = if (directional) "Neighbour cell type" else NULL,
                  y = if (directional) "Centre cell type" else NULL, caption = sig_lab) +
    ggplot2::theme_minimal() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}
