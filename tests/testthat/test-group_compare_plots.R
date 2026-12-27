test_that("plot helpers return ggplot objects", {
  skip_on_cran()
  skip_if_not_installed("ggplot2")

  df <- generate_sim_groups(
    n_samples_per_group = 2,
    group_close_ratio = list(disease = 0.8, control = 0.2),
    n_types = 4, n_cells = 200, max_loc = 400,
    test_type = "distribute",
    distance_param = 15, between_sample_noise = 0.02, seed = 99
  )
  per_sample <- nhood_enrichment_per_sample(
    df, sample_key = "sample_id", group_key = "group",
    cluster_key = "cell_type", patient_key = "patient",
    neighbors.k = 10, n_perms = 30, n_jobs = 1, seed = 99
  )
  cmp <- compare_groups(per_sample, value = "zscore",
                        method = "wilcox", adjust = "BH",
                        ref_group = "control")

  expect_s3_class(plot_group_delta_heatmap(cmp), "ggplot")
  expect_s3_class(plot_volcano_groups(cmp, label_top = 3), "ggplot")
  expect_s3_class(
    plot_pair_boxplot(per_sample, value = "zscore",
                      pairs = data.frame(cluster_i = "cell_type_1",
                                         cluster_j = "cell_type_2"),
                      add_p = TRUE,
                      ref_group = "control"),
    "ggplot"
  )
})

test_that("heatmaps show absolute percentages and legible labels on dark tiles", {
  skip_if_not_installed("ggplot2")
  lab <- c("ClusterA", "ClusterB")
  m <- matrix(c(0, 1, 0.45, NA), 2, dimnames = list(lab, lab))
  p <- plot_nhood_heatmap(list(contact = m, contact_padj = m), value = "contact")
  expect_equal(p$data$txt, c("0.0%\n***", "100.0%", "45.0%", "n/a"))
  expect_match(p$labels$caption, "max-T")
  expect_equal(p$scales$get_scales("fill")$limits, c(0, 1))
  labels <- ggplot2::ggplot_build(p)$data[[2]]
  expect_equal(labels$colour[c(1, 2, 4)], c("black", "white", "black"))
})

test_that("heatmaps handle empty or constant results and large matrices", {
  skip_if_not_installed("ggplot2")
  lab <- paste0("Cluster", 1:16)
  na <- matrix(NA_real_, 16, 16, dimnames = list(lab, lab))
  for (m in list(na, replace(na, TRUE, 0))) {
    p <- plot_nhood_heatmap(list(log2_oe = m, padj = na))
    expect_equal(p$scales$get_scales("fill")$limits, c(-1, 1))
    expect_true(all(p$data$txt == ""))
    expect_null(p$labels$caption)
    expect_no_warning(ggplot2::ggplot_build(p))
  }
  p <- plot_nhood_heatmap(list(log2_oe = na), significance = NULL, show_values = TRUE)
  expect_true(all(p$data$txt == "n/a"))
})
