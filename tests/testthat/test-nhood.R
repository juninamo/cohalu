test_that("sparse neighbourhood statistics agree with direct counts and shuffles", {
  # Asymmetric graph with a missing self-link, an isolate and an absent type.
  a <- rbind(c(1, 1, 1, 0, 0), c(1, 0, 0, 1, 0), c(0, 1, 1, 0, 0),
             c(1, 1, 1, 1, 0), c(0, 0, 0, 0, 0))
  type <- factor(c("A", "A", "B", "C", "B"), levels = LETTERS[1:4])
  other <- a
  diag(other) <- 0
  for (weighted in c(FALSE, TRUE)) {
    adj <- if (weighted) a / (1 + colSums(a)) else a
    reference <- function(labels) {
      M <- outer(labels, levels(type), "==") * 1
      nb <- other %*% M
      share <- function(hit) crossprod(M, hit) / colSums(M)
      list(count = crossprod(M, adj %*% M), contact = share(nb > 0),
           dominance = share(nb > 0 & 2 * nb >= rowSums(other)))
    }
    obs <- reference(type)
    set.seed(27)
    null <- replicate(13, reference(sample(type)), simplify = FALSE)
    res <- cohalu:::.nhood_permutation_core(Matrix::Matrix(adj, sparse = TRUE),
                                            type, weighted, 13, 27, 1)
    for (stat in names(obs)) {
      avg <- Reduce("+", lapply(null, `[[`, stat)) / length(null)
      key <- if (stat == "count") "expected" else paste0(stat, "_expected")
      expect_equal(unname(res[[stat]]), obs[[stat]])
      expect_equal(unname(res[[key]]), avg)
    }
  }
})

test_that("max-T counts ties and omits constant statistics", {
  null <- rbind(c(1, 2, 2), c(0, 0, 0))
  res <- cohalu:::.nhood_test(c(1, 0), null)
  expect_equal(res$padj, c(1, NA_real_))
})

test_that("tibbles, a single cell type and coincident cells keep their dimensions", {
  d <- tibble::tibble(x = rep(1, 6), y = 0, type = "A")
  for (k in 1:2) {
    adj <- cohalu:::.knn_graph(as.matrix(d[, 1:2]), k)
    expect_equal(Matrix::diag(adj), rep(1, 6))
    expect_equal(Matrix::rowSums(adj), rep(k, 6))
    res <- nhood_enrichment(d, "type", neighbors.k = k, n_perms = 5, n_jobs = 1)
    expect_true(all(vapply(res, function(m) identical(dim(m), c(1L, 1L)), TRUE)))
    expect_equal(res$count[1, 1], 6 * k)
    expect_equal(res$contact[1, 1], k - 1)
    expect_true(is.na(res$padj[1, 1]))
  }
  expect_error(nhood_enrichment(d, "type", n_perms = 0), "n_perms")
})

test_that("Seurat labels follow centroid IDs across interleaved images", {
  df <- data.frame(x = 1:12, y = 0, cell_type = rep(c("A", "B"), 6),
                   sample_id = rep(c("image1", "image2"), 6), row.names = paste0("s", 1:12))
  seu <- sim_to_seurat(df)
  fit <- nhood_enrichment.Seurat(seu, "cell_type", neighbors.k = 3, n_perms = 5, n_jobs = 1)
  res <- SeuratObject::Misc(fit, slot = "cell_type_nhood_enrichment")
  expect_equal(unname(res$count), diag(c(18, 18)))
  expect_equal(unname(res$contact), diag(2))
  near <- calc_co_occurrence_for_radius(seu, 2.5, "sample_id", "cell_type")
  expect_equal(unname(near$co_occur_count), diag(c(10, 10)))
  local <- cooccur_local.Seurat(seu, "A", "B", cluster_key = "cell_type",
                                 sample_key = "fov", radius = 20, maxnsteps = 0)
  expect_setequal(rownames(local), rownames(df))
  expect_equal(local[[1]], numeric(12))
})

test_that("ratio uses the row conditional and column marginal, including empty margins", {
  counts <- matrix(c(2, 4, 0, 6, 2, 0), 3, dimnames = list(letters[1:3], LETTERS[1:2]))
  expected <- matrix(c(2/8, 4/6, NaN, 6/8, 2/6, NaN), 3, dimnames = dimnames(counts))
  expected[, 1] <- expected[, 1] / (6/14)
  expected[, 2] <- expected[, 2] / (8/14)
  expect_equal(compute_co_occurrence_ratio(counts), expected)
})
