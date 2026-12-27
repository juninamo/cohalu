# From the package root, run Rscript tools/benchmark-nhood.R
# Optionally pass an earlier copy of R/cohalu_functions.R to benchmark both
# implementations on the same inputs and compare all returned matrices.
suppressPackageStartupMessages(pkgload::load_all(quiet = TRUE))
args <- commandArgs(trailingOnly = TRUE)
versions <- list(current = nhood_enrichment)
if (length(args)) {
  previous <- new.env(parent = asNamespace("cohalu"))
  sys.source(args[1], envir = previous)
  versions$previous <- previous$nhood_enrichment
}

benchmark <- function(cells, types, k, permutations, weighted = FALSE) {
  set.seed(42)
  d <- data.frame(x = runif(cells), y = runif(cells), type = sample.int(types, cells, TRUE))
  run <- function(fun, b) {
    fun(d, "type", neighbors.k = k, n_perms = b, n_jobs = 1, seed = 1,
        transformation = weighted)
  }
  for (fun in versions) invisible(run(fun, 3))
  times <- matrix(0, 5, length(versions), dimnames = list(NULL, names(versions)))
  results <- list()
  for (i in seq_len(nrow(times))) {
    order <- if (i %% 2 == 1) names(versions) else rev(names(versions))
    for (name in order) {
      times[i, name] <- system.time(results[[name]] <- run(versions[[name]], permutations))[["elapsed"]]
    }
    if (length(versions) > 1) stopifnot(isTRUE(all.equal(results$current, results$previous)))
  }
  seconds <- apply(times, 2, median)
  if (length(versions) > 1) seconds["speedup"] <- seconds[["previous"]] / seconds[["current"]]
  data.frame(cells, types, k, permutations, weighted, as.list(seconds))
}

print(rbind(benchmark(5000, 12, 20, 49), benchmark(20000, 60, 15, 29),
            benchmark(6000, 30, 20, 29, weighted = TRUE)), row.names = FALSE)
