# Initiation and termination peaks (2026-12-03, Carina): the bundled seq_bias table is a motif-wise median over ten
# libraries; its stop-codon weight is 0.1 x an ordinary codon, so the simulated coverage had no termination peak.
# codon_bias_options(start_ratio, stop_ratio) impose the site weight of the start / stop codon relative to the median codon.

site_ratio <- function(codon_bias, seed = 3) {
  withr::local_options(coverageSim.codon_bias = codon_bias)
  set.seed(seed)
  alpha <- lapply(1:20, function(i) { a <- stats::runif(120, 0.5, 2); a[1] <- 0.3; a[120] <- 0.01; a })
  attr(alpha, "start_codon_marked") <- TRUE
  res <- sim_sequence_bias(NULL, lengths(alpha) * 3, alpha, shapes(9))
  r <- vapply(seq_along(res), function(i) {
    n <- 120L; margin <- (length(res[[i]]) - 3L * n) %/% 2L
    ord <- res[[i]][margin + 1L + 3L * seq.int(2L, n - 3L)]
    c(start = res[[i]][margin + 1L] / stats::median(ord), stop = res[[i]][margin + 1L + 3L * (n - 1L)] / stats::median(ord))
  }, numeric(2))
  rowMeans(r)
}

test_that("start_ratio and stop_ratio validate and default to the table", {
  withr::local_options(coverageSim.codon_bias = NULL)
  expect_null(codon_bias_options()$start_ratio); expect_null(codon_bias_options()$stop_ratio)
  withr::local_options(coverageSim.codon_bias = list(stop_ratio = -1))
  expect_error(codon_bias_options(), "stop_ratio")
  withr::local_options(coverageSim.codon_bias = list(start_ratio = c(2, 3)))
  expect_error(codon_bias_options(), "start_ratio")
})

test_that("stop_ratio and start_ratio set the site weights of the stop and start codon", {
  r <- site_ratio(list(start_ratio = 4, stop_ratio = 6))
  expect_equal(unname(r["start"]), 4, tolerance = 0.01); expect_equal(unname(r["stop"]), 6, tolerance = 0.01)
  # without stop_ratio the table's dip stays (documents the cause)
  expect_lt(unname(site_ratio(list())["stop"]), 0.5)
})

test_that("every difficulty preset has an initiation and a termination peak in its codon layer", {
  for (nm in c("clean", "realistic", "noisy")) {
    cb <- simulation_preset(nm)$options$coverageSim.codon_bias
    expect_gte(cb$start_ratio, 2); expect_gte(cb$stop_ratio, 2)
    r <- site_ratio(cb)
    expect_gte(unname(r["start"]), 2, label = paste(nm, "start")); expect_gte(unname(r["stop"]), 2, label = paste(nm, "stop"))
  }
})
