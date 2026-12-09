# Initiation and termination peaks (2026-12-03, Carina): the bundled seq_bias table is a motif-wise median over ten
# libraries; its stop-codon weight is 0.1 x an ordinary codon, so the simulated coverage had no termination peak.
# codon_bias_options(start_ratio, stop_ratio) impose the site weight of the start / stop codon relative to the median codon.

# Ratio of the site weight at codon `start_at` / `stop_at` (1-based, in the weight vector) to the median codon.
# Defaults: the codons of an initiating / terminating ribosome for the vector's decoding site (a_shift = 1: P site,
# start codon 1 and last sense codon 119; a_shift = 0: A site, codon 2 and the stop codon 120).
site_ratio <- function(codon_bias, seed = 3, a_shift = 1L, start_at = if (a_shift == 0L) 2L else 1L,
                       stop_at = if (a_shift == 0L) 120L else 119L) {
  withr::local_options(coverageSim.codon_bias = codon_bias)
  set.seed(seed)
  alpha <- lapply(1:20, function(i) { a <- stats::runif(120, 0.5, 2); a[1] <- 0.3; a[120] <- 0.01; a })
  attr(alpha, "start_codon_marked") <- TRUE
  res <- sim_sequence_bias(NULL, lengths(alpha) * 3, alpha, shapes(9), a_shift = a_shift)
  r <- vapply(seq_along(res), function(i) {
    n <- 120L; margin <- (length(res[[i]]) - 3L * n) %/% 2L
    ord <- res[[i]][margin + 1L + 3L * seq.int(2L, n - 3L)]
    c(start = res[[i]][margin + 1L + 3L * (start_at - 1L)] / stats::median(ord),
      stop = res[[i]][margin + 1L + 3L * (stop_at - 1L)] / stats::median(ord))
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
  # without stop_ratio the table's dip stays on the stop codon (documents the cause)
  expect_lt(unname(site_ratio(list(), stop_at = 120L)["stop"]), 0.5)
})

test_that("start and stop peaks sit on the decoding codon of initiating / terminating ribosomes (2026-12-09)", {
  # A-site vector (site_reference "a_site", the geometry bank): an initiating ribosome reads codon 2 in its A site, a
  # terminating one the stop codon. Before the fix the start peak sat on codon 1, one codon too early.
  a <- site_ratio(list(start_ratio = 4, stop_ratio = 6), a_shift = 0L)
  expect_equal(unname(a["start"]), 4, tolerance = 0.01); expect_equal(unname(a["stop"]), 6, tolerance = 0.01)
  expect_lt(unname(site_ratio(list(start_ratio = 4), a_shift = 0L, start_at = 1L)["start"]), 2)
  # P-site vector: the start codon itself, and the last sense codon (stop codon in the A site)
  p <- site_ratio(list(start_ratio = 4, stop_ratio = 6), a_shift = 1L)
  expect_equal(unname(p["start"]), 4, tolerance = 0.01); expect_equal(unname(p["stop"]), 6, tolerance = 0.01)
  expect_lt(unname(site_ratio(list(stop_ratio = 6), a_shift = 1L, stop_at = 120L)["stop"]), 0.5)
  # the table's own start-codon dip (no start_ratio) stays on the start codon for both
  expect_lt(unname(site_ratio(list(), a_shift = 0L, start_at = 1L)["start"]), 1)
})

test_that("every difficulty preset has an initiation and a termination peak in its codon layer", {
  for (nm in c("clean", "realistic", "noisy")) {
    cb <- simulation_preset(nm)$options$coverageSim.codon_bias
    expect_gte(cb$start_ratio, 2); expect_gte(cb$stop_ratio, 2)
    r <- site_ratio(cb)
    expect_gte(unname(r["start"]), 2, label = paste(nm, "start")); expect_gte(unname(r["stop"]), 2, label = paste(nm, "stop"))
  }
})
