# Read-end protocol per study (2026-12-10, w144 item 1): fragment_geometry$protocol_mix and the multistudy preset.

test_that("protocol_mix_observed() gives study shares of the shipped end-bias tables", {
  m <- protocol_mix_observed()
  expect_equal(sum(m$chemistry), 1); expect_equal(sum(m$nuclease), 1)
  expect_setequal(names(m$chemistry), c("circularization", "dual_ligation", "template_switching", "ribolace"))
  expect_equal(unname(m$chemistry["circularization"]), 0.5)
  expect_false("RNase A" %in% names(m$nuclease))   # yeast only
  expect_equal(unname(m$nuclease["RNase I"]), 15 / 19)
})

test_that("each study gets one protocol, deterministic from its name, and its method_end_bias() tables", {
  g <- normalize_fragment_geometry(list(protocol_mix = protocol_mix_observed(),
                                        five_prime_bias = method_end_bias("circularization")$five_prime_bias))
  set.seed(5); before <- .Random.seed
  a <- geometry_for_library(g, "lib1", "S01"); b <- geometry_for_library(g, "lib2", "S01")
  expect_identical(.Random.seed, before)
  expect_identical(attr(a, "protocol"), attr(b, "protocol"))
  expect_null(a$protocol_mix)
  pr <- attr(a, "protocol")
  ends <- method_end_bias(pr$chemistry, nuclease = pr$nuclease)
  expect_equal(a$five_prime_bias$table, ends$five_prime_bias$table)
  expect_equal(a$three_prime_flank_bias$table, ends$three_prime_flank_bias$table)
  # many studies draw several protocols, mostly RNase I
  prs <- vapply(sprintf("S%02d", 1:60), function(s) {
    p <- attr(geometry_for_library(g, "x", s), "protocol"); paste(p$chemistry, p$nuclease)
  }, "")
  expect_gt(length(unique(sub(" .*", "", prs))), 2)
  expect_gt(mean(grepl("RNase I$", prs)), 0.5)
  # a NULL kind switches that kind of table off
  g2 <- normalize_fragment_geometry(list(protocol_mix = list(chemistry = c(dual_ligation = 1), nuclease = NULL)))
  x <- geometry_for_library(g2, "x", "S01")
  expect_identical(x$five_prime_flank_bias$source, "none")
  expect_identical(attr(x, "protocol")$chemistry, "dual_ligation")
})

test_that("protocol_mix is validated", {
  expect_error(normalize_fragment_geometry(list(protocol_mix = list(chemistry = c(foo = 1)))), "Unknown protocol_mix chemistry")
  expect_error(normalize_fragment_geometry(list(protocol_mix = list(nuclease = c(1, 2)))), "named non-negative")
  expect_error(normalize_fragment_geometry(list(protocol_mix = list(bogus = 1))), "Unknown fragment_geometry\\$protocol_mix")
  expect_true(has_active_fragment_bias(normalize_fragment_geometry(list(protocol_mix = protocol_mix_observed()))))
})

test_that("the multistudy preset draws the protocol per study; protocol_mix = FALSE keeps circularization + RNase I", {
  p <- simulation_preset("realistic_heterogeneous_multistudy")
  expect_equal(p$coverage$fragment_geometry$protocol_mix, protocol_mix_observed())
  expect_null(p$coverage$fragment_geometry$five_prime_bias)
  f <- simulation_preset("realistic_heterogeneous_multistudy", protocol_mix = FALSE)
  expect_null(f$coverage$fragment_geometry$protocol_mix)
  expect_equal(f$coverage$fragment_geometry$five_prime_bias, method_end_bias("circularization")$five_prime_bias)
  # end_bias = FALSE: no end biases at all
  expect_null(simulation_preset("realistic_heterogeneous_multistudy", end_bias = FALSE)$coverage$fragment_geometry$protocol_mix)
  # realistic itself is unchanged
  expect_null(simulation_preset("realistic")$coverage$fragment_geometry$protocol_mix)
})
