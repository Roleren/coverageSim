# Opt-in frame spread (Carina / claude-megafst 2026-12-03): wide geometry bank (frame 0 >= 0.4), frame from the bank
# library, frame-keeping RNase kernel. Defaults stay unchanged.

test_that("the wide bank covers the real frame-0 range; the original bank is unchanged", {
  b <- rfp_geometry_bank()
  w <- rfp_geometry_bank(wide = TRUE)
  expect_equal(nrow(b$libraries), 493L)  # 497 before the 2026-12-10 rebuild
  expect_gte(min(b$libraries$frame0), 0.6)
  expect_gt(nrow(w$libraries), 800L)
  expect_gte(min(w$libraries$frame0), 0.4)
  expect_lt(stats::quantile(w$libraries$frame0, 0.1), 0.5)
  expect_gt(stats::quantile(w$libraries$frame0, 0.9), 0.7)
  expect_lte(max(table(w$libraries$study)), 2L)
  expect_equal(as.vector(tapply(w$bank$probability, w$bank$run, sum)), rep(1, nrow(w$libraries)), tolerance = 1e-9)
  expect_error(rfp_geometry_bank(wide = NA), "TRUE or FALSE")
})

test_that("realistic_rfp_settings(frame_spread = TRUE) uses the wide bank, no frame bias and a frame-keeping kernel", {
  s0 <- realistic_rfp_settings()
  s1 <- realistic_rfp_settings(frame_spread = TRUE)
  expect_null(s0$rnase_bias)
  expect_identical(s0$fragment_geometry$frame_bias$source, "learned")
  expect_identical(s1$fragment_geometry$frame_bias$source, "none")
  expect_equal(length(unique(s1$fragment_geometry$geometry_bank$table$run)), nrow(rfp_geometry_bank(wide = TRUE)$libraries))
  k <- s1$rnase_bias$RFP
  expect_length(k, 7L)
  # weight only at the site and +-3 nt: the smear never leaves the frame
  expect_true(all(k[c(2, 3, 5, 6)] == 0))
  expect_equal(k[4], 10)
  expect_error(realistic_rfp_settings(geometry = "legacy_SRR12651187", frame_spread = TRUE), "needs geometry")
  expect_error(realistic_rfp_settings(frame_spread = "yes"), "TRUE or FALSE")
})

test_that("frame_spread is opt-in in the presets and only changes realistic", {
  r0 <- simulation_preset("realistic")
  r1 <- simulation_preset("realistic", frame_spread = TRUE)
  expect_null(r0$coverage$rnase_bias)
  expect_equal(r1$coverage$rnase_bias$RFP, c(0.5, 0, 0, 10, 0, 0, 0.5))
  expect_identical(r1$coverage$fragment_geometry$frame_bias$source, "none")
  m1 <- simulation_preset("realistic_heterogeneous_multistudy", frame_spread = TRUE)
  expect_equal(m1$coverage$rnase_bias$RFP, r1$coverage$rnase_bias$RFP)
  expect_false(is.null(m1$options$coverageSim.frame_variation))
  for (nm in c("clean", "noisy")) {
    a <- simulation_preset(nm); b <- simulation_preset(nm, frame_spread = TRUE)
    expect_identical(a$coverage$rnase_bias, b$coverage$rnase_bias)
    expect_identical(a$coverage$fragment_geometry$geometry_bank$table, b$coverage$fragment_geometry$geometry_bank$table)
  }
  expect_error(simulation_preset("realistic", frame_spread = NA), "TRUE or FALSE")
})
