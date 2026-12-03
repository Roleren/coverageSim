# "clean" since 2026-12-03 (Carina / claude-megafst): human_v2 at half strength (the mirror of "noisy") and the read
# geometry of the human ultraperiodic track; the former clean stays reachable as clean_model = "legacy".

test_that("clean codon layer is human_v2 at half strength, the same structure as realistic and noisy", {
  v2 <- codon_bias_preset("human_v2"); cl <- codon_bias_preset("clean"); nz <- codon_bias_preset("noisy")
  expect_equal(cl$pause_sd, v2$pause_sd / 2)
  expect_equal(cl$contrast_sd, v2$contrast_sd / 2)
  expect_equal(cl$field$field_var, v2$field$field_var / 2)
  expect_equal(cl$field$gene_sd, v2$field$gene_sd / 2)
  expect_identical(cl$sharpen, v2$sharpen)
  expect_identical(cl$pause_prob, v2$pause_prob)
  expect_false(isTRUE(cl$field$gc_bias))
  # ordering of the codon noise: clean < realistic < noisy
  expect_true(cl$pause_sd < v2$pause_sd && v2$pause_sd < nz$pause_sd)
  expect_true(all(cl$field$field_var < v2$field$field_var & v2$field$field_var < nz$field$field_var))
  withr::with_options(list(coverageSim.codon_bias = cl), expect_true(codon_bias_options()$field$active))
})

test_that("clean uses the ultraperiodic geometry with a frame-keeping kernel and a weak 3'UTR layer", {
  u <- ultraperiodic_rfp_geometry()
  expect_equal(u$site_reference, "a_site")
  expect_equal(sum(u$distribution$probability), 1, tolerance = 1e-9)
  expect_gt(u$frame0, 0.88)
  ls <- data.table::as.data.table(u$distribution)[, .(p = sum(probability)), by = fragment_length]
  expect_gt(ls[fragment_length %in% 28:29, sum(p)], 0.9)
  p <- simulation_preset("clean")
  g <- p$coverage$fragment_geometry
  expect_equal(g$distribution, u$distribution)
  expect_null(g$geometry_bank)
  expect_identical(g$frame_bias, list(source = "none"))
  k <- p$coverage$rnase_bias$RFP
  expect_true(all(k[c(2, 3, 5, 6)] == 0))
  expect_equal(p$options$coverageSim.utr3$plateau_prob, utr3_preset("human")$plateau_prob / 2)
  expect_identical(p$options$coverageSim.codon_bias, codon_bias_preset("clean"))
})

test_that("clean_model = 'legacy' reproduces the former clean preset", {
  leg <- simulation_preset("clean", clean_model = "legacy")
  geo <- realistic_rfp_settings()$fragment_geometry
  expect_identical(leg$options$coverageSim.codon_bias,
                   list(per_genome_draws = TRUE, sharpen = "fixed", sharpen_power = 1, pause_sd = 0, pause_prob = 0))
  expect_identical(leg$options$coverageSim.utr3, list())
  expect_equal(leg$coverage$rnase_bias$RFP, c(0.05, 0.4, 0.05, 10, 0.4, 0.05, 0.05))
  expect_equal(leg$coverage$fragment_geometry$distribution, single_offset_geometry(geo$distribution))
  # other presets ignore clean_model
  expect_identical(simulation_preset("realistic", clean_model = "legacy")$coverage, simulation_preset("realistic")$coverage)
  expect_error(simulation_preset("clean", clean_model = "bogus"))
})
