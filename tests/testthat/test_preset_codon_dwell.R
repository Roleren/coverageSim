# Codon dwell model in the presets (2026-12-09): realistic / multistudy get codon_dwell_preset("human"), noisy the same
# with every library peaky (peaky_default); clean none; codon_dwell = FALSE gives the presets before. Since 2026-12-16
# (dwell_terms default) the S12 global / study layers are off; with options(coverageSim.dwell_terms = FALSE) they are on.

test_that("presets carry the codon dwell model; codon_dwell = FALSE removes only that", {
  # with the unified dwell model default (2026-12-16) the S12 global / study layers are off in the presets
  human <- utils::modifyList(codon_dwell_preset("human"), list(global = "none", study_dwell = FALSE))
  expect_identical(simulation_preset("realistic")$options$coverageSim.codon_dwell, human)
  expect_identical(simulation_preset("realistic_heterogeneous_multistudy")$options$coverageSim.codon_dwell, human)
  noisy <- simulation_preset("noisy")$options$coverageSim.codon_dwell
  expect_identical(noisy[c("peaky_power", "peaky_var_ratio", "peaky_default")], list(peaky_power = 1.6, peaky_var_ratio = 2.5,
                                                                                   peaky_default = TRUE))
  expect_identical(noisy[setdiff(names(human), c("peaky_power", "peaky_var_ratio"))],
                   human[setdiff(names(human), c("peaky_power", "peaky_var_ratio"))])
  expect_null(simulation_preset("clean")$options$coverageSim.codon_dwell)
  for (n in c("realistic", "noisy", "realistic_heterogeneous_multistudy")) {
    on <- simulation_preset(n); off <- simulation_preset(n, codon_dwell = FALSE)
    expect_null(off$options$coverageSim.codon_dwell)
    expect_identical(names(off$options), setdiff(names(on$options), "coverageSim.codon_dwell"))
    expect_identical(deparse(off$coverage), deparse(on$coverage))
    expect_identical(deparse(off$genome), deparse(on$genome))
  }
  expect_error(simulation_preset("realistic", codon_dwell = NA), "codon_dwell")
})

test_that("peaky_default marks libraries without a colData peaky value", {
  coldata <- S4Vectors::DataFrame(row.names = c("L1", "L2", "L3"))
  withr::with_options(list(coverageSim.codon_dwell = list(peaky_power = 1.6, peaky_default = TRUE)), {
    d <- codon_dwell_run_setup(coldata, rownames(coldata))
    expect_false(is.null(d))
    expect_identical(unname(d$peaky), c(TRUE, TRUE, TRUE))
    coldata$peaky <- c(FALSE, NA, TRUE)
    d <- codon_dwell_run_setup(coldata, rownames(coldata))
    expect_identical(unname(d$peaky), c(FALSE, TRUE, TRUE))
    expect_identical(library_dwell_for_region(d, NULL, "L2")$power, 1.6)
    expect_identical(library_dwell_for_region(d, NULL, "L1")$power, 1)
  })
  # default FALSE: nothing changes
  withr::with_options(list(coverageSim.codon_dwell = NULL), {
    expect_null(codon_dwell_run_setup(S4Vectors::DataFrame(row.names = "L1"), "L1"))
  })
  withr::with_options(list(coverageSim.codon_dwell = list(peaky_default = NA)), expect_error(codon_dwell_options()))
})
