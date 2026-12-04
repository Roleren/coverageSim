# Frame follow-ups (claude-megafst decisions 2026-12-03): random bank pick per seed, lower gene-level frame
# variation in the multistudy preset under frame_spread.

bank_for_test <- function(pick = NULL, seed = 1L, unit = "study") {
  b <- realistic_rfp_settings()$fragment_geometry$geometry_bank
  b$seed <- as.integer(seed); b$unit <- unit
  if (!is.null(pick)) b$pick <- pick
  normalize_geometry_bank(b)
}

test_that("bank pick defaults to random and keeps sequential reachable", {
  expect_identical(bank_for_test()$pick, "random")
  expect_identical(bank_for_test("sequential")$pick, "sequential")
  expect_identical(realistic_rfp_settings(geometry_pick = "sequential")$fragment_geometry$geometry_bank$pick, "sequential")
  expect_error(bank_for_test("other"), "must be 'random' or 'sequential'")
  expect_error(realistic_rfp_settings(geometry_pick = "other"))
})

test_that("sequential pick reproduces the former rule exactly", {
  b <- bank_for_test("sequential", seed = 5L)
  runs <- unique(b$table[, .(study, run)]); studies <- unique(runs$study)
  st <- studies[(name_seed("study1") + 5L) %% length(studies) + 1L]
  in_study <- runs[runs$study == st, run]
  expect_identical(geometry_bank_pick(b, "RFP_WT_1", "study1"), in_study[(name_seed("RFP_WT_1") + 5L) %% length(in_study) + 1L])
})

test_that("random pick: deterministic per seed, does not touch the session RNG, seeds are not neighbours", {
  b1 <- bank_for_test(seed = 1L)
  set.seed(42); before <- .Random.seed
  a <- geometry_bank_pick(b1, "RFP_WT_1", "study1")
  expect_identical(.Random.seed, before)
  expect_identical(geometry_bank_pick(b1, "RFP_WT_1", "study1"), a)
  studies_of <- function(pick) {
    b0 <- bank_for_test(pick); runs <- unique(b0$table[, .(study, run)])
    vapply(1:20, function(s) { b <- bank_for_test(pick, seed = s)
      runs$study[runs$run == geometry_bank_pick(b, "RFP_WT_1", "study1")][1] }, "")
  }
  studies <- unique(unique(bank_for_test()$table[, .(study, run)])$study)
  idx <- function(x) match(x, studies)
  seq_steps <- diff(idx(studies_of("sequential"))); rnd_steps <- diff(idx(studies_of("random")))
  expect_true(all(seq_steps == 1L | seq_steps == 1L - length(studies)))  # former rule: neighbours in name order
  expect_true(mean(abs(rnd_steps) == 1L) < 0.5)                          # random: mostly not neighbours
  expect_gt(length(unique(studies_of("random"))), 15)
})

test_that("library unit uses the same pick rule", {
  b <- bank_for_test(seed = 3L, unit = "library")
  r <- geometry_bank_pick(b, "RFP_WT_2", "study1")
  expect_true(r %in% b$table$run)
  expect_identical(geometry_bank_pick(b, "RFP_WT_2", "study1"), r)
})

test_that("multistudy frame variation is 0.08 with frame_spread, 0.15 without", {
  expect_equal(realistic_heterogeneous_multistudy_preset()$options$coverageSim.frame_variation$sd, 0.15)
  expect_equal(realistic_heterogeneous_multistudy_preset(frame_spread = TRUE)$options$coverageSim.frame_variation$sd, 0.08)
})

test_that("seeds near the integer limit do not overflow (seed + study hash)", {
  for (pick in c("random", "sequential")) for (unit in c("study", "library")) {
    b <- bank_for_test(pick, seed = 2147383647L, unit = unit)
    r <- expect_no_error(geometry_bank_pick(b, "RFP_WT_1", "study1"))
    expect_true(r %in% b$table$run)
    b$seed <- .Machine$integer.max
    expect_true(geometry_bank_pick(b, "RFP_WT_1", "study1") %in% b$table$run)
  }
})

test_that("ordinary seeds pick the same library as before the overflow guard", {
  old_pick <- function(bank, library, study = "study1") {  # the rule before the guard, for small seeds
    runs <- unique(bank$table[, .(study, run)]); random <- !identical(bank$pick, "sequential")
    pos <- function(name, n, seed) { k <- name_seed(name) %% n + 1L
      if (random) with_seed(seed, sample.int(n))[k] else (name_seed(name) + seed) %% n + 1L }
    studies <- unique(runs$study); st <- studies[pos(study, length(studies), bank$seed)]
    in_study <- runs[runs$study == st, run]
    in_study[pos(library, length(in_study), bank$seed + if (random) name_seed(st) else 0L)]
  }
  for (pick in c("random", "sequential")) for (s in 1:15) {
    b <- bank_for_test(pick, seed = s)
    expect_identical(geometry_bank_pick(b, "RFP_WT_1", "study1"), old_pick(b, "RFP_WT_1", "study1"))
  }
})
