test_that("realistic preset keeps t57 and only changes the pause settings", {
  t57 <- codon_bias_preset("t57"); real <- codon_bias_preset("realistic")
  expect_equal(t57$pause_sd, 1.2); expect_equal(t57$pause_prob, 0.45)
  expect_equal(real$pause_sd, 1.0); expect_equal(real$pause_prob, 0.7)
  expect_equal(real[setdiff(names(real), c("pause_sd", "pause_prob"))],
               t57[setdiff(names(t57), c("pause_sd", "pause_prob"))])
  withr::local_options(coverageSim.codon_bias = real)
  expect_equal(codon_bias_options()$pause_sd, 1.0)
})

test_that("realistic_rfp_settings(geometry = 'legacy_SRR12651187') returns the validated t69 arguments", {
  s <- realistic_rfp_settings(geometry = "legacy_SRR12651187")
  expect_equal(names(s), c("dmn_alpha_scale", "fragment_geometry"))
  expect_equal(s$dmn_alpha_scale, 6)
  g <- s$fragment_geometry
  expect_equal(g$source, "learned"); expect_equal(g$site_reference, "a_site")
  expect_equal(g$frame_bias$strength, 0.25)
  expect_equal(sort(unique(g$distribution$fragment_length)), 25:36)
  expect_equal(nrow(g$distribution), 58L)
  expect_equal(sum(g$distribution$probability), 1, tolerance = 0.01)
  expect_equal(nrow(g$frame_bias$table), 36L)
  expect_equal(nrow(coverageSim:::normalize_fragment_geometry(g)$distribution), 58L)
  expect_null(g$geometry_bank)
})

test_that("the default realistic geometry is the multi-library bank", {
  b <- rfp_geometry_bank()
  expect_gte(nrow(b$libraries), 300L)
  expect_gte(data.table::uniqueN(b$libraries$study), 200L)
  expect_lte(max(table(b$libraries$study)), 2L)
  bank <- data.table::as.data.table(b$bank)
  expect_equal(bank[, sum(probability), by = run]$V1, rep(1, nrow(b$libraries)), tolerance = 1e-9)
  expect_true(all(bank$site_offset >= 0 & bank$site_offset < bank$fragment_length))
  expect_true(all(bank$fragment_length %in% 25:36))
  # bank median: unimodal CDS length profile with its mode at 28-30 nt
  med <- data.table::as.data.table(b$median)[, .(p = sum(probability)), by = fragment_length]
  expect_equal(sum(med$p), 1, tolerance = 1e-9)
  expect_true(med$fragment_length[which.max(med$p)] %in% 28:30)
  expect_equal(sum(diff(sign(diff(med$p))) == -2), 1L)
  s <- realistic_rfp_settings()
  g <- coverageSim:::normalize_fragment_geometry(s$fragment_geometry)
  expect_equal(g$geometry_bank$unit, "study")
  expect_equal(nrow(g$geometry_bank$table), nrow(bank))
  expect_equal(g$frame_bias$strength, 0.25)
  expect_error(coverageSim:::normalize_fragment_geometry(
    utils::modifyList(s$fragment_geometry, list(geometry_bank = list(table = bank, unit = "x")))), "unit")
})

test_that("bank geometry is assigned per study and library, deterministically", {
  g <- coverageSim:::normalize_fragment_geometry(realistic_rfp_settings()$fragment_geometry)
  pick <- function(lib, study, gg = g) attr(coverageSim:::geometry_for_library(gg, lib, study), "bank_run")
  libs <- paste0("RFP_WT_r", 1:6)
  a <- vapply(libs, pick, "", study = "studyA")
  expect_identical(a, vapply(libs, pick, "", study = "studyA"))
  # one real study per simulated study
  bank <- g$geometry_bank$table
  expect_equal(data.table::uniqueN(bank[run %in% a, study]), 1L)
  studies <- vapply(paste0("study", 1:20), function(st) {
    r <- pick("RFP_WT_r1", st); bank[run == r, study[1]] }, "")
  expect_gt(data.table::uniqueN(studies), 10L)
  # per library unit: libraries draw independently
  gl <- g; gl$geometry_bank$unit <- "library"
  expect_gt(data.table::uniqueN(vapply(paste0("lib", 1:20), pick, "", study = "s", gg = gl)), 10L)
  one <- coverageSim:::geometry_for_library(g, "RFP_WT_r1", "studyA")
  expect_null(coverageSim:::normalize_fragment_geometry(one)$geometry_bank)
  expect_equal(sum(one$distribution$probability), 1, tolerance = 1e-9)
  # without a bank the geometry is unchanged
  leg <- realistic_rfp_settings(geometry = "legacy_SRR12651187")$fragment_geometry
  expect_identical(coverageSim:::geometry_for_library(leg, "x", "y"), leg)
})

test_that("a tiny simulation runs with the realistic settings", {
  set.seed(9)
  genome <- suppressWarnings(suppressMessages(simGenome(
    n = 4, out_dir = tempfile("genome-"), cds_length = rep(600, 4), max_uorfs = 0, debug_on = FALSE)))
  cds <- ORFik::loadRegion(genome["txdb"], "cds")
  gene <- matrix(2000L, length(cds), 1L, dimnames = list(names(cds), "RFP_x"))
  counts <- SummarizedExperiment::SummarizedExperiment(
    assays = list(gene = gene, leader = gene * 0L, cds = gene), rowRanges = cds,
    colData = S4Vectors::DataFrame(libtype = factor("RFP"), condition = factor("x"),
                                   replicate = "1", row.names = colnames(gene)))
  withr::local_options(coverageSim.codon_bias = codon_bias_preset("realistic"))
  out_dir <- tempfile("reads-"); exp_dir <- tempfile("exp-"); dir.create(out_dir); dir.create(exp_dir)
  on.exit(unlink(c(out_dir, exp_dir), recursive = TRUE))
  experiment <- suppressMessages(do.call(simNGScoverage, c(list(
    simGenome = genome, count_table = counts, out_dir = out_dir, exp_name = "realistic",
    exp_save_dir = exp_dir, libFormats = list(RFP = "ofst"), validate = FALSE),
    realistic_rfp_settings())))
  total <- sum(S4Vectors::mcols(ORFik::fimport(ORFik::filepath(experiment, "default")[1]))$score)
  expect_gt(total, 0)
  src <- data.table::fread(file.path(out_dir, "RFP_x_geometry_source.tsv"))
  expect_true(src$bank_run %in% rfp_geometry_bank()$libraries$run)
  reads <- ORFik::fimport(ORFik::filepath(experiment, "default")[1])
  bank <- data.table::as.data.table(rfp_geometry_bank()$bank)
  lens <- unique(S4Vectors::mcols(reads)$size)
  if (!is.null(lens)) expect_true(all(lens %in% bank[run == src$bank_run, fragment_length]))
})
