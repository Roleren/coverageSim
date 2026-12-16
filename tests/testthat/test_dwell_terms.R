# Unified dwell model reader and composition (dwell_terms.R), on a tiny synthetic dwell_terms table.

udm_toy_terms <- function() {
  r <- function(window, term_class, term, offsets, site, level1, estimate, level2 = NA_character_, weight = NA_real_,
                stratum = "elong", scope = "consensus:homo_sapiens")
    data.table::data.table(scope = scope, library = "pooled", stratum = stratum, window = window,
                           term_class = term_class, term = term, offsets = offsets, site = site, level1 = level1,
                           level2 = level2, estimate = estimate, se = 0.01, n_obs = 1000, weight = weight,
                           amplitude = NA_real_, support = "ok", model_version = "udm-1.0.0",
                           design_signature = "toy")
  data.table::rbindlist(list(
    r("w10_5", "aa", "A:K", "0", "A", "K", 0.5, weight = 0.06),
    r("w10_5", "syn", "A:AAA", "0", "A", "AAA", 0.1, weight = 0.03),
    r("w10_5", "aa", "P:P", "-1", "P", "P", 0.3, weight = 0.05),
    r("w10_5", "aa", "P:K", "-1", "P", "K", -0.2, weight = 0.06),
    r("w10_5", "aa", "-5:D", "-5", "-5", "D", 0.05, weight = 0.05),
    r("w10_5", "pair", "E-P:P-P", "-2,-1", "E-P", "P", 0.37, level2 = "P", weight = 0.006),
    r("w10_5", "pair", "P-A:P-P", "-1,0", "P-A", "P", -0.13, level2 = "P", weight = 0.006),
    r("w10_5", "motif", "PPP@-3", "-3,-2,-1", "", "PPP@-3", -0.3, weight = 0.0012),
    r("w10_5", "motif", "tunnel_KR:2", "-10,-9,-8,-7,-6,-5,-4,-3", "", "tunnel_KR:2", 0.02, weight = 0.17),
    r("w10_5", "motif", "tunnel_KR:4+", "-10,-9,-8,-7,-6,-5,-4,-3", "", "tunnel_KR:4+", -0.05, weight = 0.02),
    r("EPA", "aa", "A:K", "0", "A", "K", 9, weight = 0.06),           # other window: must be ignored
    r("state", "state", "#:ATG", "0", "", "ATG", 1),
    r("state", "state", "#:*", "0", "", "*", 0.4),
    r("state", "state", "#+1:ATG", "+1", "", "ATG", 0.7),
    r("state", "state", "&-1:TAA", "-1", "", "TAA", 0.2),
    r("state", "state", "&:TAA", "0", "", "TAA", 1.2),
    r("state", "state", "&+1:TAA", "+1", "", "TAA", -1),
    r("state", "state", "#&:ATG-TAA", "0", "", "ATG", 2, level2 = "TAA"),
    r("state", "ramp", "ramp:3", "0", "", "3", 0.4),
    r("state", "ramp", "stop_ramp:-1", "0", "", "-1", -0.1),
    r("state", "state", "#:ATG", "0", "", "ATG", 3, stratum = "init_inhib"),
    r("tech", "tech_endbias", "5p:28:1:A", "", "", "A", 5)
  ))
}

udm_write_toy <- function(dir, terms = udm_toy_terms()) {
  f <- file.path(dir, "dwell_terms_toy.csv.gz")
  data.table::fwrite(terms, f)
  writeLines(c("organism: homo_sapiens", "version: toy_v1"), file.path(dir, "dwell_terms_toy.README"))
  f
}

test_that("load_dwell_terms reads a table, keeps one scope, the elong rows and the chosen state stratum", {
  dir <- withr::local_tempdir()
  f <- udm_write_toy(dir)
  dt <- load_dwell_terms("human", path = f)
  expect_s3_class(dt, "coverageSim_dwell_terms")
  expect_equal(dt$model_version, "udm-1.0.0")
  expect_equal(dt$header$version, "toy_v1")
  expect_false(any(startsWith(dt$terms$term_class, "tech")))
  expect_false("EPA" %in% dt$terms$window)
  expect_equal(dt$terms[term == "#:ATG"]$estimate, 1)
  hi <- load_dwell_terms("human", path = f, stratum = "init_inhib")
  expect_equal(hi$terms[term == "#:ATG"]$estimate, 3)
  expect_true(all(hi$terms[term_class == "aa"]$stratum == "elong"))   # elongation rows stay elong (O6)
  expect_error(load_dwell_terms("human", path = f, scope = "library:SRR1"), "not in")
  sub_dir <- function(name) { d <- file.path(dir, name); dir.create(d); d }
  bad <- udm_toy_terms(); bad[, estimate := NULL]
  expect_error(load_dwell_terms("human", path = udm_write_toy(sub_dir("bad"), bad)), "lacks columns")
  v2 <- udm_toy_terms(); v2[, model_version := "udm-2.0.0"]
  expect_error(load_dwell_terms("human", path = udm_write_toy(sub_dir("v2"), v2)), "not supported")
})

test_that("dwell_eta follows the coordinate table on toy ORFs (MKPGF*, start-stop, PP)", {
  dt <- load_dwell_terms("human", path = udm_write_toy(withr::local_tempdir()))
  e <- dwell_eta(dt, c(mkpgf = "ATGAAACCCGGGTTTTAA", ss = "ATGTAA", pp = "ATGCCCCCAAAATAA"))
  m <- e[orf == "mkpgf"]
  expect_equal(m$codon, 1:6)
  # p1: A = AAA (0.5 + 0.1) + #:ATG; p2: P = K (-0.2) + #+1; p3: P = P (0.3) + ramp:3 + stop_ramp:-1;
  # p4: &-1; p5: & (stop in A has no aa / syn); p6: &+1
  expect_equal(m$eta, c(1.6, 0.5, 0.6, 0.2, 1.2, -1))
  expect_equal(e[orf == "ss"]$eta, c(2, -1))        # #& replaces # and & at the start-stop ribosome
  p <- e[orf == "pp"]
  expect_equal(p[codon == 3]$dw_pair, 0.37)           # E = CCC, P = CCA
  expect_equal(p[codon == 2]$dw_pair, -0.13)          # P = CCC, A = CCA
  expect_equal(e[orf == "mkpgf"]$dw_motif, rep(0, 6))
  ea <- dwell_eta(dt, c(mkpgf = "ATGAAACCCGGGTTTTAA"), index = "A")
  expect_equal(ea$codon, 2:7)
})

test_that("weight vectors: a_shift 1 = P-site codon i, a_shift 0 = A-site codon i (P codon i - 1)", {
  dt <- load_dwell_terms("human", path = udm_write_toy(withr::local_tempdir()))
  cods <- list(g1 = c("ATG", "AAA", "CCC", "GGG", "TTT", "TAA"))
  p <- dwell_eta_vectors(dt$terms, cods, a_shift = 1L)[[1]]
  a <- dwell_eta_vectors(dt$terms, cods, a_shift = 0L)[[1]]
  expect_length(p, 6); expect_length(a, 6)
  expect_equal(p, c(1.6, 0.5, 0.6, 0.2, 1.2, -1))
  # codon 1 in the A site: P site on the leader codon; only context (A = ATG has no K row) and no #-1 row -> 0
  expect_equal(a, c(0, p[1:5]))
  expect_equal(which.max(p), 1L); expect_equal(which.max(a), 2L)   # the initiating ribosome
})

test_that("dwell_eta equals ORFik's reference dwell_terms_eta", {
  skip_if_not(requireNamespace("ORFik", quietly = TRUE) && utils::packageVersion("ORFik") >= "1.29.33" &&
                exists("dwell_terms_eta", envir = asNamespace("ORFik")), "ORFik >= 1.29.33 not available")
  dt <- load_dwell_terms("human", path = udm_write_toy(withr::local_tempdir()))
  set.seed(1)
  sense <- names(Biostrings::GENETIC_CODE)[Biostrings::GENETIC_CODE != "*"]
  rnd <- vapply(1:20, function(i) paste0("ATG", paste(sample(c(sense, rep(c("CCC", "AAA", "AAG"), 8)),
                                                             sample(0:40, 1), TRUE), collapse = ""), "TAA"), "")
  seqs <- c(mkpgf = "ATGAAACCCGGGTTTTAA", ss = "ATGTAA", l3 = "ATGAAATAA", pp = "ATGCCCCCCCCAAAATAA",
            ctg = "CTGAAACCCTAA", stats::setNames(rnd, paste0("r", 1:20)))
  ours <- dwell_eta(dt, seqs)
  # DNAStringSet: ORFik 1.29.34 drops the names of a plain character vector (as.character)
  ref <- data.table::as.data.table(ORFik::dwell_terms_eta(dt$terms, Biostrings::DNAStringSet(seqs)))
  expect_equal(ours$orf, ref$orf); expect_equal(ours$codon, ref$codon)
  for (col in c("eta", "dw_main", "dw_pair", "dw_motif", "dw_state")) expect_equal(ours[[col]], ref[[col]], tolerance = 1e-12)
  # library amplitudes on the consensus shapes
  lib <- data.table::rbindlist(list(dt$terms, data.table::data.table(
    window = "w10_5", term_class = "amplitude", term = c("pair_block:E-P", "cell:P-A:P-P", "motif:PPP@-3"),
    amplitude = c(0.5, 2, 0))), fill = TRUE)
  expect_equal(dwell_eta(lib, seqs)$eta, ORFik::dwell_terms_eta(lib, seqs)$eta, tolerance = 1e-12)
})

test_that("dwell_terms path: no smoothing / sharpening, start and stop ratios ignored", {
  dt <- load_dwell_terms("human", path = udm_write_toy(withr::local_tempdir()))
  cods <- list(g1 = c("ATG", rep(c("AAA", "CCC", "GGG"), 10), "TTT", "TAA"))
  alpha <- lapply(dwell_eta_vectors(dt$terms, cods, 1L), exp)
  attr(alpha, "dwell_terms") <- TRUE
  withr::local_options(coverageSim.codon_bias = list(start_ratio = 50, stop_ratio = 50))
  res <- sim_sequence_bias(NULL, lengths(alpha) * 3, alpha, shapes(9), rnase_acf = NULL)[[1]]
  site <- res[seq(1, length(res), 3)]
  # the codon weights reach the nucleotide level unchanged up to the scale (no smoothing, no ratio imposition)
  expect_equal(site / sum(site), alpha[[1]] / sum(alpha[[1]]), tolerance = 1e-8)
})

test_that("seq_bias AUTO: dwell_terms by default, the retired table only with the option FALSE", {
  withr::local_options(coverageSim.dwell_terms = FALSE)
  auto <- resolve_seq_bias("AUTO", "simulated_rpf", "p_site")
  expect_true(is.data.frame(auto) && all(c("seqs", "alpha") %in% names(auto)))
  expect_false(dwell_terms_active())
  f <- udm_write_toy(withr::local_tempdir())
  withr::local_options(coverageSim.dwell_terms = list(path = f, seed = 3L))
  r <- resolve_seq_bias("AUTO", "simulated_rpf", "p_site")
  expect_true(is_dwell_terms(r)); expect_equal(attr(r, "draw")$seed, 3L)
  expect_true(is_dwell_terms(resolve_seq_bias("dwell_terms", "simulated_rpf", "p_site")))
  expect_identical(resolve_seq_bias(r, "simulated_rpf", "p_site"), r)
  expect_message(dwell_terms_check_options(r, NULL), "smoothing off")
  bad_s12 <- list(opts = list(global = "atlas", study_dwell = FALSE))
  expect_error(suppressMessages(dwell_terms_check_options(r, bad_s12)), "twice")
})

test_that("library draws: study-shared, library-specific, amplitudes scale pair cells; session RNG untouched", {
  f <- udm_write_toy(withr::local_tempdir())
  spread <- data.table::data.table(window = c("w10_5", "w10_5", "state", "w10_5"),
                                   term_class = c("aa", "syn", "state", "amplitude"),
                                   term = c("A:K", "A:AAA", "&:TAA", "pair_block:E-P"),
                                   sd_study = c(0.2, 0.1, 0.3, NA), sd_library = c(0.05, 0.05, 0.1, NA),
                                   amp_sd_study = c(NA, NA, NA, 0.3), amp_sd_library = c(NA, NA, NA, 0.1))
  dt <- load_dwell_terms("human", path = f, spread = spread)
  set.seed(9); r0 <- stats::runif(1); set.seed(9)
  l1 <- dwell_terms_draw_library(dt, "S1", "lib1"); l1b <- dwell_terms_draw_library(dt, "S1", "lib1")
  expect_equal(stats::runif(1), r0)
  expect_equal(l1, l1b)
  l2 <- dwell_terms_draw_library(dt, "S1", "lib2"); l3 <- dwell_terms_draw_library(dt, "S2", "lib3")
  d <- function(x, t) x[term == t]$estimate - dt$terms[term == t]$estimate
  expect_false(isTRUE(all.equal(d(l1, "A:K"), d(l2, "A:K"))))
  # study part shared: without library spread, libraries of one study are identical, other studies differ
  s1 <- dwell_terms_draw_library(dt, "S1", "lib1", library_scale = 0)
  s2 <- dwell_terms_draw_library(dt, "S1", "lib2", library_scale = 0)
  expect_equal(s1$estimate, s2$estimate)
  expect_false(isTRUE(all.equal(d(s1, "A:K"), d(l3, "A:K"))))
  expect_equal(d(l1, "P:P"), 0)                                   # no spread row: consensus kept
  a <- l1[term == "pair_block:E-P"]$amplitude
  expect_length(a, 1)
  e1 <- dwell_eta(l1, c(pp = "ATGCCCCCAAAATAA"))[codon == 3]$dw_pair
  expect_equal(e1, 0.37 * a)
  run <- dwell_terms_run_setup(dt, list(study = c("S1", "S1")), c("lib1", "lib2"))
  fac <- dwell_terms_library_factors(run, list(c("ATG", "AAA", "AAA", "TAA")), "lib1", 1L)[[1]]
  expect_equal(log(fac), dwell_eta_vectors(l1, list(c("ATG", "AAA", "AAA", "TAA")))[[1]] -
                 dwell_eta_vectors(dt$terms, list(c("ATG", "AAA", "AAA", "TAA")))[[1]])
})

test_that("the shipped human snapshot loads with consensus rows only", {
  snaps <- dwell_terms_snapshots("homo_sapiens")
  expect_true(length(snaps) >= 1L)
  dt <- load_dwell_terms("homo_sapiens")
  expect_equal(dt$scope, "consensus:homo_sapiens")
  expect_true(all(c("aa", "syn", "state") %in% dt$terms$term_class))
  e <- dwell_eta(dt, c(x = "ATGAAACCCGGGCCCCCCCCCAAAGAATTTTAA"))
  expect_true(all(is.finite(e$eta)))
})

test_that("simNGScoverage on the dwell_terms path: planted A-site codon effect, record written, AUTO untouched", {
  set.seed(78)
  genome_dir <- withr::local_tempdir("udm-genome-"); exp_dir <- withr::local_tempdir("udm-exp-")
  out_dir <- withr::local_tempdir("udm-out-")
  sg <- suppressWarnings(simGenome(n = 4, out_dir = genome_dir, max_uorfs = 0, cds_length = rep(1500, 4),
                                   export_txdb = TRUE))
  cds <- ORFik::loadRegion(sg["txdb"], "cds")
  ct <- simCountTables(cds, libtypes = "RFP", print_statistics = FALSE, plot_PCA = FALSE, interceptMean = 11,
                       replicates = 1)
  rt <- simCountTablesRegions(ct, regionsToSample = "cds")
  rt <- assign_dwell_groups(rt, study = c("S1", "S2"))
  terms <- udm_toy_terms()
  terms <- rbind(terms, terms[term == "A:AAA"][, `:=`(term = "A:GAA", level1 = "GAA", estimate = log(8))])
  f <- udm_write_toy(withr::local_tempdir(), terms)
  spread <- data.table::data.table(window = "w10_5", term_class = "syn", term = "A:AAA", sd_study = 0.3,
                                   sd_library = 0.1)
  withr::local_options(coverageSim.codon_bias = list(start_ratio = 6), coverageSim.codon_dwell = NULL,
                       coverageSim.dwell_terms = list(path = f, spread = spread))
  expect_message(
    experiment <- simNGScoverage(sg, rt, out_dir = out_dir, exp_name = basename(out_dir), exp_save_dir = exp_dir,
                                 validate = FALSE, ground_truth = TRUE, rnase_bias = list(RFP = NULL)),
    "start_ratio) ignored")
  rec <- data.table::fread(file.path(out_dir, "dwell_terms_used.tsv"))
  expect_equal(rec$model_version, "udm-1.0.0"); expect_true(rec$spread)
  truth <- lapply(colnames(rt), function(l) data.table::fread(file.path(out_dir, paste0(l, "_ground_truth.tsv"))))
  for (t in truth) {
    share <- t[codon == "GAA", sum(score)] / sum(t$score)
    freq <- t[, mean(codon == "GAA")]
    expect_gt(share / freq, 3)
  }
})

test_that("review 20261211: presets switch off the S12 global / study layers on the dwell_terms path", {
  old <- options(coverageSim.dwell_terms = TRUE); on.exit(options(old))
  p <- coverageSim:::preset_codon_dwell("realistic")$coverageSim.codon_dwell
  expect_equal(p$global, "none"); expect_false(p$study_dwell)
  n <- coverageSim:::preset_codon_dwell("noisy")$coverageSim.codon_dwell
  expect_equal(n$global, "none"); expect_equal(n$peaky_power, 1.6)
  options(coverageSim.dwell_terms = NULL)      # the default: dwell_terms on
  expect_equal(coverageSim:::preset_codon_dwell("realistic")$coverageSim.codon_dwell$global, "none")
  options(coverageSim.dwell_terms = FALSE)     # retired path: the S12 layers as before 2026-12-16
  expect_equal(coverageSim:::preset_codon_dwell("realistic")$coverageSim.codon_dwell$global, "h1")
})

test_that("review 20261211: peaky power leaves the state factor unchanged on the dwell_terms path", {
  x <- coverageSim:::peaky_weights(c(4, 1, 2, 1, 3), 2, c(4, 1, 1, 1, 3))
  # elongation part (x / state) squared, states kept: 4 -> 4, 2 -> 4, 3 -> 3
  expect_equal(coverageSim:::peaky_weights(c(4, 1, 2), 2), c(16, 1, 4))
  expect_equal(x / x[2], c(4, 1, 4, 1, 3), tolerance = 1e-8)
})

test_that("review 20261216 A: peaky power acts on elongation only, also on the library's own state draws", {
  # elongation part powered and rescaled to its mean, states (consensus x library draw) multiplied back unchanged
  e <- c(1, 0.5, 2, 1, 1.5, 0.8); s <- c(6, 1.2, 1, 1, 1, 3)
  y <- coverageSim:::peaky_weights(e * s, 1.6, s)
  expect_equal(mean(y / s), mean(e))
  expect_equal((y / s) / e^1.6, rep((y / s)[1], 6))
  # library factors carry their state + ramp part; sim_sequence_bias() takes it out of the power
  f <- udm_write_toy(withr::local_tempdir())
  spread <- data.table::data.table(window = c("w10_5", "state", "state"), term_class = c("aa", "state", "state"),
                                   term = c("A:K", "#:ATG", "&:TAA"), sd_study = c(0.3, 0.8, 0.8),
                                   sd_library = c(0.1, 0.4, 0.4), amp_sd_study = NA_real_, amp_sd_library = NA_real_)
  dt <- load_dwell_terms("human", path = f, spread = spread)
  run <- dwell_terms_run_setup(dt, list(study = "S1"), "lib1")
  cods <- list(g1 = c("ATG", "AAA", "CCC", "AAA", "GGG", "TTT", "AAA", "CCC", "TAA"))
  fac <- dwell_terms_library_factors(run, cods, "lib1", 1L)
  st <- attr(fac, "udm_state")[[1]]
  expect_equal(log(st), dwell_eta_vectors(run$tables$lib1, cods, part = "dw_state")[[1]] -
                 dwell_eta_vectors(run$consensus, cods, part = "dw_state")[[1]])
  expect_false(isTRUE(all.equal(st[1], 1)))                     # the library's #:ATG draw
  am <- list(g1 = exp(dwell_eta_vectors(dt$terms, cods)[[1]]))
  sf <- exp(dwell_eta_vectors(dt$terms, cods, part = "dw_state")[[1]])
  attr(am, "dwell_terms") <- TRUE; attr(am, "state_factor") <- list(sf)
  w <- coverageSim:::sim_sequence_bias(NULL, 3L * length(cods$g1), am, seq_acf = NULL, rnase_acf = NULL,
                                       codon_factors = fac, peaky_power = 1.6)[[1]]
  w <- w[seq(1L, length(w), 3L)]
  full_state <- sf * st
  elong <- am$g1 * fac[[1]] / full_state
  r <- (w / full_state) / elong^1.6
  expect_equal(r, rep(r[1], length(r)))          # every codon: elongation^1.6 x its full state, no state^1.6
})

# ---- v2 default switch (2026-12-16) --------------------------------------------------------------------------------

udm_v2_expect <- function(dt, org, version) {
  expect_true(is_dwell_terms(dt))
  expect_equal(dt$organism, org)
  expect_equal(dt$scope, paste0("consensus:", org))
  expect_equal(basename(dt$source), paste0("dwell_terms_", org, "_", version, ".csv.gz"))
  expect_equal(dt$header$version, version)
  expect_equal(dt$model_version, "udm-1.0.0")
  expect_match(dt$header$model, "^FULL")
  expect_equal(dt$window, "w10_5"); expect_equal(dt$stratum, "elong")
  n <- table(dt$terms$term_class)
  # full model v2: 9 pair blocks x 400 cells, aa 16 offsets x 20, syn, 8 motif rows, states incl. #-1, ramps
  expect_equal(as.integer(n[["pair"]]), 3600L); expect_equal(as.integer(n[["aa"]]), 320L)
  expect_equal(as.integer(n[["syn"]]), 976L); expect_equal(as.integer(n[["motif"]]), 8L)
  expect_equal(length(unique(dt$terms[term_class == "pair"]$site)), 9L)
  expect_true(any(startsWith(dt$terms[term_class == "state"]$term, "#-1:")))
  expect_true(all(dt$terms$stratum == "elong"))
  expect_false(any(startsWith(dt$terms$term_class, "tech")))
  # the spread table that belongs to the snapshot is loaded by default
  expect_false(is.null(dt$spread))
  expect_true(all(c("aa", "syn", "state", "ramp", "amplitude") %in% dt$spread$term_class))
  expect_true(all(dt$spread[term_class %in% c("aa", "syn")]$sd_study >= 0, na.rm = TRUE))
  e <- dwell_eta(dt, c(x = "ATGAAACCCGGGCCCCCCCCCAAAGAATTTTAA"))
  expect_true(all(is.finite(e$eta)))
  expect_true(any(e$dw_pair != 0)); expect_true(any(e$dw_state != 0))
}

test_that("defaults load the v2 tables: human v2_20261211 and mouse v2_20261214, each with its spread", {
  hs <- load_dwell_terms()                       # organism default: human
  udm_v2_expect(hs, "homo_sapiens", "v2_20261211")
  udm_v2_expect(load_dwell_terms("human"), "homo_sapiens", "v2_20261211")
  mm <- load_dwell_terms("mus_musculus")
  udm_v2_expect(mm, "mus_musculus", "v2_20261214")
  udm_v2_expect(load_dwell_terms("mouse"), "mus_musculus", "v2_20261214")
  # the two organisms are different fits
  k <- c("term_class", "term")
  m <- merge(hs$terms[term_class %in% c("aa", "syn")], mm$terms[term_class %in% c("aa", "syn")], by = k)
  expect_equal(nrow(m), 1296L)
  expect_false(isTRUE(all.equal(m$estimate.x, m$estimate.y)))
  expect_gt(stats::cor(m$estimate.x, m$estimate.y), 0.7)   # conserved elongation, not identical
  # the retired v1 (lean) snapshot is no longer shipped
  expect_false(any(grepl("_v1_", dwell_terms_snapshots("homo_sapiens"))))
  # spread = FALSE / NULL: consensus only; TRUE on a file without a spread table: error
  expect_null(load_dwell_terms("mouse", spread = FALSE)$spread)
  expect_null(load_dwell_terms("mouse", spread = NULL)$spread)
  f <- udm_write_toy(withr::local_tempdir())
  expect_null(load_dwell_terms("human", path = f)$spread)
  expect_error(load_dwell_terms("human", path = f, spread = TRUE), "no dwell_terms spread")
})

test_that("seq_bias AUTO resolves to the v2 snapshots by default (human) and with the organism option (mouse)", {
  withr::local_options(coverageSim.dwell_terms = NULL)
  expect_true(dwell_terms_active())
  for (site in c("p_site", "a_site")) {
    r <- resolve_seq_bias("AUTO", "simulated_rpf", site)
    udm_v2_expect(r, "homo_sapiens", "v2_20261211")
  }
  udm_v2_expect(resolve_seq_bias("AUTO", "legacy_point", "p_site"), "homo_sapiens", "v2_20261211")
  withr::local_options(coverageSim.dwell_terms = TRUE)
  udm_v2_expect(resolve_seq_bias("AUTO", "simulated_rpf", "p_site"), "homo_sapiens", "v2_20261211")
  withr::local_options(coverageSim.dwell_terms = list(organism = "mus_musculus"))
  udm_v2_expect(resolve_seq_bias("AUTO", "simulated_rpf", "p_site"), "mus_musculus", "v2_20261214")
  withr::local_options(coverageSim.dwell_terms = list(organism = "mus_musculus", spread = FALSE))
  r <- resolve_seq_bias("AUTO", "simulated_rpf", "p_site")
  expect_equal(r$organism, "mus_musculus"); expect_null(r$spread)
})

test_that("presets with the default: S12 layers off, clean takes the consensus without spread", {
  withr::local_options(coverageSim.dwell_terms = NULL)
  cl <- simulation_preset("clean")
  expect_identical(cl$options$coverageSim.dwell_terms, list(spread = FALSE))
  expect_identical(simulation_preset("clean", clean_model = "legacy")$options$coverageSim.dwell_terms,
                   list(spread = FALSE))
  withr::with_options(cl$options, {
    r <- resolve_seq_bias("AUTO", "simulated_rpf", "a_site")
    expect_equal(r$organism, "homo_sapiens"); expect_null(r$spread)
  })
  re <- simulation_preset("realistic")
  expect_null(re$options$coverageSim.dwell_terms)
  expect_equal(re$options$coverageSim.codon_dwell$global, "none")
  expect_false(re$options$coverageSim.codon_dwell$study_dwell)
  expect_match(re$description, "unified dwell model v2")
  # review 20261216 B: descriptions name what acts on the dwell model path, not the retired codon layer
  expect_no_match(re$description, "codon_bias_preset('human_v2'), realistic_rfp", fixed = TRUE)
  expect_match(re$description, "start / stop ratios", fixed = TRUE)
  expect_no_match(cl$description, "turned down", fixed = TRUE)
  expect_match(cl$description, "dwell model v2 consensus", fixed = TRUE)
  expect_match(simulation_preset("noisy")$description, "not on start / stop states", fixed = TRUE)
  # a user organism choice survives the clean preset
  withr::local_options(coverageSim.dwell_terms = list(organism = "mus_musculus"))
  expect_identical(simulation_preset("clean")$options$coverageSim.dwell_terms,
                   list(organism = "mus_musculus", spread = FALSE))
  # retired path: clean adds nothing, realistic keeps the S12 layers
  withr::local_options(coverageSim.dwell_terms = FALSE)
  expect_null(simulation_preset("clean")$options$coverageSim.dwell_terms)
  expect_equal(simulation_preset("realistic")$options$coverageSim.codon_dwell$global, "h1")
  expect_match(simulation_preset("clean")$description, "turned down", fixed = TRUE)
  expect_match(simulation_preset("realistic")$description, "codon_bias_preset('human_v2'), realistic_rfp", fixed = TRUE)
})

test_that("simNGScoverage default run uses the human v2 snapshot with library draws (record)", {
  set.seed(79)
  genome_dir <- withr::local_tempdir("udm2-genome-"); exp_dir <- withr::local_tempdir("udm2-exp-")
  out_dir <- withr::local_tempdir("udm2-out-")
  sg <- suppressWarnings(simGenome(n = 3, out_dir = genome_dir, max_uorfs = 0, cds_length = rep(900, 3),
                                   export_txdb = TRUE))
  cds <- ORFik::loadRegion(sg["txdb"], "cds")
  ct <- simCountTables(cds, libtypes = "RFP", print_statistics = FALSE, plot_PCA = FALSE, interceptMean = 9,
                       replicates = 1)
  rt <- simCountTablesRegions(ct, regionsToSample = "cds")
  withr::local_options(coverageSim.dwell_terms = NULL, coverageSim.codon_dwell = NULL, coverageSim.codon_bias = NULL)
  suppressMessages(simNGScoverage(sg, rt, out_dir = out_dir, exp_name = basename(out_dir), exp_save_dir = exp_dir,
                                  validate = FALSE))
  rec <- data.table::fread(file.path(out_dir, "dwell_terms_used.tsv"))
  expect_equal(basename(rec$source), "dwell_terms_homo_sapiens_v2_20261211.csv.gz")
  expect_equal(rec$header_version, "v2_20261211"); expect_true(rec$spread)
})
