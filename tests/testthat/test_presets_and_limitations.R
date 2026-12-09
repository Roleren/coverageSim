# Difficulty presets (Carina item 1) and the cheap known-limitation fixes (item 4): nuclease cut-site context of the
# end bias (five/three_prime_flank_bias), uORF / CDS scanning coupling.

codon_bias_options_from <- function(p) withr::with_options(p$options, codon_bias_options())

test_that("the three presets exist, validate and order their difficulty knobs", {
  ps <- lapply(c(clean = "clean", realistic = "realistic", noisy = "noisy"), simulation_preset)
  for (p in ps) {
    expect_s3_class(p, "simulation_preset")
    expect_true(all(c("options", "genome", "count_tables", "regions", "coverage") %in% names(p)))
    withr::with_options(p$options, {
      expect_silent(o <- codon_bias_options())
      expect_true(is.list(utr3_options()))
    })
    r <- p$regions$region_proportion
    expect_equal(sum(vapply(r, function(x) x$RFP, numeric(1))), 1, tolerance = 1e-9)
    d <- normalize_fragment_geometry(p$coverage$fragment_geometry)$distribution
    expect_equal(sum(d$probability), 1, tolerance = 1e-6)
  }
  expect_identical(ps$realistic$options$coverageSim.codon_bias, codon_bias_preset("human_v2"))
  # CDS share, gene dispersion, DMN concentration, multimapping: clean > realistic > noisy (or reverse)
  cds <- vapply(ps, function(p) p$regions$region_proportion$cds$RFP, numeric(1))
  expect_true(cds[["clean"]] > cds[["realistic"]] && cds[["realistic"]] > cds[["noisy"]])
  disp <- vapply(ps, function(p) p$count_tables$dispMeanRel(1e6), numeric(1))
  expect_true(disp[["clean"]] < disp[["realistic"]] && disp[["realistic"]] < disp[["noisy"]])
  alpha <- vapply(ps, function(p) p$coverage$dmn_alpha_scale, numeric(1))
  expect_true(alpha[["clean"]] > alpha[["realistic"]] && alpha[["realistic"]] > alpha[["noisy"]])
  mm <- vapply(ps, function(p) normalize_technical_artifacts(p$coverage$technical_artifacts)$multimapping_rate, numeric(1))
  expect_true(mm[["clean"]] < mm[["realistic"]] && mm[["realistic"]] < mm[["noisy"]])
  expect_equal(normalize_technical_artifacts(ps$clean$coverage$technical_artifacts)$spike_sites, 0L)
  expect_gt(normalize_technical_artifacts(ps$noisy$coverage$technical_artifacts)$spike_sites, 0L)
  expect_false(codon_bias_options_from(simulation_preset("clean", clean_model = "legacy"))$field$active)
  expect_true(codon_bias_options_from(ps$noisy)$field$gc_bias)
  expect_output(print(ps$noisy), "noisy")
  expect_error(simulation_preset("bogus"))
})

test_that("clean geometry has one offset per length, noisy geometry spreads offsets and adds short reads", {
  geo <- realistic_rfp_settings()$fragment_geometry$distribution
  one <- single_offset_geometry(geo)
  expect_equal(nrow(one), data.table::uniqueN(geo$fragment_length))
  expect_equal(sum(one$probability), 1, tolerance = 1e-9)
  # length shares are kept
  lp <- data.table::as.data.table(geo)[, .(p = sum(probability)), by = fragment_length]
  expect_equal(one$probability, lp$p / sum(lp$p), tolerance = 1e-9)
  wide <- spread_offset_geometry(geo, floor = 0.6, short_share = 0.12)
  expect_equal(sum(wide$probability), 1, tolerance = 1e-9)
  expect_equal(sum(wide[fragment_length < 25, probability]), 0.12, tolerance = 1e-9)
  r <- wide[fragment_length >= 25, .(ratio = min(probability) / max(probability), n = .N), by = fragment_length]
  expect_true(all(r$ratio >= 0.6 - 1e-9))
  expect_true(all(r$n >= 3))
})

test_that("noisy draws read geometry from the bank per study and widens it; legacy geometry is opt-in", {
  nz <- simulation_preset("noisy")
  g <- nz$coverage$fragment_geometry
  real <- realistic_rfp_settings()$fragment_geometry
  # same bank, unit and seed as realistic: the same real library per simulated library
  expect_equal(nrow(g$geometry_bank$table), nrow(real$geometry_bank$table))
  expect_equal(g$geometry_bank$unit, "study")
  expect_equal(g$geometry_bank$widen, noisy_geometry_widen())
  expect_identical(g$frame_bias, list(source = "none"))
  gn <- normalize_fragment_geometry(g)
  lib_n <- geometry_for_library(gn, "RFP_WT_r1", "studyA")
  lib_r <- geometry_for_library(normalize_fragment_geometry(real), "RFP_WT_r1", "studyA")
  expect_identical(attr(lib_n, "bank_run"), attr(lib_r, "bank_run"))
  w <- noisy_geometry_widen()
  base <- data.table::as.data.table(lib_r$distribution)
  d <- data.table::as.data.table(lib_n$distribution)
  expect_equal(sum(d$probability), 1, tolerance = 1e-9)
  # short-read tail: share and lengths; offsets within +-1 of the library's most likely offset
  expect_equal(sum(d[fragment_length %in% w$short_lengths, probability]), w$short_share, tolerance = 1e-9)
  mode_off <- base[, .(p = sum(probability)), by = site_offset][which.max(p), site_offset]
  expect_true(all(abs(d[fragment_length %in% w$short_lengths, site_offset] - mode_off) <= 1L))
  # jitter bounds: every offset within +-1 nt of an offset the real library has at that length
  long <- d[!fragment_length %in% w$short_lengths]
  for (len in unique(long$fragment_length)) {
    o <- base[fragment_length == len, site_offset]
    expect_true(all(vapply(long[fragment_length == len, site_offset], function(x) min(abs(x - o)) <= 1L, logical(1))))
  }
  # length shares of the real library are kept (scaled by 1 - short_share)
  ls <- merge(base[, .(b = sum(probability)), by = fragment_length], long[, .(n = sum(probability)), by = fragment_length])
  expect_equal(ls$n, ls$b * (1 - w$short_share), tolerance = 1e-9)
  # periodicity is lower than the real library's: the most likely offset loses 2 x jitter of its own mass
  best <- base[, .SD[which.max(probability)], by = fragment_length]
  wb <- merge(best, long, by = c("fragment_length", "site_offset"))
  expect_true(all(wb$probability.y / (1 - w$short_share) < wb$probability.x))
  # jitter arithmetic on a toy library
  toy <- widen_geometry(data.frame(fragment_length = 28L, site_offset = 15L, probability = 1),
                        offset_jitter = 0.2, short_share = 0)
  expect_equal(toy$site_offset, 14:16); expect_equal(toy$probability, c(0.2, 0.6, 0.2))
  expect_error(normalize_fragment_geometry(utils::modifyList(g, list(geometry_bank = list(widen = list(offset_jitter = 0.5))))),
               "offset_jitter")
  expect_error(normalize_fragment_geometry(utils::modifyList(g, list(geometry_bank = list(widen = list(bogus = 1))))),
               "bogus")
  # legacy opt-in reproduces the former noisy geometry exactly
  # (end_bias = FALSE: the former presets had no read-end biases)
  leg <- simulation_preset("noisy", noisy_geometry = "legacy_SRR12651187", end_bias = FALSE)$coverage$fragment_geometry
  old <- realistic_rfp_settings(geometry = "legacy_SRR12651187")$fragment_geometry
  old$distribution <- spread_offset_geometry(old$distribution)
  old$geometry_bank <- NULL
  old$frame_bias <- list(source = "none")
  expect_identical(leg, old)
  expect_null(leg$geometry_bank)
  expect_equal(sum(leg$distribution[leg$distribution$fragment_length < 25, ]$probability), 0.12, tolerance = 1e-9)
  # other presets ignore the option; bad values fail
  expect_identical(simulation_preset("clean", noisy_geometry = "legacy_SRR12651187")$coverage,
                   simulation_preset("clean")$coverage)
  expect_error(simulation_preset("noisy", noisy_geometry = "bogus"))
})

test_that("noisy codon preset is human_v2 plus documented extra noise; legacy clean has no pauses", {
  v2 <- codon_bias_preset("human_v2"); nz <- codon_bias_preset("noisy"); cl <- codon_bias_preset("clean_legacy")
  expect_equal(nz$field$field_var, 2 * v2$field$field_var)
  expect_true(nz$field$gc_bias); expect_equal(nz$zero_prob, 0.3)
  expect_equal(cl$pause_sd, 0); expect_null(cl$field)
  withr::with_options(list(coverageSim.codon_bias = nz), expect_true(codon_bias_options()$field$active))
})

test_that("run_simulation_preset runs a tiny clean simulation and restores options", {
  skip_on_cran()
  withr::local_options(coverageSim.codon_bias = NULL)
  out <- tempfile("preset-"); on.exit(unlink(out, recursive = TRUE))
  e <- suppressWarnings(suppressMessages(run_simulation_preset("clean", n = 6, out_dir = out, replicates = 1,
                                                               interceptMean = 2, seed = 3)))
  expect_null(getOption("coverageSim.codon_bias"))
  f <- ORFik::filepath(e, "default")
  expect_length(f, 1L)
  # Since 307212a the clean preset has technical artefacts (duplicates, multimapping) and writes a BAM, whose records
  # carry no score column; count records then (collapsed formats carry the read count in score).
  x <- ORFik::fimport(f[1]); sc <- S4Vectors::mcols(x)$score
  expect_gt(if (is.null(sc)) length(x) else sum(sc), 0)
})

test_that("cut-site flank table: off is the old behaviour; on favours the base outside the cut", {
  geometry <- function(flank) {
    g <- list(source = "user",
      distribution = data.frame(fragment_length = 8L, site_offset = c(1L, 2L), probability = c(0.5, 0.5)),
      five_prime_bias = list(source = "user", table = data.table::data.table(kmer = "GA", weight = 4)))
    if (flank) {
      g$five_prime_bias <- list(source = "none")
      g$five_prime_flank_bias <- list(source = "user", table = data.table::data.table(
        kmer = c("A", "C", "G", "T"), weight = c(1, 1, 4, 1)))
    }
    g
  }
  # fixture: poly-A with G at 28; signal at 30. offset 1 starts at 29 (base before the cut = G),
  # offset 2 starts at 28 (first fragment base = G).
  fx <- end_selection_fixture(); fx$signal <- fx$signal[1]
  share_offset1 <- function(flank) {
    set.seed(5)
    r <- make_simulated_rpf_fragments(fx$signal, fx$models, 8L, geometry(flank))
    r[site_offset == 1L, sum(score)] / sum(r$score)
  }
  expect_equal(share_offset1(FALSE), 0.2, tolerance = 0.02)  # inside k-mer "GA" at offset 2 is favoured
  expect_equal(share_offset1(TRUE), 0.8, tolerance = 0.02)   # cut-site base "G" upstream of offset 1 is favoured
  # one API: the former spanning-k-mer field is rejected with a pointer to the flank tables
  expect_error(normalize_fragment_geometry(list(five_prime_bias = list(source = "user", flank = 1L,
                 table = data.table::data.table(kmer = "GA", weight = 2)))), "five_prime_flank_bias")
})

test_that("scan_coupling = 0 makes uORF translation independent of the CDS; default 1 keeps leaky scanning", {
  # p_init_translon = NULL: the uORF start uses p_init (ATG 0.8), as when this test was written; the default 0.3 would
  # change the expected numbers but not what is tested.
  p1 <- rdg_parameters(p_init = c(ATG = 0.8), reinit_max = 0, p_init_translon = NULL)
  p0 <- rdg_parameters(p_init = c(ATG = 0.8), reinit_max = 0.5, scan_coupling = 0, p_init_translon = NULL)
  ph <- rdg_parameters(p_init = c(ATG = 0.8), reinit_max = 0, scan_coupling = 0.5, p_init_translon = NULL)
  x1 <- rdg_gene_loads(11L, 40L, "uORF", "ATG", L = 100L, C = 400L, params = p1)
  x0 <- rdg_gene_loads(11L, 40L, "uORF", "ATG", L = 100L, C = 400L, params = p0)
  xh <- rdg_gene_loads(11L, 40L, "uORF", "ATG", L = 100L, C = 400L, params = ph)
  expect_equal(x1$cds_initiations, 0.2 * 0.8)
  expect_equal(x0$cds_initiations, 0.8)                 # no suppression, no extra reinitiation flux
  expect_equal(x0$load, 0.8 * 30)                       # uORF load unchanged
  expect_equal(xh$cds_initiations, (1 - 0.5 * 0.8) * 0.8)
  expect_error(rdg_parameters(scan_coupling = 1.5))
})
