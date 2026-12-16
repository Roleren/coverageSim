# Opt-in layers of hierarchical_profile.R (2026-11-30): hierarchical study / library codon profile, gene-level frame
# variation and the k-mer mappability mask. Each layer: off = unchanged simulation, and a truth check that the layer
# reproduces its configured parameter.

# Small single-exon plus-strand genome and point-site libraries (legacy_point, no RNase smear, almost no per-nt
# Dirichlet noise), so read positions are the decoding sites and codon counts can be compared with the truth.
hp_simulate <- function(n = 20, conditions = c("A", "B"), replicates = 2, interceptMean = 10, seed = 5,
                        cds_length = 600) {
  set.seed(seed)
  root <- tempfile("hp-"); dirs <- file.path(root, c("genome", "exp", "out"))
  for (d in dirs) dir.create(d, recursive = TRUE)
  sg <- suppressWarnings(simGenome(n = n, out_dir = dirs[1], max_uorfs = 0, cds_length = rep(cds_length, n),
                                   leader_length = rep(60, n), trailer_length = rep(90, n), strand = rep("+", n),
                                   cds_exons = 1, export_txdb = TRUE, debug_on = FALSE))
  cds <- ORFik::loadRegion(sg["txdb"], "cds")
  ct <- simCountTables(cds, libtypes = "RFP", conditions = conditions, replicates = replicates,
                       print_statistics = FALSE, plot_PCA = FALSE, interceptMean = interceptMean)
  rt <- simCountTablesRegions(ct, regionsToSample = "cds")
  e <- suppressMessages(simNGScoverage(sg, rt, out_dir = dirs[3], exp_name = "hp", exp_save_dir = dirs[2],
                                       validate = FALSE, fragment_mode = "legacy_point",
                                       rnase_bias = list(RFP = NULL), dmn_alpha_scale = 1e6))
  cds_ranges <- unlist(cds)   # one exon per CDS, plus strand
  files <- ORFik::filepath(e, "default")
  counts <- data.table::rbindlist(lapply(files, function(f) {
    x <- ORFik::fimport(f)
    h <- GenomicRanges::findOverlaps(x, cds_ranges, ignore.strand = FALSE)
    d <- data.table::data.table(transcript_id = names(cds_ranges)[S4Vectors::subjectHits(h)],
                                pos = GenomicRanges::start(x)[S4Vectors::queryHits(h)] -
                                  GenomicRanges::start(cds_ranges)[S4Vectors::subjectHits(h)],
                                score = x$score[S4Vectors::queryHits(h)], library = sub("\\..*$", "", basename(f)))
    d[, .(reads = sum(score)), by = .(library, transcript_id, codon = pos %/% 3L + 1L, frame = pos %% 3L)]
  }))
  list(out = dirs[3], counts = counts, genome = sg, cds = cds)
}

# Beta-binomial correlation of two libraries (gene-level share pi), averaged over deep genes (pooling over genes
# would let the few deepest genes dominate): independent mean-1 gamma(alpha) factors per codon in each library give
# 1 / (2 alpha + 1).
pair_rho <- function(counts, a, b, min_reads = 4000) {
  w <- data.table::dcast(counts[library %in% c(a, b), .(reads = sum(reads)), by = .(library, transcript_id, codon)],
                         transcript_id + codon ~ library, value.var = "reads", fill = 0)
  data.table::setnames(w, c(a, b), c("x", "y"))
  # thin the deeper library of each gene to the depth of the other: with equal depth the share of two independent
  # gamma(alpha) factors is Beta(alpha, alpha) (unequal depths compress it and bias alpha upwards)
  set.seed(1)
  w[, `:=`(sx = sum(x), sy = sum(y)), by = transcript_id]
  w[sx > sy, x := stats::rbinom(.N, x, sy / sx)][sy > sx, y := stats::rbinom(.N, y, sx / sy)]
  w[, pi := sum(x) / (sum(x) + sum(y)), by = transcript_id][, m := x + y]
  w[, n_gene := sum(m), by = transcript_id]
  w[m > 1 & n_gene >= min_reads, .(rho = sum((x - m * pi)^2 - m * pi * (1 - pi)) / sum(m * (m - 1) * pi * (1 - pi))),
    by = transcript_id][, mean(rho)]
}

test_that("all new layers are off by default and validate their settings", {
  withr::local_options(coverageSim.study_profile = NULL, coverageSim.frame_variation = NULL,
                       coverageSim.mappability = NULL)
  expect_null(layer_option("study_profile")); expect_null(layer_option("frame_variation"))
  expect_null(layer_option("mappability"))
  expect_null(hier_layers_for_region("cds", NULL))
  # inactive settings are the same as unset
  withr::local_options(coverageSim.study_profile = study_profile_options("none"),
                       coverageSim.frame_variation = frame_variation_options(sd = 0),
                       coverageSim.mappability = mappability_options("none"))
  expect_null(layer_option("study_profile")); expect_null(layer_option("frame_variation"))
  expect_null(layer_option("mappability"))
  # plain lists are validated
  withr::local_options(coverageSim.frame_variation = list(sd = 0.1))
  expect_equal(layer_option("frame_variation")$sd, 0.1)
  expect_error(study_profile_options("gamma", alpha = -1))
  expect_error(frame_variation_options(sd = -0.1))
  expect_error(mappability_options("genome", k = 40))
  expect_error(mappability_options("track", track = 1))
  # realistic_heterogeneous_multistudy is a separate preset; the default preset is unchanged
  expect_equal(simulation_preset()$name, "realistic")
  expect_null(simulation_preset()$options$coverageSim.study_profile)
  v3 <- simulation_preset("realistic_heterogeneous_multistudy")
  expect_equal(v3$options$coverageSim.study_profile$alpha, 1.3)
  expect_equal(v3$options$coverageSim.frame_variation$sd, 0.15)
  expect_null(v3$options$coverageSim.mappability)  # review 2026-12-02: no genome mask in the preset
  # since 2026-12-10 the multistudy preset draws the read-end protocol per study (protocol_mix); without it, the
  # coverage layer is that of realistic
  expect_equal(simulation_preset("realistic_heterogeneous_multistudy", protocol_mix = FALSE)$coverage,
               simulation_preset("realistic")$coverage)
  expect_equal(v3$coverage$fragment_geometry$protocol_mix, protocol_mix_observed())
  expect_warning(old <- simulation_preset("realistic_v3"), "deprecated")
  expect_equal(old$name, "realistic_heterogeneous_multistudy")
})

test_that("with all layers off the simulation is identical to origin/master (9a60d19)", {
  # reference md5 of the reads of hierprofile_fingerprint() computed on origin/master 9a60d19, with the amino-acid
  # seq_bias table that "AUTO" resolved to until 2026-12-10 (since then the codon-level "aa_codon" table)
  ref <- "1ccc5fccba6a1e5c5d83c101b970bf38"
  aa <- load_seq_bias(shift = "a-site")
  withr::local_options(coverageSim.study_profile = NULL, coverageSim.frame_variation = NULL,
                       coverageSim.mappability = NULL)
  expect_equal(hierprofile_fingerprint(seq_bias = aa), ref)
  withr::local_options(coverageSim.study_profile = study_profile_options("none"),
                       coverageSim.frame_variation = frame_variation_options(sd = 0),
                       coverageSim.mappability = mappability_options("none"))
  expect_equal(hierprofile_fingerprint(seq_bias = aa), ref)
})

test_that("profile factors have mean 1, CV^2 = 1 / alpha and the configured correlation length", {
  set.seed(1)
  w <- rep(1, 2e5)
  for (fam in c("gamma", "lognormal")) {
    f <- draw_profile_factor(w, fam, alpha = 1.3, corr_length = 0)
    expect_equal(mean(f), 1, tolerance = 0.02)
    expect_equal(1 / stats::var(f), 1.3, tolerance = 0.06)
  }
  # gamma: exact marginal law also with correlation
  f <- draw_profile_factor(w, "gamma", alpha = 6, corr_length = 5)
  expect_equal(1 / stats::var(f), 6, tolerance = 0.08)
  expect_gt(stats::ks.test(f[seq(1, 2e5, by = 50)], "pgamma", shape = 6, rate = 6)$p.value, 0.001)
  # lognormal: log factors are AR(1) with correlation exp(-1 / L) per codon
  lf <- log(draw_profile_factor(w, "lognormal", alpha = 1.3, corr_length = 5))
  expect_equal(stats::acf(lf, lag.max = 5, plot = FALSE)$acf[c(2, 6)], exp(-c(1, 5) / 5), tolerance = 0.05)
  # dirichlet: Var(S_i) = 1 / (alpha r_i), hot codons vary less
  w <- rep(c(0.5, 4), 1e5)
  f <- draw_profile_factor(w, "dirichlet", alpha = 2, corr_length = 0)
  r <- w / mean(w)
  expect_equal(tapply(f, r, stats::var), 1 / (2 * sort(unique(r))), tolerance = 0.05, ignore_attr = TRUE)
})

test_that("study factors are shared within a study, differ between studies and leave the session RNG alone", {
  sp <- study_profile_options("gamma", alpha = 1.3, corr_length = 5)
  res <- list(rep(1, 50), rep(2, 80))
  set.seed(9); before <- stats::runif(1); set.seed(9)
  a1 <- draw_study_factors(res, sp, "A", "cds")
  after <- stats::runif(1)
  expect_equal(before, after)
  expect_identical(a1, draw_study_factors(res, sp, "A", "cds"))
  expect_false(isTRUE(all.equal(a1, draw_study_factors(res, sp, "B", "cds"))))
  expect_false(isTRUE(all.equal(a1, draw_study_factors(res, sp, "A", "uorf"))))
  # library factors come from the session stream
  sp$library_alpha <- 6
  set.seed(2); l1 <- draw_library_factors(res, sp); l2 <- draw_library_factors(res, sp)
  expect_false(isTRUE(all.equal(l1, l2)))
})

test_that("truth check: simulated reads recover the study alpha and the library alpha", {
  # study layer only: replicates of one study agree, studies differ with rho = 1 / (2 alpha + 1)
  withr::local_options(coverageSim.study_profile = study_profile_options("gamma", alpha = 1.3, corr_length = 0,
                                                                         study_unit = "condition"),
                       coverageSim.frame_variation = NULL, coverageSim.mappability = NULL,
                       # dwell_terms default (2026-12-16): consensus codon weights, no spread-table library draws, so
                       # only the hierarchical profile layer varies between libraries
                       coverageSim.dwell_terms = list(spread = FALSE))
  s <- hp_simulate(n = 30, interceptMean = 12)
  libs <- sort(unique(s$counts$library))
  expect_equal(libs, c("RFP_A_1", "RFP_A_2", "RFP_B_1", "RFP_B_2"))
  rho_between <- mean(c(pair_rho(s$counts, "RFP_A_1", "RFP_B_1"), pair_rho(s$counts, "RFP_A_2", "RFP_B_2")))
  alpha_hat <- (1 / rho_between - 1) / 2
  expect_equal(alpha_hat, 1.3, tolerance = 0.15)
  expect_lt(abs(pair_rho(s$counts, "RFP_A_1", "RFP_A_2")), 0.01)
  # the truth tables: study factors identical within a study, CV^2 of the drawn factors = 1 / alpha
  ta1 <- data.table::fread(file.path(s$out, "RFP_A_1_cds_layer_truth.tsv.gz"))
  ta2 <- data.table::fread(file.path(s$out, "RFP_A_2_cds_layer_truth.tsv.gz"))
  tb1 <- data.table::fread(file.path(s$out, "RFP_B_1_cds_layer_truth.tsv.gz"))
  expect_equal(ta1$study_factor, ta2$study_factor)
  expect_false(isTRUE(all.equal(ta1$study_factor, tb1$study_factor)))
  expect_equal(unique(ta1$study), "A"); expect_true(all(ta1$library_factor == 1))
  expect_equal(1 / stats::var(c(ta1$study_factor, tb1$study_factor)), 1.3, tolerance = 0.2)
  expect_true(file.exists(file.path(s$out, "layer_settings.tsv")))
  # the study factor is visible in the reads: log read ratio A / B follows log factor ratio A / B
  ab <- merge(s$counts[library == "RFP_A_1", .(y = sum(reads)), by = .(transcript_id, codon)],
              s$counts[library == "RFP_B_1", .(y = sum(reads)), by = .(transcript_id, codon)],
              by = c("transcript_id", "codon"))
  ab <- merge(ab, merge(ta1[, .(transcript_id, codon, fa = study_factor)],
                        tb1[, .(transcript_id, codon, fb = study_factor)], by = c("transcript_id", "codon")),
              by = c("transcript_id", "codon"))
  ab <- ab[y.x > 20 & y.y > 20][, n := .N, by = transcript_id][n >= 100]
  expect_gt(stats::median(ab[, stats::cor(log(y.x / y.y), log(fa / fb)), by = transcript_id]$V1), 0.85)

  # library layer only: replicates differ with rho = 1 / (2 alpha_lib + 1)
  withr::local_options(coverageSim.study_profile = study_profile_options("none", library_alpha = 6),
                       coverageSim.dwell_terms = list(spread = FALSE))
  s2 <- hp_simulate(n = 30, conditions = "A", replicates = 2, seed = 6, interceptMean = 12)
  rho_rep <- pair_rho(s2$counts, "RFP_A_1", "RFP_A_2")
  expect_equal((1 / rho_rep - 1) / 2, 6, tolerance = 0.2)
  tl <- data.table::fread(file.path(s2$out, "RFP_A_1_cds_layer_truth.tsv.gz"))
  expect_true(all(tl$study_factor == 1))
  expect_equal(1 / stats::var(tl$library_factor), 6, tolerance = 0.2)
})

test_that("truth check: gene-level frame variation reproduces the configured sd and the per-gene shares", {
  withr::local_options(coverageSim.study_profile = NULL, coverageSim.mappability = NULL,
                       coverageSim.frame_variation = frame_variation_options(sd = 0.1, library_sd = 0.02))
  s <- hp_simulate(n = 60, conditions = "A", replicates = 2, cds_length = 300, seed = 7, interceptMean = 11)
  shared <- data.table::fread(file.path(s$out, "frame_variation_truth.tsv"))
  expect_equal(nrow(shared), 60L)
  expect_equal(stats::sd(shared$shared_shift), 0.1, tolerance = 0.25)
  est <- data.table::dcast(s$counts[, .(reads = sum(reads)), by = .(library, transcript_id, frame)],
                           library + transcript_id ~ frame, value.var = "reads", fill = 0)
  data.table::setnames(est, c("0", "1", "2"), c("f0", "f1", "f2"))
  # without RNase smear every read is on frame 0 unless moved: +1 nt -> frame 1, -1 nt -> frame 2
  est[, u_hat := (f1 - f2) / (f0 + f1 + f2)]
  est <- est[f0 + f1 + f2 >= 2000]   # sampling sd of u_hat <= ~0.01
  for (lib in c("RFP_A_1", "RFP_A_2")) {
    tr <- data.table::fread(file.path(s$out, paste0(lib, "_cds_frame_truth.tsv")))
    m <- merge(est[library == lib], tr, by = "transcript_id")
    expect_equal(m$shared_shift, shared$shared_shift[match(m$transcript_id, shared$transcript_id)])
    expect_gt(nrow(m), 20)
    expect_lt(max(abs(m$u_hat - m$shift)), 0.04)
    expect_gt(stats::cor(m$u_hat, m$shift), 0.98)
  }
  # the library part makes the two libraries differ (sd of the difference ~ sqrt(2) * 0.02)
  d <- merge(est[library == "RFP_A_1", .(transcript_id, a = u_hat)], est[library == "RFP_A_2", .(transcript_id, b = u_hat)])
  expect_equal(stats::sd(d$a - d$b), sqrt(2) * 0.02, tolerance = 0.35)
  # unit: a shift moves the share by one nucleotide and keeps NA margins
  expect_equal(apply_frame_shift(c(NA, 1, 0, 0, NA), 0.25), c(NA, 0.75, 0.25, 0, NA))
  expect_equal(apply_frame_shift(c(0, 0, 1, 0), -0.5), c(0, 0.5, 0.5, 0))
})

test_that("k-mer occurrences count both strands, and masked sites get no reads", {
  # ACGTT occurs at 1; its reverse complement AACGT at 8; GGGGG twice; a read with N is not mappable
  seqs <- c("ACGTTCCAACGTGGGGGTGGGGGN")
  occ <- kmer_occurrences_cpp(seqs, 5L, c(1L, 1L, 1L, 1L, 1L), c(1L, 8L, 13L, 3L, 20L),
                              c(FALSE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(occ, c(2L, 2L, 2L, 1L, 0L))
  # the minus-strand read at 1-5 is ACGTT's reverse complement AACGT, which also occurs at 8; GTTCC is unique
  expect_equal(kmer_occurrences_cpp(seqs, 5L, c(1L, 1L), c(1L, 3L), c(TRUE, TRUE)), c(2L, 1L))
  # a palindromic k-mer (fwd == revcomp) at one locus counts once (review 2026-12-02)
  expect_equal(kmer_occurrences_cpp("CCAATTGG", 4L, 1L, 3L, FALSE), 1L)
  # queries of several regions in one call give the same occurrences as separate calls (index built once per run)
  fa <- tempfile(fileext = ".fa"); writeLines(c(">chr1", seqs), fa)
  dt1 <- data.table::data.table(genes = 1L, seqnames = "chr1", start = 13:15, strand = "+")
  q <- mappability_psite_queries(dt1, a_shift = 1L)
  expect_equal(mappability_row_mask(dt1, mappability_options("genome", k = 5L, psite_offset = 0L), fa, a_shift = 1L,
                                    occ = kmer_occurrences(fa, q$chr, q$pos, q$strand, 5L, 0L)),
               mappability_row_mask(dt1, mappability_options("genome", k = 5L, psite_offset = 0L), fa, a_shift = 1L))
  # P-site rows of an A-site table are one codon upstream in the same gene
  dt <- data.table::data.table(genes = rep(1:2, each = 6), seqnames = "chr1", start = c(1:6, 11:16), strand = "+")
  tr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(c(2, 12), width = 1), strand = "+")
  mp <- mappability_options("track", track = tr)
  expect_equal(which(mappability_row_mask(dt, mp, a_shift = 1L)), c(2L, 8L))
  expect_equal(which(mappability_row_mask(dt, mp, a_shift = 0L)), c(5L, 11L))

  # inside sim_sequence_bias(): masked nucleotides get weight ~0; a gene without a mappable site is left unmasked
  tab <- load_seq_bias(type = "codon", shift = "a-site")
  set.seed(1); a <- list(tab$alpha[sample(nrow(tab), 200, TRUE)])
  set.seed(2); ref <- sim_sequence_bias(NULL, 600, a, shapes(9))
  m <- rep(c(TRUE, FALSE), length.out = length(ref[[1]]))
  set.seed(2); part <- sim_sequence_bias(NULL, 600, a, shapes(9), layers = list(nt_mask = list(m)))
  expect_true(all(part[[1]][m] <= 1e-24)); expect_true(all(part[[1]][!m] > 0))
  set.seed(2)
  expect_warning(full <- sim_sequence_bias(NULL, 600, a, shapes(9), layers = list(nt_mask = list(!logical(length(m))))),
                 "no uniquely mappable site")
  expect_equal(full, ref)

  # genome source with a short k (many repeated k-mers in random sequence): masked sites carry no reads
  withr::local_options(coverageSim.study_profile = NULL, coverageSim.frame_variation = NULL,
                       coverageSim.mappability = mappability_options("genome", k = 9L, psite_offset = 4L))
  s <- hp_simulate(n = 10, conditions = "A", replicates = 1, seed = 8)
  mt <- data.table::fread(file.path(s$out, "mappability_truth.tsv.gz"))
  cds_rows <- sum(GenomicRanges::width(unlist(s$cds)))
  expect_gt(nrow(mt), 0.05 * cds_rows)
  reads <- data.table::as.data.table(ORFik::fimport(list.files(s$out, "\\.ofst$", full.names = TRUE)[1]))
  reads[, seqnames := as.character(seqnames)]
  hit <- reads[mt, on = c("seqnames", "start"), nomatch = NULL]
  expect_equal(sum(hit$score), 0)
  expect_gt(sum(reads$score), 0)
  # the mask matches an independent count of the P-site 9-mer in the genome (both strands)
  fa <- Biostrings::readDNAStringSet(s$genome["genome"])
  one <- mt[1]
  kmer <- Biostrings::subseq(fa[[one$seqnames]], one$start - 4L, width = 9L)
  n_hits <- sum(vapply(as.list(fa), function(x) Biostrings::countPattern(kmer, x) +
                         Biostrings::countPattern(Biostrings::reverseComplement(kmer), x), numeric(1)))
  expect_gt(n_hits, 1)
})
