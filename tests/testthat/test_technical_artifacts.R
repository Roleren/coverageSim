make_artifact_records <- function() {
  fixture <- end_selection_fixture()
  fixture$signal[, score := c(10L, 10L)]
  fragments <- make_simulated_rpf_fragments(
    fixture$signal, fixture$models, 8L,
    list(source = "user", site_offset = 2L)
  )
  set.seed(901)
  simulate_alignment_artifacts(fragments, list(
    duplication_rate = 1, duplicate_copies = 2L,
    multimapping_rate = 1, secondary_alignments = 1L
  ))
}

test_that("PCR and multimapping artifacts create explicit SAM records", {
  records <- make_artifact_records()
  diagnostics <- attr(records, "diagnostics")
  expect_equal(diagnostics[["biological_molecules"]], 20)
  expect_equal(diagnostics[["pcr_duplicate_records"]], 40)
  expect_equal(diagnostics[["multimapping_molecules"]], 20)
  expect_equal(diagnostics[["secondary_alignment_records"]], 20)
  expect_equal(nrow(records), 80)
  expect_equal(sum(bitwAnd(records$flag, 1024L) != 0L), 40)
  expect_equal(sum(bitwAnd(records$flag, 256L) != 0L), 20)
  expect_equal(sum(records$is_duplicate), 40)
  expect_equal(sum(records$is_secondary), 20)
  expect_true(all(records[is_secondary == TRUE, nh] == 2L))
  expect_true(all(records[is_secondary == TRUE, qname] %in%
                  records[is_secondary == FALSE & is_duplicate == FALSE, qname]))
})

test_that("every record of a multimapper carries that molecule's own sequence", {
  # A multimapper is one molecule the aligner could place in more than one spot.
  # The coordinates differ between its records, but the sequence that was read
  # does not, so a tool that compares the records of one QNAME must see one read.
  # The secondary record borrows its coordinates from another fragment, and it
  # must not borrow that fragment's sequence along with them.
  records <- make_artifact_records()
  reverse_complement <- function(x) {
    as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(x)))
  }
  groups <- records[, .(
    reads = uniqueN(sequence),
    # SEQ is written relative to the genome, so it may legitimately differ
    # between records that sit on opposite strands -- but only in that way.
    oriented_correctly = all(
      reference_sequence == ifelse(strand == "+", sequence,
                                   reverse_complement(sequence))
    )
  ), by = qname]
  multi <- groups[records[, .N, by = qname][N > 1L], on = "qname"]
  expect_gt(nrow(multi), 0L)
  expect_true(all(multi$reads == 1L))
  expect_true(all(groups$oriented_correctly))
  # And the sequence length still matches the CIGAR, which is what makes the
  # record readable at all.
  expect_true(all(nchar(records$reference_sequence) == records$fragment_length))
})

test_that("artifact BAM preserves duplicate flags, secondary flags, and NH tags", {
  records <- make_artifact_records()
  model <- end_selection_fixture()$models$tx
  seqinfo <- GenomeInfoDb::seqinfo(model$exons)
  GenomeInfoDb::seqlengths(seqinfo) <- 90L
  base <- tempfile("artifact-bam-")
  paths <- write_artifact_library(records, base, "bam", seqinfo)
  raw <- Rsamtools::scanBam(
    paths[["default"]],
    param = Rsamtools::ScanBamParam(what = c("qname", "flag"), tag = "NH")
  )[[1]]
  expect_length(raw$flag, 80)
  expect_equal(sum(bitwAnd(raw$flag, 1024L) != 0L), 40)
  expect_equal(sum(bitwAnd(raw$flag, 256L) != 0L), 20)
  expect_equal(sum(raw$tag$NH > 1L), 40)
  expect_true("@PG" %in% names(Rsamtools::scanBamHeader(paths[["default"]])[[1]]$text))
})

test_that("technical artifact defaults are clean and settings are validated", {
  defaults <- normalize_technical_artifacts(NULL)
  expect_false(has_active_technical_artifacts(defaults))
  expect_equal(defaults$duplication_rate, 0)
  expect_equal(defaults$multimapping_rate, 0)
  expect_error(normalize_technical_artifacts(list(duplication_rate = 1.1)),
               "duplication_rate")
  expect_error(normalize_technical_artifacts(list(secondary_alignments = 0)),
               "secondary_alignments")
  expect_error(normalize_technical_artifacts(list(unknown = 1)), "Unknown")
})

test_that("a secondary alignment on the opposite strand stores the reverse complement", {
  # The case that matters for orientation is a molecule whose alternative
  # location sits on the other strand. SAM reports SEQ relative to the genome,
  # so the two records of that one molecule must hold reverse complements of
  # each other -- the molecule was read once, and only the strand it was placed
  # on differs. A plus-strand-only fixture cannot show this, because there the
  # two sequence columns are identical and leaving the orientation out would
  # look correct.
  forward <- "AAAACCCCGGGGTTTTAAAACCCCGGGGTT"
  reverse <- as.character(Biostrings::reverseComplement(
    Biostrings::DNAString(forward)
  ))
  other <- "GGGGTTTTAAAACCCCGGGGTTTTAAAACC"
  fragments <- data.table::data.table(
    seqnames = "chr1",
    start = c(100L, 500L),
    strand = c("+", "-"),
    cigar = "30M",
    fragment_length = 30L,
    score = 1L,
    sequence = c(forward, other),
    reference_sequence = c(
      forward,
      as.character(Biostrings::reverseComplement(Biostrings::DNAString(other)))
    )
  )
  set.seed(3)
  records <- simulate_alignment_artifacts(fragments, list(
    multimapping_rate = 1, secondary_alignments = 1L
  ))
  # Each molecule is now reported twice, once per strand.
  expect_equal(nrow(records), 4L)
  expect_equal(records[, .N, by = qname][, unique(N)], 2L)

  plus_molecule <- records[sequence == forward]
  expect_equal(nrow(plus_molecule), 2L)
  expect_setequal(plus_molecule$strand, c("+", "-"))
  # Read once, so one sequence in read direction ...
  expect_equal(plus_molecule[, uniqueN(sequence)], 1L)
  # ... but two different ones as written to SAM, and they are reverse
  # complements rather than two unrelated strings.
  expect_equal(plus_molecule[strand == "+", reference_sequence], forward)
  expect_equal(plus_molecule[strand == "-", reference_sequence], reverse)
  expect_true(all(nchar(records$reference_sequence) == 30L))
})

# Oligo spikes (E17-S11): one sequence at one position, many copies, odd length.
spike_fixture_models <- function() {
  sequence <- paste(rep(c("ACGT", "GGCA", "TTAC"), length.out = 40), collapse = "")
  plus <- list(transcript_id = "txp", exons = GenomicRanges::GRanges(
    "chr1", IRanges::IRanges(c(1, 101), c(80, 160)), "+", exon_rank = 1:2),
    cumulative_start = c(1L, 81L), length = 140L, strand = "+",
    sequence = substr(sequence, 1, 140))
  minus <- list(transcript_id = "txm", exons = GenomicRanges::GRanges(
    "chr2", IRanges::IRanges(201, 340), "-", exon_rank = 1L),
    cumulative_start = 1L, length = 140L, strand = "-",
    sequence = substr(sequence, 11, 150))
  list(txp = plus, txm = minus)
}

test_that("spikes are off by default and their settings are validated", {
  defaults <- normalize_technical_artifacts(NULL)
  expect_equal(defaults$spike_sites, 0L)
  expect_false(has_active_technical_artifacts(defaults))
  expect_true(has_active_technical_artifacts(
    normalize_technical_artifacts(list(spike_sites = 2))))
  expect_error(normalize_technical_artifacts(list(spike_sites = -1)), "spike_sites")
  expect_error(normalize_technical_artifacts(list(spike_library_fraction = 0)),
               "spike_library_fraction")
  expect_error(normalize_technical_artifacts(list(spike_multiplicity = c(10, 5))),
               "spike_multiplicity")
  expect_error(normalize_technical_artifacts(list(spike_lengths = 2.5)), "spike_lengths")
})

test_that("spike sites are reproducible, inside the CDS and leave the random state alone", {
  models <- spike_fixture_models()
  settings <- normalize_technical_artifacts(list(
    spike_sites = 6L, spike_library_fraction = 0.5, spike_multiplicity = c(1000, 5000)))
  set.seed(42); before <- .Random.seed
  a <- draw_spike_sites(models, 4L, settings, cds_start = c(txp = 21L, txm = 31L),
                        cds_length = c(txp = 90L, txm = 60L))
  expect_identical(.Random.seed, before)
  b <- draw_spike_sites(models, 4L, settings, cds_start = c(txp = 21L, txm = 31L),
                        cds_length = c(txp = 90L, txm = 60L))
  expect_identical(a, b)
  expect_equal(data.table::uniqueN(a$spike_id), 6L)
  expect_true(all(a$fragment_length %in% c(20L, 25L, 32L)))
  expect_true(all(a$copies >= 1000L & a$copies <= 5000L))
  expect_true(all(a$library %in% 1:4))
  cds_end <- c(txp = 110L, txm = 90L)
  expect_true(all(a$transcript_start >= c(txp = 21L, txm = 31L)[a$transcript_id]))
  expect_true(all(a$transcript_start + a$fragment_length - 1L <= cds_end[a$transcript_id]))
  expect_equal(a$sequence, unname(substr(vapply(models[a$transcript_id], `[[`, "", "sequence"),
                                  a$transcript_start,
                                  a$transcript_start + a$fragment_length - 1L)))
})

test_that("spike records are identical reads at one position, flagged in the truth", {
  models <- spike_fixture_models()
  spikes <- data.table::data.table(
    spike_id = c("spike_1", "spike_2"), transcript_id = c("txp", "txm"),
    transcript_start = c(70L, 5L), fragment_length = c(20L, 25L),
    sequence = c(substr(models$txp$sequence, 70, 89), substr(models$txm$sequence, 5, 29)),
    library = 1L, copies = c(1200L, 50L))
  fixture <- end_selection_fixture()
  fixture$signal[, score := c(10L, 10L)]
  fragments <- make_simulated_rpf_fragments(
    fixture$signal, fixture$models, 8L, list(source = "user", site_offset = 2L))
  set.seed(5)
  records <- simulate_alignment_artifacts(fragments, list(spike_sites = 2L),
                                          spikes = spikes, models = models)
  expect_equal(attr(records, "diagnostics")[["spike_records"]], 1250)
  expect_equal(nrow(records), 20 + 1250)
  spiked <- records[is_spike == TRUE]
  expect_equal(spiked[, .N, by = fragment_id][order(fragment_id), N], c(1200L, 50L))
  per_site <- spiked[, .(pos = data.table::uniqueN(start), seq = data.table::uniqueN(sequence),
                         cig = data.table::uniqueN(cigar)), by = fragment_id]
  expect_true(all(per_site$pos == 1L & per_site$seq == 1L & per_site$cig == 1L))
  # The plus-strand spike crosses the exon junction at transcript nt 80/81.
  expect_equal(spiked[fragment_id == "spike_1", unique(cigar)], "11M20N9M")
  expect_equal(spiked[fragment_id == "spike_2", unique(start)], 340L - 5L - 25L + 2L)
  expect_true(all(nchar(spiked$reference_sequence) == spiked$fragment_length))
  expect_equal(spiked[strand == "-", unique(reference_sequence)],
               as.character(Biostrings::reverseComplement(
                 Biostrings::DNAString(spikes$sequence[2]))))
  expect_false(any(records[is_spike == FALSE, is_duplicate]))
  expect_equal(data.table::uniqueN(records$qname), nrow(records))
  # And the records are written as a readable BAM.
  seqinfo <- GenomeInfoDb::Seqinfo(c("chr1", "chr2"), c(400L, 400L))
  base <- tempfile("spike-bam-")
  paths <- write_artifact_library(records, base, "bam", seqinfo)
  raw <- Rsamtools::scanBam(paths[["default"]],
                            param = Rsamtools::ScanBamParam(what = "qname"))[[1]]
  expect_length(raw$qname, 1270L)
})

# Contaminant / paralog sources: multimapping spikes with a truth table
contam_records <- function(seed = 5, settings = list()) {
  fixture <- end_selection_fixture()
  fixture$signal[, score := c(500L, 500L)]
  fragments <- make_simulated_rpf_fragments(fixture$signal, fixture$models, 8L,
                                            list(source = "user", site_offset = 2L))
  ta <- utils::modifyList(list(contaminant_sources = 2L, paralog_sources = 1L,
                               contaminant_fraction = 0.2, contaminant_hot_sites = 2L,
                               contaminant_targets = c(2L, 2L), contaminant_seed = seed), settings)
  models <- spike_fixture_models()
  sites <- draw_contaminant_sites(models, normalize_technical_artifacts(ta))
  set.seed(seed)
  list(records = simulate_alignment_artifacts(fragments, ta, models = models, contaminants = sites),
       sites = sites)
}

test_that("contaminant settings are off by default, validated and seeded", {
  d <- normalize_technical_artifacts(NULL)
  expect_equal(d$contaminant_sources, 0L)
  expect_false(has_active_technical_artifacts(d))
  expect_true(has_active_technical_artifacts(normalize_technical_artifacts(list(contaminant_sources = 1L))))
  expect_error(normalize_technical_artifacts(list(contaminant_sources = -1)), "contaminant_sources")
  expect_error(normalize_technical_artifacts(list(contaminant_targets = c(1, 3))), "contaminant_targets")
  expect_error(normalize_technical_artifacts(list(contaminant_fraction = 2)), "contaminant_fraction")
  expect_identical(contam_records(5)$sites, contam_records(5)$sites)
  expect_false(identical(contam_records(5)$sites$target_gene, contam_records(6)$sites$target_gene) &&
                 identical(contam_records(5)$sites$target_pos, contam_records(6)$sites$target_pos))
})

test_that("the truth table accounts for every contaminant read", {
  res <- contam_records()
  rec <- res$records
  truth <- attr(rec, "multimap_truth")
  contam <- rec[is_contaminant == TRUE]
  expect_gt(nrow(contam), 0L)
  expect_equal(sum(truth$n_reads), nrow(contam))
  expect_equal(nrow(contam), attr(rec, "diagnostics")[["contaminant_records"]])
  # per target: records at that gene and position equal the truth count
  per <- contam[, .N, by = .(target_gene = transcript_id, fragment_id)]
  expect_equal(sum(per$N), sum(truth$n_reads))
  # every molecule has NH records and one primary
  mol <- contam[, .(n = .N, nh = nh[1], primaries = sum(!is_secondary)), by = qname]
  expect_true(all(mol$n == mol$nh))
  expect_true(all(mol$primaries == 1L))
  expect_setequal(unique(truth$type), c("rRNA", "paralog"))
  expect_true(all(c("source_seq", "source_pos", "target_gene", "target_pos", "n_reads", "type") %in% names(truth)))
  # every target of a truth row exists as records
  expect_true(all(truth$target_gene %in% contam$transcript_id))
  # the file is written
  f <- write_multimap_truth(truth, file.path(tempdir(), "lib1"), TRUE)
  expect_equal(nrow(data.table::fread(f)), nrow(truth))
})

test_that("contaminants off leaves records unchanged", {
  res <- contam_records(settings = list(contaminant_sources = 0L, paralog_sources = 0L))
  expect_false(any(res$records$is_contaminant))
  expect_null(attr(res$records, "multimap_truth"))
})

test_that("uorf_count_probs draws per-gene counts, capped by max_uorfs, and is reproducible", {
  built <- function(...) {
    d <- withr::local_tempdir(.local_envir = parent.frame())
    set.seed(11)
    suppressWarnings(suppressMessages(simGenome(n = 60, out_dir = d, length_model = "human", debug_on = FALSE, ...)))
    data.table::fread(list.files(d, "build_log.tsv", full.names = TRUE)[1])$built_uorfs
  }
  b1 <- built(max_uorfs = 2, uorf_count_probs = c(0.5, 0.3, 0.2))
  expect_lte(max(b1), 2L)
  expect_gt(sum(b1 == 0L), 5L)     # a real share of genes has none
  expect_gt(sum(b1 >= 1L), 5L)
  expect_equal(built(max_uorfs = 2, uorf_count_probs = c(0.5, 0.3, 0.2)), b1)
  expect_error(check_uorf_count_probs(c(-1, 2)), "uorf_count_probs")
  expect_lte(max(built(max_uorfs = 1, uorf_count_probs = c(0.2, 0.2, 0.6))), 1L)
  expect_true(all(built(max_uorfs = 1) == 1L))   # unchanged default: every gene gets max_uorfs
})

test_that("human_uorf_count_probs is a probability vector", {
  p <- human_uorf_count_probs()
  expect_equal(sum(p), 1)
  expect_gt(p[1], 0.5)
})
