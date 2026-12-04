# Vectorized secondary alignments (secondary_alignment_records, 2026-12-04).

toy_primary <- function(n_pos = 6L, per_pos = 4L, lengths = c(28L, 29L)) {
  g <- data.table::CJ(fragment_length = lengths, pos = seq_len(n_pos), copy = seq_len(per_pos))
  g[, `:=`(seqnames = "chr1", start = pos * 100L, cigar = paste0(fragment_length, "M"),
           strand = ifelse(pos %% 2L == 0L, "-", "+"), qname = paste0("m", .I),
           sequence = vapply(.I, function(i) paste(sample(c("A", "C", "G", "T"), 10, TRUE), collapse = ""), ""),
           source_molecule = .I, flag = 0L, nh = 1L)]
  g[]
}

prep <- function(p) {
  key <- paste(p$seqnames, p$start, p$cigar, p$strand, sep = ":")
  list(key = key, alt = split(seq_len(nrow(p)), p$fragment_length))
}

test_that("partners are never at the molecule's own alignment and carry the molecule's sequence", {
  set.seed(1); p <- toy_primary(); x <- prep(p)
  sel <- sample(nrow(p), 20)
  r <- secondary_alignment_records(p, sel, x$alt, x$key, 2L)
  expect_equal(nrow(r), 40L)
  mol <- rep(sel, each = 2L)
  expect_identical(r$qname, p$qname[mol])
  expect_identical(r$sequence, p$sequence[mol])
  rkey <- paste(r$seqnames, r$start, r$cigar, r$strand, sep = ":")
  expect_false(any(rkey == x$key[mol]))
  expect_true(all(r$fragment_length == p$fragment_length[mol]))
  expect_true(all(r$is_secondary)); expect_true(all(r$nh == 3L))
  expect_true(all(bitwAnd(r$flag, 256L) == 256L))
  minus <- r$strand == "-"
  expect_identical(r$reference_sequence[minus],
                   as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(r$sequence[minus]))))
  expect_identical(r$reference_sequence[!minus], r$sequence[!minus])
})

test_that("partners are distinct molecules when the group has enough, reused when it has too few", {
  set.seed(2); p <- toy_primary(n_pos = 6L, per_pos = 1L, lengths = 28L); x <- prep(p)
  r <- secondary_alignment_records(p, 1:6, x$alt, x$key, 3L)
  pairs <- split(r$source_molecule * 0L + match(paste(r$start, r$strand), paste(p$start, p$strand)), rep(1:6, each = 3L))
  expect_true(all(vapply(pairs, function(v) !anyDuplicated(v), TRUE)))
  p2 <- toy_primary(n_pos = 2L, per_pos = 1L, lengths = 28L); x2 <- prep(p2)
  r2 <- secondary_alignment_records(p2, 1L, x2$alt, x2$key, 3L)   # only one other alignment: reused 3 times
  expect_equal(nrow(r2), 3L); expect_true(all(r2$start == p2$start[2]))
})

test_that("partner choice is uniform over the other alignments of the length group", {
  set.seed(3); p <- toy_primary(n_pos = 5L, per_pos = 1L, lengths = 28L); x <- prep(p)
  r <- secondary_alignment_records(p, rep(1L, 4000), x$alt, x$key, 1L)
  share <- prop.table(table(r$start))
  expect_setequal(names(share), as.character(p$start[-1]))
  expect_true(all(abs(share - 0.25) < 0.03))
})
