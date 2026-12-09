# The non-templated 5' base (fragment_geometry$added_base) together with multimapping (2026-12-04; was a stop()).

cigar_query_length <- function(cigar) {
  vapply(regmatches(cigar, gregexpr("[0-9]+[MIS=X]", cigar)), function(x) sum(as.integer(sub("[A-Z=]$", "", x))), 0)
}
read_direction <- function(seq, strand) as_reference_orientation(seq, strand)  # its own inverse

toy_fragments <- function() {
  set.seed(4)
  g <- data.table::CJ(pos = 1:20, fragment_length = c(28L, 29L))
  g[, `:=`(seqnames = "chr1", strand = ifelse(pos %% 2L == 0L, "-", "+"), score = 3L,
           start = pos * 100L, cigar = paste0(fragment_length, "M"),
           sequence = vapply(fragment_length, function(L) paste(sample(c("A", "C", "G", "T"), L, TRUE), collapse = ""), ""))]
  g[, reference_sequence := as_reference_orientation(sequence, strand)]
  g[, added_base := "none"]
  # some rows with the added T: clipped (1S at the read 5' end) or hidden (aligned one base longer)
  add <- data.table::copy(g[pos %% 3L == 0L]); add[, score := 2L]
  plus <- add$strand == "+"; h <- add$pos %% 2L == 1L
  add[plus, reference_sequence := paste0("T", reference_sequence)]
  add[!plus, reference_sequence := paste0(reference_sequence, "A")]
  add[h & plus, `:=`(start = start - 1L, cigar = paste0(fragment_length + 1L, "M"), added_base = "hidden")]
  add[!h & !plus, `:=`(cigar = paste0(fragment_length, "M1S"), added_base = "clipped")]
  add[!h & plus, `:=`(cigar = paste0("1S", fragment_length, "M"), added_base = "clipped")]
  add[h & !plus, `:=`(cigar = paste0(fragment_length + 1L, "M"), added_base = "hidden")]
  rbind(g, add)
}

test_that("added base and multimapping run together and every record is consistent", {
  f <- toy_fragments()
  set.seed(5)
  r <- simulate_alignment_artifacts(f, list(multimapping_rate = 0.5, secondary_alignments = 2L))
  sec <- r[is_secondary == TRUE]
  expect_gt(nrow(sec), 0)
  expect_true(any(sec$added_base != "none"))
  # SEQ length always matches the cigar
  expect_identical(nchar(r$reference_sequence), as.integer(cigar_query_length(r$cigar)))
  # a secondary record carries the read of its molecule (incl. the added base), in read direction
  pri <- r[is_secondary == FALSE & is_duplicate == FALSE]
  m <- match(sec$qname, pri$qname)
  expect_identical(read_direction(sec$reference_sequence, sec$strand),
                   read_direction(pri$reference_sequence[m], pri$strand[m]))
  # partners have the same read length: same footprint length and the same added-base state
  expect_identical(sec$fragment_length, pri$fragment_length[m])
  expect_identical(sec$added_base != "none", pri$added_base[m] != "none")
})
