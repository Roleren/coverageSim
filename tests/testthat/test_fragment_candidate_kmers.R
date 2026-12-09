# fragment_candidates() cuts only the end k-mers (and the codon when a codon bias is active), not the whole fragment
# sequence; the weights must equal those computed from the full sequence.

test_that("candidate end-bias weights from the end k-mers equal those from the full fragment sequence", {
  fixture <- make_end_learning_fixture()
  geometry <- fixture$geometry
  geometry$five_prime_bias <- list(source = "user", table =
    make_synthetic_end_bias(k = 2L, enriched_kmer = "GA", enriched_weight = 4))
  geometry$three_prime_bias <- list(source = "user", table =
    make_synthetic_end_bias(enriched_kmer = "C", enriched_weight = 3))
  geometry$five_prime_flank_bias <- list(source = "user", table =
    data.table::data.table(kmer = c("A", "C", "G", "T"), weight = c(1, 1, 1, 3)))
  candidates <- resolve_fragment_distribution(28:29, geometry)
  pairs <- fragment_candidates(fixture$signal, fixture$models, candidates, geometry)
  expect_gt(nrow(pairs), 0L)
  # sequence is left for the drawn fragments only
  expect_true(all(is.na(pairs$sequence)))
  seqs <- vapply(fixture$models, `[[`, character(1), "sequence")[fixture$signal$transcript_id[pairs$signal_row]]
  full <- substr(seqs, pairs$tx_start, pairs$tx_end)
  five_flank <- end_flank_kmer(seqs, pairs$tx_start, pairs$tx_end, geometry$five_prime_flank_bias)
  expected <- end_bias_weight(full, pairs$fragment_length, geometry$five_prime_bias, geometry$three_prime_bias,
                              geometry$five_prime_flank_bias, NULL, five_flank, NULL)
  expect_equal(pairs$end_bias_weight, expected)
  # candidate probabilities still sum to 1 per position
  expect_equal(as.vector(tapply(pairs$probability, pairs$signal_row, sum)),
               rep(1, length(unique(pairs$signal_row))))
})
