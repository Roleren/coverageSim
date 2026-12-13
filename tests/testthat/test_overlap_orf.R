test_that("plant_overlap_orf places host periodicity in the ORF frame", {
  f <- c(0.5, 0.2, 0.3)
  w <- c(rep(0.1, 30), rep(f, 100))                    # 10-codon leader (flat), CDS nt 31..330
  cs <- 31L; ce <- 330L
  fr_sum <- function(x, a, e) vapply(0:2, function(k) { p <- a:e; sum(x[p[(p - cs) %% 3L == k]]) }, numeric(1))
  # intORF in frame +1, codons fully inside the CDS
  w1 <- plant_overlap_orf(w, cs, ce, orf_start = cs + 31L, orf_end = cs + 31L + 3L * 40L - 1L, b = 0.5)
  tr <- attr(w1, "overlap_orf")
  expect_equal(tr$frame, 1L); expect_equal(tr$type, "intORF"); expect_equal(tr$cds_codons, 40L)
  d <- as.numeric(w1) - w
  expect_true(all(d[setdiff(seq_along(w), (cs + 31L):(cs + 150L))] == 0))
  added <- fr_sum(d, cs + 31L, cs + 150L)
  # ORF frame 0 share (0.5) lands in CDS frame 1, ORF frame 1 in CDS frame 2, ORF frame 2 in CDS frame 0
  expect_equal(added / sum(added), c(0.3, 0.5, 0.2), tolerance = 1e-12)
  expect_equal(sum(added), 0.5 * 40, tolerance = 1e-12)          # b x host density (1 per codon) x 40 codons
  expect_equal(tr$added, sum(added), tolerance = 1e-12)
  # frame +2: frame 2 carries the host frame-0 share
  w2 <- plant_overlap_orf(w, cs, ce, orf_start = cs + 32L, orf_end = cs + 32L + 89L, b = 1)
  a2 <- fr_sum(as.numeric(w2) - w, cs, ce)
  expect_equal(a2 / sum(a2), c(0.2, 0.3, 0.5), tolerance = 1e-12)
  # uoORF from the leader into the CDS: leader codons get b x leader density
  w3 <- plant_overlap_orf(w, cs, ce, orf_start = 2L, orf_end = 2L + 3L * 30L - 1L, b = 0.25)
  t3 <- attr(w3, "overlap_orf")
  expect_equal(t3$type, "uoORF"); expect_equal(t3$frame, (2L - cs) %% 3L)
  expect_equal(sum((as.numeric(w3) - w)[1:28]), 0.25 * sum(w[2:28]), tolerance = 1e-12)   # 9 leader-only codons
  expect_equal(sum(as.numeric(w3) - w), 0.25 * sum(w[2:91]), tolerance = 1e-12)
  # per-codon b and an explicit frame profile
  w4 <- plant_overlap_orf(w, cs, ce, cs + 1L, cs + 6L, b = c(1, 0), frame_profile = c(1, 0, 0))
  expect_equal(as.numeric(w4) - w, replace(numeric(length(w)), cs + 1L, 1))
})

test_that("plant_overlap_orf rejects in-frame, non-overlapping and malformed ORFs", {
  w <- rep(c(0.5, 0.2, 0.3), 50)
  expect_error(plant_overlap_orf(w, 1, 150, 4, 33, 0.5), "CDS frame")
  expect_error(plant_overlap_orf(w, 31, 150, 2, 28, 0.5), "overlap")
  expect_error(plant_overlap_orf(w, 1, 150, 2, 30, 0.5), "multiple of 3")
  expect_error(plant_overlap_orf(w, 1, 150, 2, 31, c(1, 2)), "one value per ORF codon")
  expect_identical(plant_overlap_orf(w, 1, 150, 2, 31, 0)[1:150], w)
})

test_that("plant_overlap_orf types spanning / downstream ORFs, counts partial codons and validates input", {
  w <- c(rep(0.1, 30), rep(c(0.5, 0.2, 0.3), 100), rep(0.05, 30))   # leader 1..30, CDS 31..330, trailer 331..360
  t1 <- attr(plant_overlap_orf(w, 31, 330, 29, 337, 0.2), "overlap_orf")
  expect_equal(t1$type, "uoORF_spanning"); expect_equal(t1$cds_codons, 101L)   # codon 29-31 touches the CDS
  t2 <- attr(plant_overlap_orf(w, 31, 330, 302, 358, 0.2), "overlap_orf")
  expect_equal(t2$type, "doORF"); expect_equal(t2$cds_codons, 10L)
  expect_error(plant_overlap_orf(w, 31, 330, 32.5, 91.5, 0.2), "whole numbers")
  expect_error(plant_overlap_orf(replace(w, 5, Inf), 31, 330, 32, 91, 0.2))
  expect_error(plant_overlap_orf(w, 31, 330, 32, 91, NaN))
  expect_error(plant_overlap_orf(w, 31, 330, 32, 91, 0.2, frame_profile = c(NA, 1, 1)))
})
