#' Plant an out-of-frame ORF that overlaps a CDS (opt-in)
#'
#' Adds the signal of a translated ORF that overlaps the CDS in another reading frame (a uoORF that starts in the
#' leader and ends inside the CDS, or an intORF inside the CDS, in CDS frame +1 or +2) to a per-nucleotide expected
#' weight vector of one transcript (the host signal, e.g. P-site weights after the RNase smear). Nothing else in
#' the package calls this function: the default simulation is unchanged.
#'
#' For every ORF codon k (nucleotides \eqn{a_k = orf\_start + 3k} to \eqn{a_k + 2}) the local host density is
#' \eqn{d_k = \sum_{j=0}^{2} w[a_k + j]}{d_k = sum(w[a_k + 0:2])}. The ORF adds \eqn{b_k d_k} reads to that codon,
#' split over its three nucleotides by the host frame profile \code{frame_profile} (frame-0 share on the ORF
#' codon's first nucleotide, i.e. the host's periodicity placed in the ORF frame). In CDS frame coordinates
#' (frame = (position - cds_start) mod 3) the ORF part of a window therefore has the host profile rotated by the
#' ORF frame r: frame r carries the host frame-0 share. Overlapped CDS codons keep their host signal (the
#' ribosomes of the two frames add up).
#'
#' @param w numeric vector, per-nucleotide expected weights of the transcript (non-negative).
#' @param cds_start,cds_end integer, first and last nucleotide of the CDS in \code{w} (1-based).
#' @param orf_start,orf_end integer, first nucleotide of the ORF start codon and last nucleotide of its last
#'  codon (1-based, \code{orf_end - orf_start + 1} a multiple of 3). The ORF must overlap the CDS and be out of the
#'  CDS frame: \code{(orf_start - cds_start) \%\% 3} is 1 or 2. It may start before \code{cds_start} (uoORF).
#' @param b numeric >= 0, ORF density relative to the host density: one value or one per ORF codon.
#' @param frame_profile numeric length 3 or NULL: host frame profile (shares of frames 0, 1, 2; normalised).
#'  NULL (default) takes the profile of \code{w} over the CDS.
#' @return \code{w} with the ORF signal added; attribute \code{"overlap_orf"} holds the truth (one-row
#'  data.frame: orf_start, orf_end, frame, type "uoORF", "uoORF_spanning", "intORF" or "doORF", cds_codons = ORF codons
#'  with any nucleotide in the CDS, mean b, added weight).
#' @export
#' @examples
#' w <- rep(c(0.5, 0.2, 0.3), 100)   # 100 host codons, CDS = whole vector
#' w2 <- plant_overlap_orf(w, 1, 300, orf_start = 32, orf_end = 151, b = 0.5)
#' attr(w2, "overlap_orf")
plant_overlap_orf <- function(w, cds_start, cds_end, orf_start, orf_end, b, frame_profile = NULL) {
  stopifnot(is.numeric(w), all(is.finite(w)), all(w >= 0), is.numeric(b), all(is.finite(b)), all(b >= 0))
  co <- c(cds_start, cds_end, orf_start, orf_end)
  if (!is.numeric(co) || length(co) != 4L || any(!is.finite(co)) || any(co != round(co))) stop("coordinates must be whole numbers (one value each)")
  n <- length(w)
  cds_start <- as.integer(cds_start); cds_end <- as.integer(cds_end)
  orf_start <- as.integer(orf_start); orf_end <- as.integer(orf_end)
  if (cds_start < 1L || cds_end > n || cds_end - cds_start + 1L < 3L) stop("CDS must lie inside w")
  if (orf_start < 1L || orf_end > n || orf_end < orf_start) stop("ORF must lie inside w")
  if ((orf_end - orf_start + 1L) %% 3L != 0L) stop("ORF length must be a multiple of 3")
  fr <- (orf_start - cds_start) %% 3L
  if (fr == 0L) stop("ORF is in the CDS frame; plant_overlap_orf() plants out-of-frame ORFs only")
  if (orf_end < cds_start || orf_start > cds_end) stop("ORF does not overlap the CDS")
  if (is.null(frame_profile)) {
    cw <- w[cds_start:cds_end]
    frame_profile <- vapply(0:2, function(k) sum(cw[(seq_along(cw) - 1L) %% 3L == k]), numeric(1))
  }
  stopifnot(is.numeric(frame_profile), length(frame_profile) == 3L, all(is.finite(frame_profile)), all(frame_profile >= 0), sum(frame_profile) > 0)
  frame_profile <- frame_profile / sum(frame_profile)
  nc <- (orf_end - orf_start + 1L) %/% 3L
  if (length(b) == 1L) b <- rep(b, nc)
  if (length(b) != nc) stop("b must have length 1 or one value per ORF codon")
  idx <- orf_start + matrix(0:(3L * nc - 1L), nrow = 3L)        # 3 x nc nucleotide index of each ORF codon
  d <- colSums(matrix(w[idx], nrow = 3L))                        # local host density per ORF codon
  add <- outer(frame_profile, b * d)                             # 3 x nc, ORF frame-0 share on the codon's first nt
  w[idx] <- w[idx] + as.vector(add)
  ov <- sum(colSums(matrix(idx >= cds_start & idx <= cds_end, nrow = 3L)) > 0)   # ORF codons with any nucleotide in the CDS
  attr(w, "overlap_orf") <- data.frame(orf_start = orf_start, orf_end = orf_end, frame = fr,
                                       type = if (orf_start < cds_start) { if (orf_end > cds_end) "uoORF_spanning" else "uoORF" } else if (orf_end > cds_end) "doORF" else "intORF",
                                       cds_codons = ov, b = mean(b), added = sum(add))
  w
}
