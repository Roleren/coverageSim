#' Default read-end tables per library method and nuclease
#'
#' Real Ribo-seq read ends carry two separate sequence preferences: where the
#' nuclease cut (the cut site, i.e. the nucleotide just outside the read) and how
#' the library chemistry treated the footprint ends (ligase, reverse
#' transcriptase, template-switching oligo: the first and last nucleotide inside
#' the read). This returns both as \code{fragment_geometry} entries, so a
#' simulation can look like a library made with a given method and nuclease
#' without learning from a BAM first.
#'
#' The tables are medians over public studies (each study counted once) of
#' per-library fits with ORFik's \code{codon_dwell_end_bias(end_nt = 2, flank =
#' TRUE)} on unclipped reads, from libraries whose read ends were not damaged by
#' trimming (class D of the 2026-11-22 trimming audit). The 5' terminal term of
#' the added non-templated base was corrected for hidden added bases first, so
#' that it is not counted twice when \code{added_base = TRUE} simulates the base
#' itself. Weights are relative (geometric mean 1 per end). The number of studies
#' behind each table is in \code{attr(result, "evidence")}; the non-RNase-I
#' nuclease tables rest on one study each and are a first approximation. Template
#' switching: one of its two studies poly(A)-tails the footprints, so its 3'
#' terminal A is strongly depleted (trimming the tail removes genomic A's).
#'
#' @param method library method: "circularization", "dual_ligation",
#'   "template_switching" or "ribolace" (RiboLace pull-down, circularization
#'   library), or NULL for no chemistry table.
#' @param nuclease "RNase I" (default; the same in all methods), "RNase T1",
#'   "RNase A", "RNase S7", "RNase T1 + S7", "MNase", or NULL for no cut-site
#'   table.
#' @param added_base TRUE to also return the non-templated 5' base of the method
#'   (\code{fragment_geometry$added_base}: base and rate, the median over
#'   studies of the share of reads that got it). Circularization T 10 percent,
#'   RiboLace T 16 percent; dual ligation and template switching 0 (no base
#'   dominates their 1-nt 5' clips). FALSE (default) leaves it out.
#' @param strength exponent applied to every table (1 = as measured, 0 = off).
#' @return a list with any of five_prime_bias, three_prime_bias (chemistry),
#'   five_prime_flank_bias, three_prime_flank_bias (nuclease) and added_base, to
#'   merge into \code{fragment_geometry}, e.g.
#'   \code{utils::modifyList(list(source = "default"), method_end_bias("circularization"))}.
#' @export
method_end_bias <- function(method = c("circularization", "dual_ligation",
                                       "template_switching", "ribolace"),
                            nuclease = "RNase I", added_base = FALSE,
                            strength = 1) {
  tables <- data.table::fread(system.file("extdata", "end_bias_method_tables.csv",
                                          package = "coverageSim", mustWork = TRUE))
  if (!is.null(method)) method <- match.arg(method)
  if (!is.null(nuclease)) {
    available <- tables[table == "nuclease", unique(group)]
    if (length(nuclease) != 1L || !nuclease %in% available) {
      stop("nuclease must be NULL or one of: ", paste(available, collapse = ", "))
    }
  }
  if (!is.numeric(strength) || length(strength) != 1L || !is.finite(strength) || strength < 0) {
    stop("strength must be one finite non-negative number")
  }
  profile <- function(what, group_name, end_name) {
    rows <- tables[table == what & group == group_name & end == end_name]
    list(source = "user", table = rows[, .(kmer, weight)], strength = strength)
  }
  result <- list()
  evidence <- NULL
  if (!is.null(method)) {
    result$five_prime_bias <- profile("chemistry", method, "five")
    result$three_prime_bias <- profile("chemistry", method, "three")
    evidence <- rbind(evidence, tables[table == "chemistry" & group == method,
                                       .(studies = studies[1], libraries = libraries[1]), by = .(table, group, end)])
  }
  if (!is.null(nuclease)) {
    result$five_prime_flank_bias <- profile("nuclease", nuclease, "five")
    result$three_prime_flank_bias <- profile("nuclease", nuclease, "three")
    evidence <- rbind(evidence, tables[table == "nuclease" & group == nuclease,
                                       .(studies = studies[1], libraries = libraries[1]), by = .(table, group, end)])
  }
  if (isTRUE(added_base)) {
    if (is.null(method)) stop("added_base = TRUE needs a method")
    added <- data.table::fread(system.file("extdata", "end_bias_added_base.csv",
                                           package = "coverageSim", mustWork = TRUE))
    chosen <- method
    row <- added[method == chosen]
    result$added_base <- list(base = row$base, rate = row$rate)
  }
  attr(result, "evidence") <- evidence
  result
}

#' Protocol mix of the shipped read-end tables
#'
#' The share of public studies behind each library-method (chemistry) and nuclease table of
#' \code{\link{method_end_bias}}, from the \code{studies} column of \code{inst/extdata/end_bias_method_tables.csv}.
#' Tables measured only in other organisms are left out (default: human and mouse, which drops the yeast-only
#' RNase A table). With the default this is circularization 0.50, dual ligation 0.28, template switching 0.11,
#' RiboLace 0.11 and RNase I 0.79 (MNase, RNase S7, RNase T1, RNase T1 + S7 0.05 each); RNase I matches its 78\%
#' share among human libraries with a digestion call.
#' @param organisms character, keep tables measured in any of these organisms.
#' @return a list with named weight vectors \code{chemistry} and \code{nuclease} (each sums to 1), for
#'  \code{fragment_geometry$protocol_mix}.
#' @export
#' @examples
#' protocol_mix_observed()
protocol_mix_observed <- function(organisms = c("homo_sapiens", "mus_musculus")) {
  tables <- data.table::fread(system.file("extdata", "end_bias_method_tables.csv",
                                          package = "coverageSim", mustWork = TRUE))
  keep <- vapply(strsplit(tables$organisms, ";", fixed = TRUE), function(o) any(o %in% organisms), logical(1))
  shares <- function(what) {
    s <- unique(tables[keep & table == what, .(group, studies)])
    s <- s[, .(studies = max(studies)), by = group]
    stats::setNames(s$studies / sum(s$studies), s$group)
  }
  list(chemistry = shares("chemistry"), nuclease = shares("nuclease"))
}

# Validate fragment_geometry$protocol_mix: NULL (off) or list(chemistry, nuclease, added_base, strength, seed). Each
# study draws one chemistry and one nuclease from the named weights (NULL weights: no table of that kind), and gets
# method_end_bias(chemistry, nuclease, added_base, strength) as its read-end biases.
normalize_protocol_mix <- function(mix) {
  if (is.null(mix)) return(NULL)
  if (!is.list(mix)) stop("fragment_geometry$protocol_mix must be NULL or a list")
  unknown <- setdiff(names(mix), c("chemistry", "nuclease", "added_base", "strength", "seed"))
  if (length(unknown)) stop("Unknown fragment_geometry$protocol_mix field(s): ", paste(unknown, collapse = ", "))
  m <- utils::modifyList(list(added_base = FALSE, strength = 1, seed = 1L), mix)
  for (k in c("chemistry", "nuclease")) {
    w <- m[[k]]
    if (is.null(w)) next
    if (!is.numeric(w) || is.null(names(w)) || anyNA(w) || any(w < 0) || sum(w) <= 0 || anyDuplicated(names(w))) {
      stop("fragment_geometry$protocol_mix$", k, " must be NULL or named non-negative weights")
    }
  }
  if (!is.null(m$chemistry)) {
    bad <- setdiff(names(m$chemistry), c("circularization", "dual_ligation", "template_switching", "ribolace"))
    if (length(bad)) stop("Unknown protocol_mix chemistry: ", paste(bad, collapse = ", "))
  }
  if (!is.logical(m$added_base) || length(m$added_base) != 1L || is.na(m$added_base)) {
    stop("fragment_geometry$protocol_mix$added_base must be TRUE or FALSE")
  }
  if (isTRUE(m$added_base) && is.null(m$chemistry)) stop("protocol_mix added_base = TRUE needs chemistry weights")
  m$seed <- as.integer(m$seed)
  m
}

# The protocol of one study: one chemistry and one nuclease drawn from the mix, deterministic from the study name and
# the mix seed (independent of library order; the session random state is untouched).
protocol_for_study <- function(mix, study = "study1") {
  pick <- function(w, salt) {
    if (is.null(w)) return(NULL)
    s <- as.integer((as.numeric(mix$seed) + 977 * salt + name_seed(study)) %% .Machine$integer.max)
    with_seed(s, sample(names(w), 1L, prob = w))
  }
  list(chemistry = pick(mix$chemistry, 1), nuclease = pick(mix$nuclease, 2))
}
