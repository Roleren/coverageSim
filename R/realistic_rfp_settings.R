#' Realistic RFP settings (opt-in) learned from real human Ribo-seq libraries
#'
#' Returns the extra \code{simNGScoverage()} arguments validated in backclaude t69 (null-gene false-flag test, 3
#' seeds, mid/high depth). Use them together with \code{options(coverageSim.codon_bias = codon_bias_preset("realistic"))}.
#' Nothing changes unless you pass them: package defaults are untouched.
#'
#' Read geometry (read-length shares and A-site offsets, \code{source = "learned"}, \code{site_reference = "a_site"}):
#' \describe{
#'  \item{"bank" (default)}{the multi-library geometry bank \code{\link{rfp_geometry_bank}()}: 493 public human
#'   libraries from 266 studies (CDS reads per length after each library's own P-site shift, frame leakage as offsets
#'   -1/+1). Every simulated library gets the geometry of one real library (\code{geometry_unit = "study"}: one real
#'   study per simulated study, \code{colData(count_table)$study}, and one of its libraries per simulated library;
#'   \code{"library"}: an independent real library per simulated library). The bank median is the
#'   \code{distribution} fallback.}
#'  \item{"legacy_SRR12651187"}{the original single-library geometry of SRR12651187 (6 M read subsample, 2264
#'   canonical transcripts, \code{\link{learn_fragment_geometry}}, offsets with >= 5\% of the length's best in-frame
#'   fraction). Its length shares came from all reads of the library, including rRNA fragments, which makes it
#'   bimodal (26 and 31 nt); CDS reads of that library peak at 29 nt.}
#' }
#' Both use the by-length frame bias learned from SRR12651187 (\code{learn_end_bias(by_length = TRUE)$frame_bias})
#' at \code{strength = 0.25} (full strength over-sharpens frame 0). Data: \code{inst/extdata/rfp_geometry_bank_human.rds}
#' and \code{inst/extdata/realistic_rfp_geometry_SRR12651187.rds}.
#'
#' Caveat: with these settings the simulated replicate-to-replicate window band is narrower than in real data
#' (false density flags 0.2-0.3\% against a 5\% nominal level), so a false-flag test on simulated null genes is
#' conservative. Clumping is 3.4x Poisson (real 2.7x). See \code{docs/REALISTIC_RFP.md}.
#' @param frame_strength numeric, strength of the learned frame bias (default 0.25 as validated).
#' @param geometry "bank" (default) or "legacy_SRR12651187".
#' @param geometry_unit "study" (default) or "library": how bank geometries are assigned (ignored for the legacy
#'  geometry).
#' @param geometry_seed integer, seed of the bank assignment (deterministic from library and study names).
#' @param geometry_pick "random" (default since 2026-12-04): the seed draws a random permutation of the bank, so
#'  different seeds give independent random draws of real studies; "sequential": the former rule, under which
#'  consecutive seeds pick neighbouring studies in name order (kept to reproduce earlier runs).
#' @param frame_spread logical (opt-in, default FALSE; needs \code{geometry = "bank"}). TRUE gives every simulated
#'  library the frame-0 share of its real bank library, so simulated studies differ like real ones: the wide bank
#'  (\code{rfp_geometry_bank(wide = TRUE)}, pooled frame 0 >= 0.4, real p10-p90 0.43-0.75), no extra frame bias (the
#'  bank's frame leakage, offsets -1/+1, is the library's measured frame profile, RNase smear included) and an RNase
#'  kernel that keeps the frame (\code{c(0.5, 0, 0, 10, 0, 0, 0.5)}: the default kernel's +-1 / +-2 nt smear moves 35\%
#'  of the signal out of frame on top of the bank's own leakage). Simulated frame 0 then equals the bank library's
#'  (slope 1.00, 8 libraries 0.61-0.80); without it the simulation compresses it (0.32 + 0.38 x bank frame 0).
#' @return a list with \code{dmn_alpha_scale} (6) and \code{fragment_geometry} (with \code{frame_spread = TRUE} also
#'  \code{rnase_bias}), to pass with
#'  \code{do.call(simNGScoverage, c(list(...), realistic_rfp_settings()))}. \code{dmn_gdm_scale} stays at its default 1.
#' @examples
#' options(coverageSim.codon_bias = codon_bias_preset("realistic"))
#' s <- realistic_rfp_settings()
#' names(s)
#' legacy <- realistic_rfp_settings(geometry = "legacy_SRR12651187")
#' @export
realistic_rfp_settings <- function(frame_strength = 0.25, geometry = c("bank", "legacy_SRR12651187"),
                                   geometry_unit = c("study", "library"), geometry_seed = 1L,
                                   frame_spread = FALSE, geometry_pick = c("random", "sequential")) {
  geometry <- match.arg(geometry); geometry_unit <- match.arg(geometry_unit); geometry_pick <- match.arg(geometry_pick)
  if (!is.logical(frame_spread) || length(frame_spread) != 1L || is.na(frame_spread)) {
    stop("frame_spread must be TRUE or FALSE")
  }
  if (frame_spread && geometry != "bank") stop("frame_spread = TRUE needs geometry = 'bank'")
  learned <- legacy_rfp_geometry()
  fg <- list(
    source = "learned",
    site_reference = "a_site",
    distribution = data.table::as.data.table(learned$distribution),
    frame_bias = list(source = "learned", table = data.table::as.data.table(learned$frame_bias_table),
                      strength = frame_strength)
  )
  if (geometry == "bank") {
    bank <- rfp_geometry_bank(wide = frame_spread)
    fg$distribution <- data.table::as.data.table(bank$median)
    fg$geometry_bank <- list(table = data.table::as.data.table(bank$bank), unit = geometry_unit,
                             seed = as.integer(geometry_seed), pick = geometry_pick)
  }
  if (frame_spread) {
    fg$frame_bias <- list(source = "none")
    return(list(dmn_alpha_scale = 6, fragment_geometry = fg,
                rnase_bias = list(RFP = frame_keeping_rnase_kernel(), RNA = 1, CAGE = 1, PAS = 1)))
  }
  list(dmn_alpha_scale = 6, fragment_geometry = fg)
}

# RNase kernel of frame_spread = TRUE: the default kernel c(0.5, 2, 1, 10, 2, 1, 0.5) without its +-1 / +-2 nt
# weights, so the smear stays in frame (the bank geometry already carries each library's measured frame leakage).
frame_keeping_rnase_kernel <- function() c(0.5, 0, 0, 10, 0, 0, 0.5)

legacy_rfp_geometry <- function() {
  path <- system.file("extdata", "realistic_rfp_geometry_SRR12651187.rds", package = "coverageSim")
  if (!nzchar(path)) stop("realistic_rfp_geometry_SRR12651187.rds not found in the coverageSim installation", call. = FALSE)
  readRDS(path)
}

#' Multi-library read geometry bank of human Ribo-seq libraries
#'
#' Per-library read-length shares and A-site offsets of 493 public human Ribo-seq libraries (265 studies, at most 2
#' per study) from the stored collection frame table (unique mappers, CDS reads per length 25-36 after each library's
#' own P-site shift, >= 1e6 CDS reads, >= 6 lengths, pooled frame 0 >= 0.6). For a length with P-site shift o and
#' frame shares f0/f1/f2 the A-site offset a = -o + 3 gets f0, a - 1 gets f1 and a + 1 gets f2. Lengths the
#' library's shifting did not accept (weak periodicity, mostly >= 31 nt) are absent, so long reads are rarer than
#' in whole-library length distributions. Built by \code{analysis/geometry_bank/build_geometry_bank.R}.
#' A length whose shift is >= 2 nt from the library's modal shift is moved by whole codons to the frame-equivalent
#' shift nearest the mode: a shift one codon off is invisible in the frame counts but would put that length's start /
#' stop peaks 3 nt away from the other lengths.
#' The wide bank (\code{wide = TRUE}, \code{inst/extdata/rfp_geometry_bank_human_wide.rds}) is built the same way with
#' pooled frame 0 >= 0.4 instead of 0.6: 881 libraries from 460 studies,
#' frame 0 0.40-0.88 (median 0.60), so it covers
#' the real range (source libraries p10 / median / p90 0.43 / 0.58 / 0.75). Used by
#' \code{realistic_rfp_settings(frame_spread = TRUE)}.
#' @param wide logical, FALSE (default) the original bank (frame 0 >= 0.6), TRUE the wide bank (frame 0 >= 0.4).
#' @return a list: \code{source} (text), \code{site_reference} ("a_site"), \code{bank} (study, run,
#'  fragment_length, site_offset, probability; sums to 1 per run), \code{libraries} (study, run, cds_reads, frame0,
#'  n_lengths, mode_length) and \code{median} (the bank median geometry: median length share, most common offset
#'  and median frame shares per length).
#' @export
#' @examples
#' b <- rfp_geometry_bank()
#' nrow(b$libraries)
rfp_geometry_bank <- function(wide = FALSE) {
  if (!is.logical(wide) || length(wide) != 1L || is.na(wide)) stop("wide must be TRUE or FALSE")
  file <- if (wide) "rfp_geometry_bank_human_wide.rds" else "rfp_geometry_bank_human.rds"
  path <- system.file("extdata", file, package = "coverageSim")
  if (!nzchar(path)) stop(file, " not found in the coverageSim installation", call. = FALSE)
  readRDS(path)
}

# Validate fragment_geometry$geometry_bank: NULL (off) or list(table, unit = "study"/"library", seed, widen, pick =
# "random" (default) / "sequential"),
# widen = NULL (bank geometry as is) or list(offset_jitter, short_share, short_lengths) for widen_geometry().
normalize_geometry_bank <- function(bank) {
  if (is.null(bank)) return(NULL)
  if (!is.list(bank) || is.data.frame(bank)) stop("fragment_geometry$geometry_bank must be a list with a table")
  unknown <- setdiff(names(bank), c("table", "unit", "seed", "widen", "pick"))
  if (length(unknown)) stop("Unknown fragment_geometry$geometry_bank field(s): ", paste(unknown, collapse = ", "))
  tab <- bank$table
  if (is.character(tab)) tab <- readRDS(tab)$bank
  tab <- data.table::as.data.table(tab)
  need <- c("study", "run", "fragment_length", "site_offset", "probability")
  if (!nrow(tab) || !all(need %in% names(tab))) {
    stop("fragment_geometry$geometry_bank$table needs columns: ", paste(need, collapse = ", "))
  }
  unit <- if (is.null(bank$unit)) "study" else bank$unit
  if (!unit %in% c("study", "library")) stop("fragment_geometry$geometry_bank$unit must be 'study' or 'library'")
  seed <- if (is.null(bank$seed)) 1L else as.integer(bank$seed)
  pick <- if (is.null(bank$pick)) "random" else bank$pick
  if (!pick %in% c("random", "sequential")) stop("fragment_geometry$geometry_bank$pick must be 'random' or 'sequential'")
  list(table = tab[, ..need], unit = unit, seed = seed, widen = normalize_geometry_widen(bank$widen), pick = pick)
}

# Validate the widening of bank geometries (noisy preset): NULL (off) or offset_jitter in [0, 1/3], short_share in
# [0, 1), short_lengths positive integers.
normalize_geometry_widen <- function(widen) {
  if (is.null(widen)) return(NULL)
  if (!is.list(widen)) stop("fragment_geometry$geometry_bank$widen must be NULL or a list")
  unknown <- setdiff(names(widen), c("offset_jitter", "short_share", "short_lengths"))
  if (length(unknown)) stop("Unknown fragment_geometry$geometry_bank$widen field(s): ", paste(unknown, collapse = ", "))
  w <- utils::modifyList(list(offset_jitter = 0, short_share = 0, short_lengths = 20:24), widen)
  if (!is.numeric(w$offset_jitter) || length(w$offset_jitter) != 1L || is.na(w$offset_jitter) ||
      w$offset_jitter < 0 || w$offset_jitter > 1 / 3) {
    stop("fragment_geometry$geometry_bank$widen$offset_jitter must be one number in [0, 1/3]")
  }
  if (!is.numeric(w$short_share) || length(w$short_share) != 1L || is.na(w$short_share) ||
      w$short_share < 0 || w$short_share >= 1) {
    stop("fragment_geometry$geometry_bank$widen$short_share must be one number in [0, 1)")
  }
  if (!is.numeric(w$short_lengths) || !length(w$short_lengths) || anyNA(w$short_lengths) ||
      any(w$short_lengths < 1) || any(w$short_lengths != as.integer(w$short_lengths))) {
    stop("fragment_geometry$geometry_bank$widen$short_lengths must be positive integers")
  }
  w$short_lengths <- sort(unique(as.integer(w$short_lengths)))
  w
}

# Widen one library geometry (noisy preset): +-1 nt offset jitter (a share `offset_jitter` of every length / offset
# cell moves to offset - 1 and the same share to offset + 1; length shares are kept), then a short-read tail:
# `short_share` of all reads spread evenly over `short_lengths`, each at the library's most likely offset with the
# same +-1 jitter (short footprints keep the 5' end of the full footprint, so their A-site offset is that of the
# full-length reads). Offsets stay inside [0, fragment_length).
widen_geometry <- function(distribution, offset_jitter = 0.2, short_share = 0.08, short_lengths = 20:24) {
  d <- data.table::as.data.table(distribution)[, .(fragment_length = as.integer(fragment_length),
                                                    site_offset = as.integer(site_offset), probability)]
  j <- offset_jitter
  jit <- function(x) {
    x <- rbind(x[, .(fragment_length, site_offset, probability = probability * (1 - 2 * j))],
               x[, .(fragment_length, site_offset = site_offset - 1L, probability = probability * j)],
               x[, .(fragment_length, site_offset = site_offset + 1L, probability = probability * j)])
    x <- x[site_offset >= 0L & site_offset < fragment_length & probability > 0]
    x[, .(probability = sum(probability)), by = .(fragment_length, site_offset)]
  }
  lshare <- d[, .(share = sum(probability)), by = fragment_length]
  out <- jit(d)
  # renormalise within length so the jitter keeps each length's share (edge offsets can fall off)
  out[, probability := probability / sum(probability), by = fragment_length]
  out[lshare, probability := probability * i.share, on = "fragment_length"]
  out[, probability := probability / sum(probability) * (1 - short_share)]
  if (short_share > 0) {
    mode_offset <- d[, .(p = sum(probability)), by = site_offset][which.max(p), site_offset]
    short <- jit(data.table::data.table(fragment_length = short_lengths, site_offset = mode_offset,
                                        probability = short_share / length(short_lengths)))
    short[, probability := probability / sum(probability), by = fragment_length]
    short[, probability := probability * short_share / length(short_lengths)]
    out <- rbind(out[!fragment_length %in% short_lengths], short,
                 out[fragment_length %in% short_lengths])[, .(probability = sum(probability)),
                                                          by = .(fragment_length, site_offset)]
  }
  out[, probability := probability / sum(probability)]
  data.table::setorder(out, fragment_length, site_offset)
  out[]
}

# The bank library a simulated library gets: deterministic from the study / library names and the seed, so it
# does not use or change the session random state and does not depend on library order.
# pick = "random" (default since 2026-12-04): the seed draws a permutation of the bank (with a local seed, the session
# random state is untouched) and the names index into it, so consecutive seeds give unrelated draws. pick =
# "sequential": the former rule (name seed + seed) mod n, under which consecutive seeds pick neighbouring studies in
# name order; kept to reproduce earlier runs.
geometry_bank_pick <- function(bank, library, study = "study1") {
  runs <- unique(bank$table[, .(study, run)])
  random <- !identical(bank$pick, "sequential")
  # Seeds are summed in double precision and folded back into the integer range: seed + study hash can exceed
  # .Machine$integer.max for a valid seed (e.g. 2147383647), which gave NA and an error in set.seed().
  pos <- function(name, n, seed) {
    k <- name_seed(name) %% n + 1L
    if (random) with_seed(as.integer(as.numeric(seed) %% .Machine$integer.max), sample.int(n))[k]
    else as.integer((as.numeric(name_seed(name)) + as.numeric(seed)) %% n) + 1L
  }
  if (identical(bank$unit, "library")) return(runs$run[pos(library, nrow(runs), bank$seed)])
  studies <- unique(runs$study)
  st <- studies[pos(study, length(studies), bank$seed)]
  in_study <- runs[runs$study == st, run]
  in_study[pos(library, length(in_study), as.numeric(bank$seed) + if (random) as.numeric(name_seed(st)) else 0)]
}

# Geometry of simulated library `library` (study `study`): the bank library's distribution in place of
# fragment_geometry$distribution; with a protocol mix, the read-end biases of the study's drawn protocol
# (attribute "protocol"); unchanged without either.
geometry_for_library <- function(fragment_geometry, library, study = "study1") {
  g <- fragment_geometry
  if (!is.null(g$protocol_mix)) {
    mix <- g$protocol_mix
    protocol <- protocol_for_study(mix, study)
    ends <- method_end_bias(protocol$chemistry, nuclease = protocol$nuclease, added_base = mix$added_base,
                            strength = mix$strength)
    attr(ends, "evidence") <- NULL
    # the study's tables replace any fixed end-bias fields; kinds the protocol lacks are switched off
    for (f in c("five_prime_bias", "three_prime_bias", "five_prime_flank_bias", "three_prime_flank_bias")) {
      g[[f]] <- if (is.null(ends[[f]])) list(source = "none") else ends[[f]]
    }
    if (!is.null(ends$added_base)) g$added_base <- ends$added_base
    g["protocol_mix"] <- list(NULL)
    attr(g, "protocol") <- protocol
  }
  bank <- g$geometry_bank
  if (is.null(bank)) return(g)
  run_id <- geometry_bank_pick(bank, library, study)
  rows <- bank$table$run == run_id
  g$distribution <- bank$table[rows, .(fragment_length, site_offset, probability)]
  if (!is.null(bank$widen)) {
    g$distribution <- widen_geometry(g$distribution, bank$widen$offset_jitter, bank$widen$short_share,
                                     bank$widen$short_lengths)
  }
  g["geometry_bank"] <- list(NULL)
  attr(g, "bank_run") <- run_id
  attr(g, "bank_study") <- bank$table$study[rows][1]
  g
}
