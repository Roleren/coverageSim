# Opt-in layers from the Dirichlet-multinomial vs Poisson analysis (claude-megafst, 2026-11-30,
# open_workspace/claude-megafst/dmn_vs_poisson_20261130/REFLECTION.md) and the gene-level frame gap of the
# coverageSim benchmark (docs/REALISTIC_RFP.md: real shared gene frame sd 0.06-0.15, simulated 0.005):
#   study_profile_options()   hierarchical consensus -> study -> library codon profile, per-codon library noise
#   frame_variation_options() gene-level frame-share variation
#   mappability_options()     k-mer uniqueness mask of P sites
# Every layer is off by default; with all three off simNGScoverage() takes exactly the code path and random draws it
# took before (test_hierarchical_profile.R checks this against a fingerprint of origin/master 9a60d19).

#' Hierarchical study and library codon profile (opt-in)
#'
#' Set with \code{options(coverageSim.study_profile = study_profile_options(...))}; \code{NULL} (default) is off.
#' Real libraries deviate from the consensus codon profile of all studies by a continuous, gamma-like multiplier per
#' codon: alpha about 1.3 per codon (CV^2 about 0.76) between studies, with an excess that is smooth along the CDS
#' (correlation about 0.36 / 0.16 / 0.10 at lags 1 / 2 / 5 codons), and replicates of one study deviate from each
#' other with alpha about 4-10 per codon (claude-megafst dmn_vs_poisson_20261130/REFLECTION.md). This layer makes
#' the codon weights (the Dirichlet concentrations) of a library
#' \deqn{w_{lib,i} = w_i \cdot S_{study,i} \cdot L_{lib,i}}
#' where \eqn{w} is the consensus (all earlier layers), \eqn{S} the study factor and \eqn{L} the library factor, both
#' with mean 1. It is an alternative to the site-level zero mask (\code{codon_bias_options(zero_prob)}): the zeros then
#' come from the low tail of the study and library factors and depend on depth as in real data. The two are
#' independent switches: with both set, the zero mask is applied on top (hard zeros); leave \code{zero_prob = 0}
#' (as \code{realistic_heterogeneous_multistudy} does) to use the profile alone.
#'
#' Families (same for \code{family} and \code{library_family}):
#' \describe{
#'  \item{gamma}{\eqn{S_i \sim Gamma(\alpha, \alpha)}: constant CV (\eqn{CV^2 = 1 / \alpha}) whatever the codon's
#'   weight, as in a negative binomial with one shape (the real mean-variance law).}
#'  \item{dirichlet}{\eqn{S_i \sim Gamma(\alpha r_i, \alpha r_i)} with \eqn{r_i = w_i / mean(w)}: hot codons vary
#'   less. With \code{corr_length = 0} the normalised profile is exactly a Dirichlet with concentration \eqn{\alpha}
#'   per average codon around the consensus; with correlation it is a correlated (Gaussian-copula) model with the same
#'   per-codon marginals, not a Dirichlet.}
#'  \item{lognormal}{\eqn{S_i = \exp(\sigma z_i - \sigma^2 / 2)}, \eqn{\sigma^2 = \log(1 + 1 / \alpha)} (same CV^2).}
#' }
#' Correlation along the CDS: the factors are drawn through a Gaussian copula from a stationary AR(1) path with
#' correlation \eqn{\exp(-1 / L)} per codon (\code{corr_length = L}; 0 = independent codons), so the marginal law is
#' exact and neighbouring codons share part of their deviation.
#'
#' Draws: study factors per genome and study (seed + 7000 + a hash of the study name; region uORF + 100), identical
#' in every library of the study and independent of the session random state; library factors from the library's
#' own random stream (different in every library, reproducible with the run seed). Applied to the codon weights
#' after the S12-S14 layers and before the codon-to-nucleotide step, the RNase smear, the zero mask and tau2.
#' With the "dirichlet" family the shapes use the weights of the library at that point, so libraries of one study
#' share the same latent draw but may get slightly different factors when library-specific layers (S12) are on.
#' The factors are written per library to \code{<library>_<region>_layer_truth.tsv.gz} (columns
#' \code{study_factor}, \code{library_factor}).
#' @param family "none" (default, no study layer), "gamma", "dirichlet" or "lognormal".
#' @param alpha numeric > 0, study concentration per codon (CV^2 = 1 / alpha). Human: 1.3 (1.2-1.5).
#' @param corr_length numeric >= 0, correlation length in codons of the study deviation (human ~5).
#' @param library_alpha numeric > 0 or Inf (default, off): per-codon library noise concentration (human 5-8). This
#'  is drawn per codon, shared by the 3 nucleotides of the codon, on top of the per-nucleotide Dirichlet
#'  (\code{dmn_alpha_scale}).
#' @param library_family "gamma" (default) or "dirichlet" (same meaning as \code{family}).
#' @param library_corr_length numeric >= 0, correlation length in codons of the library noise (default 0).
#' @param study_unit "study" (default: \code{colData(count_table)$study}, one study when missing), "condition"
#'  (\code{colData(count_table)$condition}) or "library" (every library is its own study).
#' @param regions character, regions with codon weights that get the layer: "cds" and/or "uorf".
#' @param seed integer seed of the study draws.
#' @return a validated options list (class "coverageSim_layer_options").
#' @export
#' @examples
#' options(coverageSim.study_profile = study_profile_options("gamma", alpha = 1.3, corr_length = 5,
#'                                                           library_alpha = 6))
#' options(coverageSim.study_profile = NULL)
study_profile_options <- function(family = c("none", "gamma", "dirichlet", "lognormal"), alpha = 1.3,
                                  corr_length = 5, library_alpha = Inf,
                                  library_family = c("gamma", "dirichlet", "lognormal"),
                                  library_corr_length = 0, study_unit = c("study", "condition", "library"),
                                  regions = c("cds", "uorf"), seed = 1L) {
  family <- match.arg(family); library_family <- match.arg(library_family); study_unit <- match.arg(study_unit)
  stopifnot(is.numeric(alpha), length(alpha) == 1L, is.finite(alpha), alpha > 0,
            is.numeric(corr_length), length(corr_length) == 1L, is.finite(corr_length), corr_length >= 0,
            is.numeric(library_alpha), length(library_alpha) == 1L, !is.na(library_alpha), library_alpha > 0,
            is.numeric(library_corr_length), length(library_corr_length) == 1L, is.finite(library_corr_length),
            library_corr_length >= 0, all(regions %in% c("cds", "uorf")), length(seed) == 1L, !is.na(seed))
  structure(list(family = family, alpha = alpha, corr_length = corr_length, library_alpha = library_alpha,
                 library_family = library_family, library_corr_length = library_corr_length,
                 study_unit = study_unit, regions = regions, seed = as.integer(seed),
                 active = family != "none" || is.finite(library_alpha)),
            class = c("coverageSim_layer_options", "list"))
}

#' Gene-level frame-share variation (opt-in)
#'
#' Set with \code{options(coverageSim.frame_variation = frame_variation_options(sd = ...))}; \code{NULL} (default)
#' is off. Real genes differ in their reading-frame profile in a way that replicates share (gene-level shared frame
#' sd 0.06-0.15, backclaude t64 / t69; the simulator without this layer: 0.005), for example through gene-specific
#' read-length mixes and offsets. Each gene gets a signed share \eqn{u_g \sim N(0, sd)} (cut at
#' \code{+-max_share}): a fraction \eqn{|u_g|} of its expected decoding-site signal moves by one nucleotide,
#' downstream (+1 nt, into frame 1) when \eqn{u_g > 0} and upstream (-1 nt, frame 2) when \eqn{u_g < 0}. The shift
#' acts on the per-nucleotide weights after the RNase smear, so every read of the moved share keeps its fragment
#' geometry and the gene's frame profile becomes \eqn{(1 - |u|) f + |u| \, rot(f)}. For a pooled profile
#' f = (0.62, 0.17, 0.20) the replicate-shared gene frame sd of t64 (sqrt of the mean shared chi-square
#' deviation) is about 1.16 x \code{sd} before fragment geometry, so \code{sd = 0.08} targets ~0.09.
#'
#' Shared part: per genome (seed + 8000, uORF region + 100), identical in all libraries. Optional library part
#' \eqn{N(0, library\_sd)} from the library's own random stream (added to the shared share). The shares are written
#' to \code{frame_variation_truth.tsv} (shared) and per library to \code{<library>_<region>_frame_truth.tsv}.
#' @param sd numeric >= 0, sd of the shared signed shift share per gene (0 = off).
#' @param library_sd numeric >= 0, sd of an extra library-specific shift share (0 = off).
#' @param max_share numeric in (0, 1), cap of |share|.
#' @param regions "cds" and/or "uorf".
#' @param seed integer seed of the shared draws.
#' @return a validated options list.
#' @export
#' @examples
#' options(coverageSim.frame_variation = frame_variation_options(sd = 0.08))
#' options(coverageSim.frame_variation = NULL)
frame_variation_options <- function(sd = 0, library_sd = 0, max_share = 0.9, regions = c("cds", "uorf"),
                                    seed = 1L) {
  stopifnot(is.numeric(sd), length(sd) == 1L, is.finite(sd), sd >= 0,
            is.numeric(library_sd), length(library_sd) == 1L, is.finite(library_sd), library_sd >= 0,
            is.numeric(max_share), length(max_share) == 1L, max_share > 0, max_share < 1,
            all(regions %in% c("cds", "uorf")), length(seed) == 1L, !is.na(seed))
  structure(list(sd = sd, library_sd = library_sd, max_share = max_share, regions = regions,
                 seed = as.integer(seed), active = sd > 0 || library_sd > 0),
            class = c("coverageSim_layer_options", "list"))
}

#' k-mer mappability mask of P sites (opt-in)
#'
#' Set with \code{options(coverageSim.mappability = mappability_options(...))}; \code{NULL} (default) is off.
#' A unique-mapper library has no reads at positions whose read sequence occurs more than once in the genome: in
#' human CDSs 9.3\% of codons have a non-unique 28-mer at their P site, 62\% of them are zero at every depth and above
#' 30 reads per codon they are about half of all zero codons (REFLECTION.md). This layer gives the decoding sites
#' whose P-site k-mer is not unique a weight of zero (all three nucleotides of a site are judged by their own P-site
#' position), after the RNase smear, so the gene's reads go to its mappable positions (gene totals are kept: the
#' count table is read as unique-mapper counts). A gene without any mappable site cannot keep its reads anywhere;
#' it is left unmasked (with a warning) and still listed in the truth table. Sources:
#' \describe{
#'  \item{"genome"}{computed from the simulated genome (\code{simGenome["genome"]}): every k-mer on both strands is
#'   counted (exact matches, C++); a P site at genomic position p is mappable when the k-mer of the read whose 5' end
#'   lies \code{psite_offset} nt upstream (on its strand) occurs exactly once. The read is taken on the unspliced
#'   genome (reads across an exon junction use the genomic k-mer). Random simulated sequence is almost fully unique
#'   at k = 28; the mask matters for genomes with repeated sequence (duplicated or paralogous genes). Use for
#'   simulated genomes of up to a few hundred Mb (8 bytes x 2 per position). The k-mer index is built once per
#'   run and shared by all regions.}
#'  \item{"track"}{an external track: a GRanges (or the path of an .rds holding one) of the P-site positions that
#'   are NOT uniquely mappable, in the genome's coordinates (e.g. the exact human 28-mer track, P site = read start +
#'   12). Strand "*" masks both strands.}
#' }
#' Simplification: one read length (\code{k}) and one P-site offset (\code{psite_offset}) are used for every site,
#' whereas real unique-mapper loss depends on the read-length mix of the library and the per-length offsets.
#' The masked positions are written to \code{mappability_truth.tsv.gz}.
#' @param source "none" (default), "genome" or "track".
#' @param k integer read length for the k-mer test (1-32), default 28.
#' @param psite_offset integer, P-site position in the read (0-based from the 5' end), default 12.
#' @param track GRanges or path to an .rds file with a GRanges (source "track").
#' @param regions "cds" and/or "uorf".
#' @return a validated options list.
#' @export
#' @examples
#' options(coverageSim.mappability = mappability_options("genome", k = 28))
#' options(coverageSim.mappability = NULL)
mappability_options <- function(source = c("none", "genome", "track"), k = 28L, psite_offset = 12L,
                                track = NULL, regions = c("cds", "uorf")) {
  source <- match.arg(source)
  stopifnot(length(k) == 1L, k >= 1, k <= 32, length(psite_offset) == 1L, psite_offset >= 0,
            psite_offset < k, all(regions %in% c("cds", "uorf")))
  if (source == "track") {
    if (is.character(track)) track <- readRDS(track)
    if (!methods::is(track, "GRanges")) stop("mappability_options(source = 'track') needs a GRanges track")
  }
  structure(list(source = source, k = as.integer(k), psite_offset = as.integer(psite_offset),
                 track = track, regions = regions, active = source != "none"),
            class = c("coverageSim_layer_options", "list"))
}

# Current options of one layer: NULL when unset or inactive. A plain list in options() is validated here.
layer_option <- function(name) {
  o <- getOption(paste0("coverageSim.", name))
  if (is.null(o)) return(NULL)
  if (!inherits(o, "coverageSim_layer_options")) {
    fun <- switch(name, study_profile = study_profile_options, frame_variation = frame_variation_options,
                  mappability = mappability_options)
    o <- do.call(fun, o)
  }
  if (isTRUE(o$active)) o else NULL
}

# Layers of one library and region for sim_sequence_bias(); NULL when none is active (the original path).
hier_layers_for_region <- function(region, count_table, nt_mask = NULL) {
  sp <- layer_option("study_profile"); fv <- layer_option("frame_variation")
  if (!is.null(sp) && !region %in% sp$regions) sp <- NULL
  if (!is.null(fv) && !region %in% fv$regions) fv <- NULL
  if (is.null(sp) && is.null(fv) && is.null(nt_mask)) return(NULL)
  list(study_profile = sp, study = if (!is.null(sp)) profile_study(count_table, sp$study_unit),
       frame = fv, nt_mask = nt_mask, region = region)
}

# Study of the (single) library of a count table for the study profile.
profile_study <- function(count_table, unit = "study") {
  if (identical(unit, "library")) return(as.character(colnames(count_table)[1]))
  col <- if (identical(unit, "condition")) "condition" else "study"
  st <- SummarizedExperiment::colData(count_table)[[col]]
  if (is.null(st) || !length(st) || is.na(st[1])) "study1" else as.character(st[1])
}

region_seed_offset <- function(region) if (identical(region, "uorf")) 100L else 0L

# Mean-1 multiplicative factors for codon weights w (one vector), through a Gaussian copula of an AR(1) path.
draw_profile_factor <- function(w, family, alpha, corr_length) {
  n <- length(w)
  if (n < 1L) return(numeric(0))
  z <- if (corr_length > 0) field_ar1(n, corr_length, 1) else stats::rnorm(n)
  if (family == "lognormal") {
    s2 <- log1p(1 / alpha)
    return(exp(sqrt(s2) * z - s2 / 2))
  }
  u <- pmin(pmax(stats::pnorm(z), 1e-15), 1 - 1e-15)
  shape <- if (family == "dirichlet") {
    r <- w / mean(w)
    pmax(alpha * r, 1e-8)
  } else rep(alpha, n)
  f <- stats::qgamma(u, shape = shape, rate = shape)
  if (family == "dirichlet") f[!(w > 0)] <- 1
  f
}

# Study factors (fixed seed per study, session random state untouched) and library factors (session stream).
draw_study_factors <- function(res, sp, study, region) {
  if (sp$family == "none") return(NULL)
  with_gene_seed(list(per_genome_draws = TRUE,
                      seed = sp$seed + 7000L + name_seed(study) + region_seed_offset(region)),
                 length(res), function(k) lapply(res, draw_profile_factor, family = sp$family,
                                                 alpha = sp$alpha, corr_length = sp$corr_length))
}

draw_library_factors <- function(res, sp) {
  if (!is.finite(sp$library_alpha)) return(NULL)
  lapply(res, draw_profile_factor, family = sp$library_family, alpha = sp$library_alpha,
         corr_length = sp$library_corr_length)
}

# Signed shift shares per gene: shared (fixed seed) + library part (session stream), capped.
draw_frame_shifts <- function(n, fv, region) {
  shared <- if (fv$sd > 0) {
    with_gene_seed(list(per_genome_draws = TRUE, seed = fv$seed + 8000L + region_seed_offset(region)), n,
                   function(k) stats::rnorm(k, 0, fv$sd))
  } else numeric(n)
  lib <- if (fv$library_sd > 0) stats::rnorm(n, 0, fv$library_sd) else numeric(n)
  list(shared = shared, library = lib, total = pmin(pmax(shared + lib, -fv$max_share), fv$max_share))
}

# Move a share |u| of a per-nucleotide weight vector by one nucleotide (u > 0: downstream, u < 0: upstream).
apply_frame_shift <- function(x, u) {
  n <- length(x)
  if (n < 2L || u == 0) return(x)
  # NA marks the unused ends of the RNase-smoothed vector: keep them NA, move nothing in or out of them (the share
  # that would move from the outermost margin nucleotide into the NA end is dropped; the later mean rescaling
  # restores the total, and the margin nucleotides carry only the RNase tail)
  na <- is.na(x); x[na] <- 0
  moved <- if (u > 0) c(0, x[-n]) else c(x[-1L], 0)
  out <- (1 - abs(u)) * x + abs(u) * moved
  out[na] <- NA
  out
}

# Mappability mask (TRUE = not uniquely mappable) of every row of a region table (one row per nucleotide of a
# gene's site vector, in transcript order, column genes). The P site of a row is the row 3 * (1 - a_shift) rows
# upstream in the same gene (decoding site = A site when a_shift = 0); rows without one are kept.
mappability_row_mask <- function(dt, mp, genome_fasta = NULL, a_shift = 1L, occ = NULL) {
  n <- nrow(dt)
  if (!n) return(logical(0))
  shift <- 3L * (1L - as.integer(a_shift))
  idx <- seq_len(n) - shift
  ok <- idx >= 1L
  ok[ok] <- dt$genes[idx[ok]] == dt$genes[ok]
  pchr <- as.character(dt$seqnames[idx[ok]]); ppos <- dt$start[idx[ok]]; pstr <- as.character(dt$strand[idx[ok]])
  masked <- logical(n)
  if (mp$source == "track") {
    tr <- mp$track
    key <- paste(as.character(GenomicRanges::seqnames(tr)), GenomicRanges::start(tr),
                 as.character(GenomicRanges::strand(tr)))
    # every position of wider ranges
    if (any(GenomicRanges::width(tr) > 1L)) {
      tl <- unlist(GenomicRanges::tile(tr, width = 1L), use.names = FALSE)
      key <- paste(as.character(GenomicRanges::seqnames(tl)), GenomicRanges::start(tl),
                   as.character(GenomicRanges::strand(tl)))
    }
    hit <- paste(pchr, ppos, pstr) %in% key | paste(pchr, ppos, "*") %in% key
  } else {
    if (is.null(occ)) occ <- kmer_occurrences(genome_fasta, pchr, ppos, pstr, mp$k, mp$psite_offset)
    hit <- occ != 1L
  }
  masked[ok] <- hit
  masked
}

# P-site positions of the rows that have one (same order as in mappability_row_mask()).
mappability_psite_queries <- function(dt, a_shift = 1L) {
  n <- nrow(dt); shift <- 3L * (1L - as.integer(a_shift))
  idx <- seq_len(n) - shift; ok <- idx >= 1L
  ok[ok] <- dt$genes[idx[ok]] == dt$genes[ok]
  list(chr = as.character(dt$seqnames[idx[ok]]), pos = dt$start[idx[ok]], strand = as.character(dt$strand[idx[ok]]))
}

# Number of genome positions (both strands) of the k-mer read whose P site is at (chr, pos, strand).
kmer_occurrences <- function(genome_fasta, chr, pos, strand, k = 28L, psite_offset = 12L) {
  fa <- Biostrings::readDNAStringSet(genome_fasta)
  nm <- sub(" .*", "", names(fa))
  minus <- strand == "-"
  start <- ifelse(minus, pos + psite_offset - k + 1L, pos - psite_offset)
  kmer_occurrences_cpp(as.character(fa), as.integer(k), match(chr, nm), as.integer(start), minus)
}

# Run-level setup in simNGScoverage(): per DMN region with codon weights, the mask split per gene (list) and the
# truth table. Returns NULL when the layer is off.
mappability_run_masks <- function(env, regions, genome_fasta, a_shift) {
  mp <- layer_option("mappability")
  if (is.null(mp)) return(NULL)
  out <- list(); truth <- list()
  use <- Filter(function(region) {
    dt <- get0(paste0("dt_", region), envir = env, inherits = FALSE)
    !is.null(dt) && !is.null(get0(paste0("seq_alpha_list_", region), envir = env, inherits = FALSE)) && !is.null(dt$genes)
  }, intersect(regions, mp$regions))
  # "genome": one k-mer index for all regions (queries of every region in one call)
  occ_by_region <- NULL
  if (mp$source == "genome" && length(use)) {
    q <- lapply(use, function(region) mappability_psite_queries(get(paste0("dt_", region), envir = env), a_shift))
    occ <- kmer_occurrences(genome_fasta, unlist(lapply(q, `[[`, "chr")), unlist(lapply(q, `[[`, "pos")),
                            unlist(lapply(q, `[[`, "strand")), mp$k, mp$psite_offset)
    occ_by_region <- split(occ, factor(rep(use, vapply(q, function(z) length(z$pos), 1L)), levels = use))
  }
  for (region in use) {
    dt <- get(paste0("dt_", region), envir = env)
    m <- mappability_row_mask(dt, mp, genome_fasta, a_shift, occ = occ_by_region[[region]])
    g <- factor(dt$genes, levels = unique(dt$genes))
    out[[region]] <- split(m, g)
    if (any(m)) truth[[region]] <- data.table::data.table(
      region = region, transcript_id = dt$transcript_id[m], seqnames = as.character(dt$seqnames[m]),
      start = dt$start[m], strand = as.character(dt$strand[m]),
      region_position = if (!is.null(dt$region_position)) dt$region_position[m] else NA_integer_)
  }
  attr(out, "truth") <- data.table::rbindlist(truth)
  attr(out, "options") <- mp
  out
}

write_mappability_truth <- function(masks, out_dir) {
  if (is.null(masks)) return(invisible(NULL))
  tr <- attr(masks, "truth")
  if (is.null(tr) || !nrow(tr)) tr <- data.table::data.table(region = character(0), transcript_id = character(0),
                                                            seqnames = character(0), start = integer(0),
                                                            strand = character(0), region_position = integer(0))
  data.table::fwrite(tr, file.path(out_dir, "mappability_truth.tsv.gz"), sep = "\t")
  invisible(tr)
}

# Shared frame shares per region and gene, for frame_variation_truth.tsv (same draws as inside the libraries).
write_frame_variation_truth <- function(env, regions, out_dir) {
  fv <- layer_option("frame_variation")
  if (is.null(fv) || fv$sd <= 0) return(invisible(NULL))
  tabs <- lapply(intersect(regions, fv$regions), function(region) {
    a <- get0(paste0("seq_alpha_list_", region), envir = env, inherits = FALSE)
    dt <- get0(paste0("dt_", region), envir = env, inherits = FALSE)
    if (is.null(a) || is.null(dt)) return(NULL)
    shared <- with_gene_seed(list(per_genome_draws = TRUE, seed = fv$seed + 8000L + region_seed_offset(region)),
                             length(a), function(k) stats::rnorm(k, 0, fv$sd))
    tx <- dt[, .(transcript_id = transcript_id[1L]), by = genes]$transcript_id
    data.table::data.table(region = region, gene = seq_along(a), transcript_id = tx[seq_along(a)],
                           shared_shift = pmin(pmax(shared, -fv$max_share), fv$max_share))
  })
  tab <- data.table::rbindlist(tabs)
  data.table::fwrite(tab, file.path(out_dir, "frame_variation_truth.tsv"), sep = "\t")
  invisible(tab)
}

# Settings of the active layers, one row per parameter, for layer_settings.tsv.
write_layer_settings <- function(out_dir) {
  rows <- list()
  for (nm in c("study_profile", "frame_variation", "mappability")) {
    o <- layer_option(nm)
    if (is.null(o)) next
    o$track <- if (!is.null(o$track)) paste(length(o$track), "ranges") else NULL
    o$active <- NULL
    rows[[nm]] <- data.table::data.table(layer = nm, parameter = names(o),
                                         value = vapply(o, function(v) paste(v, collapse = ","), character(1)))
  }
  if (!length(rows)) return(invisible(NULL))
  tab <- data.table::rbindlist(rows)
  data.table::fwrite(tab, file.path(out_dir, "layer_settings.tsv"), sep = "\t")
  invisible(tab)
}

# Per-library truth of the study / library factors and frame shares (written by nt_coverage_all_regions()).
write_library_layer_truth <- function(truth, transcript_ids, library, region, out_dir) {
  if (is.null(truth) || is.null(out_dir)) return(invisible(NULL))
  base <- file.path(out_dir, paste0(library, "_", region))
  if (!is.null(truth$study) || !is.null(truth$library)) {
    n <- if (!is.null(truth$study)) lengths(truth$study) else lengths(truth$library)
    gene <- rep(seq_along(n), n)
    tab <- data.table::data.table(transcript_id = rep(transcript_ids[seq_along(n)], n), gene = gene,
                                  codon = sequence(n), study = truth$study_name,
                                  study_factor = if (!is.null(truth$study)) unlist(truth$study, use.names = FALSE) else 1,
                                  library_factor = if (!is.null(truth$library)) unlist(truth$library, use.names = FALSE) else 1)
    data.table::fwrite(tab, paste0(base, "_layer_truth.tsv.gz"), sep = "\t")
  }
  if (!is.null(truth$frame)) {
    fr <- truth$frame
    data.table::fwrite(data.table::data.table(transcript_id = transcript_ids[seq_along(fr$total)],
                                              gene = seq_along(fr$total), shared_shift = fr$shared,
                                              library_shift = fr$library, shift = fr$total),
                       paste0(base, "_frame_truth.tsv"), sep = "\t")
  }
  invisible(NULL)
}

# Codon-level layer (study + library factors) inside sim_sequence_bias(), on the codon weights.
apply_profile_layers <- function(res, layers) {
  sp <- layers$study_profile
  if (is.null(sp)) return(list(res = res, study = NULL, library = NULL))
  sf <- draw_study_factors(res, sp, layers$study, layers$region)
  if (!is.null(sf)) res <- lapply(seq_along(res), function(i) res[[i]] * sf[[i]])
  lf <- draw_library_factors(res, sp)
  if (!is.null(lf)) res <- lapply(seq_along(res), function(i) res[[i]] * lf[[i]])
  list(res = res, study = sf, library = lf)
}
