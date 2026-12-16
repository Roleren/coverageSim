# Difficulty presets (Carina's item 1, 2026-11-23): "clean" (easier than real data), "realistic" (human_v2, the
# calibrated human setting) and "noisy" (harder than real data, with edge cases), to test ORF callers and metrics at
# known difficulty levels. Each preset is one documented parameter set over all simulator layers. Validation against
# real human libraries: docs/PRESETS.md.

# Fragment geometry with every read length's offsets collapsed onto its most likely offset (legacy clean preset,
# clean_model = "legacy"): after a single per-length P-site offset every read lands in its true frame.
single_offset_geometry <- function(distribution) {
  d <- data.table::as.data.table(distribution)
  best <- d[, .(site_offset = site_offset[which.max(probability)], probability = sum(probability)),
            by = fragment_length]
  best[, probability := probability / sum(probability)]
  best[]
}

#' Read geometry of the human ultraperiodic track
#'
#' Read-length shares and A-site offsets (with frame leakage as offsets -1 / +1) of the human ultraperiodic merged
#' track: the library x read-length pairs with about 90\% frame 0 or more, read-weighted (mostly 28-29 nt, 3\% 21 nt;
#' pooled frame 0 0.91). Built by \code{analysis/geometry_bank/build_ultraperiodic_geometry.R} from the same stored
#' frame table as \code{\link{rfp_geometry_bank}}. Used by \code{simulation_preset("clean")}.
#' @return a list: \code{source}, \code{site_reference} ("a_site"), \code{distribution} (fragment_length,
#'  site_offset, probability), \code{libraries} (study, run, cds_reads, frame0, lengths) and \code{frame0}.
#' @export
#' @examples
#' u <- ultraperiodic_rfp_geometry()
#' u$frame0
ultraperiodic_rfp_geometry <- function() {
  path <- system.file("extdata", "rfp_geometry_ultraperiodic_human.rds", package = "coverageSim")
  if (!nzchar(path)) stop("rfp_geometry_ultraperiodic_human.rds not found in the coverageSim installation", call. = FALSE)
  readRDS(path)
}

# Fragment geometry with a flat offset spread (noisy preset): every length keeps its offsets and gets the two
# neighbouring offsets, with the off-peak offsets lifted to `floor` of the length's best offset, and an extra
# short-read tail (20-24 nt, offsets 8-12) carrying `short_share` of the reads.
spread_offset_geometry <- function(distribution, floor = 0.6, short_share = 0.12) {
  d <- data.table::as.data.table(distribution)
  ext <- d[, .(site_offset = seq(min(site_offset) - 1L, max(site_offset) + 1L)), by = fragment_length]
  d <- d[ext, on = c("fragment_length", "site_offset")]
  d[is.na(probability), probability := 0]
  d[, probability := pmax(probability, floor * max(probability)), by = fragment_length]
  d[, probability := probability / sum(probability) * (1 - short_share)]
  short <- data.table::CJ(fragment_length = 20:24, site_offset = 8:12)
  short[, probability := short_share / .N]
  out <- rbind(short, d)
  out[, probability := probability / sum(probability)]
  data.table::setorder(out, fragment_length, site_offset)
  out[]
}

# Widening of the bank geometry in the noisy preset (documented in docs/PRESETS.md): conservative on top of a real
# library (which already has its own frame leakage): 20% of each offset's reads to each neighbouring offset (60%
# stay), 8% extra short reads (real human median of reads < 25 nt: 6%).
noisy_geometry_widen <- function() list(offset_jitter = 0.2, short_share = 0.08, short_lengths = 20:24)

# Fragment geometry of the noisy preset: the bank geometry (one real study per simulated study, each simulated
# library one library of that study, as "realistic")
# widened per library, no frame bias; or the former legacy spread (opt-in).
noisy_fragment_geometry <- function(bank_geometry, noisy_geometry = c("bank", "legacy_SRR12651187")) {
  noisy_geometry <- match.arg(noisy_geometry)
  if (noisy_geometry == "legacy_SRR12651187") {
    legacy <- realistic_rfp_settings(geometry = "legacy_SRR12651187")$fragment_geometry
    legacy$distribution <- spread_offset_geometry(legacy$distribution)
    legacy$geometry_bank <- NULL
    legacy$frame_bias <- list(source = "none")
    return(legacy)
  }
  w <- noisy_geometry_widen()
  g <- bank_geometry
  g$geometry_bank$widen <- w
  # the distribution is the fallback without a bank: the widened bank median
  g$distribution <- widen_geometry(g$distribution, w$offset_jitter, w$short_share, w$short_lengths)
  g$frame_bias <- list(source = "none")
  g
}

# Read-end biases of the presets (on since 2026-12-09, claude-megafst decision 2026-12-03; end_bias = FALSE: none).
# RNase I everywhere (78% of the human libraries with a digestion call; other nuclease tables rest on one study
# each). Protocol: circularization, the most common one behind the end-bias tables (9 of 18 studies; dual ligation
# 5, template switching 2, RiboLace 2). noisy: the same at 1.5x strength plus the non-templated 5' T of
# circularization (10% of reads), the case that breaks P-site callers. clean: none.
preset_end_bias <- function(name, end_bias = TRUE) {
  if (!isTRUE(end_bias) || name == "clean") return(list())
  switch(name,
    realistic = method_end_bias("circularization", nuclease = "RNase I", added_base = FALSE),
    noisy = method_end_bias("circularization", nuclease = "RNase I", added_base = TRUE, strength = 1.5),
    list())
}

# Codon dwell model of the presets (2026-12-09, Carina / problem list point 2): the per-codon x offset dwell model
# (codon_dwell_preset("human"): H1 context offsets, study and library deviations) in realistic, the multistudy sketch
# and noisy; noisy also makes every library "peaky" (power 1.6, variance ratio 2.5: the strongest setting whose
# clumping stays inside the real range 3.2-17.1; 2.0 / 3.0 gave 21). clean: none. Coverage-matched RUST at 1M P-sites:
# realistic 0.036 -> 0.066, noisy -> 0.075 (real 0.05-0.08, noisy libraries 0.10-0.13).
preset_codon_dwell <- function(name, codon_dwell = TRUE) {
  if (!isTRUE(codon_dwell) || name == "clean") return(list())
  dw <- codon_dwell_preset("human")
  # Unified dwell model path (the "AUTO" default since 2026-12-16, unless options(coverageSim.dwell_terms = FALSE) is
  # set BEFORE the preset is built): the context dwell, study and library deviations come from the dwell_terms table
  # and its spread table, so the S12 global / study layers are off; tissue groups and peaky libraries stay (peaky power
  # on the elongation part only).
  if (dwell_terms_active()) dw <- utils::modifyList(dw, list(global = "none", study_dwell = FALSE))
  if (name == "noisy") dw <- utils::modifyList(dw, list(peaky_power = 1.6, peaky_var_ratio = 2.5, peaky_default = TRUE))
  list(coverageSim.codon_dwell = dw)
}

# Unified dwell model in the clean preset: the consensus profile only (no study / library draws from the spread table),
# keeping whatever else options(coverageSim.dwell_terms) selects (organism, path, ...). Nothing when the path is off.
preset_dwell_terms_consensus <- function() {
  o <- getOption("coverageSim.dwell_terms", NULL)
  if (isFALSE(o) || is_dwell_terms(o)) return(list())
  o <- if (is.null(o) || isTRUE(o)) list() else if (is.character(o)) list(path = o) else o
  list(coverageSim.dwell_terms = utils::modifyList(o, list(spread = FALSE)))
}

# Codon layer part of a preset description. On the unified dwell model path (the seq_bias "AUTO" default since
# 2026-12-16) the codon weights are exp(eta) of the dwell model, with its start / stop states and ramps; of the
# codon_bias_preset() only the single-codon pauses, the residual field and (noisy) the zero mask act, while contrast
# (sharpening), smoothing, start_ratio / stop_ratio and the Pro-Pro / Pro-run layers are off (review carina-claude
# 20261216 point B). With options(coverageSim.dwell_terms = FALSE) the former codon layer texts.
preset_codon_text <- function(name) {
  if (dwell_terms_active()) {
    off <- "(contrast, smoothing, start / stop ratios and Pro-Pro layers off on this path)"
    switch(name,
      clean = paste("codon weights from the unified dwell model v2 consensus (seq_bias 'AUTO': amino acid + codon per",
                    "offset -10..+5, pair cells, motifs, start / stop states and ramps; no study / library draws),",
                    "single-codon pauses and residual field of codon_bias_preset('clean') at half the realistic strength",
                    off),
      realistic = paste("codon weights from the unified dwell model v2 (seq_bias 'AUTO': amino acid + codon per offset",
                        "-10..+5, pair cells, motifs, start / stop states and ramps) with study and library draws from",
                        "its spread table, single-codon pauses and residual field of codon_bias_preset('human_v2')", off),
      noisy = paste("codon weights from the unified dwell model v2 with study and library draws from its spread table",
                    "(as realistic), single-codon pauses at pause_sd 1.0", off),
      clean_legacy = paste("codon weights from the unified dwell model v2 consensus (seq_bias 'AUTO'), no pauses or",
                           "residual field"))
  } else switch(name,
    clean = paste("codon layer human_v2 turned down (pauses, contrast and residual field at half strength)"),
    clean_legacy = "mild codon dwell without pauses or residual field",
    realistic = "codon_bias_preset('human_v2')",
    noisy = NULL)
}

# End of a preset description: the optional end-bias and codon dwell parts, comma-separated, then a full stop.
preset_description_extras <- function(name, end_bias, codon_dwell) {
  parts <- c(
    if (isTRUE(end_bias)) switch(name,
      realistic = "read-end biases of circularization libraries digested with RNase I",
      noisy = "read-end biases of circularization + RNase I at 1.5x strength with the non-templated 5' T"),
    if (isTRUE(codon_dwell)) {
      # dwell path: the S12 layers are off, codon_dwell adds only tissue groups / peaky libraries (colData marks)
      if (dwell_terms_active()) switch(name,
        noisy = "every library peaky (power 1.6 on the elongation part of the dwell weights, not on start / stop states; variance ratio 2.5)")
      else switch(name,
        realistic = "codon dwell model codon_dwell_preset('human') (per codon and ribosome position, study and library deviations)",
        noisy = "codon dwell model codon_dwell_preset('human') with every library peaky (power 1.6, variance ratio 2.5)")
    })
  paste0(if (length(parts)) paste0(", ", paste(parts, collapse = ", ")), ".")
}

# Merge end-bias fields into the fragment geometry of a realistic_rfp_settings() list.
with_end_bias <- function(settings, end_bias_fields) {
  if (length(end_bias_fields)) {
    settings$fragment_geometry <- utils::modifyList(settings$fragment_geometry, end_bias_fields)
  }
  settings
}

#' Simulation difficulty presets: clean, realistic and noisy
#'
#' One parameter set per difficulty level over every simulator layer (genome, gene counts, region shares, codon
#' structure, fragment geometry and frame, technical artefacts). "realistic" is the calibrated human setting
#' (\code{codon_bias_preset("human_v2")}, \code{realistic_rfp_settings()}, \code{utr3_preset("human")}, B1 region
#' shares). Codon weights: since 2026-12-16 the unified dwell model v2 (\code{seq_bias = "AUTO"},
#' \code{\link{load_dwell_terms}}; consensus in "clean", study / library draws from its spread table in "realistic" and
#' "noisy"), whose state rows set the start / stop peaks; of the \code{codon_bias_preset()} only the pauses, the
#' residual field and the zero mask then act (contrast, smoothing, \code{start_ratio} / \code{stop_ratio} and the
#' Pro-Pro layers are off on that path). "clean" is easier than real data: high periodicity (one P-site offset per read length, as in the
#' ultraperiodic human libraries with ~90\% frame 0), little codon-level noise, low gene dispersion, few UTR reads,
#' no spikes, no multimapping. "noisy" is harder than real data: low periodicity (the read geometry of the geometry
#' bank, one real study per simulated study and one of its libraries per simulated library, as in "realistic", widened by +-1 nt offset jitter and an
#' extra 20-24 nt short-read tail, no frame bias; \code{noisy_geometry = "legacy_SRR12651187"} restores the
#' former flat spread of the single-library SRR12651187 table), strong codon-level noise (doubled residual field, footprint GC bias, zero mask), high gene
#' dispersion, UTR background (contamination-like reads outside the CDS), spikes, multimapping and PCR duplicates,
#' and gene architectures with more uORFs. Where each preset falls relative to real human libraries:
#' \code{docs/PRESETS.md}.
#'
#' @param name (the old name "realistic_v3" still works but is deprecated and warns) "clean", "realistic", "noisy" or "realistic_heterogeneous_multistudy" (a sketch, not the default: "realistic" plus the
#'  opt-in hierarchical study / library profile and gene-level frame variation layers; see
#'  \code{\link{study_profile_options}} and \code{docs/PRESETS.md}).
#' @param noisy_geometry read geometry of the "noisy" preset (ignored by the other presets): "bank" (default; one
#'  geometry bank study per simulated study and one of its libraries per simulated library, widened with \code{noisy_geometry_widen()}: 20\% of every offset's
#'  reads moved to each neighbouring offset (+-1 nt) and 8\% extra 20-24 nt reads at the library's most likely
#'  offset) or "legacy_SRR12651187" (the geometry "noisy" used before 2026-12-02: the single-library SRR12651187
#'  table with offsets +-1 nt, off-peak offsets lifted to 0.6 x the best and 12\% 20-24 nt reads at offsets 8-12;
#'  its length shares include rRNA fragments, hence a bimodal 26 / 31 nt profile).
#' @param clean_model the "clean" preset (ignored by the others): "ultraperiodic" (default since 2026-12-03; read
#'  geometry of the human ultraperiodic track, \code{ultraperiodic_rfp_geometry()}, with a frame-keeping narrow RNase
#'  kernel; codon layer \code{codon_bias_preset("clean")} = human_v2 at half strength (on the dwell model path: its
#'  pauses and residual field at half strength on the dwell model consensus); weak 3'UTR layer, plateau_prob
#'  half of human) or "legacy" (the former clean: bank median collapsed to one offset per length, narrow kernel,
#'  \code{codon_bias_preset("clean_legacy")}, 3'UTR layer off), for reproducing earlier runs.
#' @param frame_spread logical, opt-in (default FALSE) for "realistic" and "realistic_heterogeneous_multistudy"
#'  (ignored by "clean" and "noisy"): \code{realistic_rfp_settings(frame_spread = TRUE)}, every simulated library
#'  gets the frame-0 share of its real library from the wide geometry bank (frame 0 >= 0.4), so simulated studies
#'  vary like real ones (real p10-p90 0.46-0.80) instead of 0.56-0.62.
#' @param end_bias logical (default TRUE): read-end sequence biases (\code{method_end_bias()}) in
#'  "realistic", "realistic_heterogeneous_multistudy" (circularization + RNase I) and "noisy" (the same at 1.5x
#'  strength with the non-templated 5' base); "clean" has none. FALSE: no read-end biases.
#' @param codon_dwell logical (default TRUE since 2026-12-09): the codon dwell model
#'  (\code{codon_dwell_preset("human")}, \code{\link{codon_dwell_options}}) in "realistic",
#'  "realistic_heterogeneous_multistudy" and "noisy"; noisy also marks every library peaky (power 1.6, variance ratio
#'  2.5). "clean" has none. FALSE reproduces the presets before 2026-12-09. With the unified dwell model (the
#'  \code{seq_bias = "AUTO"} default since 2026-12-16, \code{\link{load_dwell_terms}}) the S12 global / study layers
#'  are off (the model and its spread table carry the context dwell and the study / library deviations); tissue
#'  groups and peaky libraries stay. "clean" then uses the consensus profile without study / library draws.
#' @param protocol_mix logical (default TRUE), "realistic_heterogeneous_multistudy" only (with
#'  \code{end_bias = TRUE}): each study (\code{colData(count_table)$study}) draws its library method and nuclease from
#'  the mix behind the shipped end-bias tables (\code{\link{protocol_mix_observed}()}: circularization 0.50, dual
#'  ligation 0.28, template switching 0.11, RiboLace 0.11; RNase I 0.79) and gets their read-end tables
#'  (\code{fragment_geometry$protocol_mix}). FALSE: circularization + RNase I for every study.
#' @param uorf_counts "preset" (default): each preset's own uORF counts per gene (clean: cap 1; realistic: human
#'  distribution, cap 5; noisy: flatter, human^0.7). "realistic": every preset uses the realistic genome, so presets
#'  differ only in measurement noise and artefacts, not in uORF biology (for benchmarks comparing presets).
#' @return a list of class "simulation_preset": \code{name}, \code{description}, \code{options} (session options to
#'  set: \code{coverageSim.codon_bias}, \code{coverageSim.utr3}), \code{genome} (extra \code{simGenome()} arguments),
#'  \code{count_tables} (\code{simCountTables()}), \code{regions} (\code{simCountTablesRegions()}) and
#'  \code{coverage} (\code{simNGScoverage()}). Use \code{\link{run_simulation_preset}} or the parts by hand:
#'  \preformatted{p <- simulation_preset("noisy")
#' withr::with_options(p$options, {
#'   g <- do.call(simGenome, c(list(n = 500, out_dir = dir), p$genome))
#'   ct <- do.call(simCountTables, c(list(n = ORFik::loadRegion(g["txdb"], "cds")), p$count_tables))
#'   rc <- do.call(simCountTablesRegions, c(list(count_table = ct), p$regions))
#'   do.call(simNGScoverage, c(list(simGenome = g, count_table = rc), p$coverage))
#' })}
#' @export
#' @examples
#' p <- simulation_preset("clean")
#' p$description
#' names(p$coverage)
simulation_preset <- function(name = c("realistic", "clean", "noisy", "realistic_heterogeneous_multistudy"),
                              noisy_geometry = c("bank", "legacy_SRR12651187"), frame_spread = FALSE,
                              clean_model = c("ultraperiodic", "legacy"), end_bias = TRUE,
                              codon_dwell = TRUE, uorf_counts = c("preset", "realistic"), protocol_mix = TRUE) {
  if (length(name) == 1L && identical(name, "realistic_v3")) {
    .Deprecated(msg = paste("simulation_preset('realistic_v3') is deprecated; use",
                            "simulation_preset('realistic_heterogeneous_multistudy')."))
    name <- "realistic_heterogeneous_multistudy"
  }
  name <- match.arg(name)
  noisy_geometry <- match.arg(noisy_geometry)
  clean_model <- match.arg(clean_model)
  uorf_counts <- match.arg(uorf_counts)
  if (!is.logical(frame_spread) || length(frame_spread) != 1L || is.na(frame_spread)) {
    stop("frame_spread must be TRUE or FALSE")
  }
  if (!is.logical(end_bias) || length(end_bias) != 1L || is.na(end_bias)) stop("end_bias must be TRUE or FALSE")
  if (!is.logical(codon_dwell) || length(codon_dwell) != 1L || is.na(codon_dwell)) {
    stop("codon_dwell must be TRUE or FALSE")
  }
  if (!is.logical(protocol_mix) || length(protocol_mix) != 1L || is.na(protocol_mix)) {
    stop("protocol_mix must be TRUE or FALSE")
  }
  if (name == "realistic_heterogeneous_multistudy") {
    # (the multistudy sketch uses the realistic genome either way, so uorf_counts changes nothing here)
    return(realistic_heterogeneous_multistudy_preset(frame_spread, end_bias = end_bias, codon_dwell = codon_dwell,
                                                     protocol_mix = protocol_mix))
  }
  real <- realistic_rfp_settings()
  # opt-in frame spread: realistic only (clean and noisy keep the original bank and their own RNase kernels)
  if (isTRUE(frame_spread) && name == "realistic") real <- realistic_rfp_settings(frame_spread = TRUE)
  geo <- real$fragment_geometry
  # clean: ultraperiodic track geometry (legacy: one offset per length of the bank median); noisy: bank geometry per
  # study, widened (or the legacy spread)
  v2 <- codon_bias_preset("human_v2")
  b1 <- list(leader = list(RFP = 0.025, RNA = 0.3, CAGE = 1, PAS = 0),
             cds = list(RFP = 0.938, RNA = 0.4, CAGE = 0, PAS = 0),
             trailer = list(RFP = 0.017, RNA = 0.3, CAGE = 0, PAS = 1),
             uorf = list(RFP = 0.02, RNA = 0, CAGE = 0, PAS = 0))
  # the learned geometry with another offset distribution and no frame bias
  with_geometry <- function(g, distribution) {
    g$distribution <- distribution
    g$geometry_bank <- NULL
    g$frame_bias <- list(source = "none")
    g
  }
  regions_with <- function(leader, cds, trailer, uorf) {
    r <- b1
    r$leader$RFP <- leader; r$cds$RFP <- cds; r$trailer$RFP <- trailer; r$uorf$RFP <- uorf
    r
  }
  p <- switch(name,
    clean = if (clean_model == "ultraperiodic") list(
      description = paste("Easier than real data: read geometry of the human ultraperiodic track (frame 0 0.91, mostly",
                          "28-29 nt) with a frame-keeping narrow RNase kernel,", paste0(preset_codon_text("clean"), ","),
                          "weak 3'UTR layer, low gene dispersion, 98% CDS reads, no spikes, no multimapping."),
      options = c(list(coverageSim.codon_bias = codon_bias_preset("clean"),
                       coverageSim.utr3 = utils::modifyList(utr3_preset("human"),
                                                            list(plateau_prob = utr3_preset("human")$plateau_prob / 2))),
                  preset_dwell_terms_consensus()),
      genome = list(length_model = "human", max_uorfs = 1, uorf_count_probs = human_uorf_count_probs(), on_infeasible = "warning"),
      count_tables = list(dispMeanRel = function(x) 1 / x + 0.001),
      regions = list(region_proportion = regions_with(0.006, 0.98, 0.006, 0.008)),
      coverage = list(dmn_alpha_scale = 30,
                      # the clean kernel without its +-1 / +-2 nt weights: the ultraperiodic geometry already carries
                      # the track's measured frame leakage (as frame_spread does for realistic)
                      rnase_bias = list(RFP = c(0.05, 0, 0, 10, 0, 0, 0.05), RNA = 1, CAGE = 1, PAS = 1),
                      fragment_geometry = with_geometry(geo, ultraperiodic_rfp_geometry()$distribution),
                      technical_artifacts = list(multimapping_rate = 0.05, secondary_alignments = 1L, duplication_rate = 0.02, duplicate_copies = 1L))) else list(
      description = paste("Easier than real data (legacy clean, before 2026-12-03): one P-site offset per read length (bank",
                          "median lengths) and a narrow RNase kernel (frame 0 ~0.9 like the ultraperiodic human libraries),",
                          paste0(preset_codon_text("clean_legacy"), ","),
                          "low gene dispersion, 98% CDS reads, no spikes, no multimapping."),
      options = c(list(coverageSim.codon_bias = codon_bias_preset("clean_legacy"),
                       coverageSim.utr3 = list()),
                  preset_dwell_terms_consensus()),
      genome = list(length_model = "human", max_uorfs = 1, uorf_count_probs = human_uorf_count_probs(), on_infeasible = "warning"),
      count_tables = list(dispMeanRel = function(x) 1 / x + 0.001),
      regions = list(region_proportion = regions_with(0.006, 0.98, 0.006, 0.008)),
      coverage = list(dmn_alpha_scale = 30,
                      # RNase kernel with little smear (default c(0.5, 2, 1, 10, 2, 1, 0.5) puts 41% off the site)
                      rnase_bias = list(RFP = c(0.05, 0.4, 0.05, 10, 0.4, 0.05, 0.05), RNA = 1, CAGE = 1, PAS = 1),
                      fragment_geometry = with_geometry(geo, single_offset_geometry(geo$distribution)),
                      technical_artifacts = list(multimapping_rate = 0.05, secondary_alignments = 1L, duplication_rate = 0.02, duplicate_copies = 1L))),
    realistic = list(
      description = paste(paste0("Calibrated human setting: ", preset_codon_text("realistic"), ", realistic_rfp_settings()"),
                          if (isTRUE(frame_spread)) {
                            paste("(frame_spread: read geometry and frame-0 share of one of 881 real human libraries per",
                                  "simulated library, from the wide geometry bank; frame-keeping RNase kernel),")
                          } else {
                            paste("(read geometry from the geometry bank of 493 real human libraries: one real study per simulated",
                                  "study, one of its libraries per simulated library; frame bias of SRR12651187),")
                          },
                          paste0("utr3_preset('human'), B1 region shares (median of 757 human libraries), 15% multimapped reads",
                                 preset_description_extras("realistic", end_bias, codon_dwell))),
      options = c(list(coverageSim.codon_bias = v2, coverageSim.utr3 = utr3_preset("human")),
                  preset_codon_dwell("realistic", codon_dwell)),
      genome = list(length_model = "human", max_uorfs = 5, uorf_count_probs = human_uorf_count_probs(), on_infeasible = "warning"),
      count_tables = list(dispMeanRel = function(x) 4 / x + 0.01),
      regions = list(region_proportion = b1),
      coverage = c(with_end_bias(real, preset_end_bias("realistic", end_bias)),
                   list(technical_artifacts = list(multimapping_rate = 0.12, secondary_alignments = 1L,
                                                                duplication_rate = 0.10, duplicate_copies = 1L,
                                                                contaminant_sources = 2L, paralog_sources = 1L,
                                                                contaminant_fraction = 0.03)))),
    noisy = list(
      description = paste(if (noisy_geometry == "bank") {
                            paste("Harder than real data: read geometry of one real study per simulated study, one of its libraries",
                                  "per simulated library (geometry bank) with +-1 nt offset jitter, an extra 20-24 nt short-read tail and a wide RNase kernel",
                                  "(low periodicity),")
                          } else {
                            paste("Harder than real data: flat P-site offset spread of the legacy SRR12651187 geometry,",
                                  "a wide RNase kernel and a 20-24 nt short-read tail (low periodicity),")
                          },
                          paste0(c(preset_codon_text("noisy"), "doubled residual field with footprint GC bias and a 30% zero mask,"),
                                 collapse = ", "),
                          "high gene dispersion, 25% of reads outside the CDS (contamination-like background),",
                          "spikes in a third of the libraries, 35% multimapped reads, 20% PCR duplicates,",
                          paste0("uORF counts per leader from a flatter human distribution (up to 5)", preset_description_extras("noisy", end_bias, codon_dwell))),
      options = c(list(coverageSim.codon_bias = codon_bias_preset("noisy"),
                       coverageSim.utr3 = utils::modifyList(utr3_preset("human"), list(plateau_prob = 0.12))),
                  preset_codon_dwell("noisy", codon_dwell)),
      genome = list(length_model = "human", max_uorfs = 5, uorf_count_probs = human_uorf_count_probs()^0.7, on_infeasible = "warning"),
      count_tables = list(dispMeanRel = function(x) 8 / x + 0.4),
      regions = list(region_proportion = regions_with(0.09, 0.75, 0.13, 0.03)),
      coverage = list(dmn_alpha_scale = 1.5,
                      # wider RNase smear than the default kernel
                      rnase_bias = list(RFP = c(1, 3, 2, 10, 3, 2, 1), RNA = 1, CAGE = 1, PAS = 1),
                      fragment_geometry = utils::modifyList(noisy_fragment_geometry(geo, noisy_geometry),
                                                            preset_end_bias("noisy", end_bias)),
                      technical_artifacts = list(multimapping_rate = 0.35, secondary_alignments = 2L,
                                                 duplication_rate = 0.2, duplicate_copies = 1L,
                                                 contaminant_sources = 3L, paralog_sources = 2L,
                                                 contaminant_fraction = 0.06,
                                                 spike_sites = 4L, spike_library_fraction = 0.34,
                                                 spike_multiplicity = c(300, 3000)))))
  # uorf_counts = "realistic" (2026-12-09): the uORF count per gene is biology, not a difficulty level; clean (cap 1)
  # and noisy (human^0.7) change it, so a caller that differs between presets cannot be traced to noise alone. With
  # "realistic" every preset simulates the realistic genome (human uORF counts, cap 5).
  if (uorf_counts == "realistic") {
    p$genome <- list(length_model = "human", max_uorfs = 5, uorf_count_probs = human_uorf_count_probs(),
                     on_infeasible = "warning")
  }
  structure(c(list(name = name), p), class = "simulation_preset")
}

#' @export
print.simulation_preset <- function(x, ...) {
  cat("coverageSim simulation preset '", x$name, "'\n", strwrap(x$description, prefix = "  "), sep = "\n")
  cat("  layers: options (", toString(names(x$options)), "), genome, count_tables, regions, coverage (",
      toString(names(x$coverage)), ")\n", sep = "")
  invisible(x)
}

#' Run a whole RFP simulation with a difficulty preset
#'
#' Builds a genome, gene and region count tables and the reads with one \code{\link{simulation_preset}}. The
#' preset's options are set only for the duration of the call. RFP output is BAM when the preset has technical
#' artefacts (they need SAM/BAM), else ofst.
#' @param preset a \code{simulation_preset()} result or its name.
#' @param n number of genes.
#' @param out_dir directory for genome, reads and experiment (created).
#' @param conditions,replicates libraries: \code{length(conditions) * replicates} RFP libraries.
#' @param interceptMean log mean count per gene (\code{simCountTables()}).
#' @param seed RNG seed.
#' @param ... further \code{simNGScoverage()} arguments (override the preset).
#' @return the ORFik experiment of the simulated libraries (invisibly), with the genome in attribute "genome".
#' @export
run_simulation_preset <- function(preset = "realistic", n = 500, out_dir = tempfile("preset-"),
                                  conditions = "WT", replicates = 2, interceptMean = 6, seed = 1, ...) {
  if (is.character(preset)) preset <- simulation_preset(preset)
  stopifnot(inherits(preset, "simulation_preset"))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  old <- options(preset$options)
  on.exit(options(old), add = TRUE)
  set.seed(seed)
  g <- do.call(simGenome, c(list(n = n, out_dir = file.path(out_dir, "genome"), debug_on = FALSE), preset$genome))
  cds <- ORFik::loadRegion(g["txdb"], "cds")
  ct <- do.call(simCountTables, c(list(n = cds, libtypes = "RFP", conditions = conditions, replicates = replicates,
                                       interceptMean = interceptMean, plot_PCA = FALSE, print_statistics = FALSE),
                                  preset$count_tables))
  # uORF reads only for genes that have a uORF in this genome, at the preset's library-wide uORF share
  # (carina-claude 2026-12-10, agreed with Håkon); before, genes without a uORF lost their uORF reads in step 4.
  reg <- preset$regions
  if (is.null(reg$genes_with_uorf) && !is.na(g["uorfs"]) && file.exists(g["uorfs"]))
    reg$genes_with_uorf <- unique(txNames(readRDS(g["uorfs"])))
  else if (is.null(reg$genes_with_uorf)) reg$genes_with_uorf <- character(0)
  rc <- do.call(simCountTablesRegions, c(list(count_table = ct), reg))
  args <- preset$coverage
  dots <- list(...)
  # explicit technical_artifacts fields override the preset's field by field (a NULL turns all artefacts off)
  if ("technical_artifacts" %in% names(dots) && is.list(dots$technical_artifacts) && is.list(args$technical_artifacts))
    dots$technical_artifacts <- utils::modifyList(args$technical_artifacts, dots$technical_artifacts)
  args[names(dots)] <- dots
  if (has_active_technical_artifacts(normalize_technical_artifacts(args$technical_artifacts)))
    args$libFormats <- list(RFP = "bam")
  reads <- file.path(out_dir, "reads"); exps <- file.path(out_dir, "experiment")
  dir.create(reads, showWarnings = FALSE); dir.create(exps, showWarnings = FALSE)
  e <- do.call(simNGScoverage, c(list(simGenome = g, count_table = rc, out_dir = reads,
                                      exp_name = paste0("preset_", preset$name), exp_save_dir = exps,
                                      validate = FALSE), args))
  attr(e, "genome") <- g
  invisible(e)
}

# Sketch of a next realistic preset (2026-11-30, NOT the default; Håkon has not decided on a default change):
# "realistic" plus two opt-in layers of hierarchical_profile.R (study profile, frame variation; no mappability) with the values of
# claude-megafst dmn_vs_poisson_20261130/REFLECTION.md (study alpha 1.3 per codon, correlation length ~5 codons,
# library alpha 5-8 per codon) and the gene-level frame sd of backclaude t64 / t69 (0.06-0.15). Validation at small
# scale: open_workspace/claude-megafst/hierprofile_20261130/VALIDATION.md.
realistic_heterogeneous_multistudy_preset <- function(frame_spread = FALSE, end_bias = TRUE, codon_dwell = TRUE,
                                                      protocol_mix = TRUE) {
  p <- unclass(simulation_preset("realistic", frame_spread = frame_spread, end_bias = end_bias,
                                 codon_dwell = codon_dwell))
  p$name <- NULL
  # Read-end protocol per study (2026-12-10, Håkon w144 item 1): each study draws its library method and nuclease from
  # the mix behind the shipped end-bias tables (protocol_mix_observed()) instead of circularization + RNase I for all.
  mixed <- isTRUE(end_bias) && isTRUE(protocol_mix)
  if (mixed) {
    fg <- p$coverage$fragment_geometry
    fg[c("five_prime_bias", "three_prime_bias", "five_prime_flank_bias", "three_prime_flank_bias")] <- NULL
    fg$protocol_mix <- protocol_mix_observed()
    p$coverage$fragment_geometry <- fg
  }
  p$description <- paste("Sketch, not the default: 'realistic' plus a hierarchical consensus -> study -> library",
                         "codon profile (gamma, study alpha 1.3 per codon, correlation length 5 codons; library",
                         paste0("alpha 8 per codon) and gene-level frame-share variation (sd 0.15; 0.08 with frame_spread)",
                                if (mixed) paste0(", read-end biases of one library method and nuclease per study drawn",
                                                  " from the mix behind the end-bias tables (protocol_mix_observed())"),
                                ". No mappability mask"),
                         "(a random simulated genome is ~fully unique at 28 nt; add mappability_options('track', ...)",
                         "for a real-genome track).")
  # gene-level frame variation: sd 0.15; with frame_spread 0.08 (the low end of the real range, ~0.09 measured): the
  # bank geometry already carries each library's pooled frame leakage, so a larger shift share double counts it and
  # pulls frame 0 down (sd 0.15: slope 0.76 against the bank library instead of 0.97)
  p$options <- c(p$options, list(
    coverageSim.study_profile = study_profile_options("gamma", alpha = 1.3, corr_length = 5, library_alpha = 8,
                                                      library_family = "gamma", library_corr_length = 0),
    coverageSim.frame_variation = frame_variation_options(sd = if (isTRUE(frame_spread)) 0.08 else 0.15)))
  structure(c(list(name = "realistic_heterogeneous_multistudy"), p), class = "simulation_preset")
}
