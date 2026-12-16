# IDEA:
# Sample regions by beta distribution, with given shape parameters.
# Sample then positional coverage by either codon, or location bias. Urn sampling.
# Maybe then also sample noise from beta again

#' Simulate NGS coverage on from count tables on a genome.
#'
#' Simulated read coordinates from count tables given a genome.
#' For each read type bias the way reads are distributed by their properties.
#' Like sampling type, variance, skew, region bias, sequence bias etc.
#' @param simGenome named character vector, the genome to simulate data on.
#' @param count_table a summarized experiment of gene counts with rownames being transcript names.
#' Must contain at least 2 out of 5 named assays: gene, leaders, cds, trailer, uorf
#' @param out_dir directory to save simulated read files, name of individual files decided by naming columns
#' @param exp_name name of ORFik experiment to be created for these read files and annotation
#' @param exp_save_dir path, default ORFik::config()["exp"]. Set to tempdir()
#' or other location to not clutter your real experiments.
#' @param transcripts character vector, default \code{names(count_table)}, default uses all transcripts,
#' alternativly a subset of genes to assign reads to.
#' @param ideal_coverage list, default: list(leader =  list(CAGE = quote(c(1, rep.int(0, x -1)))),
#' cds =          list(RFP = quote(rep.int(c(1, 0, 0), length.out = x))),
#' trailer =      list(PAS = quote(c(rep.int(0, x -1), 1))),
#' uorf =         list(RFP = quote(rep.int(c(1, 0, 0), length.out = x))))
#' @param rnase_bias Named list with **one numeric kernel per library type** (not
#' per region), default \code{list(RFP = c(0.5, 2, 1, 10, 2, 1, 0.5), RNA = 1,
#' CAGE = 1, PAS = 1)}. The kernel models RNase digestion smearing reads across
#' the footprint boundary: it is convolved with a region's nucleotide-level
#' Dirichlet alpha vector, so it only affects regions sampled with
#' \code{sampling = "DMN"}. Use \code{1} or \code{NULL} to disable smearing for
#' a library type (not \code{0}, which would make every smoothed weight zero).
#' Each kernel must be numeric, of **odd** length (it is applied center-aligned,
#' and the row layout is extended by \code{floor(length/2)} per side), finite,
#' non-negative, and have at least one positive weight; it need not be
#' symmetric -- the default deliberately is not, which is what produces the
#' roughly 5:1:2 ratio between the three reading frames. Quoted expressions are
#' not
#' evaluated for this argument (unlike \code{ideal_coverage} and
#' \code{auto_correlation}) and are rejected.
#'
#' Note that a region's row layout is extended by the **RFP** kernel's reach
#' (\code{floor(length/2)}) alone, because only RFP is modeled as having
#' RNase-footprint smearing. Consequently a *different* library type that samples
#' a DMN region with a kernel whose length differs from RFP's is currently not
#' supported and fails with a row-count mismatch.
#'
#' Unlike \code{ideal_coverage}, \code{auto_correlation}, \code{sampling} and
#' \code{simCountTablesRegions()}'s \code{region_proportion}, this argument is
#' *not* nested by region. A region-nested list is rejected, because it would
#' otherwise silently disable the RNase kernel entirely.
#' @param auto_correlation per region and library type, default
#'    \code{list(cds = list(RFP = shapes(9)), uorf = list(RFP = shapes(9)))}: the codon-level smoothing of
#'    \code{\link{shapes}()} for RFP CDS and uORF reads, none elsewhere. Alternatives: another \code{shapes(i)}
#'    expression, e.g. a cosine kernel \code{quote(abs(cos(seq(0, pi*(x/30), pi/30))) + 0.1)}, or 1 (none).
#' A numeric odd-length kernel can also be supplied, including the learned
#' kernel returned by code{learn_end_bias()$auto_correlation}.
#' @param read_lengths_per a list, default: list(RFP = 25:36, RNA = 100, CAGE = 1, PAS = 1).
#' RFP lengths are weighted by the pooled length distribution of 702 human RFP
#' runs (mode 30-31 nt; \code{measured_rfp_length_weights()}).
#' @param sampling a list, default: list(leader = list(RFP = "MN", RNA = "MN"),
#' cds =    list(RFP = "DMN"),
#' trailer =list(RFP = "MN"),
#' uorf =   list(RFP = "DMN"))
#' @param dmn_alpha_scale NULL or a positive numeric scalar. NULL (default) uses
#' a unique dmn_alpha_scale stored in seq_bias, as produced by learn_end_bias(),
#' and otherwise falls back to 1. The value multiplies the final Step-4
#' Dirichlet alpha vector immediately before sampling. Values below 1 increase
#' position-to-position variation, producing more isolated peaks and zeros;
#' values above 1 make coverage smoother. Relative expected coverage and the
#' total read count per transcript region remain unchanged. This parameter
#' affects only regions using \code{sampling = "DMN"}.
#' @param libClasses = list(RFP = "GRanges", RNA = "GAlignment", CAGE = "GRanges", PAS = "GRanges")
#' @param libFormats The output formats, a named list of characters:
#'  list(RFP = "ofst", RNA = "ofst", CAGE = "ofst", PAS = "ofst"). Alternatives:
#'  "sam" and "bam".
#' @param true_uorf_ranges = "AUTO". Load from uorf string in 'simGenome'.
#' @param seq_bias the sequence bias used for simulation, default \code{"AUTO"}:
#' since 2026-12-16 the unified dwell model v2 (\code{\link{load_dwell_terms}}): the shipped human consensus
#' snapshot with its spread table (study / library draws), or what \code{options(coverageSim.dwell_terms = ...)}
#' selects (e.g. \code{list(organism = "mus_musculus")} for the mouse v2 snapshot, \code{list(spread = FALSE)} for
#' the consensus profile only). The weight of a codon position is exp(eta) of the decoding-site ribosome (P site, or
#' A site for \code{site_reference = "a_site"}): amino acid + codon per offset -10..+5, pair cells, motifs, start /
#' stop states and ramps. \code{"dwell_terms"} or a \code{load_dwell_terms()} object select this path explicitly.
#' With \code{options(coverageSim.dwell_terms = FALSE)}, \code{"AUTO"} is the retired single-site table (for
#' reproducing runs before 2026-12-16):
#' \code{load_seq_bias(type = "aa_codon", shift = fragment_geometry$site_reference)}:
#' a codon-level table,
#' amino-acid effect x codon-within-amino-acid deviation, from the motif-wise medians of the
#' amino-acid and codon alpha estimates measured from the ten
#' bundled human Ribo-seq libraries R1--R10, shifted to match whichever ribosome
#' site \code{fragment_geometry$site_reference} uses to place simulated-RPF
#' fragments around each nucleotide's signal position. Only resolved this way
#' for \code{fragment_mode = "simulated_rpf"} (including the deprecated
#' \code{"physical"} alias), the only mode where \code{site_reference} has any
#' effect; for \code{"legacy_point"}, \code{"AUTO"} always resolves to the
#' P-site table regardless of \code{fragment_geometry}. Pass a table (or
#' \code{NULL}, to disable codon bias) explicitly to opt out of this
#' matching. Otherwise it is:
#' a data.table with correctly named columns:
#'  "seq", "alpha"\cr
#'  the column seq (Amino acid, 1 letter per)
#'  or by codons (3 letter per), and a mean column and dispersion, with relative usage.
#'  In addition iMethionin
#'  (start codon) can be differentiated by setting seq = "#" and stop codon
#'  as seq = "*". Gives ability to scale these two important regions seperatly
#'  from other codons.
#'  If a \code{variable} column is present, it must identify exactly one profile.
#'  Tables returned by \code{load_seq_bias(bias = "all")} must be subset first.
#' @param uorf_prop_within_gene = "uniform". How should counts for uORF be
#' distributed. Alternatives: 'length' (length biased), or user specified
#' list of numeric values for all ORFs. A gene can have uORF reads in the count
#' table but no uORF in the genome (e.g. its leader was too short to hold one); those
#' reads are left out, reported in a message and listed in
#' `<sample>_dropped_reads.tsv` with region "uorf" and reason "no uORF in the
#' genome".
#' @param validate logical, TRUE, check that experiment was correctly made.
#' Set to false if you know it won't and you will fix it later. This happens
#' if you want to put a new sample with different parameters,
#' in a folder with other libraries you made
#' earlier, so then only validate when you create the ORFik experiment after the
#' last sample is made.
#' @param fragment_mode RFP representation. `"simulated_rpf"` (default) creates
#' complete simulated transcript-derived RPFs; `"legacy_point"` preserves the
#' historical behavior where the simulated signal position is the read start.
#' The former name `"physical"` remains as a deprecated compatibility alias.
#' @param fragment_geometry Named list controlling simulated RPFs. Supports
#' `source` (`"default"`, `"user"`, or `"learned"`), `site_reference`
#' (`"p_site"` or `"a_site"`; also selects the default \code{seq_bias} table's
#' site convention, see \code{seq_bias} above), a joint `distribution` with fragment_length,
#' site_offset, and probability columns, an optional `geometry_bank`
#' (`list(table, unit = "study" or "library", seed)`, a table of per-library
#' distributions with study and run columns, e.g. \code{rfp_geometry_bank()$bank}:
#' each library then uses the distribution of one bank library, chosen from its
#' name and \code{colData(count_table)$study}, recorded in
#' `<sample>_geometry_source.tsv`), an optional `protocol_mix`
#' (`list(chemistry, nuclease, added_base = FALSE, strength = 1, seed = 1)`, named weights as from
#' \code{\link{protocol_mix_observed}()}: each study, \code{colData(count_table)$study}, draws one library
#' method and one nuclease and gets their \code{\link{method_end_bias}()} read-end tables in place of
#' the fixed end-bias fields; recorded in the same file), and `boundary_action`. The default
#' `"renormalize"` keeps, near a transcript end, only the fragment lengths and
#' offsets that fit inside the transcript. A position where none of the
#' configured lengths and offsets fits (a ribosome too close to the end for the
#' footprints the distribution allows) gets no reads: they
#' go to the other positions of the same region of the same transcript, and if
#' no position of that region with reads has room, they are left out. Reads left out are
#' reported in a message and in `<sample>_dropped_reads.tsv` next to the
#' library file, with reason "no position with reads and room for a whole
#' fragment". `"error"` stops at the first such position.
#' End-bias sources may also be `"user"` or `"learned"` with a table of
#' `kmer`, `weight`, and optionally `fragment_length`; use
#' \code{make_synthetic_end_bias()} to create a simple explicit profile.
#' Each end accepts `strength` (default 1): 0 disables it, 0.5 weakens it,
#' and values above 1 strengthen it using weight^strength.
#' `five_prime_flank_bias` and `three_prime_flank_bias` (opt-in, same table
#' format) weight the nuclease cut site: the k bases just outside the fragment
#' (upstream of the 5' end, downstream of the 3' end, read 5' to 3' along the
#' transcript), multiplied with the terminal (chemistry) weights above; ends whose
#' flank runs past the transcript are neutral. \code{learn_end_bias(flank = TRUE)}
#' learns them and \code{method_end_bias()} gives defaults per method and
#' nuclease. The terminal and cut-site terms are separate factors (one k-mer
#' spanning the cut is not modelled; an end-bias `flank` field is rejected).
#' `added_base = list(base = "T", rate = 0)` (opt-in, rate 0 = off) adds a
#' non-templated base in front of the 5' end of a share `rate` of the reads after
#' they are drawn: soft clipped (1S) where it differs from the transcript base
#' upstream, aligned ("hidden": one nt longer, 5' end one nt early) where it
#' matches. At an exon start it is always clipped. The ground-truth columns keep
#' the footprint and gain a column `added_base` (none / clipped / hidden).
#' Active end biases
#' jointly weight sites and fragment geometry before the final read draw,
#' preserving each transcript/region read budget and the input site support.
#' Length-specific `codon_bias` and `frame_bias` fields use the same source and
#' strength convention; their tables contain codon/frame, fragment_length and
#' weight columns. They act during physical-fragment selection and can be
#' learned with `learn_end_bias(by_length = TRUE)`.
#' The joint draw can be made faster with
#' \code{options(coverageSim.fragment_draw = "two_stage")} (default
#' \code{"joint"}): reads are drawn first over positions, then over lengths and
#' offsets. The distribution and the per-region read budgets are the same, but
#' for a given seed the reads are not identical to the default draw. It applies
#' when no end-bias or codon-bias table is active and \code{boundary_action} is
#' not \code{"error"}; otherwise the default draw runs.
#' When to use it. Pros: much faster for deep or large simulations (fragment
#' step about 10x faster with \code{realistic_rfp_settings()}); same read
#' distribution and exact region totals. Cons: reads differ from the default
#' draw for the same seed, so results are not reproducible against runs made
#' with the default draw (e.g. earlier benchmarks); no speed-up when an end-bias
#' or codon-bias table is set (those runs silently use the default draw, the
#' end bias itself still works); frame bias is supported. Keep the default when
#' outputs must match earlier runs exactly.
#' @param ground_truth FALSE, TRUE, or a directory path. In simulated-RPF mode, TRUE
#' writes one compressed fragment truth table next to each simulated library.
#' @param technical_artifacts Optional list controlling alignment artifacts in
#' simulated RPF SAM/BAM output: duplication_rate and multimapping_rate default
#' to zero; duplicate_copies and secondary_alignments default to one. Active
#' artifacts require RFP output format sam or bam. Extra PCR copies carry flag
#' 0x400; alternate alignments share the primary QNAME and carry flag 0x100 and
#' an NH tag greater than one. Biological fragment counts remain in the regular
#' ground truth; the expanded artifact truth is written separately.
#' Oligo spikes (opt-in, off by default; E17-S11, measured in backclaude E6 and
#' E16): \code{spike_sites} (integer, default 0 = off) sites per run, each one
#' read sequence of a length from \code{spike_lengths} (default 20, 25, 32 nt,
#' outside the footprint range) at one position inside the CDS (anywhere on the
#' transcript if no CDS is sampled). Each site is carried by each library with
#' probability \code{spike_library_fraction} (default 0.25; at least one library)
#' with log-uniform copies in \code{spike_multiplicity} (default 1e3 to 1e5).
#' Sites are drawn with \code{spike_seed} (default 1) and do not change the other
#' draws. Spike reads are primary records without duplicate flag
#' (\code{is_spike = TRUE} in the artifact truth); with \code{ground_truth} each
#' library also gets a \code{_spike_truth.tsv}.
#' Contaminant and paralog sources (opt-in, off by default): \code{contaminant_sources} (rRNA1..k) and
#' \code{paralog_sources} (paralog1..k) are virtual sources, no sequence is added to the genome. Each source has
#' \code{contaminant_hot_sites} (default 3) hot positions, i.e. one read sequence; each hot site maps to
#' \code{contaminant_targets} (c(min, max) targets, default 2-6; \code{paralog_targets}, default 2) transcripts at
#' one position each, so its reads are multimappers (NH = number of targets, one primary + secondary records,
#' \code{is_contaminant = TRUE}) that make a spike at each target. \code{contaminant_fraction} (default 0.03)
#' of the biological molecules are added as contaminant molecules, split over the sources and hot sites with
#' geometrically falling weights (\code{contaminant_decay}, default 0.5); lengths from
#' \code{contaminant_lengths} (default 26:32). Sites are drawn with \code{contaminant_seed} (default 2), shared by
#' all libraries, and do not change the other draws. Truth: with \code{ground_truth} each library also gets
#' \code{_multimap_truth.tsv} (source_seq, source_pos, target_gene, target_pos, n_reads, type), whose n_reads sum
#' to the number of contaminant records. The first target's sequence is used for all records of a hot site.
#' @param debug_coverage logical, default FALSE. If TRUE, debug steps of coverage calculation,
#' for parameter errors or just to understand how it all works.
#' @param dmn_family "dirichlet" (default) or "generalized". Selects the
#' distribution family used for Step-4 DMN sampling, see \code{rgdirmnom()}.
#' At the default, sampling is byte-for-byte identical to always calling
#' \code{extraDistr::rdirmnom()} directly (no behavior change). Applies to
#' regions using \code{sampling = "DMN"}, including libraries with an active
#' \code{fragment_geometry} bias under \code{fragment_mode = "simulated_rpf"}
#' (those draw latent site probabilities via \code{draw_site_probabilities()}
#' rather than integer counts via \code{rgdirmnom()} directly, but use the
#' same family/scale/zero-inflation logic).
#' @param dmn_gdm_scale positive numeric, default 1 (the standard Dirichlet
#' distribution; same distribution as \code{dmn_family = "dirichlet"}, but
#' not the same random numbers for a given seed). Only used when
#' \code{dmn_family = "generalized"} (but always validated); see
#' \code{rgdirmnom()}. Unlike \code{dmn_alpha_scale}, values away from 1
#' reshape the expected per-position coverage rather than only its variance,
#' and the effect is large: at 2.2 the tallest position of a realistic profile
#' keeps under half of its expected share, and coverage drifts from the start
#' of each region towards its end. Keep it at 1 unless that reshape is the
#' goal; the Details section of \code{rgdirmnom()} gives the numbers.
#' @param dmn_zero_inflation numeric in [0, 1), default 0 (off). Probability
#' that an eligible Step-4 position is forced to a structural zero for a
#' given simulated library, layered on top of the usual DMN sampling; see
#' \code{rgdirmnom()}. Preserves the total read count per transcript region.
#' @param cores positive whole number, default 1. How many samples are
#' simulated at the same time, each in its own process. Every sample draws from
#' its own random numbers, derived from the seed of the run, so a given seed
#' gives the same result for any number of cores. Each process needs about as
#' much memory as a run with one core, so the peak memory grows with
#' \code{cores}. Values above the number of samples are lowered to it. On
#' Windows, which cannot start processes this way, only 1 is possible; larger
#' values fall back to 1 with a warning.
#' @return an \code{\link[ORFik]{experiment}}. Next to the libraries in
#'   \code{out_dir} it also writes \code{simulation_report.tsv}: one row per
#'   setting of every step that made this run (\code{simGenome()},
#'   \code{simCountTables()}, \code{simCountTablesRegions()} and this function),
#'   with its value, whether it was the default, and the versions of R, the
#'   computing packages and the coverageSim commit (and whether there were unsaved
#'   changes). \code{simulation_report.rds} holds the same plus the full values and
#'   the random state each step started from. A step that was not run through
#'   coverageSim (for example a genome made elsewhere) is listed as having no record.
#' @import ORFik data.table GenomicRanges
#' @export
#' @examples
#' ## Simple example
#' # 6 genes on 6 chromosomes (No active uORFs)
#' simGenome6 <- simGenome(n = 6, max_uorfs = 0)
#' # Simulate Ribo-seq only
#' gene_count_table <-simCountTables(loadRegion(simGenome6["txdb"], "cds"),
#'  libtypes = "RFP", print_statistics = FALSE)
#' region_count_table <- simCountTablesRegions(gene_count_table,
#'                  regionsToSample = c("leader", "cds", "trailer"))
#' simNGScoverage(simGenome6, region_count_table)
# Step 4 of the simulation: turn per-region read counts into actual reads.
#
# The first three steps decided how many reads each region of each gene gets.
# This one decides where inside the region they land, and writes them out as an
# alignment file. What happens per sample, in order:
#
#   1. Settle the settings. Several arguments accept "work it out for me", so
#      they are resolved to concrete values once, up front, rather than being
#      re-derived deep inside loops.
#   2. Load the annotation and line it up with the count table. Annotation
#      loaders do not promise to return transcripts in the order they were asked
#      for, so every region is re-indexed against the count table's row names;
#      getting this wrong would put one gene's reads on another gene.
#   3. Build the per-position weights from the sequence (see add_sequence_bias()
#      and sim_sequence_bias()).
#   4. Distribute each region's reads over its positions, one sample at a time
#      (or several side by side, see `cores`).
#   5. Place a fragment around each signal position, then export.
#
# Between 4 and 5 the read total is checked: distributing reads must never create
# or lose any, and a mismatch is a bug rather than a rounding artefact.
simNGScoverage <- function(simGenome,
                           count_table = simCountTablesRegions(
                             simCountTables(loadRegion(simGenome["txdb"], "cds"))),
                           out_dir = file.path(dirname(simGenome["genome"]), ""),
                           exp_name = "simulated_data",
                           exp_save_dir = ORFik::config()["exp"],
                           transcripts = names(count_table),
                           ideal_coverage = list(leader =  list(CAGE = quote(c(1, rep.int(0, x -1)))),
                                            cds =          list(RFP = quote(rep(c(1, 0, 0), length.out = x))),
                                            trailer =      list(PAS = quote(c(rep.int(0, x -1), 1))),
                                            uorf =         list(RFP = quote(rep(c(1, 0, 0), length.out = x)))),
                           rnase_bias = list(RFP = c(0.5,2,1,10,2,1,0.5), RNA = 1,
                                             CAGE = 1, PAS = 1),
                           auto_correlation = list(cds = list(RFP = shapes(9)),
                                                   uorf =list(RFP = shapes(9))),
                           read_lengths_per = list(RFP = 25:36, RNA = 100,
                                                   CAGE = 1, PAS = 1),
                           sampling = list(leader = list(RFP = "MN", RNA = "MN"),
                                           cds =    list(RFP = "DMN"),
                                           trailer =list(RFP = "MN"),
                                           uorf =   list(RFP = "DMN")),
                           dmn_alpha_scale = NULL,
                           libClasses = list(RFP = "GRanges", RNA = "GAlignment",
                                             CAGE = "GRanges", PAS = "GRanges"),
                           libFormats = list(RFP = "ofst", RNA = "ofst",
                                             CAGE = "ofst", PAS = "ofst"),
                           seq_bias = "AUTO",
                           true_uorf_ranges = "AUTO", uorf_prop_within_gene = "uniform",
                           validate = TRUE,
                           fragment_mode = c("simulated_rpf", "legacy_point", "physical"),
                           fragment_geometry = list(
                             source = "default", site_reference = "a_site",
                             distribution = NULL, boundary_action = "renormalize",
                             five_prime_bias = list(source = "none"),
                             three_prime_bias = list(source = "none"),
                             codon_bias = list(source = "none"),
                             frame_bias = list(source = "none")
                           ),
                           technical_artifacts = NULL,
                           ground_truth = FALSE,
                           debug_coverage = FALSE,
                           dmn_family = c("dirichlet", "generalized"),
                           dmn_gdm_scale = 1,
                           dmn_zero_inflation = 0,
                           cores = 1) {
  # Read before any setting is used, so recording cannot change the draws.
  rng_state <- current_rng_state()
  supplied <- names(match.call())[-1]
  fragment_mode <- match.arg(fragment_mode)
  technical_artifacts <- normalize_technical_artifacts(technical_artifacts)
  if (has_active_technical_artifacts(technical_artifacts)) {
    if (fragment_mode != "simulated_rpf") {
      stop("Active technical_artifacts require fragment_mode = 'simulated_rpf'")
    }
    artifact_format <- resolve_export_format(libFormats, "RFP")
    if (!artifact_format %in% c("sam", "bam")) {
      stop("Active technical_artifacts require RFP output format 'sam' or 'bam'")
    }
  }
  if (fragment_mode == "physical") {
    warning("fragment_mode = 'physical' is deprecated; use 'simulated_rpf'")
    fragment_mode <- "simulated_rpf"
  }
  fragment_geometry <- normalize_fragment_geometry(fragment_geometry)
  seq_bias <- resolve_seq_bias(seq_bias, fragment_mode, fragment_geometry$site_reference)
  validate_sequence_profile(seq_bias)
  dmn_alpha_scale <- resolve_dmn_alpha_scale(dmn_alpha_scale, seq_bias)
  dmn_family <- match.arg(dmn_family)
  validate_dmn_gdm_scale(dmn_gdm_scale)
  validate_dmn_zero_inflation(dmn_zero_inflation)
  validate_rnase_bias(rnase_bias)
  cores <- resolve_cores(cores)
  # Translon shares per library from simRDGflow(), unless given explicitly.
  rdg_share <- S4Vectors::metadata(count_table)$rdg_feature_share
  if (!is.null(rdg_share) && !"uorf_prop_within_gene" %in% supplied) {
    # Libraries may have been subset after simRDGflow(): keep their columns only.
    if (!is.null(colnames(rdg_share)) && all(colnames(count_table) %in% colnames(rdg_share)))
      rdg_share <- rdg_share[, colnames(count_table), drop = FALSE]
    uorf_prop_within_gene <- rdg_share
  }
  input_validation_controller()

  # 2. Load the annotation for the requested transcripts.
  txdb <- loadTxdb(simGenome["txdb"])
  if (fragment_mode == "simulated_rpf") {
    mrna_ranges <- loadRegion(txdb, "mrna", names.keep = transcripts)
    models <- transcript_models(mrna_ranges, simGenome["genome"])
  }
  loadRegions(txdb, parts = regionsToSample[!(regionsToSample %in% "uorf")],
              envir = environment(), extension = "_ranges", names.keep = transcripts)
  # Annotation loaders need not preserve the requested transcript order.
  # Keep every region's tiling aligned with the count-table row identifiers.
  count_table <- count_table[transcripts, ]
  for (region in setdiff(regionsToSample, "uorf")) {
    object <- paste0(region, "_ranges")
    ranges <- get(object, envir = environment())
    index <- match(rownames(count_table), names(ranges))
    if (anyNA(index)) stop("Missing ", region, " annotation for requested transcripts")
    assign(object, ranges[index], envir = environment())
  }
  if ("uorf" %in% regionsToSample) {
    keep <- if (length(uorf_ranges)) txNames(uorf_ranges) %in% transcripts else logical(0)
    uorf_ranges <- uorf_ranges[keep]
    if (uorf_prop_mode == "numeric") {
      uorf_prop_within_gene <- if (is.matrix(uorf_prop_within_gene)) {
        uorf_prop_within_gene[keep, , drop = FALSE]
      } else uorf_prop_within_gene[keep]
    }
    # None of the requested genes has a uORF: their uORF reads are left out
    # and reported per sample, so there is nothing to tile.
    if (!length(uorf_ranges)) regionsToSample <- setdiff(regionsToSample, "uorf")
  }
  # Chromosome of every transcript, in count-table order. Taken from the whole
  # transcript, not the CDS, so region sets without a CDS (e.g. leader only) work.
  tx_ranges_all <- loadRegion(txdb, "mrna", names.keep = transcripts)
  tx_seqnames <- seqnamesPerGroup(
    tx_ranges_all[match(rownames(count_table), names(tx_ranges_all))], keep.names = FALSE)
  if ("cds" %in% regionsToSample) {
    if (any((widthPerGroup(cds_ranges, FALSE) %% 3) != 0)) {
      warning("Detected CDS ranges that ends on incomplete codon (is not %% 3 == 0 in length")
    }
  }
  # Oligo spike sites (technical_artifacts$spike_sites > 0, E17-S11): drawn
  # once for the run with their own seed, shared by the libraries that carry them.
  spike_table <- NULL
  if (fragment_mode == "simulated_rpf" && technical_artifacts$spike_sites > 0L) {
    cds_xy <- if ("cds" %in% regionsToSample) {
      cds_transcript_coordinates(cds_ranges, models)
    } else list(start = NULL, length = NULL)
    spike_table <- draw_spike_sites(models, ncol(count_table), technical_artifacts,
                                    cds_xy$start, cds_xy$length)
  }
  contaminant_table <- if (fragment_mode == "simulated_rpf") draw_contaminant_sites(models, technical_artifacts)
  # Opt-in library codon dwell (codon_dwell_options(), S12): one profile per library, drawn before any sampling.
  codon_dwell <- codon_dwell_run_setup(colData(count_table), colnames(count_table))
  # Offsets are relative to the A site; the decoding site of the codon table is the A site for simulated RPFs with
  # site_reference "a_site" (resolve_seq_bias() picks the same table), else the P site (A = P + 1).
  dwell_a_shift <- if (fragment_mode == "simulated_rpf" && fragment_geometry$site_reference == "a_site") 0L else 1L
  # Opt-in unified dwell model (seq_bias "dwell_terms"): run checks and per-library draws (NULL without a spread table).
  dwell_terms_check_options(seq_bias, codon_dwell)
  dwell_terms_run <- dwell_terms_run_setup(seq_bias, colData(count_table), colnames(count_table))
  # 3. Read the sequences and attach a weight to every position.
  sequence_table_controller()
  # Opt-in 3'UTR features (utr3_options(), S10): drawn once per run, shared by all libraries.
  utr3_run <- if ("trailer" %in% regionsToSample) {
    utr3_run_features(lengths_trailer, rownames(count_table))
  }
  if (!is.null(utr3_run)) {
    data.table::fwrite(utr3_run$features, file.path(out_dir, "utr3_features.tsv"), sep = "\t")
  }
  write_codon_dwell_profiles(codon_dwell, out_dir)
  write_dwell_terms_record(seq_bias, out_dir)
  # Opt-in mappability mask and gene-level frame variation (2026-11-30): run-level masks and truth tables.
  mappability_masks <- mappability_run_masks(environment(), regionsToSample, simGenome["genome"], dwell_a_shift)
  write_mappability_truth(mappability_masks, out_dir)
  write_frame_variation_truth(environment(), regionsToSample, out_dir)
  write_layer_settings(out_dir)

  # Sum the per-region assays: a gene's reads are spread over leader, CDS,
  # trailer and uORFs, and the total per gene is what has to be placed.
  assay <- assay(count_table); assay <- assay - assay
  for (i in seq_along(assayNames(count_table))[-1]) {
    assay <- assay + assay(count_table, i)
  }
  assay_by_chromosome <- assay_by_chromo(assay,
                tx_seqnames)

  colnames <- colnames(assay)
  libtypes <- as.character(colData(count_table)$libtype)
  run_env <- environment()
  message("- Sample coverage")
  # 4. Per sample: distribute its reads, place fragments, export. Returns the
  # file that was written.
  simulate_sample <- function(s) {
    assay_column <- colnames[s]
    message("-- ", assay_column)

    libClass <- unlist(libClasses[libtypes[s]], use.names = FALSE)
    defer_counts <- fragment_mode == "simulated_rpf" && libtypes[s] == "RFP" &&
      has_active_fragment_bias(fragment_geometry)
    # Step 4 (NT coverage distribution)
    dt_final <- nt_coverage_all_regions(count_table[, s], libClass, ideal_coverage,
                                        rnase_bias, auto_correlation, read_lengths_per,
                                        uorf_ranges, uorf_prop_mode,
                                        if (is.matrix(uorf_prop_within_gene)) {
                                          uorf_prop_within_gene[, s]
                                        } else uorf_prop_within_gene, sampling,
                                        dmn_alpha_scale,
                                        dmn_family, dmn_gdm_scale, dmn_zero_inflation,
                                        debug_coverage, env = run_env,
                                        defer_counts = defer_counts)
    # uORF reads of genes that got no uORF in step 1 have nowhere to go.
    no_uorf <- uorf_reads_without_uorf(count_table[, s], uorf_ranges)
    if (nrow(no_uorf)) {
      message("-- ", assay_column, ": ", sum(no_uorf$reads), " uORF reads left out ",
              "for ", nrow(no_uorf), " transcript(s) without a uORF in the genome; ",
              "see ", assay_column, "_dropped_reads.tsv")
    }
    # Distributing reads only moves them between positions, so the total must
    # match exactly, apart from the uORF reads left out above. A difference
    # here means a real defect, not rounding.
    expected_counts <- data.table::data.table(
      seqnames = assay_by_chromosome$seqnamesPer,
      expected = assay_by_chromosome[, assay_column, with = FALSE][[1]]
    )
    if (nrow(no_uorf)) {
      left_out <- data.table::data.table(
        seqnames = tx_seqnames[no_uorf$row],
        reads = no_uorf$reads
      )[, .(reads = sum(reads)), by = seqnames]
      expected_counts[left_out, expected := expected - i.reads, on = "seqnames"]
    }
    actual_counts <- dt_final[, .(actual = sum(score)), by = "seqnames"]
    count_check <- merge(expected_counts, actual_counts, by = "seqnames", all = TRUE)
    count_check[is.na(count_check)] <- 0
    stopifnot(isTRUE(all.equal(count_check$expected, count_check$actual)))
    dt_final <- dt_final[score > 0,]
    # The region labels are only needed to build fragments; point libraries
    # are written without them, as before.
    if (!(fragment_mode == "simulated_rpf" && libtypes[s] == "RFP")) {
      dt_final[, sampling_group := NULL]
    }
    simulated_rpf <- fragment_mode == "simulated_rpf" && libtypes[s] == "RFP"
    if (simulated_rpf) {
      # With a geometry bank every library gets the geometry of one real library (deterministic from the names).
      sample_geometry <- geometry_for_library(fragment_geometry, assay_column,
                                              profile_study(count_table[, s], "study"))
      protocol <- attr(sample_geometry, "protocol")
      if (!is.null(attr(sample_geometry, "bank_run")) || !is.null(protocol)) {
        if (!is.null(attr(sample_geometry, "bank_run")))
          message("-- ", assay_column, ": read geometry of ", attr(sample_geometry, "bank_run"),
                  " (", attr(sample_geometry, "bank_study"), ")")
        if (!is.null(protocol))
          message("-- ", assay_column, ": read-end biases of protocol ",
                  if (is.null(protocol$chemistry)) "none" else protocol$chemistry, " + ",
                  if (is.null(protocol$nuclease)) "none" else protocol$nuclease)
        source_row <- data.table::data.table(library = assay_column)
        if (!is.null(attr(sample_geometry, "bank_run")))
          source_row[, `:=`(bank_run = attr(sample_geometry, "bank_run"), bank_study = attr(sample_geometry, "bank_study"))]
        if (!is.null(protocol))
          source_row[, `:=`(chemistry = if (is.null(protocol$chemistry)) NA_character_ else protocol$chemistry,
                            nuclease = if (is.null(protocol$nuclease)) NA_character_ else protocol$nuclease)]
        data.table::fwrite(source_row, file.path(out_dir, paste0(assay_column, "_geometry_source.tsv")), sep = "\t")
      }
      fragment_table <- make_simulated_rpf_fragments(
        dt_final,
        transcript_models = models,
        fragment_lengths = unlist(read_lengths_per[libtypes[s]], use.names = FALSE),
        fragment_geometry = sample_geometry
      )
      dropped <- attr(fragment_table, "dropped_reads")
      if (nrow(dropped)) {
        message("-- ", assay_column, ": ", sum(dropped$reads), " reads left out in ",
                nrow(dropped), " transcript region(s) without a position that ",
                "has reads and room for a complete fragment; see ",
                assay_column, "_dropped_reads.tsv")
      }
      stopifnot(isTRUE(all.equal(sum(fragment_table$score) + sum(dropped$reads),
                                 sum(dt_final$score))))
      dropped <- data.table::rbindlist(list(
        no_uorf[, .(sampling_group, transcript_id, reads)], dropped), use.names = TRUE)
      gr_final <- simulated_rpf_alignments(
        fragment_table,
        seqinfo = fill_missing_seqlengths(GenomeInfoDb::seqinfo(mrna_ranges),
                                          simGenome["genome"])
      )
    } else if (libClass == "GRanges") {
      gr_final <- makeGRangesFromDataFrame(dt_final, keep.extra.columns = TRUE)
    } else {
      gr_final <- ORFik:::getGAlignments(dt_final)
    }
    output_seqinfo <- fill_missing_seqlengths(GenomeInfoDb::seqinfo(gr_final),
                                              simGenome["genome"])
    format <- resolve_export_format(libFormats, libtypes[s])
    file_base <- file.path(out_dir, assay_column)
    if (!simulated_rpf) dropped <- no_uorf[, .(sampling_group, transcript_id, reads)]
    write_dropped_reads(dropped, file_base)
    if (simulated_rpf) {
      write_fragment_ground_truth(fragment_table, file_base, ground_truth)
    } else if (!identical(ground_truth, FALSE) && !is.null(ground_truth)) {
      warning("Ground truth is currently written only for simulated RPF libraries")
    }
    artifact_output <- simulated_rpf &&
      has_active_technical_artifacts(technical_artifacts)
    if (artifact_output && !format %in% c("sam", "bam")) {
      stop("Active technical_artifacts require RFP output format 'sam' or 'bam'")
    }
    written_files <- if (artifact_output) {
      lib_spikes <- if (!is.null(spike_table)) spike_table[library == s] else NULL
      artifact_records <- simulate_alignment_artifacts(
        fragment_table, technical_artifacts, spikes = lib_spikes, models = models,
        contaminants = contaminant_table
      )
      write_multimap_truth(attr(artifact_records, "multimap_truth"), file_base, ground_truth)
      write_artifact_ground_truth(
        artifact_records, file_base, ground_truth
      )
      write_spike_ground_truth(lib_spikes, file_base, ground_truth)
      write_artifact_library(
        artifact_records, file_base, format, output_seqinfo
      )
    } else {
      write_simulated_library(
        gr_final, file_base = file_base, format = format,
        seqinfo = output_seqinfo
      )
    }
    unname(written_files["default"])
  }
  # Every sample gets its own seed, drawn here from the run's random state, so
  # the result does not depend on whether samples run one after another or side
  # by side.
  sample_seeds <- sample.int(.Machine$integer.max, length(colnames))
  files <- unlist(run_samples(simulate_sample, sample_seeds,
                              min(cores, length(colnames))), use.names = FALSE)
  replicates <- as.character(colData(count_table)$replicate)
  conditions <- as.character(colData(count_table)$condition)
  create.experiment(out_dir, exp_name, txdb = simGenome["txdb"],
                    fa = simGenome["genome"], saveDir = exp_save_dir,
                    organism = "Homo sapiens", author = "Simulated by ORFikSim",
                    libtype = libtypes,
                    condition = conditions,
                    rep = replicates, #[order(colnames(count_table))]
                    files = files)
  message("Saved ORFik experiment with name:")
  message(exp_name)
  experiment <- read.experiment(exp_name, in.dir = exp_save_dir, validate = validate)
  # Recorded last, once every setting has been used in its own order, and after
  # they were resolved (seq_bias "AUTO" -> its table, fragment_geometry with its
  # defaults filled in), so the record shows what ran.
  step_record <- make_step_record(
    "simNGScoverage", sys.function(), environment(), supplied, rng_state,
    not_used = if (!"uorf" %in% regionsToSample) {
      c("true_uorf_ranges", "uorf_prop_within_gene")
    },
    summarize_only = "count_table"
  )
  write_simulation_report(out_dir, simGenome["genome"], count_table, step_record)
  return(experiment)
}

nt_coverage_all_regions <- function(count_table_regions, libClass,
                                    ideal_coverage,
                                    rnase_bias, auto_correlation,
                                    read_lengths_per, uorf_ranges,
                                    uorf_prop_mode, uorf_prop_within_gene,
                                    sampling, dmn_alpha_scale,
                                    dmn_family, dmn_gdm_scale, dmn_zero_inflation,
                                    debug_coverage, env, defer_counts = FALSE) {
  regionsToSample <- assayNames(count_table_regions)[-1]
  data.table::rbindlist(lapply(regionsToSample, function(region) {
    assay <- assay(count_table_regions, region)
    region_counts <- as.vector(assay)
    # Without any uORF, all uORF reads were left out (uorf_reads_without_uorf()).
    if (region == "uorf" && !length(uorf_ranges)) return(NULL)
    if (sum(region_counts) > 0) {
      lengths <- get(paste0("lengths_", region), envir = env)
      libtype <- as.character(count_table_regions$libtype)

      if (region == "uorf") {
        region_counts <-  distribute_reads_to_uORFs(region_counts, assay,
                                                    uorf_ranges, uorf_prop_mode,
                                                    uorf_prop_within_gene)
      }
      region_ranges <- get(paste0(region, "_ranges"), mode = "S4", envir = env)
      dt_region <- copy(get(paste0("dt_", region), envir = env))
      # Opt-in 3'UTR features (S10): multipliers of the trailer weights, NULL when off.
      utr3 <- if (region == "trailer") get0("utr3_run", envir = env, inherits = FALSE)
      ideal_cov <- get_value(ideal_coverage, region, libtype) # skew_cov
      if (is.null(ideal_cov)) ideal_cov <- quote(rep(1, x))
      auto_cor <- get_value(auto_correlation, region, libtype) # bump_shape
      read_lengths <- unlist(read_lengths_per[libtype], use.names = FALSE)
      sampling_mode <- get_value(sampling, region, libtype)
      if (is.null(sampling_mode)) sampling_mode <- "MN"
      if (sampling_mode == "DMN") {
        region_length_matrix <- get(paste0("region_length_matrix", region),
                                    envir = env)
        alpha_matrix <- get(paste0("seq_alpha_list_", region), envir = env)
        # Opt-in library codon dwell (S12): factors per codon, peaky power and concentration.
        dwell <- library_dwell_for_region(get0("codon_dwell", envir = env, inherits = FALSE),
                                          get0(paste0("seq_codons_", region), envir = env, inherits = FALSE),
                                          colnames(count_table_regions),
                                          get0("dwell_a_shift", envir = env, inherits = FALSE, ifnotfound = 1L))
        # Opt-in unified dwell model library draws (dwell_terms spread): exp(eta_library - eta_consensus) per codon.
        udm_f <- dwell_terms_library_factors(get0("dwell_terms_run", envir = env, inherits = FALSE),
                                             get0(paste0("seq_codons_", region), envir = env, inherits = FALSE),
                                             colnames(count_table_regions),
                                             get0("dwell_a_shift", envir = env, inherits = FALSE, ifnotfound = 1L))
        if (!is.null(udm_f)) {
          dwell$factors <- if (is.null(dwell$factors)) udm_f else Map(`*`, dwell$factors, udm_f)
          attr(dwell$factors, "udm_state") <- attr(udm_f, "udm_state")   # kept out of the peaky power
        }
        # Opt-in layers (study_profile_options(), frame_variation_options(), mappability_options()); NULL when off.
        hier_layers <- hier_layers_for_region(
          region, count_table_regions,
          get0("mappability_masks", envir = env, inherits = FALSE)[[region]])
        # Calculate bias of coverage
        res <- sim_sequence_bias(ideal_cov, lengths,
                                 alpha_matrix, auto_cor,
                                 rnase_bias[[libtype]], region = region,
                                 codon_factors = dwell$factors, peaky_power = dwell$power,
                                 codons = get0(paste0("seq_codons_", region), envir = env, inherits = FALSE),
                                 a_shift = get0("dwell_a_shift", envir = env, inherits = FALSE, ifnotfound = 1L),
                                 study = field_study(count_table_regions),
                                 layers = hier_layers)
        # Opt-in hierarchical profile / frame variation (2026-11-30): per-library truth of the drawn factors.
        if (!is.null(attr(res, "layer_truth"))) {
          write_library_layer_truth(attr(res, "layer_truth"),
                                    dt_region[, .(t = transcript_id[1L]), by = genes]$t,
                                    colnames(count_table_regions)[1], region,
                                    get0("out_dir", envir = env, inherits = FALSE))
        }
        if (!is.null(utr3)) {
          res <- lapply(seq_along(res), function(i) apply_utr3_factors(res[[i]], lengths[i], i, libtype, utr3))
        }
        res <- scale_dmn_alpha(res, dmn_alpha_scale / dwell$var_ratio)
        sampled_lengths <- lengths(res)
        if (defer_counts) {
          # draw_site_probabilities() draws latent site probabilities
          # directly (for downstream physical-fragment selection in
          # make_simulated_rpf_fragments()), not integer counts via
          # rgdirmnom() -- but it applies the same
          # family/gdm_scale/zero_inflation logic internally.
          sample <- unlist(lapply(seq_along(res), function(i) {
            draw_site_probabilities(res[[i]], dirichlet = TRUE,
                                    family = dmn_family, gdm_scale = dmn_gdm_scale,
                                    zero_inflation = dmn_zero_inflation) * region_counts[i]
          }), use.names = FALSE)
        } else {
          res_lengths <- lengths(res)
          res_matrix <- pack_alpha_rows(res, region_length_matrix)
          #i <- 3; 57- sum(alpha_mat_3[i,] == 1e-24); lengths[i]
          n_genes <- length(res)
          sample <- rgdirmnom(n = n_genes, size = region_counts,
                              alpha = res_matrix, family = dmn_family,
                              gdm_scale = dmn_gdm_scale,
                              zero_inflation = dmn_zero_inflation)
          sample <- flatten_sample_rows(sample, res_lengths)
        }
      } else { #MN
        # sequence_table_controller() extends dt_region's rows by this same
        # reach at each gene's 5' and 3' end whenever *any* libtype samples
        # this region with DMN and a real (>0 reach) rnase_bias kernel is
        # set, regardless of which libtype we're sampling here -- see its
        # region_rnase_reach_<region> comment. MN sampling never applies
        # rnase_bias itself, so it zero-pads to match instead of inventing
        # smeared reads for positions it doesn't model; 0 when this region
        # wasn't extended, which reduces to the original unpadded behavior.
        region_rnase_reach <- get(paste0("region_rnase_reach_", region), envir = env)
        sampled_lengths <- if (region_rnase_reach > 0L) {
          lengths + 2L * region_rnase_reach
        } else lengths
        # The usual flat profile can be sampled for all genes in one call.
        # Keep arbitrary user expressions and deferred probabilities on the R path.
        uniform_batch <- !identical(getOption("coverageSim.engine"), "R") &&
          identical(ideal_cov, quote(rep(1, x))) && !defer_counts && is.null(utr3) &&
          length(lengths) == length(region_counts) &&
          length(lengths) == length(region_ranges) && all(lengths > 0L) &&
          all(is.finite(region_counts) & region_counts >= 0 &
                region_counts == floor(region_counts) & region_counts <= .Machine$integer.max)
        if (uniform_batch) {
          sample <- sample_uniform_regions_cpp(as.integer(lengths),
                                              as.numeric(region_counts),
                                              as.integer(region_rnase_reach))
        } else sample <- lapply(seq_along(region_ranges), function(y) {
          x <- lengths[y]
          weights <- eval(ideal_cov)
          if (!is.null(utr3)) weights <- apply_utr3_factors(weights, x, y, libtype, utr3)
          values <- if (defer_counts) draw_site_probabilities(weights) * region_counts[y]
          else as.vector(rmultinom(1, region_counts[y], weights))
          if (region_rnase_reach > 0L) {
            c(rep(0, region_rnase_reach), values, rep(0, region_rnase_reach))
          } else values
        })
        if (!uniform_batch) sample <- unlist(sample, use.names = FALSE)
      }
      # Which region of which transcript each position belongs to, so that
      # fragment building can keep each region's reads within that region.
      dt_region[, sampling_group := rep(paste(region, seq_along(sampled_lengths), sep = ":"), sampled_lengths)]
      if (defer_counts) {
        dt_region[, read_count := rep(region_counts, sampled_lengths)]
      }

      dt_region <- dt_region[, !(colnames(dt_region) %in% c("AA", "genes", "position", "proportion")), with = FALSE]
      dt_region[, score := sample]
      #dt_region[, score := unlist(sample, use.names = FALSE)]
      if (libClass == "GRanges") {
        if (length(read_lengths) == 1) {
          dt_region[, size := rep(read_lengths, .N)]
        } else dt_region[, size := sample(read_lengths, size = .N, replace = TRUE)]
      } else {
        # One CIGAR per position, picked from the few possible strings instead of
        # pasting a string per position; the random draws are the same as
        # sample(read_lengths, .N, replace = TRUE) (= x[sample.int(length(x), ...)]).
        cigars <- paste0(read_lengths, "M")
        if (length(read_lengths) == 1) {
          invisible(sample.int(nrow(dt_region), nrow(dt_region), replace = TRUE))
          dt_region[, cigar := rep(cigars, .N)]
        } else dt_region[, cigar := cigars[sample.int(length(read_lengths), .N, replace = TRUE)]]
      }
    } else dt_region <- data.table::data.table()
    return(dt_region)
  }))
}

# Some ideas for CIGAR I did not create
# mrna <- loadRegion(df, "mrna")
# overlaps <- findOverlaps(RFP, mrna)
# overlaps <- overlaps[!duplicated(from(overlaps))]
# x_ir <- IRanges(start=start(RFP), width = readWidths(RFP), names = seq(length(RFP)))

# Draw the latent DMN probabilities before applying technical library
# selection. family/gdm_scale/zero_inflation mirror rgdirmnom()'s own
# parameters (see ZIGDM.R) -- at their defaults this function is unchanged
# from before ZIGDM: zero_inflation = 0 skips the masking step entirely, and
# family = "dirichlet" keeps using the original Gamma-augmentation draw
# below rather than rgdirichlet_generalized().
# Turn per-position weights into the probabilities a region's reads are drawn with.
#
# With `dirichlet = FALSE` the weights are simply normalised, so every simulated
# library from the same settings has exactly the same expected shape. With
# `dirichlet = TRUE` the probabilities are drawn afresh for each library, which
# is what makes two replicates of the same experiment differ from each other the
# way real ones do. The weights act as concentrations: the larger they are, the
# closer each draw stays to the average shape.
draw_site_probabilities <- function(weights, dirichlet = FALSE,
                                    family = c("dirichlet", "generalized"),
                                    gdm_scale = 1, zero_inflation = 0) {
  family <- match.arg(family)
  if (any(!is.finite(weights) | weights < 0) || !any(weights > 0)) {
    stop("Site weights must be finite, non-negative and not all zero")
  }
  if (dirichlet) {
    if (zero_inflation > 0) {
      weights <- apply_zero_inflation_mask_vector(weights, zero_inflation)
    }
    if (family == "generalized") {
      return(rgdirichlet_generalized(weights, gdm_scale))
    }
    positive <- weights > 0
    alpha <- weights[positive]
    # Drawing a Dirichlet means drawing one Gamma variable per position and
    # normalising. Done directly, very small concentrations underflow to exactly
    # zero in every position at once, leaving nothing to normalise. Using the
    # identity Gamma(a) = Gamma(a + 1) * U^(1/a) and working in logarithms keeps
    # the arithmetic in a range that survives, which matters because small
    # concentrations are exactly the setting that produces realistically spiky
    # coverage.
    log_weights <- log(stats::rgamma(length(alpha), alpha + 1)) +
      log(stats::runif(length(alpha))) / alpha
    shift <- max(log_weights)
    if (is.finite(shift)) {
      weights[positive] <- exp(log_weights - shift)
    } else {
      # Below roughly 1e-300 the division by alpha overflows and every term
      # becomes -Inf, so there is no longer a largest one to divide through.
      # That is the limit the Dirichlet approaches as the concentration goes to
      # zero: a single position takes the whole region's coverage, and it is
      # picked with probability proportional to its own weight. Taking that
      # limit explicitly keeps the result a valid distribution instead of NaN.
      winner <- sample.int(length(alpha), 1L, prob = alpha / sum(alpha))
      weights[positive] <- replace(numeric(length(alpha)), winner, 1)
    }
  }
  weights / sum(weights)
}

# uORF reads of one sample for genes that have no uORF in the genome: step 3
# does not know the genome, so it can give uORF reads to a gene whose leader
# had no room for a uORF in step 1. `row` is the gene's row in the count table.
uorf_reads_without_uorf <- function(count_table_sample, uorf_ranges) {
  empty <- data.table::data.table(sampling_group = character(0),
                                  transcript_id = character(0),
                                  reads = numeric(0), row = integer(0))
  if (!"uorf" %in% assayNames(count_table_sample)) return(empty)
  counts <- as.vector(assay(count_table_sample, "uorf"))
  ids <- rownames(count_table_sample)
  with_uorf <- if (!length(uorf_ranges)) character(0) else txNames(uorf_ranges)
  missing <- which(counts > 0 & !ids %in% with_uorf)
  if (!length(missing)) return(empty)
  data.table::data.table(sampling_group = "uorf:no_uorf", transcript_id = ids[missing],
                         reads = counts[missing], row = missing)
}
