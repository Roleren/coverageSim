#' Convert GAlignment to sam/bam
#' @param x A GRanges or GAlignment object
#' @param path character path to save sam/bam file
#' @param seqinfo a Seqinfo object, default GenomeInfoDb::seqinfo(x)
#' @param MAPQ numeric, full read quality score, default 30.
#' @param sequences character, default "*", empty, this saves space if not needed.
#' @param per_base_quality character, per base quality score, default "*"
#' @param RNEXT character, default "*", see bam format manual if relevant
#' @param PNEXT numeric, default 0, see bam format manual if relevant
#' @param TLEN numeric, default 0, see bam format information if relevant
#' @param FLAGS numeric flags, default is vector of ifelse(strandBool(x), 0, 16),
#' giving +/- strand flag.
#' @param make_bam logical, default TRUE
#' @return a named character vector of path to SAM and BAM (if bam was created)
samFromGAlignment <- function(x, path, seqinfo = GenomeInfoDb::seqinfo(x),
                              MAPQ = 30, sequences = "*", per_base_quality = "*",
                              RNEXT = "*", PNEXT = 0, TLEN = 0, FLAGS = ifelse(strandBool(x), 0, 16),
                              make_bam = TRUE) {
  stopifnot(is(seqinfo, "Seqinfo"))
  if (is(x, "GRanges")) x <- GAlignments(seqnames = seqnames(x), pos = start(x),
                                         cigar = paste0(readWidths(x),"M"), strand = strand(x),
                                         score = mcols(x)$score)
  if (identical(sequences, "*") && !is.null(S4Vectors::mcols(x)$reference_sequence)) {
    # Reference/genome-plus-strand-oriented sequence (see fragment_geometry.R),
    # already reverse-complemented for minus-strand alignments where needed.
    # Preferred over `sequence` (transcript-oriented) whenever present.
    sequences <- as.character(S4Vectors::mcols(x)$reference_sequence)
  } else if (identical(sequences, "*") && !is.null(S4Vectors::mcols(x)$sequence)) {
    sequences <- as.character(S4Vectors::mcols(x)$sequence)
  }
  chr_header <- c(paste("@SQ", paste0("SN:", seqnames(seqinfo)),
                        paste0("LN:",seqlengths(seqinfo)), sep = "\t"),
                  simulated_pg_header())

  # A library without reads is written as a header only.
  reads <- character(0)
  if (length(x)) {
    reads <- paste(FLAGS, seqnames(x), start(x), MAPQ, cigar(x),
                   RNEXT, PNEXT, TLEN, sequences, per_base_quality, "NH:i:1", sep = "\t")
    if (!is.null(mcols(x)$score)) reads <- reads[rep.int(seq(length(reads)), mcols(x)$score)]
    reads <- paste(paste0("read", seq(length(reads))), reads, sep = "\t")
  }

  writeLines(c(chr_header, reads), path)
  res <- c(SAM = path)
  if (make_bam) {
    res <- c(res, BAM = Rsamtools::asBam(path))
  }
  message("Done")
  return(res)
}

# @PG header line marking a SAM/BAM file as simulated by coverageSim, as
# aligners and samtools add their own. It keeps simulated files from being
# taken for sequenced ones by accident; it does not prevent removing it.
simulated_pg_header <- function() {
  paste("@PG", "ID:coverageSim", "PN:coverageSim",
        paste0("VN:", as.character(utils::packageVersion("coverageSim"))),
        "DS:simulated Ribo-seq reads, not sequenced; settings in simulation_report.tsv",
        sep = "\t")
}

normalize_lib_formats <- function(libFormats) {
  if (is.character(libFormats)) {
    return(as.list(libFormats))
  }
  libFormats
}

resolve_export_format <- function(libFormats, libtype) {
  libFormats <- normalize_lib_formats(libFormats)
  format <- unlist(libFormats[libtype], use.names = FALSE)
  if (!length(format)) {
    stop("Missing libFormats entry for libtype: ", libtype)
  }
  if (length(format) != 1) {
    stop("Exactly one output format must be provided per libtype")
  }
  format
}

validate_lib_formats <- function(libFormats, allowed = c("ofst", "sam", "bam")) {
  libFormats <- normalize_lib_formats(libFormats)
  format_values <- unlist(libFormats, use.names = FALSE)
  stopifnot(length(format_values) > 0)
  if (!all(format_values %in% allowed)) {
    stop(
      "Unsupported libFormats value. Allowed values are: ",
      paste(allowed, collapse = ", ")
    )
  }
}

write_ofst_library <- function(x, path) {
  export.ofst(x, file = path)
  c(default = path, ofst = path)
}

write_sam_library <- function(x, path, seqinfo = GenomeInfoDb::seqinfo(x)) {
  sam_path <- sub("\\.[^.]+$", ".sam", path)
  if (!grepl("\\.sam$", sam_path)) {
    sam_path <- paste0(sam_path, ".sam")
  }
  samFromGAlignment(x, path = sam_path, seqinfo = seqinfo, make_bam = FALSE)
  c(default = sam_path, sam = sam_path)
}

# Write the simulated reads as BAM, via a SAM file that is removed afterwards.
#
# BAM is compressed and indexed, so it is what downstream tools expect, but it is
# written by first producing plain-text SAM and converting. The intermediate file
# is deleted once the BAM exists, so a run leaves only the finished library.
write_bam_library <- function(x, path, seqinfo = GenomeInfoDb::seqinfo(x)) {
  bam_path <- sub("\\.[^.]+$", ".bam", path)
  if (!grepl("\\.bam$", bam_path)) {
    bam_path <- paste0(bam_path, ".bam")
  }
  sam_path <- sub("\\.bam$", ".sam", bam_path)
  samFromGAlignment(x, path = sam_path, seqinfo = seqinfo, make_bam = TRUE)
  if (file.exists(sam_path)) {
    unlink(sam_path)
  }
  c(default = bam_path, bam = bam_path)
}

write_simulated_library <- function(x, file_base, format,
                                    seqinfo = GenomeInfoDb::seqinfo(x)) {
  switch(
    format,
    ofst = write_ofst_library(x, paste0(file_base, ".ofst")),
    sam = write_sam_library(x, paste0(file_base, ".sam"), seqinfo = seqinfo),
    bam = write_bam_library(x, paste0(file_base, ".bam"), seqinfo = seqinfo),
    stop("Unsupported format: ", format)
  )
}



list_to_mat <- function(lengths, rnase_length) {
  length_max <- max(lengths)
  region_length_matrix <- lapply(lengths, function(x)
    c(rep(TRUE, x), rep(TRUE, rnase_length),
      rep(FALSE, length_max - x)))
  if (length(unique(lengths(region_length_matrix))) != 1)
    stop("list to mat failed to create square matrix,
         report on github!")
  matrix(unlist(region_length_matrix), nrow = length(lengths),
         byrow = TRUE)
}

matrix_row_indices <- function(row_lengths) {
  cbind(
    rep.int(seq_along(row_lengths), row_lengths),
    sequence(row_lengths)
  )
}

# Lay the per-gene weight vectors into one rectangular matrix.
#
# Genes differ in length, but the sampler wants a matrix, so every row is as wide
# as the longest gene and shorter genes are padded on the right. The padding is a
# vanishingly small positive number rather than zero, because these entries are
# used as Dirichlet concentrations and zero is not a valid one; the value is
# small enough that padded positions receive no reads in practice.
pack_alpha_rows <- function(alpha_rows, region_length_matrix, pad_value = 1e-24) {
  if (!length(alpha_rows)) {
    return(matrix(pad_value, nrow = 0L, ncol = ncol(region_length_matrix)))
  }

  row_lengths <- lengths(alpha_rows)
  alpha_matrix <- matrix(
    pad_value,
    nrow = length(alpha_rows),
    ncol = ncol(region_length_matrix)
  )
  alpha_matrix[matrix_row_indices(row_lengths)] <- unlist(alpha_rows, use.names = FALSE)
  alpha_matrix
}

flatten_sample_rows <- function(sample_matrix, row_lengths) {
  if (!length(row_lengths)) {
    return(numeric())
  }
  sample_matrix[matrix_row_indices(row_lengths)]
}

validate_dmn_alpha_scale <- function(scale) {
  if (!is.numeric(scale) || length(scale) != 1L || is.na(scale) ||
      !is.finite(scale) || scale <= 0) {
    stop("dmn_alpha_scale must be one finite number greater than zero", call. = FALSE)
  }
  invisible(scale)
}

# rnase_bias is keyed by library type only, while every other per-library
# argument of simNGScoverage() (ideal_coverage, auto_correlation, sampling) and
# simCountTablesRegions()'s region_proportion are nested by region. Passing a
# region-nested rnase_bias is therefore an easy mistake, and a silent one:
# rnase_bias[["RFP"]] is then NULL, which switches the RNase kernel off for
# every region instead of failing -- collapsing the simulated reading-frame
# distribution from roughly 5:1:2 to 100:0:0. Reject that shape explicitly, and
# reject non-numeric entries too, since a quoted expression is never evaluated
# for this argument (unlike ideal_coverage's).
validate_rnase_bias <- function(rnase_bias) {
  if (is.null(rnase_bias)) return(invisible(NULL))
  if (!is.list(rnase_bias) || is.null(names(rnase_bias)) ||
      any(!nzchar(names(rnase_bias)))) {
    stop("rnase_bias must be a named list with one entry per library type",
         call. = FALSE)
  }
  # Duplicate names are another silent way to lose the kernel: rnase_bias[["RFP"]]
  # returns the FIRST match, so list(RFP = NULL, RFP = c(1, 2, 1)) disables
  # smearing while looking like it enables it.
  duplicated_names <- unique(names(rnase_bias)[duplicated(names(rnase_bias))])
  if (length(duplicated_names)) {
    stop("rnase_bias must name each library type once, but got duplicates: ",
         paste(duplicated_names, collapse = ", "),
         ". Only the first entry per name is ever used.", call. = FALSE)
  }
  nested <- names(rnase_bias)[vapply(rnase_bias, is.list, logical(1))]
  if (length(nested)) {
    stop("rnase_bias ",
         if (length(nested) > 1L) "entries '" else "entry '",
         paste(nested, collapse = "', '"), "' ",
         if (length(nested) > 1L) "contain" else "contains",
         " a list, so this looks like a per-region list. rnase_bias is ",
         "the one argument here that is grouped by library type only, not by ",
         "region. Written per region it would be read as 'no kernel for RFP', ",
         "which switches RNase smearing off everywhere: the simulated coverage ",
         "then sits only on exact codon positions instead of spreading over all ",
         "three reading-frame positions. Use one kernel per library type, e.g. ",
         "list(RFP = c(0.5, 2, 1, 10, 2, 1, 0.5), RNA = 1).", call. = FALSE)
  }
  # Odd length: the kernel is applied center-aligned, and rnase_kernel_reach()
  # extends each gene by floor(length/2) rows per side. An even-length kernel has
  # no center, so sim_sequence_bias() returns one alpha value fewer than the row
  # count -- e.g. a 9 nt region with c(1, 1) yields 10 alphas against 11 rows.
  # An all-zero kernel (including the scalar 0, which looks like a natural way to
  # say "off") makes every smoothed weight 0, so the mean-preserving rescale
  # divides by zero and the whole alpha vector becomes NaN; that surfaces later as
  # a misleading "dmn_alpha_scale produced invalid Dirichlet alpha values".
  # Use 1 or NULL to disable smearing instead.
  # Each message says what is wrong, why it matters and what to do instead: the
  # reader of a validation error is by definition someone who does not know this
  # file, so "applied center-aligned" or "reach" would help nobody.
  problem <- vapply(names(rnase_bias), function(name) {
    kernel <- rnase_bias[[name]]
    label <- paste0("rnase_bias$", name)
    if (is.null(kernel)) return(NA_character_)
    if (!is.numeric(kernel) || !length(kernel)) {
      return(paste0(
        label, " is not a numeric vector. This argument takes plain numbers, one",
        " weight per position; unlike ideal_coverage and auto_correlation a",
        " quote(...) expression is never evaluated here, so it would silently",
        " switch RNase smearing off."
      ))
    }
    if (!all(is.finite(kernel))) {
      return(paste0(label, " contains NA, NaN or Inf. Every weight must be a",
                    " finite number."))
    }
    if (length(kernel) %% 2L != 1L) {
      return(paste0(
        label, " has ", length(kernel), " weights, which is an even number. The",
        " weights describe how far RNase digestion spreads a read's signal onto",
        " neighbouring positions, and they are applied centred on the read's own",
        " position -- so one weight has to land on that position, which needs an",
        " odd count. The weights themselves need not be symmetric: the default is",
        " not, and setting the weights on one side to zero spreads the signal in",
        " one direction only, which is a perfectly reasonable thing to ask for.",
        " What an even count breaks is the centring, so the simulated coverage",
        " would come out shifted by one nucleotide."
      ))
    }
    if (any(kernel < 0)) {
      return(paste0(
        label, " contains a negative weight. A weight is the share of a read's",
        " signal that lands on a neighbouring position, so it cannot be negative."
      ))
    }
    if (!any(kernel > 0)) {
      return(paste0(
        label, " has no positive weight, so every position would receive a share",
        " of zero and the coverage could not be rescaled (you would get NaN",
        " further down). To switch RNase smearing off for a library type, use 1",
        " or NULL rather than 0."
      ))
    }
    NA_character_
  }, character(1), USE.NAMES = FALSE)
  invalid <- !is.na(problem)
  if (any(invalid)) {
    stop(paste(problem[invalid], collapse = " "), call. = FALSE)
  }
  invisible(NULL)
}

resolve_dmn_alpha_scale <- function(scale, seq_bias) {
  if (!is.null(scale)) {
    validate_dmn_alpha_scale(scale)
    return(scale)
  }
  # Two situations look the same here and must not be treated the same. A table
  # without the column at all was never meant to carry a concentration -- the
  # bundled tables and hand-built ones are like that -- and the historical
  # default of 1 is right for them. A table that has the column but no value in
  # it comes from learning that ran and could not measure the concentration,
  # and silently simulating with 1 would make the spikiness decision for the
  # caller while looking like a measurement.
  carries_column <- !is.null(seq_bias) && "dmn_alpha_scale" %in% names(seq_bias)
  learned <- if (carries_column) {
    unique(seq_bias$dmn_alpha_scale[!is.na(seq_bias$dmn_alpha_scale)])
  } else numeric()
  if (length(learned) > 1L) {
    stop("seq_bias contains multiple dmn_alpha_scale values", call. = FALSE)
  }
  if (!length(learned)) {
    if (carries_column) {
      stop("seq_bias was learned without a usable coverage concentration: the ",
           "reads it was learned from were too few to measure how uneven the ",
           "coverage is. Simulating anyway would mean choosing that unevenness ",
           "silently, so set dmn_alpha_scale yourself to say what it should be ",
           "-- 1 gives the unlearned default, smaller values spikier coverage ",
           "-- or learn again from a more deeply sequenced library.",
           call. = FALSE)
    }
    return(1)
  }
  validate_dmn_alpha_scale(learned)
  learned
}

# "AUTO" (simNGScoverage()'s seq_bias default) picks the bundled table whose
# `shift` matches fragment_geometry$site_reference, so the codon-bias table
# and the simulated-RPF fragment placement describe the same ribosome site by
# default (see simNGScoverage()'s seq_bias/fragment_geometry docs). site_reference
# only affects simulated_rpf's physical fragment placement, so "AUTO" keeps the
# historical P-site table for every other fragment_mode. Matches the
# true_uorf_ranges = "AUTO" sentinel convention already used by
# simNGScoverage(); any other seq_bias value -- including NULL, which
# disables codon bias -- is always used as-is, and (unlike a missing()-based
# check) this still works when a wrapper function redeclares its own
# seq_bias = "AUTO" default and forwards it explicitly.
resolve_seq_bias <- function(seq_bias, fragment_mode, site_reference) {
  # Unified dwell model (dwell_terms.R): seq_bias = "dwell_terms", a load_dwell_terms() object, or "AUTO" (the default
  # since 2026-12-16: shipped v2 snapshot + spread of options(coverageSim.dwell_terms), human unless set otherwise).
  if (is_dwell_terms(seq_bias)) return(seq_bias)
  if (identical(seq_bias, "dwell_terms") || (identical(seq_bias, "AUTO") && dwell_terms_active()))
    return(resolve_dwell_terms(seq_bias))
  if (!identical(seq_bias, "AUTO")) return(seq_bias)
  # options(coverageSim.dwell_terms = FALSE): the retired single-site table (R1-R10 medians), for reproducing runs
  # before 2026-12-16. site_reference only governs simulated_rpf's physical fragment placement; every other
  # fragment_mode keeps the historical P-site table.
  shift <- if (fragment_mode == "simulated_rpf") site_reference else "p_site"
  # codon level (amino-acid effect + codon-within-amino-acid deviation, 2026-12-10; before: the "AA" table)
  load_seq_bias(type = "aa_codon", shift = gsub("_", "-", shift, fixed = TRUE))
}

scale_dmn_alpha <- function(alpha_rows, scale) {
  validate_dmn_alpha_scale(scale)
  scaled <- lapply(alpha_rows, function(alpha) alpha * scale)
  valid <- vapply(scaled, function(alpha) {
    length(alpha) > 0L && all(is.finite(alpha)) && all(alpha > 0)
  }, logical(1))
  if (!all(valid)) {
    stop("dmn_alpha_scale produced invalid Dirichlet alpha values", call. = FALSE)
  }
  scaled
}

is_list_or_null <- function(...) {
  args <- list(...)
  mc <- match.call(expand.dots = FALSE)
  for (i in seq_along(args)) {
    l <- args[[i]]
    if(!(is.list(l) | is.null(l))) {
      stop("Argument: '", mc$...[[i]], "' is neither list or null!")
    }
  }
}

get_value <- function(x, region, libtype) {
  res <- try(x[[region]][[libtype]], silent = TRUE)
  if (is(res, "try-error")) res <- NULL
  return(res)
}

assay_by_chromo <- function(assay, seqnamesPer) {
  # as.matrix(): as.data.table() on a single-column DelayedMatrix silently
  # drops its column name (its as.array(x, drop = TRUE) collapses to a bare
  # vector, so data.table falls back to naming the column after that
  # deparsed expression instead) -- only reproducible with exactly one
  # column, since a wider DelayedMatrix keeps its real dimensions and names.
  # A plain base matrix (or a DelayedMatrix coerced to one) isn't affected.
  assay_by_chromosome <- as.data.table(as.matrix(assay))
  assay_by_chromosome <- if (nrow(assay_by_chromosome) == 1) {
    # Column name must match the `else` branch's own grouping column
    # (seqnamesPer, not seqnamesPerGroup) -- the caller
    # (assay_by_chromosome$seqnamesPer in simNGScoverage()) currently only
    # resolves correctly here by data.table's $ partial-name matching.
    cbind(seqnamesPer = seqnamesPer, assay_by_chromosome)
  } else {
    assay_by_chromosome[, lapply(.SD, sum, na.rm=TRUE), by=.(seqnamesPer)]
  }
}

# Check the caller's arguments before any work starts.
#
# Everything here is cheap to test and expensive to get wrong: a simulation that
# fails after an hour because a region name was misspelled costs far more than
# the check. The function deliberately runs inside its caller's environment, so
# it sees that call's arguments directly and can also fill in values the caller
# then uses -- uorf_ranges and regionsToSample are set here, not just verified.
input_validation_controller <- function() {
  with(rlang::caller_env(), {
    message("- Validating input")
    # Sanity test of input
    stopifnot(dir.exists(out_dir))
    stopifnot(is(simGenome, "character") & (c("genome", "gtf", "txdb") %in% names(simGenome)))
    stopifnot(all(transcripts %in% names(count_table)))
    is_list_or_null(ideal_coverage, rnase_bias, auto_correlation,
                    sampling, read_lengths_per)
    stopifnot(is(count_table, "SummarizedExperiment"))
    if (!is.null(seq_bias) && !is_dwell_terms(seq_bias))
      stopifnot(c("seqs", "alpha") %in% colnames(seq_bias))
    validate_lib_formats(libFormats)
    all_allowed_regions <- c("leader", "cds", "trailer", "uorf")
    regionsToSample <- assayNames(count_table)[-1]
    stopifnot(all(regionsToSample %in% all_allowed_regions))

    if ("uorf" %in% regionsToSample) {
      if (is.character(true_uorf_ranges)) {
        uorf_file <- if (!is.na(simGenome["uorfs"])) simGenome["uorfs"] else
          file.path(dirname(simGenome["genome"]), "true_uORFs.rds")
        # A genome made with max_uorfs = 0 has no uORF file: then there are no
        # uORFs, and any uORF reads in the count table are left out and listed
        # (uorf_reads_without_uorf()), as for genes whose leader had no room.
        uorf_ranges <- if (file.exists(uorf_file)) readRDS(uorf_file) else {
          message("No uORF annotation for this genome (", basename(uorf_file),
                  " not found): uORF reads are left out")
          GenomicRanges::GRangesList()
        }
      } else {
        uorf_ranges <- true_uorf_ranges
      }
      if (any((widthPerGroup(uorf_ranges, FALSE) %% 3) != 0)) {
        warning("Detected uORF ranges that ends on incomplete codon (is not %% 3 == 0 in length")
      }
      uorf_prop_mode <- ifelse(is(uorf_prop_within_gene, "character"),
                               "character", "numeric")
      if (uorf_prop_mode == "numeric" && is.matrix(uorf_prop_within_gene)) {
        # One column per library (simRDGflow()): rows follow true_uORFs.rds.
        stopifnot(nrow(uorf_prop_within_gene) == length(uorf_ranges),
                  ncol(uorf_prop_within_gene) == ncol(count_table))
      } else if (uorf_prop_mode == "numeric") {
        stopifnot(length(uorf_ranges) == length(uorf_prop_within_gene))
        stopifnot(all(txNames(uorf_ranges) == names(uorf_prop_within_gene)))
      } else stopifnot(uorf_prop_within_gene %in% c("uniform", "length"))
    }
  })
}

sequence_table_controller <- function() {
  with(rlang::caller_env(),{
    message("- Setting up sequence tables")
    # Create tiling for ranges
    for (region in regionsToSample) {
      region_ranges <- get(paste0(region, "_ranges"), mode = "S4")
      lengths <- widthPerGroup(region_ranges, FALSE)
      assign(paste0("lengths_", region), lengths)
      if (is(region_ranges, "GRanges")) {
        tile <- tile(region_ranges, width = 1)
        tile <- sortPerGroup(tile, quick.rev = TRUE)
      } else {
        region_ranges_noname <- region_ranges
        names(region_ranges_noname) <- NULL
        tile <- tile1(region_ranges_noname, sort.on.return = TRUE)
      }
      dt_range <- data.table::data.table(seqnames = as.character(unlist(seqnames(tile), use.names = FALSE)),
                                         start = unlist(start(tile), use.names = FALSE),
                                         end = unlist(start(tile), use.names = FALSE),
                                         strand = as.character(unlist(strand(tile), use.names = FALSE)))
      tile_groups <- groupings(tile)
      transcript_ids <- txNames(region_ranges)
      dt_range[, transcript_id := transcript_ids[tile_groups]]
      dt_range[, region_position := seq_len(.N), by = tile_groups]
      alpha_matrix <- NULL
      add_sequence_bias <- region %in% c("cds", "uorf") & !is.null(seq_bias)
      # Only DMN sampling (via sim_sequence_bias()'s RNase-kernel smoothing,
      # which grows each gene's alpha vector by the kernel's extra reach)
      # consumes the RNase-extended rows added below. MN sampling never
      # applies rnase_bias at all and only ever produces one score per
      # original position, so extending dt_range for a region no libtype
      # samples with DMN would only add rows nothing fills in, breaking the
      # score-assignment length match later in nt_coverage_all_regions().
      # Resolve each libtype actually present in count_table's per-sample
      # sampling mode the same way nt_coverage_all_regions() itself does
      # (get_value() falling back to "MN") -- not just the raw sampling[[region]]
      # list -- so a libtype named in `sampling` that isn't actually part of
      # this experiment is ignored, and a real libtype silently defaulting to
      # MN (because it's missing from `sampling`) is still accounted for.
      # Also skip a libtype whose samples all have zero counts *for this
      # region*: nt_coverage_all_regions() itself never samples those (its
      # `if (sum(region_counts) > 0)` guard), so they can never hit the
      # length-mismatch this check exists to catch, e.g. an RNA library with
      # reads only in the leader while cds is being set up here.
      # as.matrix(): assay() preserves whatever matrix-like class the assay
      # was stored as (e.g. a DelayedMatrix), which base::colSums() (the
      # unqualified name in scope here) does not accept.
      region_assay <- as.matrix(assay(count_table, region))
      sample_libtypes <- as.character(colData(count_table)$libtype)
      region_libtypes <- unique(sample_libtypes[colSums(region_assay) > 0])
      region_modes <- vapply(region_libtypes, function(lt) {
        mode <- get_value(sampling, region, lt)
        if (is.null(mode)) "MN" else mode
      }, character(1))
      region_uses_dmn <- any(region_modes == "DMN")
      if (region_uses_dmn) {
        rnase_extra <- max(0, length(rnase_bias[["RFP"]]) - 1)
        region_length_matrix <- list_to_mat(lengths, rnase_extra)
        assign(paste0("region_length_matrix", region), region_length_matrix)
      }

      if (add_sequence_bias) {
        dt_range[, genes := groupings(tile)]
        alpha_matrix <- if (is_dwell_terms(seq_bias)) {
          add_dwell_terms_bias(simGenome, dt_range, seq_bias, region_ranges, lengths, region,
                               a_shift = get0("dwell_a_shift", inherits = FALSE, ifnotfound = 1L))
        } else add_sequence_bias(simGenome, dt_range, seq_bias, region_ranges, lengths, region)
      }
      # Codon identities for the library dwell layers (codon_dwell_options(), S12) and the Pro-Pro stall / Pro-run
      # layers (codon_bias_options(pp_stall, pro_run), S13), only when they are active.
      assign(paste0("seq_codons_", region),
             if (add_sequence_bias && ((exists("codon_dwell", inherits = FALSE) && !is.null(codon_dwell)) ||
                                       s13_needs_codons() ||
                                       (exists("dwell_terms_run", inherits = FALSE) && !is.null(dwell_terms_run)))) {
               translate_orf_seq(region_ranges, simGenome["genome"], is.sorted = TRUE, as = "codon",
                                 return.as.list = TRUE)
             })
      needs_rnase_extension <- !is.null(rnase_bias[["RFP"]]) &&
        (region %in% c("cds", "uorf")) && region_uses_dmn &&
        rnase_kernel_reach(rnase_bias) > 0L
      # A non-DMN libtype sharing this region's (possibly RNase-extended)
      # dt_range never applies rnase_bias itself, so its MN branch in
      # nt_coverage_all_regions() zero-pads its own sample vector by this
      # same reach at both ends of every gene (matching the prefix/original/
      # suffix row layout append_rnase_to_dt()/append_rnase_to_simulated_rpf_
      # table() both produce) instead of contributing invented smeared reads
      # to the flanking positions it doesn't model.
      assign(
        paste0("region_rnase_reach_", region),
        if (needs_rnase_extension) rnase_kernel_reach(rnase_bias) else 0L
      )
      if (needs_rnase_extension) {
        if (is.null(dt_range$genes)) {
          dt_range[, genes := groupings(tile)]
          dt_range[, position := seq_len(.N), by = genes]
        }
        dt_range <- if (exists("fragment_mode") && fragment_mode == "simulated_rpf") {
          append_rnase_to_simulated_rpf_table(dt_range, rnase_bias, models)
        } else {
          append_rnase_to_dt(dt_range, lengths, rnase_bias)
        }
      }
      dt_range[, signal_position := start]


      assign(paste0("seq_alpha_list_", region), alpha_matrix)
      assign(paste0("dt_", region), dt_range)
    }})
}

# Insist on exactly one weight profile before simulating.
#
# load_seq_bias(bias = "all") returns all ten measured libraries stacked in one
# table, which is useful for comparing them in a figure but meaningless as a
# simulation input: there is no way to tell which library a given position should
# follow. Rejecting it here turns what would otherwise be a silently wrong
# simulation into a message that names the alternative.
validate_sequence_profile <- function(seq_bias) {
  if (is.null(seq_bias) || is.null(seq_bias$variable)) return(invisible(NULL))
  profiles <- unique(as.character(seq_bias$variable))
  if (length(profiles) != 1L || anyNA(profiles) || !nzchar(profiles)) {
    stop(
      "seq_bias must contain exactly one named sequence profile. ",
      "Select one with load_seq_bias(bias = 'median') or subset your table; ",
      "bias = 'all' is for inspection, not simulation.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

# Look up a weight for every codon (or amino acid) in a region's actual sequence.
#
# Translation does not run at a constant speed. How long a ribosome dwells over a
# codon depends on how readily the matching tRNA is available, so each codon
# carries its own weight; `tAI` is that lookup table, one positive weight per
# motif. This function reads the region's real sequence out of the genome,
# replaces each motif by its weight, and hands back one weight vector per gene,
# ready to be turned into per-nucleotide weights.
#
# Four positions are treated as motifs of their own, marked by the symbols #, %,
# & and *: the start codon, the one after it, the one before the stop, and the
# stop itself. Initiation and termination are slower and differently regulated
# than elongation, so those positions need weights that are not tied to which
# codon happens to sit there. The symbols only appear if the supplied table
# defines them, so a table without them simply treats those positions normally.
#
# The checks here are deliberately strict and fail rather than guess: a motif
# present in the sequence but missing from the table would otherwise silently
# shift every later weight onto the wrong position.
add_sequence_bias <- function(simGenome, dt_range, tAI, region_ranges, lengths, region) {
  validate_sequence_profile(tAI)
  tAI <- data.table::copy(tAI)
  if (!is.null(tAI$variable)) {
    tAI$variable <- NULL
  }
  if (is.factor(tAI$seqs)) tAI[, seqs := as.character(seqs)]
  if (anyNA(tAI$seqs) || anyDuplicated(tAI$seqs) || anyNA(tAI$alpha) ||
      any(!is.finite(tAI$alpha)) || any(tAI$alpha <= 0)) {
    stop("seq_bias needs exactly one finite, positive alpha value per motif",
         call. = FALSE)
  }
  unique_seqs <- tAI$seqs
  by_AA <- all(nchar(unique_seqs) == 1)
  by_codon <- any(nchar(unique_seqs) == 3)
  if (by_AA) {
    special_symbols <- c("#", "%", "&", "*") %in% unique_seqs
    as_seq <- "AA"
  } else if (by_codon) {
    special_symbols <- c("###", "%%%", "&&&", "***") %in% unique_seqs
    as_seq <- "codon"
  } else stop("Malformed format of tAI table of codon/AA scores")
  message("-- Biasing ", as_seq, " estimators from: ", region)

  seqs <- translate_orf_seq(region_ranges, simGenome["genome"], is.sorted = TRUE,
                            as = as_seq,
                            start.as.hash = special_symbols[1], startp1.as.per = special_symbols[2],
                            stopm1.as.amp = special_symbols[3], return.as.list = TRUE)
  missing_motifs <- setdiff(unique(unlist(seqs, use.names = FALSE)), tAI$seqs)
  if (length(missing_motifs)) {
    stop("seq_bias does not contain every ", as_seq, " found in the ", region,
         " sequences (missing: ", paste(head(missing_motifs, 10), collapse = ", "),
         "). Alpha values would be assigned to the wrong positions.", call. = FALSE)
  }
  dt_range[, position := seq_len(.N), by = genes]
  tAI_short <- tAI[, c("seqs", "alpha")]
  tAI_merged <- data.table::merge.data.table(data.table(seqs = unlist(seqs, use.names = FALSE)),
                                             tAI_short, by = "seqs", sort = FALSE)
  # Create the alpha matrix for region
  seq_alpha <- tAI_merged$alpha[!is.na(tAI_merged$alpha)]
  if (length(seq_alpha) != sum(lengths) / 3) {
    stop("seq_bias contains missing alpha values for motifs in the ", region,
         " sequences.", call. = FALSE)
  }
  # One weight per codon, but dt_range has one row per nucleotide, so every third
  # row names the gene that codon belongs to.
  seq_alpha <- split(seq_alpha, dt_range$genes[c(T, F, F)])
  # Tell sim_sequence_bias() whether the first weight of each gene is the start
  # codon's own position weight or just the weight of the codon ATG. Only the
  # former is restored after the smoothing (see there).
  attr(seq_alpha, "start_codon_marked") <- special_symbols[1]
  # seq_lengths <- lengths / 3
  # if (any(seq_lengths != as.integer(lengths/3))) stop("Mismatch of seqlength and divisor")
  # seq_length_max <- max(seq_lengths)
  # seq_alpha_max <- lapply(seq_alpha, function(x)
  #   c(x, rep(1e-24, length.out = seq_length_max - length(x))))
  # alpha_matrix <- t(matrix(unlist(seq_alpha_max, F, F), nrow = seq_length_max))
  seq_alpha
}


apply_autocorrelation_kernel <- function(signal, kernel) {
  if (!is.numeric(kernel) || !length(kernel) || length(kernel) %% 2L != 1L ||
      any(!is.finite(kernel) | kernel < 0) || !any(kernel > 0)) {
    stop("Numeric auto_correlation must be an odd, non-negative kernel")
  }
  radius <- (length(kernel) - 1L) %/% 2L
  lags <- seq.int(-radius, radius)
  vapply(seq_along(signal), function(i) {
    positions <- i + lags
    keep <- positions >= 1L & positions <= length(signal)
    sum(signal[positions[keep]] * kernel[keep]) / sum(kernel[keep])
  }, numeric(1))
}

# Build the per-nucleotide weights that decide where reads land inside a region.
#
# The biology this walks through, in order. A ribosome does not sit evenly along a
# transcript: it lingers at some codons and hurries past others, so each codon
# attracts a different amount of signal. That is what `alpha_matrix` holds -- one
# weight per codon, larger meaning more signal. Four things then happen to those
# weights, and each has a physical reason:
#
#   1. Neighbouring codons influence each other. A ribosome covers roughly 30
#      nucleotides, so what is happening a few codons away is not independent of
#      the A-site. `seq_acf` spreads each codon's weight onto its neighbours.
#   2. The ribosome steps one whole codon at a time, so signal piles up on one
#      nucleotide of each triplet and not on the other two. The weights move from
#      codon level to nucleotide level as (weight, 0, 0), the ideal triplet
#      translocation pattern. This is what makes the 3-nt periodicity of
#      Ribo-seq.
#   3. RNase does not cut at exactly the same place every time. A read's signal
#      therefore lands slightly before or after where the ribosome actually was,
#      spread over a few neighbouring positions. `rnase_acf` is that spread.
#   4. All of the above only redistributes signal; it must not create or destroy
#      any. The last step rescales each region back to its original mean.
#
# Returns one numeric vector per region, used as the Dirichlet concentration
# (alpha) when the region's read budget is distributed over its positions.
#
# A warning about `seq_acf`, because its meaning depends on its TYPE:
#   * a numeric vector is used directly as kernel weights. A single number is
#     therefore a kernel of width one, which averages each position with itself
#     and changes nothing -- `seq_acf = 9` does NOT mean "9 codons each side".
#   * an unevaluated expression (what `shapes(9)` returns) is evaluated below,
#     and only that branch also applies the rescaling in step 1b.
# The rnase_acf default has to match simNGScoverage()'s rnase_bias default,
# because that is the value every normal call passes in. Two different defaults
# for the same quantity are a trap: a script calling this function directly
# would get a different amount of smearing than the simulation it is meant to
# mirror, with nothing in the output to show it.
# Peaky-library power on codon weights; state_factor (dwell_terms path: the library's start / stop states and ramps,
# consensus x library draw) is divided out before the power and multiplied back after, so only the elongation contrast
# is sharpened. The powered elongation part is rescaled to its own mean before the states go back on, so the start /
# stop peaks keep their height relative to the CDS interior (without it, mean(e^p) > mean(e)^p lowers every state
# relative to the interior; review carina-claude 20261216 point A).
peaky_weights <- function(x, peaky_power, state_factor = NULL) {
  if (peaky_power == 1) return(x)
  if (!is.null(state_factor) && length(state_factor) == length(x)) {
    e <- x / state_factor
    ep <- e^peaky_power
    ep * (mean(e) / mean(ep)) * state_factor
  } else x^peaky_power
}

sim_sequence_bias <- function(ideal_coverage, lengths, alpha_matrix,
                              seq_acf = 9, rnase_acf =
                                c(0.5, 2, 1, 10, 2, 1, 0.5), region = "cds",
                              codon_factors = NULL, peaky_power = 1, codons = NULL, a_shift = 1L,
                              study = NULL, layers = NULL) {
  # The start codon's weight says how often a decoding site sits on the start
  # codon itself. For an A-site table that is almost never, because initiation
  # places the start codon in the P site, not the A site. The chain below cannot
  # keep such a single-codon dip: the sharpening and the 19-codon smoothing fill
  # it from its neighbours, above all from the initiation peak on the very next
  # codon. Measured in a 300-gene run, the start codon came out at about twice
  # the ordinary level, against 0.03 times in a real human library. So its ratio to
  # an ordinary codon is recorded here and imposed again at the very end. The end
  # and not just after the smoothing, because the table value was measured from
  # real reads and therefore already contains the real RNase blur; letting the
  # RNase step blur it a second time would leak the initiation peak back in.
  # Only the start codon is treated this way. The initiation peak and the codons
  # after it come out close to real data through the chain as it is.
  start_ratio <- NULL
  cb_peaks <- codon_bias_options()
  # Unified dwell model weights (add_dwell_terms_bias()): states, context and Pro-Pro terms are in the weights, so
  # sharpening, smoothing, start / stop ratios and the S13 Pro layers are off on this path (PLAN D-a, D-b; the run-level
  # message is dwell_terms_check_options()).
  udm <- !is.null(alpha_matrix) && isTRUE(attr(alpha_matrix, "dwell_terms"))
  if (udm) { cb_peaks$start_ratio <- NULL; cb_peaks$stop_ratio <- NULL }
  # Codon (1-based, in the weight vector) that carries the start / stop value. The weight vector is indexed by the
  # decoding site: the A site when a_shift = 0 (site_reference "a_site", e.g. the geometry bank), else the P site.
  # The table's own start-codon dip belongs on the start codon itself (codon 1). The explicit peaks are ribosomes:
  # an initiating ribosome has the start codon in the P site, so its A site is codon 2; a terminating ribosome has
  # the stop codon in the A site, so its P site is the last sense codon (2026-12-09: the peaks sat one codon off,
  # start-peak offset 15 nt vs stop-peak 12 nt for 28 nt reads; real data 12 / 12).
  start_site <- 1L
  stop_back <- if (isTRUE(a_shift == 0L)) 0L else 1L
  if (!is.null(alpha_matrix) && !is.null(cb_peaks$start_ratio)) {
    # explicit initiation peak (codon_bias_options(start_ratio)): the same imposition, with the user's ratio
    start_ratio <- rep(cb_peaks$start_ratio, length(alpha_matrix))
    start_site <- if (isTRUE(a_shift == 0L)) 2L else 1L
  } else if (!is.null(alpha_matrix) &&
      isTRUE(attr(alpha_matrix, "start_codon_marked"))) {
    start_ratio <- vapply(alpha_matrix, function(a) {
      n <- length(a)
      if (n < 5L) return(NA_real_)
      a[1L] / stats::median(a[-c(1L, 2L, n - 1L, n)])
    }, numeric(1))
  }
  if (!is.null(alpha_matrix)){
    # res <- as.data.table(t(alpha_matrix))
    res <- alpha_matrix
    alpha_means <- unlist(lapply(alpha_matrix, mean), use.names = FALSE)
  } else {
    res <- lapply(lengths, function(x) eval(ideal_coverage))
    alpha_means <- rep(mean(res[[1]]), length(res))
  }
  # Step 1: smear each codon's weight onto its neighbouring codons (not on the dwell_terms path).
  if (udm) {
  } else if (is.numeric(seq_acf)) {
    res <- lapply(res, apply_autocorrelation_kernel, kernel = seq_acf)
  } else if (!is.null(seq_acf)) { # Higher order auto correlation
    # Step 1b: sharpen the contrast between codons before smearing, so that
    # smearing does not flatten the differences away entirely. Two properties of
    # this step are worth knowing before changing anything here. It raises the
    # weights to a fixed power and then divides by a quantile of themselves, so
    # its effect on the spread depends on the gene; and the quantile is drawn at
    # random on every call, so repeated runs do not produce identical alphas
    # unless the random seed is fixed. Both are deliberate and long-standing.
    if (!is.null(alpha_matrix)) { # Rescale alpha values
      scalers <- unlist(lapply(res, function(x) {
        codon_extreme <- max(x) / median(x)
        codon_variance <- sd(x) / median(x)
        30*(codon_variance / codon_extreme)
      }), use.names = FALSE)

      cb <- codon_bias_options()
      if (cb$sharpen == "fixed") scalers <- rep(1, length(res))
      # S14: one contrast exponent per gene, N(contrast_mean, contrast_sd), drawn per genome.
      if (cb$sharpen == "contrast") scalers <- draw_contrast_exponents(length(res), cb)
      # Scale signal before auto correlation smearing
      power <- if (cb$sharpen == "contrast") 1 else cb$sharpen_power   # contrast mode: the exponent is the gene's own
      res <- lapply(res, function(x) {
        x**power
      })
      quantile <- with_gene_seed(cb, length(res), function(n)
        sample(seq(7, 9), n, TRUE, prob = c(0.4, 0.5, 0.1))/10)
      # Sample number of extreme peaks
      # quants <- unlist(alpha_matrix[, lapply(.SD, function(x) quantile(x, 0.8))],
      #                  use.names = FALSE)
      res <- lapply(seq_along(res), function(x) {
        (res[[x]] /
          (quantile(res[[x]], quantile[x])))**(scalers[x])
      })
    }
    if (any(c("sin","cos") %in% as.character(quote(1)))) stop("Implement me")
    # S14: codon_bias_options(smooth = FALSE) skips the smoothing of codon weights (gene alpha matrices only).
    if (is.null(alpha_matrix) || isTRUE(codon_bias_options()$smooth)) {
      res <- lapply(res, function(alpha_vec)
        eval(seq_acf))
    }
  }
  # Step 1c (opt-in, codon_bias_options(pause_sd > 0)): replicate-shared single-codon pauses, added after the
  # smoothing so the 19-codon window does not erase them. Drawn with a fixed seed so every library of a genome
  # gets the same pauses (t57: real replicates share single-codon structure the simulator lacked).
  # With pause_sharp (S13) the same draws act as sharp pauses: a pause (factor > 1) takes its extra weight from the
  # pause_flank_width neighbouring codons, conserving the local total; dips stay multiplicative.
  if (!is.null(alpha_matrix)) {
    cb <- codon_bias_options()
    if (cb$pause_sd > 0) {
      res <- with_gene_seed(cb, length(res), function(n) lapply(res, function(x) {
        hit <- stats::runif(length(x)) < cb$pause_prob
        m <- ifelse(hit, exp(stats::rnorm(length(x), 0, cb$pause_sd)), 1)
        if (isTRUE(cb$pause_sharp)) {
          sharp_pause_redistribute(x, m, cb$pause_flank_width, cb$pause_flank_take)
        } else x * m
      }))
    }
  }
  # Step 1c2 (opt-in, codon_dwell_options(), port S12): library-specific codon dwell (global context layer + study +
  # library deviation + tissue delta) as one multiplicative factor per codon, then the peaky-library power. Applied
  # after the smoothing, like the pauses, so single-codon effects survive.
  # On the dwell_terms path the power acts on the elongation part only: the start / stop states and ramps (consensus
  # state factor) are divided out before and multiplied back after, so peaky libraries get sharper codon contrast but
  # not sharper start / stop peaks (peaky calibration is on elongation clumping, RUST).
  # The library's state factor is the consensus one times the library's own state / ramp draw (spread table,
  # attr "udm_state" of codon_factors), so the power does not amplify the library's start / stop deviations either.
  sf <- if (udm) attr(alpha_matrix, "state_factor") else NULL
  sf_lib <- if (udm) attr(codon_factors, "udm_state") else NULL
  if (!is.null(alpha_matrix) && (!is.null(codon_factors) || peaky_power != 1)) {
    res <- lapply(seq_along(res), function(i) {
      x <- res[[i]]
      if (!is.null(codon_factors)) {
        if (length(codon_factors[[i]]) != length(x)) stop("codon_factors do not match the codons of gene ", i)
        x <- x * codon_factors[[i]]
      }
      s <- sf[[i]]
      if (!is.null(s) && !is.null(sf_lib) && length(sf_lib[[i]]) == length(s)) s <- s * sf_lib[[i]]
      peaky_weights(x, peaky_power, s)
    })
  }
  # Step 1c3 (opt-in, codon_bias_options(pp_stall, pro_run), port S13): codon-identity pauses after the dwell layers,
  # so the stall takes its reads from the flanks relative to the model weights: Pro-run depletion, then the Pro-Pro
  # stall kernel. a_shift: 1 when position i is the P site, 0 when it is the A site.
  if (!is.null(alpha_matrix) && !is.null(codons)) {
    cb <- codon_bias_options()
    if (udm) { cb$pp_stall <- FALSE; cb$pro_run <- FALSE }
    if (s13_needs_codons(cb)) {
      if (length(codons) != length(res)) stop("codons do not match the genes of the codon weights")
      res <- lapply(seq_along(res), function(i) apply_s13_codon_layers(res[[i]], codons[[i]], a_shift, cb))
    }
  }
  # Steps 1f-1h (opt-in, codon_bias_options(field = residual_field_options(...)), port S14): footprint-GC factor,
  # multi-scale study-shared log-field and the P-site smear kernel, after the pauses so a pause is smeared like real
  # offset heterogeneity smears it. study: the library's study (field part not shared between studies).
  if (!is.null(alpha_matrix)) {
    res <- apply_residual_field(res, codon_bias_options()$field, codons, a_shift, study)
  }
  # Step 1i (opt-in, study_profile_options(), 2026-11-30): hierarchical study / library codon profile, the study
  # factor drawn per study (fixed seed), the library factor from the library's own random stream.
  hier_truth <- NULL
  if (!is.null(alpha_matrix) && !is.null(layers) && !is.null(layers$study_profile)) {
    pl <- apply_profile_layers(res, layers)
    res <- pl$res
    hier_truth <- list(study = pl$study, library = pl$library, study_name = layers$study)
  }
  # Step 1d (opt-in, codon_bias_options(zero_prob > 0)): replicate-shared masked codon sites, drawn after the pauses
  # with seed + 1000 (independent of the pause draws, identical for all libraries of a genome, also when
  # per_genome_draws is FALSE). Applied to all 3 nucleotides of the codon in the cleanup below, after the RNase smearing
  # (which would otherwise leak ~10% of the neighbours' weight back onto the masked site), so the site gets no reads.
  zero_mask <- NULL
  if (!is.null(alpha_matrix)) {
    cb <- codon_bias_options()
    if (cb$zero_prob > 0) {
      cbz <- modifyList(cb, list(per_genome_draws = TRUE, seed = cb$seed + 1000L))
      zero_mask <- with_gene_seed(cbz, length(res), function(n) lapply(res, function(x)
        stats::runif(length(x)) < cb$zero_prob))
    }
  }
  # Step 1e (opt-in, codon_bias_options(tau2 > 0), backclaude E17-S9): replicate-shared multiplicative window variance. One
  # log-normal factor (mean 1, relative variance tau2 of the region) per block of tau2_window nt, drawn per genome with
  # seed + 2000 / 3000 / 4000 (cds / utr5 / utr3; independent of the codon pause and zero draws, identical for all libraries
  # of a genome, also when per_genome_draws is FALSE), applied to the final per-nucleotide weights below.
  tau2_blocks <- NULL
  cbt <- codon_bias_options()
  tau2_r <- switch(region, cds = cbt$tau2[["cds"]], leader = cbt$tau2[["utr5"]], trailer = cbt$tau2[["utr3"]], 0)
  if (tau2_r > 0) {
    sdl <- sqrt(log1p(tau2_r))
    cbz <- modifyList(cbt, list(per_genome_draws = TRUE,
                                seed = cbt$seed + c(cds = 2000L, leader = 3000L, trailer = 4000L)[[region]]))
    tau2_blocks <- with_gene_seed(cbz, length(res), function(n) lapply(seq_len(n), function(i)
      exp(stats::rnorm(ceiling((max(lengths[i], if (!is.null(alpha_matrix)) 3L * length(alpha_matrix[[i]])) + 2L * cbt$tau2_window) / cbt$tau2_window), 0, sdl) - sdl^2 / 2)))
  }
  # Step 2: move from one weight per codon to one weight per nucleotide. The
  # ribosome translocates a whole codon at a time, so all of a codon's weight is
  # placed on its first nucleotide and the other two are left at zero. Reading
  # across a transcript this gives the (1, 0, 0) pattern that produces Ribo-seq's
  # 3-nt periodicity.
  if (!is.null(alpha_matrix)) { # Codon to NT level
    res <- lapply(res, function(x) {
      weights_per_nucleotide <- rep(x, each = 3)
      weights_per_nucleotide[seq(weights_per_nucleotide) %% 3 %in% c(2,0)] = 0
      weights_per_nucleotide
    })
  }


  # Step 3: spread each position's weight onto its immediate neighbours, because
  # the enzyme cuts slightly before or after the ribosome's true position. The
  # weights are applied centred, which is why an even number of them has no
  # middle and would shift the whole profile by one nucleotide (see
  # validate_rnase_bias()). The zero padding lets the first and last real
  # positions be smeared like any other instead of being cut short.
  if (!is.null(rnase_acf)) { # Lower order auto correlation
    edge_padding <- rep(0, length(rnase_acf) - 1)
    res <- lapply(res, function(x) {
      rolling_weighted_sum(c(edge_padding, x, edge_padding), rnase_acf)
    })
  }
  # Step 3b (opt-in, frame_variation_options(), 2026-11-30): gene-level frame-share variation, a share of each gene's
  # site signal moved by one nucleotide.
  if (!is.null(alpha_matrix) && !is.null(layers) && !is.null(layers$frame)) {
    fs <- draw_frame_shifts(length(res), layers$frame, layers$region)
    res <- lapply(seq_along(res), function(i) apply_frame_shift(res[[i]], fs$total[i]))
    hier_truth$frame <- fs
  }
  # Step 4: restore the scale. Smearing moved signal around; rescaling to the
  # original mean makes sure it neither created nor destroyed any. Exact zeros
  # are then nudged to a tiny positive number, because a Dirichlet concentration
  # of zero is not a valid parameter -- it would assert that a position can never
  # receive a read, which is stronger than "very unlikely" and is not what a
  # weight of zero is meant to say here.
  # Cleanup
  res <- lapply(seq_along(res), function(i) {
    codon_ac_rnase_alphas <- res[[i]]
    codon_ac_rnase_alphas <- codon_ac_rnase_alphas[!is.na(codon_ac_rnase_alphas)]
    if (!is.null(start_ratio) && is.finite(start_ratio[i])) {
      # The vector is the gene's nucleotides plus the RNase margin on both
      # sides, so the start codon's first nucleotide sits just past the margin.
      # Ordinary codons are compared on their first nucleotide, where step 2
      # put their weight.
      n_codons <- length(alpha_matrix[[i]])
      margin <- (length(codon_ac_rnase_alphas) - 3L * n_codons) %/% 2L
      ordinary <- margin + 1L + 3L * seq.int(2L, n_codons - 3L)
      codon_ac_rnase_alphas[margin + 1L + 3L * (start_site - 1L)] <- start_ratio[i] *
        stats::median(codon_ac_rnase_alphas[ordinary])
    }
    if (!is.null(cb_peaks$stop_ratio) && !is.null(alpha_matrix) && length(alpha_matrix[[i]]) >= 5L) {
      # termination peak (codon_bias_options(stop_ratio)): the site weight of the terminating ribosome's decoding
      # codon (the stop codon for an A-site vector, the last sense codon for a P-site vector; first nt) relative to
      # the median ordinary codon, as the start codon above
      n_codons <- length(alpha_matrix[[i]])
      margin <- (length(codon_ac_rnase_alphas) - 3L * n_codons) %/% 2L
      ordinary <- margin + 1L + 3L * seq.int(2L, n_codons - 3L)
      codon_ac_rnase_alphas[margin + 1L + 3L * (n_codons - 1L - stop_back)] <- cb_peaks$stop_ratio *
        stats::median(codon_ac_rnase_alphas[ordinary])
    }
    if (!is.null(zero_mask)) {
      n_codons <- length(alpha_matrix[[i]])
      margin <- (length(codon_ac_rnase_alphas) - 3L * n_codons) %/% 2L
      first <- margin + 1L + 3L * (which(zero_mask[[i]]) - 1L)
      # all three nucleotides of the codon: reads are counted per codon site (sum of its 3 nt), and off-frame reads
      # (frame bias, RNase smearing) land on the codon's 2nd and 3rd nucleotide
      codon_ac_rnase_alphas[c(first, first + 1L, first + 2L)] <- 0
    }
    # Opt-in mappability mask (mappability_options(), 2026-11-30): sites whose P-site k-mer is not unique get no
    # reads; a gene without any mappable site keeps its weights.
    if (!is.null(layers$nt_mask)) {
      m <- layers$nt_mask[[i]]
      if (length(m) != length(codon_ac_rnase_alphas)) stop("mappability mask does not match the sites of gene ", i, ": ", length(m), " vs ", length(codon_ac_rnase_alphas))
      if (all(m)) {
        warning("mappability: gene ", i, " has no uniquely mappable site; left unmasked", call. = FALSE)
      } else if (any(m)) codon_ac_rnase_alphas[m] <- 0
    }
    if (!is.null(tau2_blocks)) {
      n_nt <- if (!is.null(alpha_matrix)) 3L * length(alpha_matrix[[i]]) else lengths[i]
      margin <- max((length(codon_ac_rnase_alphas) - n_nt) %/% 2L, 0L)
      blk <- (seq_along(codon_ac_rnase_alphas) - margin - 1L) %/% cbt$tau2_window
      codon_ac_rnase_alphas <- codon_ac_rnase_alphas * tau2_blocks[[i]][pmax(blk, 0L) + 1L]
    }
    codon_ac_rnase_alphas <- codon_ac_rnase_alphas * (alpha_means[i] / mean(codon_ac_rnase_alphas))
    codon_ac_rnase_alphas[codon_ac_rnase_alphas == 0] <- 1e-24
    return(codon_ac_rnase_alphas)
  })
  if (!is.null(hier_truth)) attr(res, "layer_truth") <- hier_truth
  return(res)
}

#' Fetch internal sequence bias tables
#'
#' Translation does not run at a constant speed: a ribosome dwells longer over
#' some codons than others. These tables give one weight per sequence motif,
#' measured from ten real human Ribo-seq libraries, and are used as the
#' Dirichlet concentration that decides how strongly a position attracts reads.
#'
#' The tables are read from files named
#' \code{paste0(type, "_bias_", shift, "_estimates_human.csv")} in \code{dir}.
#' @param type character, default "AA". How finely the sequence is described.
#' \code{"codon"} gives one weight per triplet; \code{"AA"} pools the triplets
#' that code for the same amino acid, which is steadier when a library is small
#' but cannot distinguish synonymous codons. \code{"aa_codon"} (the table of
#' \code{simNGScoverage(seq_bias = "AUTO")} until 2026-12-16; now only with
#' \code{options(coverageSim.dwell_terms = FALSE)}, see \code{\link{load_dwell_terms}}) is codon level
#' built as amino-acid effect + codon-within-amino-acid deviation: every codon
#' gets the weight of its amino acid from the \code{"AA"} table times
#' \code{exp(d)}, where \code{d} is the codon's log weight in the \code{"codon"}
#' table minus the mean log weight of its synonymous codons (stop codons count
#' as one amino acid "*"). So the amino-acid-level effects (e.g. the acidic D / E
#' A-site effect) stay those of the \code{"AA"} table (geometric mean of the
#' synonymous codons), synonymous codons differ as in the codon table, and the
#' start / start + 1 / stop - 1 markers keep their \code{"AA"} weights
#' (\code{"###"}, \code{"\%\%\%"}, \code{"&&&"}).
#' @param shift character, default "p-site". Alternative: "a-site". Which site
#' inside the ribosome the weights were referenced to. The P-site holds the
#' growing peptide chain and the A-site receives the incoming tRNA; they sit one
#' codon apart, so a table referenced to one site is displaced by three
#' nucleotides if used as though it were referenced to the other. Match this to
#' wherever the simulation places its reads.
#' @param dir Directory with sequence biases, default is internal path
#' predefined estimators: system.file(package = "coverageSim", "extdata")
#' @param bias The default, \code{"median"}, calculates the motif-wise median
#' of the alpha values in libraries R1--R10. Alternatively, use one profile
#' name (e.g. "R2"), one of the aliases "start_codon" (R2), "stop_codon"
#' (R1), and "similar" (R10), or \code{"all"} to load every profile for
#' inspection. Select one profile before passing a table loaded with
#' \code{bias = "all"} to \code{simNGScoverage()}.
#' @return a data.table of bias per sequence motif
#' @export
#' @examples
#' load_seq_bias()
#' load_seq_bias(type = "codon")
#' load_seq_bias(type = "aa_codon", shift = "a-site")
#' load_seq_bias(bias = "all")
# The three aliases name the feature each library shows most strongly: R2 a
# pronounced start-codon peak, R1 a pronounced stop-codon one, R10 the least
# distinctive of the ten. "all" is rejected downstream by
# validate_sequence_profile(), since a simulation cannot follow ten profiles at
# once.
load_seq_bias <- function(type = "AA", shift = "p-site",
                          dir = system.file(package = "coverageSim", "extdata"),
                          bias = "median") {
  stopifnot(type %in% c("AA", "codon", "aa_codon"))
  stopifnot(shift %in% c("p-site", "a-site"))
  if (!is.character(bias) || length(bias) != 1L || is.na(bias) || !nzchar(bias)) {
    stop("bias must be one profile name, alias, or 'all'", call. = FALSE)
  }
  shift <- gsub("-", "_", shift)
  read_table <- function(type) fread(file.path(dir, paste0(type, "_bias_", shift, "_estimates_human.csv")))
  select_profile <- function(dt) {
    if (bias == "all") return(dt)
    if (bias == "median") return(median_sequence_profile(dt))
    aliases <- c(start_codon = "R2", stop_codon = "R1", similar = "R10")
    profile <- if (bias %in% names(aliases)) unname(aliases[[bias]]) else bias
    if (!profile %in% dt$variable) {
      stop(
        "Unknown bias profile: ", bias, ". Choose one of: ",
        paste(c("median", names(aliases), unique(dt$variable), "all"), collapse = ", "),
        call. = FALSE
      )
    }
    dt[variable == profile, ]
  }
  # aa_codon: the chosen profile (or median) of each table first, then composed, so the amino-acid level is exactly
  # that of the "AA" table
  if (type == "aa_codon") return(aa_codon_profiles(select_profile(read_table("AA")), select_profile(read_table("codon"))))
  select_profile(read_table(type))
}

# Codon-level weights = amino-acid weight x codon-within-amino-acid deviation, per profile (R1..R10), from an AA and
# a codon table in load_seq_bias() format (load_seq_bias(type = "aa_codon")). Sense and stop codons: alpha_AA(aa) *
# exp(log alpha_codon - mean over the synonymous codons of log alpha_codon); markers ###, %%%, &&& take the AA table's
# #, %, & weights. One row per codon of the codon table (64 codons + 3 markers).
aa_codon_profiles <- function(aa, codon) {
  aa <- data.table::as.data.table(aa); codon <- data.table::copy(data.table::as.data.table(codon))
  markers <- c("###" = "#", "%%%" = "%", "&&&" = "&")
  code <- Biostrings::GENETIC_CODE
  codon[, aa_seq := ifelse(seqs %in% names(markers), markers[seqs], unname(code[seqs]))]
  if (anyNA(codon$aa_seq)) stop("codon table has motifs that are neither codons nor markers", call. = FALSE)
  codon[, dev := ifelse(seqs %in% names(markers), 0, log(alpha) - mean(log(alpha))), by = .(variable, aa_seq)]
  codon[aa, aa_alpha := i.alpha, on = c("variable", aa_seq = "seqs")]
  if (anyNA(codon$aa_alpha)) stop("AA table lacks amino acids or profiles of the codon table", call. = FALSE)
  codon[, .(variable, seqs, alpha = aa_alpha * exp(dev))]
}

# Combine the ten measured libraries into one representative weight table.
#
# The bundled codon and amino-acid weights were measured from ten real human
# Ribo-seq libraries, R1 to R10. Any single one of them carries that experiment's
# own quirks -- one has a pronounced start-codon peak, another an unusual stop
# signal. Taking the median per motif keeps what the libraries agree on and drops
# what only one of them shows, which is what makes it a sensible default.
#
# The median is taken motif by motif, so the result is not any one library but a
# consensus. All ten must be present and describe the same motifs, or the
# comparison would be between different things; that is what the checks enforce.
median_sequence_profile <- function(profiles) {
  required_profiles <- paste0("R", seq_len(10L))
  selected <- profiles[variable %in% required_profiles]
  if (!setequal(unique(selected$variable), required_profiles)) {
    stop("Median sequence bias requires profiles R1 through R10", call. = FALSE)
  }
  if (anyNA(selected$seqs) || anyNA(selected$alpha) ||
      any(!is.finite(selected$alpha)) || any(selected$alpha <= 0)) {
    stop("Sequence-bias alpha values must be finite and positive", call. = FALSE)
  }
  support <- selected[, .N, by = .(variable, seqs)]
  if (any(support$N != 1L)) {
    stop("Each sequence motif must occur once in every profile", call. = FALSE)
  }
  motif_support <- support[, .N, by = seqs]
  if (any(motif_support$N != length(required_profiles))) {
    stop("Profiles R1 through R10 must contain the same sequence motifs", call. = FALSE)
  }
  motif_order <- unique(selected$seqs)
  result <- selected[, .(alpha = stats::median(alpha)), by = seqs]
  result <- result[match(motif_order, seqs)]
  result[, variable := "median"]
  data.table::setcolorder(result, c("variable", "seqs", "alpha"))
  result[]
}

# Give each gene a margin at both ends so RNase smearing has somewhere to go.
#
# The smearing spreads a position's signal onto its neighbours. Near a gene's
# first and last nucleotide some of those neighbours lie outside the gene, and
# without room for them the outermost positions would be smeared with less signal
# than the rest and end up artificially quiet. Adding as many extra positions at
# each end as the kernel reaches lets every real position be treated alike.
append_rnase_to_dt <- function(dt_range, lengths, rnase_bias) {
  gene_split_sites_end <- cumsum(lengths)
  gene_split_sites_start <- c(1, (gene_split_sites_end + 1)[-length(lengths)])
  gene_split_sites <- sort(c(gene_split_sites_start, gene_split_sites_end))
  rnase_reach <- rnase_kernel_reach(rnase_bias)
  gene_split_sites <- rep.int(gene_split_sites, rnase_reach)
  new_index_map <- sort(c(seq.int(nrow(dt_range)), gene_split_sites))
  dt_range <- dt_range[new_index_map, ]
  # Extend each gene by the RNase reach at its 5' and 3' end, in transcript
  # direction: genomic coordinates run backwards along minus-strand genes.
  extension <- seq.int(rnase_reach, 0L)
  direction <- function(strand) data.table::fifelse(strand == "-", -1L, 1L)
  dt_range[position == 1, start := start - direction(strand) * extension]
  dt_range[dt_range[, .I[position == max(position)], by = genes]$V1,
           start := start + direction(strand) * rev(extension)]
  dt_range[, end := start]
  return(dt_range)
}

#' Get shape function
#'
#' Returns a quoted expression describing the codon-level smoothing applied
#' along a gene: a rolling window (\code{autocor_window()}, width
#' \code{2*i + 1}, its \code{max.lag} argument) that averages each codon's
#' weight with those of its neighbours.
#'
#' What this represents is ribosome queuing. A ribosome that is slow to leave a
#' codon holds up the ones behind it, so a single slow position raises the
#' occupancy of the positions around it rather than only its own. The window
#' therefore couples positions by \emph{distance}: a codon \code{d} places away
#' contributes with weight \code{1 / (d + 1)^1.5}. It never sees which codons
#' they are, so it models nothing that depends on codon identity -- in
#' particular not any effect of two nearby codons being read by the same tRNA,
#' which would need a table over codon pairs rather than one weight per codon.
#'
#' Because of that distance penalty the nominal width matters far less than it
#' looks. Measured on an independently drawn weight vector, the lag-1
#' correlation it produces is 0.67 for \code{i = 3}, \code{i = 9} and
#' \code{i = 20} alike, against 0.15 with the smoothing switched off: positions
#' beyond about three codons carry too little weight to change the result.
#' @param i integer, default 9 (the same default \code{simNGScoverage()}
#'  itself uses). Half-width of the smoothing window (the full window is
#'  \code{2*i + 1} codons). Raising it above about 3 has little further effect.
#'  Larger \code{i} matters most for sparsely sampled genes: at low read depth
#'  it increases how much reads cluster into a few positions rather than
#'  spreading out (higher skew and peak-to-median ratio), while at high read
#'  depth the effect is negligible. \code{i = 0} disables only this smoothing
#'  step; codon bias and RNase-kernel processing elsewhere in the pipeline
#'  still apply, so this alone does not produce a fully uniform coverage model.
#' @return a quote object to be evaluated inside the coverage function, or
#'  NULL when \code{i = 0}.
#' @export
shapes <- function(i = 9) {
  if (i == 0) return(NULL)
  bquote(autocor_window(alpha_vec, .(i), padding.rm = T))
}

# Sequence lengths for SAM/BAM headers: use the reference FASTA where the
# annotation carries none (a TxDb built from a GTF has NA lengths).
# Recover chromosome lengths that the annotation did not carry.
#
# An alignment file has to declare how long each reference sequence is, but a
# TxDb built from a GTF often does not know: a GTF describes features, not the
# genome they sit on. The FASTA index does know, so the missing lengths are
# filled in from there. Names the FASTA does not have are left as they are rather
# than guessed.
fill_missing_seqlengths <- function(seqinfo, fasta_file) {
  lengths <- GenomeInfoDb::seqlengths(seqinfo)
  missing <- is.na(lengths) | lengths <= 0L
  if (!any(missing)) return(seqinfo)
  index <- Rsamtools::scanFaIndex(fasta_file)
  reference <- stats::setNames(GenomicRanges::width(index),
                               as.character(GenomicRanges::seqnames(index)))
  fill <- names(lengths)[missing]
  known <- fill %in% names(reference)
  lengths[fill[known]] <- reference[fill[known]]
  GenomeInfoDb::Seqinfo(GenomeInfoDb::seqnames(seqinfo), unname(lengths),
                        GenomeInfoDb::isCircular(seqinfo),
                        GenomeInfoDb::genome(seqinfo))
}

#' Codon-bias options of the simulator (sequence-bias step of simNGScoverage)
#'
#' Set with \code{options(coverageSim.codon_bias = list(...))}; unset fields keep the defaults, which reproduce the
#' original behaviour. backclaude t57 (2026-11-19) found that the original per-gene sharpening makes the simulated
#' expectation differ from the A-site table in a replicate-shared way (false density flags on null genes) and that
#' simulated replicates share less single-codon structure than real ones; \code{codon_bias_preset("t57")} turns on
#' the proposed alternative. backclaude t63 validated the preset values (pause_sd 1.2, pause_prob 0.45: replicate codon
#' r 0.52-0.53 at 600-1200 P-sites vs real 0.45-0.54; false density flags 4.0 / 2.6\% vs the TRUE simulated alphas).
#' Truth checks must use the alpha vectors the simulator used (they include the pauses), not the global A-site table;
#' the pauses are drawn with \code{seed} over the whole gene set, so they depend on gene order and count.
#' @param sharpen "per_gene" (original: exponent scaled per gene by its codon spread) or "fixed" (one exponent).
#' @param sharpen_power numeric, power applied to the codon weights before sharpening (original 1.25).
#' @param per_genome_draws logical, draw the per-gene quantile (and pauses) once per genome with \code{seed}, so all
#'  libraries share them; FALSE (original) draws per library from the session RNG.
#' @param pause_sd numeric, sd of the log pause factor per codon (0 = no pauses, original).
#' @param pause_prob numeric, fraction of codons that get a pause factor.
#' @param zero_prob numeric in [0, 1), probability that a codon site is masked (alpha ~ 0, i.e. no reads) in ALL
#'  libraries of a genome (0 = off, original). Drawn per genome with \code{seed + 1000} (independent of the pause draws,
#'  identical across libraries) and applied after the pauses. Unlike \code{dmn_zero_inflation}, which masks each library
#'  independently, this keeps replicate agreement (backclaude t77). Needs a gene alpha matrix (codon-level bias).
#' @param tau2 replicate-shared relative variance of the per-window expectation (backclaude E17-S9; 0 = off, original).
#'  A single number applies to all regions, or a named vector with \code{cds}, \code{utr5}, \code{utr3} (missing names = 0).
#'  Human values (E7/A, E10/C): CDS 0.026 (deep) / 0.039 (mid), 5'UTR 0.15-0.19, 3'UTR 0.25-0.45; the simulator itself
#'  needs about 1.5-2x the human value to pass the same band. One log-normal factor (mean 1, relative variance
#'  \code{tau2}) per block of \code{tau2_window} nt, identical in all libraries of a genome (drawn with \code{seed} + 2000 /
#'  3000 / 4000 per region, independent of the codon pause and zero draws), applied to the final per-nucleotide weights.
#'  Window-aligned estimators recover \code{tau2}; windows straddling two blocks see about half of it.
#' @param tau2_window block length in nt of the shared factor, default 90 (30 codons, the window of the density test).
#' @param pause_sharp logical (S13; FALSE = original). TRUE makes every pause of \code{pause_sd} a sharp single-codon
#'  change that conserves the local total: a pause with factor m > 1 gains (m - 1) x its weight, which its
#'  \code{pause_flank_width} neighbours on each side give in proportion to their weights, so a peak has depleted flanks
#'  as in real data (M16-acf: residual log density -0.14 / +0.10 / -0.09 at Pro-Pro stall offsets -1 / 0 / +1). Dips
#'  (m < 1) stay multiplicative. FALSE multiplies the codon only. With dense pauses (pause_prob 0.5-0.9) the take cap
#'  shrinks the codon-level variance and raises the autocorrelation at lags 2-10; meant for sparse pauses.
#' @param pause_flank_width integer >= 1, number of neighbouring codons on each side that feed a sharp pause.
#' @param pause_flank_take numeric in (0, 1], the largest fraction of its flanks' total weight one sharp pause can take.
#' @param pp_stall logical (S13; FALSE = original), the Pro-Pro stall kernel: a codon whose P site follows a Pro (E
#'  site) and is a Pro, with a non-Pro A site, takes \code{pp_stall_take} of the weight of each neighbour (P-site
#'  offsets -w..-1, +1..+w) and is then multiplied by \code{pp_stall_peak}. Needs codon identities (codon-level
#'  \code{seq_bias}); applied after the library codon dwell layers of \code{\link{codon_dwell_options}}.
#' @param pp_stall_take numeric, even length 2w: the fraction each flank gives, ordered -w..-1, +1..+w. Default
#'  c(0.20, 0.10), calibrated so that simulated reads reproduce the real residual profile (M16-acf: -0.14 / +0.10 /
#'  -0.09 at offsets -1 / 0 / +1; simulated -0.14 / +0.10 / -0.09 with \code{codon_bias_preset("human")}, 1,000 genes at
#'  30,000 reads). The direct translation 1 - exp(c(-0.14, -0.09)) = c(0.13, 0.09) gives only -0.08 / -0.08 on the flanks,
#'  because the RNase blur of the simulator spreads part of the loss onto the next codons.
#' @param pp_stall_peak numeric > 0, extra multiplier on the stall codon (1 = pure redistribution). Default 0.9: the
#'  real peak gains less than its flanks lose (residual +0.10 vs -0.14 / -0.09), so the local total is not fully kept.
#' @param pro_run logical (S13; FALSE = original), Pro-run depletion: the codon whose P site has nP Pro codons in P-site
#'  +-2 gets \code{pro_run_factor[nP]}.
#' @param pro_run_factor named numeric (names = Pro counts). Default: nP 3 0.766, 4-5 0.45 = exp(-0.266) / exp(-0.799),
#'  the real minus additive-dwell-model log density by Pro count relative to nP = 0 (M16, m16_repeats/raw_pro.R:
#'  observed 0 -0.28, 1 -0.32, 2 -0.44, 3 -0.64, 4-5 -1.18; model -0.09 .. -0.20). Add "2" = 0.90 for the milder nP = 2.
#' @param contrast_mean,contrast_sd numeric (S14), used when \code{sharpen = "contrast"}: every gene raises its codon
#'  weights to its own exponent N(contrast_mean, contrast_sd^2) (floored at 0.05; \code{sharpen_power} is not used),
#'  drawn per genome with \code{seed} + 5000, instead of the original per-gene sharpening (which is set by the codon
#'  spread of the gene and too strong: S13-check, 13 of 20-27\% false table-E flags). Real data (Fable review
#'  hypothesis 7, peek7): per-gene slope of log O on log E median 1.03, 5-95\% 0.82-1.31.
#' @param smooth logical (S14; TRUE = original), apply the \code{seq_acf} smoothing of the codon weights. FALSE leaves
#'  the autocorrelation to the residual field and the smear kernel of \code{field}.
#' @param field list of \code{\link{residual_field_options}} arguments (S14): multi-scale study-shared log-field,
#'  P-site smear kernel applied after the pauses, footprint-GC bias. Default \code{list()} = all off.
#' @param start_ratio,stop_ratio numeric > 0 or NULL (default NULL = the weight of the \code{seq_bias} table). Initiation and
#'  termination peaks: the site weight of an initiating / terminating ribosome relative to the median ordinary codon.
#'  It sits on that ribosome's decoding-site codon: with an A-site weight track (\code{site_reference = "a_site"},
#'  e.g. the geometry bank) the codon after the start codon and the stop codon; with a P-site track the start codon
#'  and the last sense codon (start codon in the P site, stop codon in the A site),
#'  imposed on the final per-nucleotide weights (after smoothing, pauses and RNase smear, which would otherwise fill
#'  them in). The bundled table is the motif-wise median of ten libraries; the stop codon (\code{*}) comes out at 0.1 x
#'  an ordinary codon (stop-codon P-site dip), so without \code{stop_ratio} the simulated coverage has no termination
#'  peak. \code{codon_bias_preset("human_v2")} sets both. Needs a gene alpha matrix (codon-level bias).
#' @param seed integer seed for the per-genome draws.
#' @return a list of options
#' @export
codon_bias_options <- function(sharpen = "per_gene", sharpen_power = 1.25, per_genome_draws = FALSE,
                               pause_sd = 0, pause_prob = 1, zero_prob = 0, tau2 = 0, tau2_window = 90L,
                               pause_sharp = FALSE, pause_flank_width = 1L, pause_flank_take = 0.5,
                               pp_stall = FALSE, pp_stall_take = c(0.20, 0.10), pp_stall_peak = 0.9,
                               pro_run = FALSE, pro_run_factor = c(`3` = 0.766, `4` = 0.45, `5` = 0.45),
                               contrast_mean = 1.03, contrast_sd = 0.15, smooth = TRUE, field = list(), seed = 1L,
                               start_ratio = NULL, stop_ratio = NULL) {
  def <- list(sharpen = sharpen, sharpen_power = sharpen_power, per_genome_draws = per_genome_draws,
              pause_sd = pause_sd, pause_prob = pause_prob, zero_prob = zero_prob, tau2 = tau2,
              tau2_window = tau2_window, pause_sharp = pause_sharp, pause_flank_width = pause_flank_width,
              pause_flank_take = pause_flank_take, pp_stall = pp_stall, pp_stall_take = pp_stall_take,
              pp_stall_peak = pp_stall_peak, pro_run = pro_run, pro_run_factor = pro_run_factor,
              contrast_mean = contrast_mean, contrast_sd = contrast_sd, smooth = smooth, field = field, seed = seed,
              start_ratio = start_ratio, stop_ratio = stop_ratio)
  set <- getOption("coverageSim.codon_bias", list())
  bad <- setdiff(names(set), names(def)); if (length(bad)) stop("unknown coverageSim.codon_bias fields: ", toString(bad))
  def[names(set)] <- set
  for (r in c("start_ratio", "stop_ratio"))
    if (!is.null(def[[r]]) && !(length(def[[r]]) == 1L && is.finite(def[[r]]) && def[[r]] > 0))
      stop(r, " must be NULL or one finite positive number")
  def$tau2 <- normalize_tau2(def$tau2)
  f <- def$field; f$active <- NULL
  def$field <- do.call(residual_field_options, as.list(f))
  stopifnot(def$sharpen %in% c("per_gene", "fixed", "contrast"), def$contrast_mean > 0, def$contrast_sd >= 0,
            is.logical(def$smooth), def$pause_sd >= 0, def$pause_prob >= 0, def$pause_prob <= 1,
            def$zero_prob >= 0, def$zero_prob < 1, all(def$tau2 >= 0), def$tau2_window >= 3,
            is.logical(def$pause_sharp), def$pause_flank_width >= 1, def$pause_flank_take > 0, def$pause_flank_take <= 1,
            is.logical(def$pp_stall), length(def$pp_stall_take) %% 2L == 0L, length(def$pp_stall_take) >= 2L,
            all(def$pp_stall_take >= 0), all(def$pp_stall_take < 1), def$pp_stall_peak > 0,
            is.logical(def$pro_run), !is.null(names(def$pro_run_factor)), all(def$pro_run_factor > 0))
  def
}

#' Named codon-bias settings
#' @param name "original", "t57" (fixed sharpening, per-genome draws, replicate-shared pauses), "realistic"
#'  (the t57 base with pause_sd 1.0 and pause_prob 0.7, backclaude t75: keeps the t69 clumping/frame gains and the real peak ratio;
#'  use together with \code{\link{realistic_rfp_settings}}) or "human" (port S13, M16-acf: the original per-gene
#'  sharpening and smoothing, which give the smooth positively autocorrelated background, plus per-genome pauses
#'  pause_sd 0.9 / pause_prob 0.8, CDS tau2 0.06 (S9), the Pro-Pro stall kernel and the Pro-run depletion; simulated
#'  per-codon ACF at lags 1-5 0.64 / 0.42 / 0.35 / 0.31 / 0.26 vs real 0.58 / 0.42 / 0.37 / 0.33 / 0.28). The
#'  "realistic" preset has almost no autocorrelation beyond lag 1 (0.39 / 0.03 / 0 ...): its fixed sharpening and strong
#'  pauses drown the smooth component. "t57" and "realistic" have no such terms.
#'  "human_v2" (port S14): instead of the per-gene sharpening, the smoothing and tau2 of "human" it uses a per-gene contrast exponent N(1.03, 0.15), a multi-scale log-field (AR(1) components of 3 / 12 / 400 codons,
#'  variances 0.04 / 0.05 / 0.155, 72\% shared between libraries, per-gene amplitude sd 0.62) and a P-site smear kernel
#'  (1, 0.06, 0.03, 0.02, 0.01 at offsets 0..4) after the pauses (pause_sd 0.75 / pause_prob 0.8, Pro-Pro stalls and Pro
#'  runs as in "human"); every library is its own study pool (\code{study_unit = "library"}). Calibrated on two merged
#'  half-pools (codon-table flags 7.6\% vs the real density-fail rate 8.7\%, "human" 20-27\%): see
#'  \code{\link{residual_field_options}} and docs/EXPLAINABILITY_PORTS.md (S14) for the targets met. Add
#'  \code{field$gc_bias = TRUE} for the footprint-GC library bias (M22).
#'  "clean" (difficulty preset, easier than real data): "human_v2" turned down, the mirror of
#'  "noisy": pause_sd 0.375 and contrast sd 0.075 (half), residual field variances halved (0.02 / 0.025 / 0.0775) with
#'  gene amplitude sd 0.31 (half); same structure as "realistic" and "noisy", so the three presets differ only in
#'  strength. "clean_legacy": the codon layer of the \code{clean_model = "legacy"} clean preset (per-genome dwell with fixed sharpening, no pauses, no
#'  residual field). "noisy" (harder than real data): "human_v2" with pause_sd 1.0, a 30\% shared zero mask, the
#'  residual field doubled (variances 0.08 / 0.10 / 0.31, 50\% shared, gene amplitude sd 0.8), a wider smear and the
#'  footprint-GC bias. Both are the codon layer of \code{\link{simulation_preset}}; validation in docs/PRESETS.md.
#' @return a list for \code{options(coverageSim.codon_bias = ...)}
#' @export
codon_bias_preset <- function(name = c("original", "t57", "realistic", "human", "human_v2", "clean", "noisy",
                                       "clean_legacy")) {
  name <- match.arg(name)
  if (name == "clean_legacy")
    return(list(per_genome_draws = TRUE, sharpen = "fixed", sharpen_power = 1, pause_sd = 0, pause_prob = 0))
  if (name == "clean") {
    v2 <- codon_bias_preset("human_v2")
    return(utils::modifyList(v2, list(
      start_ratio = 6, stop_ratio = 6,
      pause_sd = v2$pause_sd / 2, contrast_sd = v2$contrast_sd / 2,
      field = residual_field_options(field_var = c(0.04, 0.05, 0.155) / 2, field_scales = c(3, 12, 400),
                                     shared = 0.72, gene_sd = 0.62 / 2, smear = c(1, 0.06, 0.03, 0.02, 0.01),
                                     study_unit = "library"))))
  }
  if (name == "noisy")
    return(utils::modifyList(codon_bias_preset("human_v2"), list(
      start_ratio = 3, stop_ratio = 3,
      pause_sd = 1.0, zero_prob = 0.3,
      field = residual_field_options(field_var = 2 * c(0.04, 0.05, 0.155), field_scales = c(3, 12, 400),
                                     shared = 0.5, gene_sd = 0.8, smear = c(1, 0.12, 0.06, 0.04, 0.02),
                                     gc_bias = TRUE, study_unit = "library"))))
  switch(name,
         original = list(),
         t57 = list(sharpen = "fixed", sharpen_power = 1, per_genome_draws = TRUE, pause_sd = 1.2, pause_prob = 0.45),
         realistic = list(sharpen = "fixed", sharpen_power = 1, per_genome_draws = TRUE, pause_sd = 1.0, pause_prob = 0.7),
         human = list(per_genome_draws = TRUE, pause_sd = 0.9, pause_prob = 0.8, tau2 = c(cds = 0.06),
                      pp_stall = TRUE, pro_run = TRUE),
         human_v2 = list(start_ratio = 8, stop_ratio = 8, per_genome_draws = TRUE, sharpen = "contrast", contrast_mean = 1.03, contrast_sd = 0.15,
                         smooth = FALSE, pause_sd = 0.75, pause_prob = 0.8, pp_stall = TRUE, pro_run = TRUE,
                         field = residual_field_options(field_var = c(0.04, 0.05, 0.155), field_scales = c(3, 12, 400),
                                                        shared = 0.72, gene_sd = 0.62,
                                                        smear = c(1, 0.06, 0.03, 0.02, 0.01),
                                                        study_unit = "library")))
}

# tau2 as a numeric vector named by region (cds, utr5, utr3): one number = all regions, missing names = 0
normalize_tau2 <- function(x) {
  regs <- c("cds", "utr5", "utr3")
  if (is.null(names(x))) return(stats::setNames(rep_len(as.numeric(x), 3L), regs))
  bad <- setdiff(names(x), regs); if (length(bad)) stop("unknown tau2 regions: ", toString(bad))
  out <- stats::setNames(numeric(3L), regs); out[names(x)] <- as.numeric(x); out
}

# Run fun(n) with a fixed seed when per-genome draws are on (session RNG state restored), else as is.
with_gene_seed <- function(cb, n, fun) {
  if (!isTRUE(cb$per_genome_draws)) return(fun(n))
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv()) else NULL
  on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old, globalenv()))
  set.seed(cb$seed)
  fun(n)
}
