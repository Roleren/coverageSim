normalize_technical_artifacts <- function(technical_artifacts) {
  defaults <- list(
    duplication_rate = 0,
    duplicate_copies = 1L,
    multimapping_rate = 0,
    secondary_alignments = 1L,
    spike_sites = 0L,
    spike_library_fraction = 0.25,
    spike_multiplicity = c(1000, 100000),
    spike_lengths = c(20L, 25L, 32L),
    spike_seed = 1L,
    # Contaminant / paralog sources (virtual: no sequence is added to the genome). Reads of a source map to
    # several target genes at once and make spikes there; see draw_contaminant_sites().
    contaminant_sources = 0L,
    paralog_sources = 0L,
    contaminant_fraction = 0.03,
    contaminant_hot_sites = 3L,
    contaminant_targets = c(2L, 6L),
    paralog_targets = 2L,
    contaminant_lengths = 26:32,
    contaminant_source_length = 2000L,
    contaminant_decay = 0.5,
    contaminant_seed = 2L
  )
  if (is.null(technical_artifacts)) return(defaults)
  if (!is.list(technical_artifacts)) stop("technical_artifacts must be a list")
  unknown <- setdiff(names(technical_artifacts), names(defaults))
  if (length(unknown)) {
    stop("Unknown technical_artifacts field(s): ", paste(unknown, collapse = ", "))
  }
  result <- utils::modifyList(defaults, technical_artifacts)
  for (name in c("duplication_rate", "multimapping_rate")) {
    value <- result[[name]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < 0 || value > 1) {
      stop(name, " must be one finite probability from zero to one")
    }
  }
  for (name in c("duplicate_copies", "secondary_alignments")) {
    value <- result[[name]]
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
        value < 1 || value != as.integer(value)) {
      stop(name, " must be one positive integer")
    }
    result[[name]] <- as.integer(value)
  }
  result <- validate_contaminant_settings(result)
  validate_spike_settings(result)
}

validate_contaminant_settings <- function(result) {
  whole <- function(x, min) is.numeric(x) && length(x) == 1L && is.finite(x) && x >= min && x == as.integer(x)
  for (name in c("contaminant_sources", "paralog_sources"))
    if (!whole(result[[name]], 0)) stop(name, " must be one non-negative integer")
  for (name in c("contaminant_hot_sites", "paralog_targets", "contaminant_source_length"))
    if (!whole(result[[name]], 1)) stop(name, " must be one positive integer")
  f <- result$contaminant_fraction
  if (!is.numeric(f) || length(f) != 1L || !is.finite(f) || f < 0 || f > 1)
    stop("contaminant_fraction must be one number from zero to one")
  t <- result$contaminant_targets
  if (!is.numeric(t) || length(t) != 2L || any(!is.finite(t)) || t[1] < 2 || t[2] < t[1])
    stop("contaminant_targets must be c(min, max) with 2 <= min <= max")
  if (result$paralog_targets < 2) stop("paralog_targets must be at least 2")
  l <- result$contaminant_lengths
  if (!is.numeric(l) || !length(l) || any(!is.finite(l)) || any(l < 1)) stop("contaminant_lengths must be positive integers")
  d <- result$contaminant_decay
  if (!is.numeric(d) || length(d) != 1L || !is.finite(d) || d <= 0 || d > 1)
    stop("contaminant_decay must be one number in (0, 1]")
  if (!is.numeric(result$contaminant_seed) || length(result$contaminant_seed) != 1L) stop("contaminant_seed must be one number")
  result$contaminant_targets <- as.integer(t)
  result$contaminant_lengths <- as.integer(l)
  result
}

has_contaminants <- function(settings) {
  (settings$contaminant_sources + settings$paralog_sources) > 0L && settings$contaminant_fraction > 0
}

# Contaminant (rRNA-like) and paralog sources. Every source has `contaminant_hot_sites` hot positions (a read
# sequence at one source position); each hot site maps to several target transcripts at one position each, so
# its reads are multimappers that pile up as a spike at every target. Source weights fall geometrically
# (`contaminant_decay`), hot sites inside a source are weighted the same way. The genome is not extended: the
# read sequence is the one of the first target. Own seed, shared by all libraries; random state restored.
draw_contaminant_sites <- function(models, settings) {
  if (!has_contaminants(settings) || !length(models)) return(NULL)
  with_seed(settings$contaminant_seed, {
    ids <- names(models)
    tx_len <- vapply(models, function(m) m$length, numeric(1))
    n_src <- settings$contaminant_sources + settings$paralog_sources
    src_type <- c(rep("rRNA", settings$contaminant_sources), rep("paralog", settings$paralog_sources))
    src_name <- c(if (settings$contaminant_sources) paste0("rRNA", seq_len(settings$contaminant_sources)),
                  if (settings$paralog_sources) paste0("paralog", seq_len(settings$paralog_sources)))
    src_w <- settings$contaminant_decay^(seq_len(n_src) - 1L)
    hot_w <- settings$contaminant_decay^(seq_len(settings$contaminant_hot_sites) - 1L)
    rows <- list()
    for (k in seq_len(n_src)) for (h in seq_len(settings$contaminant_hot_sites)) {
      len <- resample_values(settings$contaminant_lengths, 1L)
      ok <- ids[tx_len >= len]
      n_t <- if (src_type[k] == "rRNA") {
        resample_values(seq.int(settings$contaminant_targets[1], settings$contaminant_targets[2]), 1L)
      } else settings$paralog_targets
      n_t <- min(n_t, length(ok))
      if (n_t < 2L) next
      tx <- ok[sample.int(length(ok), n_t)]
      pos <- vapply(tx, function(x) sample.int(tx_len[[x]] - len + 1L, 1L), integer(1))
      rows[[length(rows) + 1L]] <- data.table::data.table(
        source_seq = src_name[k], type = src_type[k], hot_site = h,
        source_pos = sample.int(settings$contaminant_source_length - len + 1L, 1L),
        fragment_length = len, target_gene = tx, target_pos = unname(pos),
        target_index = seq_len(n_t), n_targets = n_t,
        sequence = substr(models[[tx[1]]]$sequence, pos[1], pos[1] + len - 1L),
        weight = src_w[k] * hot_w[h])
    }
    out <- data.table::rbindlist(rows)
    if (nrow(out)) out[, site_id := sprintf("%s_h%d", source_seq, hot_site)]
    out
  })
}

# Contaminant molecules of one library: `contaminant_fraction` of the biological molecule count, spread over the
# hot sites by weight. Each molecule is one primary record at its first target and (n_targets - 1) secondary
# records at the others, all with NH = n_targets. Returns the records and the truth table.
contaminant_records <- function(sites, original_count, settings, models) {
  if (is.null(sites) || !nrow(sites)) return(NULL)
  hot <- unique(sites[, .(site_id, weight)])
  total <- stats::rbinom(1L, original_count, settings$contaminant_fraction)
  n_mol <- if (total > 0L) as.integer(stats::rmultinom(1L, total, hot$weight)) else integer(nrow(hot))
  hot[, n_reads := n_mol]
  sites <- merge(sites, hot[, .(site_id, n_reads)], by = "site_id", sort = FALSE)
  sites <- sites[n_reads > 0L]
  if (!nrow(sites)) return(NULL)
  idx <- match(sites$target_gene, names(models))
  aln <- fragment_alignments(models[unique(idx)], match(idx, unique(idx)),
                             sites$target_pos, sites$fragment_length)
  sites[, `:=`(
    seqnames = vapply(models[idx], function(m) as.character(GenomicRanges::seqnames(m$exons)[1]), character(1)),
    start = aln$pos, cigar = aln$cigar,
    strand = unname(vapply(models[idx], function(m) m$strand, character(1))))]
  rec <- sites[rep.int(seq_len(.N), n_reads)]
  rec[, molecule := seq_len(.N), by = .(site_id, target_index)]
  rec[, `:=`(
    qname = sprintf("contam_%s_%d", site_id, molecule),
    reference_sequence = as_reference_orientation(sequence, strand),
    flag = bitwOr(ifelse(strand == "+", 0L, 16L), ifelse(target_index > 1L, 256L, 0L)),
    mapq = 30L, nh = n_targets, score = 1L, is_duplicate = FALSE,
    is_secondary = target_index > 1L, is_spike = FALSE, is_contaminant = TRUE,
    source_molecule = NA_integer_, transcript_id = target_gene, fragment_id = site_id)]
  truth <- sites[, .(source_seq, source_pos, target_gene, target_pos, n_reads, type,
                     hot_site, fragment_length)]
  list(records = rec, truth = truth)
}

write_multimap_truth <- function(truth, file_base, ground_truth) {
  if (identical(ground_truth, FALSE) || is.null(ground_truth) || is.null(truth)) return(NULL)
  path <- if (identical(ground_truth, TRUE)) paste0(file_base, "_multimap_truth.tsv") else {
    dir.create(ground_truth, recursive = TRUE, showWarnings = FALSE)
    file.path(ground_truth, paste0(basename(file_base), "_multimap_truth.tsv"))
  }
  data.table::fwrite(truth, path, sep = "\t")
  path
}

# Oligo spikes (carina-claude, E17-S11): one read sequence at one position,
# repeated 10^3-10^5 times in a few libraries, with a length outside the
# footprint range. Measured in backclaude E16 (genes12: LSM4 20 nt, TEKTL1
# 25 nt) and E6 (PRJNA807729 H1-2, 32 nt).
validate_spike_settings <- function(result) {
  n <- result$spike_sites
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 0 ||
      n != as.integer(n)) {
    stop("spike_sites must be one non-negative integer")
  }
  result$spike_sites <- as.integer(n)
  f <- result$spike_library_fraction
  if (!is.numeric(f) || length(f) != 1L || !is.finite(f) || f <= 0 || f > 1) {
    stop("spike_library_fraction must be one number in (0, 1]")
  }
  m <- result$spike_multiplicity
  if (!is.numeric(m) || length(m) != 2L || any(!is.finite(m)) || m[1] < 1 ||
      m[2] < m[1]) {
    stop("spike_multiplicity must be two numbers c(min, max) with 1 <= min <= max")
  }
  l <- result$spike_lengths
  if (!is.numeric(l) || !length(l) || any(!is.finite(l)) || any(l < 1) ||
      any(l != as.integer(l))) {
    stop("spike_lengths must be positive integers")
  }
  result$spike_lengths <- as.integer(l)
  s <- result$spike_seed
  if (!is.numeric(s) || length(s) != 1L || !is.finite(s)) {
    stop("spike_seed must be one number")
  }
  result
}

has_active_technical_artifacts <- function(technical_artifacts) {
  technical_artifacts$duplication_rate > 0 ||
    technical_artifacts$multimapping_rate > 0 ||
    isTRUE(technical_artifacts$spike_sites > 0L) ||
    has_contaminants(technical_artifacts)
}

# Draw the spike sites of one simulation, shared by all its libraries: which
# transcript, where, which length, and in which libraries with how many copies.
# Uses its own seed (spike_seed) and puts the random state back, so the other
# draws of the run do not change. A site lies inside the CDS when `cds_start`
# and `cds_length` (transcript coordinates, named by transcript) are given,
# else anywhere on the transcript. Copies are log-uniform in spike_multiplicity;
# every site is in at least one library.
draw_spike_sites <- function(models, n_libraries, settings,
                             cds_start = NULL, cds_length = NULL) {
  empty <- data.table::data.table(
    spike_id = character(0), transcript_id = character(0),
    transcript_start = integer(0), fragment_length = integer(0),
    sequence = character(0), library = integer(0), copies = integer(0)
  )
  if (settings$spike_sites < 1L || !length(models) || n_libraries < 1L) return(empty)
  with_seed(settings$spike_seed, {
    ids <- names(models)
    lens <- settings$spike_lengths
    sites <- lapply(seq_len(settings$spike_sites), function(k) {
      len <- lens[sample.int(length(lens), 1L)]
      if (!is.null(cds_start)) {
        room <- cds_length[ids] - len + 1L
        ok <- ids[!is.na(room) & room >= 1L]
        if (!length(ok)) return(NULL)
        tx <- ok[sample.int(length(ok), 1L)]
        start <- cds_start[[tx]] + sample.int(room[[tx]], 1L) - 1L
      } else {
        room <- vapply(models, function(m) m$length, numeric(1)) - len + 1L
        ok <- ids[room >= 1L]
        if (!length(ok)) return(NULL)
        tx <- ok[sample.int(length(ok), 1L)]
        start <- sample.int(room[[tx]], 1L)
      }
      libs <- which(stats::runif(n_libraries) < settings$spike_library_fraction)
      if (!length(libs)) libs <- sample.int(n_libraries, 1L)
      lm <- log(settings$spike_multiplicity)
      copies <- as.integer(round(exp(stats::runif(length(libs), lm[1], lm[2]))))
      data.table::data.table(
        spike_id = sprintf("spike_%d", k), transcript_id = tx,
        transcript_start = as.integer(start), fragment_length = len,
        sequence = substr(models[[tx]]$sequence, start, start + len - 1L),
        library = libs, copies = copies
      )
    })
    out <- data.table::rbindlist(sites)
    if (!nrow(out)) empty else out
  })
}

# SAM records for the spike sites of one library: `copies` identical primary
# reads per site (same QNAME stem, same sequence, same position).
spike_records <- function(spikes, models) {
  if (is.null(spikes) || !nrow(spikes)) return(NULL)
  index <- match(spikes$transcript_id, names(models))
  aln <- fragment_alignments(models[unique(index)],
                             match(index, unique(index)),
                             spikes$transcript_start, spikes$fragment_length)
  strand <- vapply(models[spikes$transcript_id], function(m) m$strand, character(1))
  seqnames <- vapply(models[spikes$transcript_id], function(m)
    as.character(GenomicRanges::seqnames(m$exons)[1]), character(1))
  sites <- data.table::data.table(
    seqnames = seqnames, start = aln$pos, end = aln$end, strand = unname(strand),
    cigar = aln$cigar, fragment_length = spikes$fragment_length,
    sequence = spikes$sequence, transcript_id = spikes$transcript_id,
    fragment_id = spikes$spike_id, copies = spikes$copies
  )
  records <- sites[rep.int(seq_len(.N), copies)]
  records[, `:=`(
    qname = paste0(fragment_id, "_", base::sequence(rle(fragment_id)$lengths)),
    reference_sequence = as_reference_orientation(sequence, strand),
    score = 1L,
    flag = ifelse(strand == "+", 0L, 16L),
    mapq = 30L, nh = 1L, is_duplicate = FALSE, is_secondary = FALSE,
    is_spike = TRUE, source_molecule = NA_integer_, copies = NULL
  )]
  records
}

expand_fragment_records <- function(fragment_table) {
  index <- rep.int(seq_len(nrow(fragment_table)), fragment_table$score)
  records <- data.table::copy(fragment_table[index])
  records[, `:=`(
    qname = sprintf("molecule_%d", seq_len(.N)),
    flag = ifelse(strand == "+", 0L, 16L),
    mapq = 30L, nh = 1L, is_duplicate = FALSE,
    is_secondary = FALSE, is_spike = FALSE, source_molecule = seq_len(.N)
  )]
  records
}

# Draw from a vector of values. Unlike sample(), a single numeric value is never
# treated as the range 1:value.
resample_values <- function(values, size, replace = FALSE) {
  values[sample.int(length(values), size, replace = replace)]
}

# SAM reports SEQ relative to the genome's plus strand, while `sequence` is kept
# in the direction the fragment was read off the transcript. A record placed on
# the minus strand therefore stores the reverse complement. This mirrors how
# `reference_sequence` is first built in fragment_geometry.R, and is needed again
# whenever a record is moved to a location whose strand may differ.
as_reference_orientation <- function(sequence, strand) {
  flip <- strand == "-"
  if (any(flip)) {
    sequence[flip] <- as.character(Biostrings::reverseComplement(
      Biostrings::DNAStringSet(sequence[flip])
    ))
  }
  sequence
}

# Secondary alignment records for the multimapping molecules `selected`: each gets `k` partner alignments drawn
# uniformly from the molecules of its fragment length that sit at a different alignment (distinct partners when the
# group has at least k of them, else with replacement), and every record carries the molecule's own sequence.
# Vectorized (2026-12-04): partners are drawn for all molecules at once and only clashes (same alignment as the
# molecule, or a repeated partner) are redrawn; one indexed copy and one reverse-complement call for all records.
# The former per-molecule loop (copy + filter + reverseComplement per molecule) took ~85 % of a noisy run.
# Same distribution as before, but a different random stream, so a fixed seed gives other (equally valid) partners.
secondary_alignment_records <- function(primary, selected, alternatives, alignment_key, k,
                                        read_group = as.character(primary$fragment_length)) {
  len <- read_group
  grp_size <- vapply(alternatives, length, integer(1))
  same_key <- stats::ave(seq_along(alignment_key), len, alignment_key, FUN = length)
  n_mol <- length(selected)
  mol <- rep(selected, each = k)
  grp <- rep(seq_len(n_mol), each = k)  # one group of k records per selected molecule
  n_choices <- grp_size[len[selected]] - same_key[selected]
  replace <- rep(n_choices < k, each = k)
  g_mol <- len[mol]
  flat <- unlist(alternatives, use.names = FALSE)
  offset <- stats::setNames(cumsum(c(0L, grp_size[-length(grp_size)])), names(alternatives))
  draw <- function(rows) {
    g <- g_mol[rows]
    flat[offset[g] + 1L + floor(stats::runif(length(rows)) * grp_size[g])]
  }
  chosen <- integer(length(mol))
  todo <- seq_along(mol)
  for (round in seq_len(200L)) {
    if (!length(todo)) break
    chosen[todo] <- draw(todo)
    bad <- alignment_key[chosen] == alignment_key[mol]
    if (any(!replace)) {
      # distinct partners per molecule: keep the first copy of a repeated partner, redraw the later ones
      bad <- bad | (!replace & duplicated(paste(grp, chosen)))
    }
    todo <- which(bad)
  }
  if (length(todo)) {  # rare: groups where almost every molecule shares one alignment; exact per-row fallback
    for (r in todo) {
      i <- mol[r]
      choices <- alternatives[[len[i]]]
      choices <- choices[alignment_key[choices] != alignment_key[i]]
      taken <- chosen[grp == grp[r] & seq_along(mol) != r]
      if (!replace[r]) choices <- setdiff(choices, taken)
      chosen[r] <- resample_values(choices, 1L)
    }
  }
  result <- data.table::copy(primary[chosen])
  result[, `:=`(
    qname = primary$qname[mol],
    sequence = primary$sequence[mol],
    flag = bitwOr(ifelse(strand == "+", 0L, 16L), 256L),
    nh = 1L + k,
    is_secondary = TRUE,
    source_molecule = primary$source_molecule[mol]
  )]
  # SEQ is the molecule's read in read direction (with its added 5' base, if any), turned to this location's strand
  read_seq <- if ("added_base" %in% names(primary)) {
    as_reference_orientation(primary$reference_sequence[mol], primary$strand[mol])  # undo the primary's orientation
  } else primary$sequence[mol]
  result[, reference_sequence := as_reference_orientation(read_seq, strand)]
  result
}

simulate_alignment_artifacts <- function(fragment_table, technical_artifacts,
                                         spikes = NULL, models = NULL,
                                         contaminants = NULL) {
  settings <- normalize_technical_artifacts(technical_artifacts)
  primary <- expand_fragment_records(fragment_table)
  original_count <- nrow(primary)

  duplicate_count <- stats::rbinom(
    1L, original_count, settings$duplication_rate
  )
  duplicates <- primary[0]
  if (duplicate_count > 0L) {
    selected <- sample.int(original_count, duplicate_count, replace = FALSE)
    duplicate_index <- rep(selected, each = settings$duplicate_copies)
    duplicates <- data.table::copy(primary[duplicate_index])
    duplicates[, `:=`(
      qname = paste0(qname, "_dup", sequence(.N), "_", seq_len(.N)),
      flag = bitwOr(flag, 1024L), is_duplicate = TRUE
    )]
  }

  alignment_key <- paste(primary$seqnames, primary$start, primary$cigar,
                         primary$strand, sep = ":")
  # Partners come from molecules with the same read length: the same footprint length and, with the
  # non-templated 5' base (fragment_geometry$added_base), the same added-base state (its cigar has one more base).
  read_group <- if ("added_base" %in% names(primary)) {
    paste0(primary$fragment_length, ifelse(primary$added_base == "none", "", "+1"))
  } else as.character(primary$fragment_length)
  alternatives <- split(seq_len(original_count), read_group)
  requested_multi <- stats::rbinom(
    1L, original_count, settings$multimapping_rate
  )
  # A molecule can become a multimapper if another molecule of the same length
  # sits at a different alignment, i.e. its length group holds at least two
  # distinct alignment keys. Counted once per group (linear time) and only when
  # needed; the former per-molecule scan was quadratic and dominated runtime
  # whenever any artifact (e.g. spikes) switched this path on.
  eligible <- if (requested_multi > 0L) {
    keys_per_length <- vapply(alternatives, function(idx)
      length(unique(alignment_key[idx])), integer(1))
    unname(keys_per_length[read_group] > 1L)
  } else logical(original_count)
  selected_multi <- if (requested_multi > 0L && any(eligible)) {
    resample_values(which(eligible), min(requested_multi, sum(eligible)))
  } else integer()
  secondary <- primary[0]
  if (length(selected_multi)) {
    primary[selected_multi, nh := 1L + settings$secondary_alignments]
    secondary <- secondary_alignment_records(primary, selected_multi, alternatives, alignment_key,
                                             settings$secondary_alignments, read_group)
  }
  spiked <- spike_records(spikes, models)
  contam <- if (has_contaminants(settings)) contaminant_records(contaminants, original_count, settings, models)
  records <- data.table::rbindlist(
    list(primary, duplicates, secondary, spiked, contam$records), use.names = TRUE, fill = TRUE
  )
  records[is.na(is_spike), is_spike := FALSE]
  if (!"is_contaminant" %in% names(records)) records[, is_contaminant := FALSE]
  records[is.na(is_contaminant), is_contaminant := FALSE]
  attr(records, "multimap_truth") <- contam$truth
  attr(records, "diagnostics") <- c(
    biological_molecules = original_count,
    pcr_duplicate_records = nrow(duplicates),
    requested_multimapping_molecules = requested_multi,
    multimapping_molecules = length(selected_multi),
    secondary_alignment_records = nrow(secondary),
    spike_records = if (is.null(spiked)) 0L else nrow(spiked),
    contaminant_records = if (is.null(contam)) 0L else nrow(contam$records),
    output_records = nrow(records)
  )
  records
}

write_artifact_sam <- function(records, path, seqinfo) {
  header <- c(paste(
    "@SQ", paste0("SN:", GenomeInfoDb::seqnames(seqinfo)),
    paste0("LN:", GenomeInfoDb::seqlengths(seqinfo)), sep = "\t"
  ), simulated_pg_header())
  lines <- paste(
    records$qname, records$flag, records$seqnames, records$start,
    records$mapq, records$cigar, "*", 0L, 0L, records$reference_sequence, "*",
    paste0("NH:i:", records$nh), sep = "\t"
  )
  writeLines(c(header, lines), path)
  path
}

write_artifact_library <- function(records, file_base, format, seqinfo) {
  sam_path <- paste0(file_base, ".sam")
  write_artifact_sam(records, sam_path, seqinfo)
  if (format == "sam") return(c(default = sam_path, sam = sam_path))
  bam_path <- Rsamtools::asBam(sam_path, destination = file_base, overwrite = TRUE)
  unlink(sam_path)
  c(default = bam_path, bam = bam_path)
}

# Spike truth of one library: site, position, length, sequence and copies.
write_spike_ground_truth <- function(spikes, file_base, ground_truth) {
  if (identical(ground_truth, FALSE) || is.null(ground_truth) ||
      is.null(spikes) || !nrow(spikes)) return(NULL)
  path <- if (identical(ground_truth, TRUE)) {
    paste0(file_base, "_spike_truth.tsv")
  } else {
    dir.create(ground_truth, recursive = TRUE, showWarnings = FALSE)
    file.path(ground_truth, paste0(basename(file_base), "_spike_truth.tsv"))
  }
  data.table::fwrite(spikes, path, sep = "\t")
  path
}

# CDS start (first CDS nt, transcript coordinates) and CDS length per transcript,
# named by transcript, for placing spike sites inside the CDS.
cds_transcript_coordinates <- function(cds_ranges, models) {
  ids <- intersect(names(cds_ranges), names(models))
  starts <- vapply(ids, function(tx) {
    ex <- cds_ranges[[tx]]
    g <- if (as.character(GenomicRanges::strand(ex)[1]) == "-") {
      max(GenomicRanges::end(ex))
    } else min(GenomicRanges::start(ex))
    genomic_site_to_transcript(models[[tx]], g)
  }, integer(1))
  lens <- vapply(ids, function(tx) as.integer(sum(GenomicRanges::width(cds_ranges[[tx]]))),
                 integer(1))
  keep <- !is.na(starts)
  list(start = starts[keep], length = lens[keep])
}

write_artifact_ground_truth <- function(records, file_base, ground_truth) {
  if (identical(ground_truth, FALSE) || is.null(ground_truth)) return(NULL)
  path <- if (identical(ground_truth, TRUE)) {
    paste0(file_base, "_artifact_truth.tsv")
  } else {
    dir.create(ground_truth, recursive = TRUE, showWarnings = FALSE)
    file.path(ground_truth, paste0(basename(file_base), "_artifact_truth.tsv"))
  }
  columns <- c(
    "qname", "source_molecule", "fragment_id", "seqnames", "start",
    "strand", "cigar", "fragment_length", "flag", "nh",
    "is_duplicate", "is_secondary", "is_spike", "is_contaminant"
  )
  data.table::fwrite(records[, ..columns], path, sep = "\t")
  path
}
