# Unified dwell model (ORFik dwell_terms) as the codon-weight source (opt-in 2026-12-11, default of seq_bias = "AUTO"
# since 2026-12-16: full model v2, human and mouse snapshots in inst/extdata).
#
# One long table `dwell_terms` (ORFik >= 1.29.33, dwell_terms_model()) holds every codon-dwell input: amino acid +
# codon-within-amino-acid per offset (-10..+5 from the A site), named pair cells and pair blocks, motifs (PPP, tunnel
# charge), ribosome-state rows at start and stop (#, #+1, &-1, &, &+1, #&, optional #-1) and ramps, all natural-log
# and multiplicative. Composition rule and coordinates: ORFik::dwell_terms_eta() (vendored here as dwell_eta(); the
# test test_dwell_terms.R compares both when ORFik >= 1.29.33 is installed). Plan: claude-megafst
# unified_dwell_plan_20261211/PLAN.md sections 1.1 and 2 (decisions D-a..D-g approved 2026-12-11).
#
# On this path (seq_bias = "dwell_terms", or "AUTO" unless options(coverageSim.dwell_terms = FALSE)):
#   - the weight of a codon position is exp(eta) of the decoding-site ribosome (P site, or A site when a_shift = 0);
#   - no ###/%%%/&&& tokens: start / stop states come from the ORF coordinates;
#   - sharpening and the codon smoothing are off (D-a; the model already has -10..+5 context);
#   - codon_bias_options(start_ratio, stop_ratio, pp_stall, pro_run) are ignored with a message (D-b; the state rows,
#     the Pro-Pro cells and the PPP motif carry them);
#   - the S12 global / study layers of codon_dwell_options() are refused (they would count the context twice);
#     library variation comes from a dwell_terms_spread() table instead (sd_study / sd_library, amp_sd_*).

DWELL_TERMS_REQUIRED <- c("scope", "window", "term_class", "term", "offsets", "site", "level1", "level2", "estimate")
DWELL_TERMS_MAJOR <- "1"   # model_version udm-<major>.<minor>.<patch> this reader understands
DWELL_TERMS_ELONG_CLASSES <- c("aa", "syn", "pair", "motif", "amplitude")

organism_dir_name <- function(organism) {
  o <- tolower(gsub(" ", "_", organism))
  switch(o, human = "homo_sapiens", mouse = "mus_musculus", yeast = "saccharomyces_cerevisiae", o)
}

# Bundled consensus snapshot(s) of an organism, newest version last (by the v<major>_<yyyymmdd> version name).
dwell_terms_snapshots <- function(organism) {
  dir <- system.file("extdata", package = "coverageSim")
  if (!nzchar(dir)) return(character(0))
  f <- list.files(dir, pattern = paste0("^dwell_terms_", organism_dir_name(organism), "_v[0-9]+_.*\\.csv\\.gz$"),
                  full.names = TRUE)
  v <- sub(".*_v([0-9]+)_([0-9]+).*$", "\\1 \\2", basename(f))
  f[order(as.integer(sub(" .*", "", v)), sub(".* ", "", v))]
}

# The spread table that belongs to a dwell_terms file: dwell_terms_spread_<organism>_<version>.csv.gz next to a shipped
# snapshot, dwell_terms_spread.fst / .csv(.gz) in a dwell_model/<version> folder; NULL when there is none.
dwell_terms_spread_file <- function(file) {
  b <- basename(file); d <- dirname(file)
  cand <- if (grepl("^dwell_terms_.*_v[0-9]+_.*\\.csv\\.gz$", b) && !startsWith(b, "dwell_terms_spread_")) {
    file.path(d, sub("^dwell_terms_", "dwell_terms_spread_", b))
  } else file.path(d, c("dwell_terms_spread.fst", "dwell_terms_spread.csv.gz", "dwell_terms_spread.csv"))
  cand <- cand[file.exists(cand)]
  if (length(cand)) cand[1] else NULL
}

# "key: value" lines of a README / header sidecar.
read_dwell_terms_header <- function(file) {
  if (is.null(file) || !file.exists(file)) return(list())
  l <- readLines(file, warn = FALSE)
  l <- l[grepl(":", l, fixed = TRUE)]
  stats::setNames(as.list(trimws(sub("^[^:]*:", "", l))), trimws(sub(":.*$", "", l)))
}

read_dwell_table <- function(file) {
  if (grepl("\\.fst$", file)) {
    if (!requireNamespace("fst", quietly = TRUE)) stop("reading ", file, " needs the fst package", call. = FALSE)
    return(data.table::as.data.table(fst::read_fst(file)))
  }
  chr <- intersect(c("offsets", "site", "level1", "level2"), names(data.table::fread(file, nrows = 0L)))
  data.table::fread(file, na.strings = c("", "NA"), integer64 = "double",
                    colClasses = if (length(chr)) list(character = chr))
}

#' Load a unified dwell model table (dwell_terms)
#'
#' Reads the consensus \code{dwell_terms} of an organism (ORFik \code{dwell_terms_model()} /
#' \code{dwell_terms_write()}) for the opt-in codon-weight source \code{seq_bias = "dwell_terms"} of
#' \code{\link{simNGScoverage}}. Where the table comes from, first match wins:
#' \enumerate{
#'  \item \code{path}: a \code{dwell_terms.fst} / \code{.csv(.gz)} file or a \code{dwell_model/<version>} folder;
#'  \item \code{version}: \code{<root>/<organism>/dwell_model/<version>/dwell_terms.fst} (\code{"current"} is the
#'   validated release pointer; the real folder is recorded);
#'  \item the snapshot shipped in \code{inst/extdata} (\code{dwell_terms_<organism>_<version>.csv.gz}, consensus rows
#'   only, works off-server). Shipped: human \code{v2_20261211} and mouse \code{v2_20261214} (full model v2: aa +
#'   syn per offset -10..+5, 9 pair blocks, PPP / tunnel motifs, start / stop states incl. \code{#-1}, ramps), each
#'   with its spread table.
#' }
#' This is the default codon-weight source of \code{\link{simNGScoverage}} (\code{seq_bias = "AUTO"}) since
#' 2026-12-16: the shipped human v2 snapshot with its spread table, unless
#' \code{options(coverageSim.dwell_terms = ...)} says otherwise (\code{list(organism = "mus_musculus")} for mouse,
#' \code{FALSE} for the retired single-site tables).
#' Rows kept: one scope (default \code{consensus:<organism>}); elongation classes (aa, syn, pair, motif, amplitude)
#' from stratum \code{"elong"} and state / ramp rows from \code{stratum} (CHX and no-drug libraries are pooled in
#' \code{"elong"}; harringtonine / lactimidomycin libraries use \code{"init_inhib"} states on the elongation rows);
#' window \code{window} plus the state rows. \code{tech_*} rows (read-end bias) are never used. Lean tables (a few
#' named pair cells) and full pair blocks are read alike.
#' @param organism character, e.g. "homo_sapiens" (or "human").
#' @param version NULL or a version folder name, e.g. "v1_20261211" or "current".
#' @param path NULL or a file / folder (overrides \code{version}).
#' @param scope NULL (= \code{consensus:<organism>}) or a scope label of the table.
#' @param stratum "elong" (default) or "init_inhib": stratum of the state rows.
#' @param window "w10_5" (default, offsets -10..+5) or "EPA".
#' @param spread "auto" (default): the spread table that belongs to the dwell_terms table (shipped
#'  \code{dwell_terms_spread_<organism>_<version>.csv.gz} next to a snapshot, \code{dwell_terms_spread.fst} in a
#'  version folder), none if there is none; \code{TRUE}: the same, error if there is none; \code{NULL} or
#'  \code{FALSE}: no spread (every library gets the consensus profile); or a \code{dwell_terms_spread()} table
#'  (data.frame or .fst / .csv(.gz) path; columns window, term_class, term, sd_study, sd_library, amp_sd_study,
#'  amp_sd_library) for per-study / per-library draws.
#' @param root references root of the server.
#' @return an object of class \code{coverageSim_dwell_terms}: a list with \code{terms} (data.table), \code{spread},
#'  \code{header} (README fields), \code{source}, \code{md5}, \code{model_version}, \code{design_signature},
#'  \code{organism}, \code{scope}, \code{stratum}, \code{window}.
#' @examples
#' \dontrun{
#' dt <- load_dwell_terms("homo_sapiens")                       # shipped snapshot (+ its spread table)
#' dm <- load_dwell_terms("mouse")                              # shipped mouse snapshot
#' dt <- load_dwell_terms("homo_sapiens", version = "current")  # live server table
#' head(dwell_eta(dt, c(orf1 = "ATGAAACCCGGGTTTTAA")))
#' }
#' @export
load_dwell_terms <- function(organism = "homo_sapiens", version = NULL, path = NULL, scope = NULL,
                             stratum = c("elong", "init_inhib"), window = "w10_5", spread = "auto",
                             root = "~/livemount/Bio_data/references") {
  stratum <- match.arg(stratum)
  org <- organism_dir_name(organism)
  file <- NULL; header_file <- NULL
  if (is.null(path) && !is.null(version)) path <- file.path(path.expand(root), org, "dwell_model", version)
  if (!is.null(path)) {
    path <- normalizePath(path.expand(path), mustWork = TRUE)   # resolves the `current` symlink
    if (dir.exists(path)) {
      file <- file.path(path, "dwell_terms.fst")
      if (!file.exists(file)) file <- list.files(path, "^dwell_terms.*\\.csv(\\.gz)?$", full.names = TRUE)[1]
      if (is.na(file) || !file.exists(file)) stop("no dwell_terms table in ", path, call. = FALSE)
      header_file <- file.path(path, "README")
    } else file <- path
  } else {
    snaps <- dwell_terms_snapshots(org)
    if (!length(snaps)) stop("no dwell_terms snapshot shipped for ", org, "; give version or path", call. = FALSE)
    file <- snaps[length(snaps)]
  }
  if (is.null(header_file) || !file.exists(header_file)) header_file <- sub("\\.(csv\\.gz|csv|fst)$", ".README", file)
  x <- read_dwell_table(file)
  miss <- setdiff(DWELL_TERMS_REQUIRED, names(x))
  if (length(miss)) stop("dwell_terms table ", file, " lacks columns: ", toString(miss), call. = FALSE)
  if (!"stratum" %in% names(x)) x[, stratum := "elong"]
  for (col in c("weight", "amplitude")) if (!col %in% names(x)) x[, (col) := NA_real_]
  for (col in c("model_version", "design_signature", "support")) if (!col %in% names(x)) x[, (col) := NA_character_]
  mv <- unique(stats::na.omit(x$model_version))
  if (length(mv) > 1L) stop("dwell_terms table mixes model versions: ", toString(mv), call. = FALSE)
  if (length(mv) && sub("^udm-([0-9]+)\\..*$", "\\1", mv) != DWELL_TERMS_MAJOR)
    stop("dwell_terms model_version ", mv, " is not supported (reader: udm-", DWELL_TERMS_MAJOR, ".x)", call. = FALSE)
  if (is.null(scope)) scope <- paste0("consensus:", org)
  if (!scope %in% x$scope) stop("scope '", scope, "' not in ", file, " (has: ", toString(head(unique(x$scope), 5)),
                                ")", call. = FALSE)
  x <- x[x$scope == scope & !startsWith(x$term_class, "tech")]
  # O6: elongation classes always from stratum elong, states / ramps from the chosen stratum
  keep <- (x$term_class %in% DWELL_TERMS_ELONG_CLASSES & x$stratum == "elong" & x$window == window) |
    (x$term_class %in% c("state", "ramp") & x$stratum == stratum)
  x <- x[keep]
  if (!any(x$term_class %in% c("aa", "syn"))) stop("no aa / syn rows for window '", window, "' in ", file, call. = FALSE)
  if (!any(x$term_class == "state")) warning("dwell_terms: no state rows for stratum '", stratum, "'", call. = FALSE)
  if (isFALSE(spread)) spread <- NULL
  if (isTRUE(spread) || identical(spread, "auto")) {
    sf <- dwell_terms_spread_file(file)
    if (is.null(sf) && isTRUE(spread)) stop("no dwell_terms spread table next to ", file, call. = FALSE)
    spread <- sf
  }
  if (!is.null(spread)) spread <- validate_dwell_spread(spread)
  structure(list(terms = x[], spread = spread, header = read_dwell_terms_header(header_file),
                 source = file, md5 = unname(tools::md5sum(file)), model_version = if (length(mv)) mv else NA_character_,
                 design_signature = toString(unique(stats::na.omit(x$design_signature))), organism = org, scope = scope,
                 stratum = stratum, window = window),
            class = "coverageSim_dwell_terms")
}

#' @export
print.coverageSim_dwell_terms <- function(x, ...) {
  n <- table(x$terms$term_class)
  cat("dwell_terms", x$model_version, "|", x$scope, "| stratum", x$stratum, "| window", x$window, "\n")
  cat(" rows:", paste(names(n), n, sep = " ", collapse = ", "), "\n")
  cat(" source:", x$source, "(md5", substr(x$md5, 1, 8), ")\n")
  if (!is.null(x$spread)) cat(" spread:", nrow(x$spread), "terms (study / library draws)\n")
  invisible(x)
}

is_dwell_terms <- function(x) inherits(x, "coverageSim_dwell_terms")

validate_dwell_spread <- function(spread) {
  if (is.character(spread)) spread <- read_dwell_table(spread)
  spread <- data.table::as.data.table(spread)
  need <- c("window", "term_class", "term", "sd_study", "sd_library")
  miss <- setdiff(need, names(spread))
  if (length(miss)) stop("dwell_terms spread lacks columns: ", toString(miss), call. = FALSE)
  for (col in c("amp_sd_study", "amp_sd_library")) if (!col %in% names(spread)) spread[, (col) := NA_real_]
  spread[]
}

# ---- composition (vendored from ORFik dwell_states.R: udm_tables / udm_eta_rows / dwell_terms_eta, 8f430e1) -------

`%|na|%` <- function(x, y) { x[is.na(x)] <- y; x }

# Lookup tables of one scope / window: main (aa + syn) per offset, pair matrices x amplitudes, motif values, states.
dwell_eta_tables <- function(terms, window = "w10_5", code = Biostrings::GENETIC_CODE) {
  sense <- names(code)[code != "*"]; aa <- unname(code[sense])
  tw <- data.table::as.data.table(terms)
  tw <- tw[tw$window %in% c(window, "state") & !startsWith(tw$term_class, "tech")]
  if (any(duplicated(tw[tw$term_class %in% c("state", "ramp")]$term)))
    stop("dwell_terms: duplicated state / ramp terms (several strata or scopes?): subset first", call. = FALSE)
  aa_lv <- sort(unique(aa)); A <- length(aa_lv)
  main <- list()
  ma <- tw[tw$term_class == "aa"]; ms <- tw[tw$term_class == "syn"]
  for (o in unique(c(ma$offsets, ms$offsets))) {
    a <- ma[ma$offsets == o]; s <- ms[ms$offsets == o]
    main[[o]] <- (a$estimate[match(aa, a$level1)] %|na|% 0) + (s$estimate[match(sense, s$level1)] %|na|% 0)
  }
  amp <- tw[tw$term_class == "amplitude"]
  pr <- tw[tw$term_class == "pair"]
  pairs <- list()
  for (lab in unique(pr$site)) {
    x <- pr[pr$site == lab]
    M <- matrix(0, A, A)
    M[cbind(match(x$level1, aa_lv), match(x$level2, aa_lv))] <- x$estimate
    ab <- amp$amplitude[amp$term == paste0("pair_block:", lab)]
    cells <- amp[startsWith(amp$term, paste0("cell:", lab, ":"))]
    M2 <- M * (if (length(ab)) ab[1] else 1)
    for (k in seq_len(nrow(cells))) {
      aa2 <- strsplit(sub(".*:", "", cells$term[k]), "-")[[1]]
      i <- match(aa2[1], aa_lv); j <- match(aa2[2], aa_lv)
      M2[i, j] <- M[i, j] * cells$amplitude[k]
    }
    pairs[[length(pairs) + 1L]] <- list(offsets = as.integer(strsplit(x$offsets[1], ",")[[1]]), M = M2)
  }
  mo <- tw[tw$term_class == "motif"]
  motifs <- list()
  fam <- sub(":.*", "", mo$term)
  for (k in seq_len(nrow(mo))) {
    a <- amp$amplitude[amp$term == paste0("motif:", fam[k])]
    # relative to the family's reference level (centred estimates: sum over all levels of weight * estimate = 0)
    f <- fam == fam[k]; w_ref <- 1 - sum(mo$weight[f])
    ref <- if (is.finite(w_ref) && w_ref > 0) -sum(mo$weight[f] * mo$estimate[f]) / w_ref else 0
    motifs[[k]] <- list(term = mo$term[k], offsets = as.integer(strsplit(mo$offsets[k], ",")[[1]]),
                        value = (mo$estimate[k] - ref) * (if (length(a)) a[1] else 1))
  }
  st <- tw[tw$term_class %in% c("state", "ramp")]
  list(main = main, pairs = pairs, motifs = motifs, states = stats::setNames(st$estimate, st$term),
       aa_levels = aa_lv, sense = sense, aa = aa)
}

# Core: eta per (ORF, P-site codon p) for p = p_first..(n + p_last_off). codons: list of codon vectors (CDS incl. the
# stop codon). The codon at offset o of the ribosome with P-site codon p is p + 1 + o; it counts when 1 <= p + 1 + o
# <= n - 1 and it is a sense codon (the stop codon enters only through state rows).
dwell_eta_core <- function(tabs, codons, p_first = 1L, p_last_off = 0L) {
  n <- lengths(codons); G <- length(n)
  if (any(n < 2L)) stop("dwell_eta: every ORF needs a start and a stop codon (>= 2 codons)", call. = FALSE)
  allc <- toupper(unlist(codons, use.names = FALSE))
  sidx <- match(allc, tabs$sense) %|na|% 0L
  base <- c(0L, cumsum(n)[-G])
  nrow_g <- n + p_last_off - p_first + 1L
  orf <- rep.int(seq_len(G), nrow_g)
  p <- sequence(nrow_g, from = p_first)
  ng <- n[orf]; bg <- base[orf]
  cod_at <- function(o) {
    t <- p + 1L + o; ok <- t >= 1L & t <= ng - 1L
    out <- integer(length(p)); out[ok] <- sidx[bg[ok] + t[ok]]; out
  }
  aai <- match(tabs$aa, tabs$aa_levels)
  dm <- numeric(length(p))
  for (o in names(tabs$main)) dm <- dm + c(0, tabs$main[[o]])[cod_at(as.integer(o)) + 1L]
  dp <- numeric(length(p))
  for (pr in tabs$pairs) {
    c1 <- cod_at(pr$offsets[1]); c2 <- cod_at(pr$offsets[2]); ok <- c1 > 0L & c2 > 0L
    dp[ok] <- dp[ok] + pr$M[cbind(aai[c1[ok]], aai[c2[ok]])]
  }
  dmo <- numeric(length(p))
  fam <- vapply(tabs$motifs, function(m) sub(":.*", "", m$term), "")
  for (f in unique(fam)) {
    ms <- tabs$motifs[fam == f]
    off <- ms[[1]]$offsets
    if (startsWith(f, "PPP@")) {
      set <- c(FALSE, tabs$aa == "P")
      all_in <- Reduce(`&`, lapply(off, function(o) set[cod_at(o) + 1L]))
      dmo[all_in] <- dmo[all_in] + sum(vapply(ms, `[[`, 0, "value"))
    } else {
      v <- numeric(9)
      for (m in ms) {
        lv <- sub(".*:", "", m$term)
        if (lv == "4+") v[5:9] <- v[5:9] + m$value else v[as.integer(lv) + 1L] <- v[as.integer(lv) + 1L] + m$value
      }
      set <- c(FALSE, if (startsWith(f, "tunnel_KR")) tabs$aa %in% c("K", "R") else tabs$aa %in% c("D", "E"))
      cnt <- Reduce(`+`, lapply(off, function(o) as.integer(set[cod_at(o) + 1L])))
      dmo <- dmo + v[pmin(cnt + 1L, length(v))]
    }
  }
  dst <- numeric(length(p))
  if (length(tabs$states)) {
    lab <- function(x) { v <- unname(tabs$states[x]); v[is.na(v)] <- 0; v }
    startc <- vapply(codons, function(x) toupper(x[1]), "")[orf]
    stopc <- vapply(codons, function(x) toupper(x[length(x)]), "")[orf]
    sc <- ifelse(paste0("#:", startc) %in% names(tabs$states), startc, "*")
    L1 <- ng == 2L
    c1 <- p
    dst <- ifelse(c1 == 1L & !L1, lab(paste0("#:", sc)), 0) + ifelse(c1 == 2L & !L1, lab(paste0("#+1:", sc)), 0) +
      ifelse(c1 == 1L & L1, lab(paste0("#&:", sc, "-", stopc)), 0) +
      ifelse(c1 == ng - 2L & !L1 & c1 >= 1L, lab(paste0("&-1:", stopc)), 0) +
      ifelse(c1 == ng - 1L & !L1, lab(paste0("&:", stopc)), 0) + ifelse(c1 == ng, lab(paste0("&+1:", stopc)), 0) +
      ifelse(c1 >= 3L, lab(paste0("ramp:", c1)), 0)
    dist <- ng - 2L - c1
    dst <- dst + ifelse(dist >= 1L & c1 >= 1L, lab(paste0("stop_ramp:-", dist)), 0)
    # #-1 (start codon in the A site, P site on the leader codon): only when the table has such rows
    sc0 <- ifelse(paste0("#-1:", startc) %in% names(tabs$states), startc, "*")
    dst <- dst + ifelse(c1 == 0L, lab(paste0("#-1:", sc0)), 0)
  }
  data.table::data.table(orf_i = orf, p = p, eta = dm + dp + dmo + dst, dw_main = dm, dw_pair = dp, dw_motif = dmo,
                         dw_state = dst)
}

as_codon_list <- function(seqs) {
  if (is.list(seqs)) return(seqs)
  nm <- names(seqs)
  seqs <- as.character(seqs)
  names(seqs) <- if (is.null(nm)) paste0("orf", seq_along(seqs)) else nm
  if (any(nchar(seqs) %% 3L != 0L)) stop("dwell_eta: sequence lengths must be multiples of 3", call. = FALSE)
  lapply(seqs, function(s) substring(s, seq(1L, nchar(s) - 2L, 3L), seq(3L, nchar(s), 3L)))
}

#' Log dwell per codon position from a dwell_terms table
#'
#' Vendored copy of ORFik's reference composition \code{dwell_terms_eta()} (same numbers; tested against ORFik when
#' available): per P-site codon p of each ORF,
#' eta = sum over offsets o of (aa + syn) at codon p + 1 + o + pair cells (x amplitudes) + motifs (x amplitudes)
#' + state and ramp terms (\code{#:} P site at codon 1, \code{#+1} codon 2, \code{&-1} codon n - 2, \code{&} codon
#' n - 1 = stop in the A site, \code{&+1} codon n = stop in the P site, \code{#&:} ORFs with one sense codon,
#' \code{ramp:k}, \code{stop_ramp:-k}). With \code{index = "A"} (and on the simulator's A-site path, \code{a_shift = 0})
#' the positions are A-site codons 1..n (P-site codons 0..n - 1), so the \code{&+1} state
#' (stop codon in the P site, A site beyond the CDS) has no position and is not used: those reads fall outside the
#' A-site-indexed CDS. Offsets outside the ORF's sense codons contribute 0; \code{tech_*} rows are
#' never used. Library tables (from \code{\link{dwell_terms_draw_library}}) carry their amplitude rows themselves.
#' @param terms dwell_terms rows of one scope and stratum, or a \code{\link{load_dwell_terms}} object.
#' @param seqs named character vector of ORF sequences including the stop codon, or a list of codon vectors.
#' @param window "w10_5" (default) or "EPA".
#' @param index "P" (default) or "A": codon index of the returned position (P-site codon p, or A-site codon p + 1).
#' @param code genetic code, default \code{Biostrings::GENETIC_CODE}.
#' @return data.table: orf, codon, eta and the class parts dw_main, dw_pair, dw_motif, dw_state (state + ramp).
#' @export
dwell_eta <- function(terms, seqs, window = "w10_5", index = c("P", "A"), code = Biostrings::GENETIC_CODE) {
  index <- match.arg(index)
  if (is_dwell_terms(terms)) { window <- terms$window; terms <- terms$terms }
  codons <- as_codon_list(seqs)
  if (is.null(names(codons))) names(codons) <- paste0("orf", seq_along(codons))
  e <- dwell_eta_core(dwell_eta_tables(terms, window, code), codons)
  data.table::data.table(orf = names(codons)[e$orf_i], codon = e$p + (index == "A"), eta = e$eta,
                         dw_main = e$dw_main, dw_pair = e$dw_pair, dw_motif = e$dw_motif, dw_state = e$dw_state)
}

# eta in weight-vector order, one vector per gene of n codons: position i is the decoding site, i.e. P-site codon i
# (a_shift = 1) or A-site codon i = P-site codon i - 1 (a_shift = 0; codon 1 gets the #-1 state if the table has it).
# part = "dw_state" returns the state + ramp part only (used to keep peaky_power off the start / stop states).
dwell_eta_vectors <- function(terms, codons, a_shift = 1L, window = "w10_5", part = "eta") {
  tabs <- if (is.list(terms) && !is.data.frame(terms) && !is.null(terms$main)) terms else dwell_eta_tables(terms, window)
  e <- if (isTRUE(a_shift == 0L)) dwell_eta_core(tabs, codons, 0L, -1L) else dwell_eta_core(tabs, codons, 1L, 0L)
  split(e[[part]], factor(e$orf_i, levels = seq_along(codons)))
}

# ---- library draws (replace the S12 study / library layers on this path) ------------------------------------------

#' Draw the dwell_terms of one simulated library
#'
#' Adds a study deviation N(0, (study_scale * sd_study)^2) and a library deviation N(0, (library_scale *
#' sd_library)^2) to the consensus aa, syn, state and ramp rows, and draws library amplitudes 1 + N(0, amp_sd_study^2)
#' + N(0, amp_sd_library^2) (floored at 0) for the pair blocks / named cells / motifs in the spread table, as
#' \code{amplitude} rows. Study draws depend only on \code{seed} and the study name, library draws on the library
#' name (order independent; the session random state is untouched).
#' @param dt a \code{\link{load_dwell_terms}} object with a \code{spread} table.
#' @param study,library character names.
#' @param seed integer.
#' @param study_scale,library_scale numeric multipliers of the spread sds (1 = as measured).
#' @return dwell_terms rows (data.table) of the library.
#' @export
dwell_terms_draw_library <- function(dt, study, library, seed = 1L, study_scale = 1, library_scale = 1) {
  stopifnot(is_dwell_terms(dt))
  x <- data.table::copy(dt$terms)
  sp <- dt$spread
  if (is.null(sp) || !nrow(sp)) return(x)
  sp <- sp[order(sp$window, sp$term_class, sp$term)]
  draw <- function(s, sd) with_gene_seed(list(per_genome_draws = TRUE, seed = s), length(sd),
                                         function(n) stats::rnorm(n, 0, ifelse(is.finite(sd), sd, 0)))
  ds <- draw(seed + 9000L + name_seed(study), study_scale * ifelse(sp$term_class == "amplitude", sp$amp_sd_study,
                                                                  sp$sd_study))
  dl <- draw(seed + 9500L + name_seed(library), library_scale * ifelse(sp$term_class == "amplitude",
                                                                       sp$amp_sd_library, sp$sd_library))
  sp[, delta := ds + dl]
  main <- sp[term_class %in% c("aa", "syn", "state", "ramp")]
  key_x <- paste(ifelse(x$term_class %in% c("state", "ramp"), "state", x$window), x$term_class, x$term)
  key_s <- paste(ifelse(main$term_class %in% c("state", "ramp"), "state", main$window), main$term_class, main$term)
  d <- main$delta[match(key_x, key_s)]
  x[, estimate := estimate + (d %|na|% 0)]
  amp <- sp[term_class == "amplitude" & window %in% c(dt$window, "state")]
  if (nrow(amp)) {
    x <- x[!(term_class == "amplitude" & term %in% amp$term)]
    add <- data.table::data.table(scope = paste0("library:", library), window = dt$window, term_class = "amplitude",
                                  term = amp$term, amplitude = pmax(0, 1 + amp$delta), stratum = "elong")
    x <- data.table::rbindlist(list(x, add), fill = TRUE)
  }
  x[]
}

# ---- simulation wiring ---------------------------------------------------------------------------------------------

# options(coverageSim.dwell_terms = ...): NULL (default since 2026-12-16) or TRUE: shipped human snapshot + spread; a
# path; a list of load_dwell_terms() arguments (e.g. organism = "mus_musculus", spread = FALSE) plus study_scale /
# library_scale / seed for the library draws; a load_dwell_terms() object; FALSE: off ("AUTO" then resolves to the
# retired single-site table load_seq_bias(type = "aa_codon"), for reproducing runs before 2026-12-16). Returns NULL
# when off.
dwell_terms_option <- function() {
  o <- getOption("coverageSim.dwell_terms", NULL)
  if (isFALSE(o)) return(NULL)
  if (is.null(o) || isTRUE(o)) return(list())
  if (is.character(o)) return(list(path = o))
  if (is_dwell_terms(o)) return(list(object = o))
  if (!is.list(o)) stop("coverageSim.dwell_terms must be NULL, TRUE, FALSE, a path or a list", call. = FALSE)
  o
}

# Is the dwell_terms path the "AUTO" codon-weight source (the default; off only with options(coverageSim.dwell_terms =
# FALSE))?
dwell_terms_active <- function() !is.null(dwell_terms_option())

# seq_bias = "dwell_terms" (or "AUTO" unless the option is FALSE) -> the loaded table.
resolve_dwell_terms <- function(seq_bias) {
  o <- dwell_terms_option()
  if (is.null(o)) o <- list()
  if (!is.null(o$object)) return(o$object)
  args <- o[intersect(names(o), names(formals(load_dwell_terms)))]
  dt <- do.call(load_dwell_terms, args)
  attr(dt, "draw") <- list(seed = o$seed %||% 1L, study_scale = o$study_scale %||% 1,
                           library_scale = o$library_scale %||% 1)
  dt
}

`%||%` <- function(x, y) if (is.null(x)) y else x

# Run-level checks of the dwell_terms path, once per simNGScoverage() call: messages for the knobs it ignores (D-b),
# error for the S12 layers it would double count.
dwell_terms_check_options <- function(seq_bias, codon_dwell) {
  if (!is_dwell_terms(seq_bias)) return(invisible(FALSE))
  cb <- codon_bias_options()
  ign <- c(if (!is.null(cb$start_ratio)) "start_ratio", if (!is.null(cb$stop_ratio)) "stop_ratio",
           if (isTRUE(cb$pp_stall)) "pp_stall", if (isTRUE(cb$pro_run)) "pro_run")
  if (length(ign)) message("seq_bias dwell_terms: codon_bias_options(", toString(ign), ") ignored (the state rows, ",
                           "Pro-Pro cells and PPP motif of the model carry them)")
  message("seq_bias dwell_terms ", seq_bias$model_version, " (", basename(seq_bias$source), "): sharpening and codon ",
          "smoothing off")
  if (is.null(seq_bias$spread))
    message("seq_bias dwell_terms: no spread table, every library gets the consensus profile (no study / library ",
            "deviations; give load_dwell_terms(spread = ) for realistic between-library variation)")
  if (!is.null(codon_dwell) && (codon_dwell$opts$global != "none" || isTRUE(codon_dwell$opts$study_dwell)))
    stop("codon_dwell_options(global / study_dwell) would count the context dwell twice with seq_bias dwell_terms; ",
         "use a dwell_terms spread table for study / library draws (tissue groups and peaky libraries stay allowed)",
         call. = FALSE)
  invisible(TRUE)
}

# Codon weights of one region on the dwell_terms path (replaces add_sequence_bias()'s table lookup).
add_dwell_terms_bias <- function(simGenome, dt_range, dt, region_ranges, lengths, region, a_shift = 1L) {
  message("-- Biasing codon estimators from: ", region, " (dwell_terms ", dt$model_version, ")")
  codons <- translate_orf_seq(region_ranges, simGenome["genome"], is.sorted = TRUE, as = "codon",
                              return.as.list = TRUE)
  eta <- dwell_eta_vectors(dt$terms, codons, a_shift, dt$window)
  if (sum(lengths(eta)) != sum(lengths) / 3) stop("dwell_terms weights do not match the ", region, " codons",
                                                  call. = FALSE)
  dt_range[, position := seq_len(.N), by = genes]
  seq_alpha <- lapply(eta, exp)
  names(seq_alpha) <- levels(factor(dt_range$genes[c(TRUE, FALSE, FALSE)]))
  # state + ramp factor per codon: sim_sequence_bias() applies peaky_power to the elongation part only
  attr(seq_alpha, "state_factor") <- lapply(dwell_eta_vectors(dt$terms, codons, a_shift, dt$window, "dw_state"), exp)
  attr(seq_alpha, "start_codon_marked") <- FALSE
  attr(seq_alpha, "dwell_terms") <- TRUE
  seq_alpha
}

# Per-library terms (NULL when no spread table: every library uses the consensus weights).
dwell_terms_run_setup <- function(seq_bias, coldata, libnames) {
  if (!is_dwell_terms(seq_bias) || is.null(seq_bias$spread)) return(NULL)
  d <- attr(seq_bias, "draw") %||% list(seed = 1L, study_scale = 1, library_scale = 1)
  study <- if (!is.null(coldata$study)) as.character(coldata$study) else rep("study1", length(libnames))
  tabs <- lapply(seq_along(libnames), function(s)
    dwell_eta_tables(dwell_terms_draw_library(seq_bias, study[s], libnames[s], d$seed, d$study_scale,
                                              d$library_scale), seq_bias$window))
  list(tables = stats::setNames(tabs, libnames), consensus = dwell_eta_tables(seq_bias$terms, seq_bias$window),
       study = stats::setNames(study, libnames))
}

# Library factors exp(eta_library - eta_consensus) per gene, multiplied into sim_sequence_bias()'s codon_factors.
# attr "udm_state": the state + ramp part of those factors, exp(state_library - state_consensus), so peaky_weights() can
# keep the library's start / stop draw out of the peaky power.
dwell_terms_library_factors <- function(run, codons, library, a_shift = 1L) {
  if (is.null(run) || is.null(codons) || !library %in% names(run$tables)) return(NULL)
  el <- dwell_eta_vectors(run$tables[[library]], codons, a_shift)
  ec <- dwell_eta_vectors(run$consensus, codons, a_shift)
  sl <- dwell_eta_vectors(run$tables[[library]], codons, a_shift, part = "dw_state")
  sc <- dwell_eta_vectors(run$consensus, codons, a_shift, part = "dw_state")
  out <- Map(function(a, b) exp(a - b), el, ec)
  attr(out, "udm_state") <- Map(function(a, b) exp(a - b), sl, sc)
  out
}

# Provenance of the dwell_terms used (simulation record, PLAN 1.1).
write_dwell_terms_record <- function(seq_bias, out_dir) {
  if (!is_dwell_terms(seq_bias)) return(invisible(NULL))
  cl <- table(seq_bias$terms$term_class)
  rec <- data.table::data.table(model_version = seq_bias$model_version, design_signature = seq_bias$design_signature,
                                source = seq_bias$source, md5 = seq_bias$md5, scope = seq_bias$scope,
                                stratum = seq_bias$stratum, window = seq_bias$window,
                                classes = paste(names(cl), cl, sep = ":", collapse = ","),
                                low_support_rows = sum(seq_bias$terms$support %in% "low_support"),
                                spread = !is.null(seq_bias$spread),
                                header_version = seq_bias$header$version %||% NA_character_)
  data.table::fwrite(rec, file.path(out_dir, "dwell_terms_used.tsv"), sep = "\t")
  invisible(rec)
}
