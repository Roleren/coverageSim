# Ribosome flow on the ribosome decision graph (RDG plan step 4, 2026-11-18).
#
# Each transcript gets a scanning flux of 1 at the cap. Scanning ribosomes meet
# the start codons of the translated features and the CDS in 5' -> 3' order. At
# each start a fraction initiates (by start codon), the rest scan on (leaky
# scanning). Ribosomes that finish a short ORF can resume scanning
# (reinitiation; less likely after longer ORFs) but can only initiate again
# after re-acquiring an initiator ternary complex, modelled as a minimum
# distance downstream of the stop (optionally followed by a graded reload,
# reinit_d0). A small fraction reinitiates after the CDS.
# A feature's ribosome load is its initiations times its length; loads set how
# a gene's translated reads are split between the CDS and its translons.
# Conditions change the parameters per library (e.g. the integrated stress
# response lengthens the distance needed to reinitiate, so ribosomes skip an
# ATF4-like uoORF and reach the CDS).

#' Parameters of the ribosome flow model
#'
#' @param p_init initiation probability per start codon for a scanning
#'  ribosome (named numeric); codons not listed use \code{p_init_other}.
#' @param p_init_other initiation probability of start codons not in \code{p_init}.
#' @param reinit_max reinitiation probability after a very short ORF.
#' @param reinit_scale_codons length scale: reinitiation after an ORF of
#'  \code{k} codons is \code{reinit_max * exp(-k / reinit_scale_codons)}.
#' @param reinit_distance nt after a stop codon before reinitiating ribosomes
#'  can initiate again (ternary complex re-acquisition).
#' @param reinit_d0 NULL (default) or one number > 0, in nt: graded ternary-complex re-acquisition. NULL keeps the hard
#'  step: every reinitiating ribosome can initiate again at the first start at least \code{reinit_distance} nt past the
#'  stop. With a number, reinitiating ribosomes regain an initiator ternary complex gradually while they scan: of those
#'  still unloaded, the fraction \code{1 - exp(-x / reinit_d0)} is loaded after a further \code{x} nt beyond
#'  \code{reinit_distance}, so the share reaching a start at distance \code{d} past the stop is
#'  \code{1 - exp(-(d - reinit_distance) / reinit_d0)}. Unloaded ribosomes scan past a start without initiating; ribosomes
#'  still unloaded after the last start are lost. Not fitted: see Details.
#' @param reinit_after_cds reinitiation probability after the CDS stop.
#' @param p_frameshift default fraction of CDS ribosomes that shift frame at an
#'  "FS" feature (a feature's own \code{efficiency} overrides it).
#' @param p_readthrough default fraction of CDS ribosomes that read through the
#'  CDS stop into a "CTE" feature.
#' @param scan_coupling fraction of the ribosomes that initiate at a start codon which are removed from the scanning
#'  flux (default 1: leaky scanning, so a translated uORF takes ribosomes from the CDS and suppresses it, as in the
#'  canonical scanning model). 0 decouples the features: each start codon sees the full scanning flux, so a uORF's
#'  load follows only its own initiation probability and length (an independent translation efficiency) and the CDS
#'  is not suppressed. Values in between give partial suppression.
#' @param p_init_translon one initiation probability (default 0.3) for the start of the extra translated features
#'  whose class is in \code{translon_classes}, used instead of \code{p_init}; the CDS start and other classes keep
#'  \code{p_init} (also a per-condition \code{p_init}; \code{p_init_scale} still applies). NULL gives the behaviour
#'  before 2026-11 (every start uses \code{p_init} by its start codon). Fitted on 62 human marker genes with
#'  Ribo-seq-detected uORFs (clean-CDS usage, 5-fold cross-validation by gene): a codon-specific fit drove
#'  near-cognate starts to ~1 (selection effect: detected translons are used whatever their start codon), while one
#'  shared value of 0.3 cut the held-out RMSE on the logit scale from 1.67 (NULL) to 1.00.
#'  With 0.3 a translated uORF captures few ribosomes, so delayed reinitiation (ATF4-like ISR via
#'  \code{reinit_distance}) moves little to the CDS; \code{translon_exempt} keeps such genes on the codon table.
#' @param translon_classes feature classes that \code{p_init_translon} applies to, default the classes that start in
#'  the leader and were in the fit: \code{c("uORF", "uoORF", "NTE")}. Downstream and internal ORFs (dORF, doORF,
#'  intORF) were not in the fitted panel and keep \code{p_init}.
#' @param translon_gene_sd numeric >= 0, default 0 (off). sd of a per-gene log-normal factor (mean 1) on the initiation
#'  probabilities of the gene's extra features in \code{translon_classes}, drawn once per \code{simRDGflow()} call (shared by all libraries and
#'  conditions; stored in \code{metadata(result)$rdg_gene_factor}). Real genes vary much more than uORF count and
#'  overlap predict (Kozak context, uORF peptide, structure); 0.5 matches the spread of real clean-CDS usage in the
#'  same 62 genes (variance of logit usage 1.66 vs 1.69 real).
#' @param uoorf_cds_factor numeric in (0, 1], default 0.8 (1 = off, the behaviour before 2026-11). Extra factor on
#'  the CDS initiations for every overlapping uoORF of the gene, on top of the ribosomes the uoORF already takes from
#'  the scanning flux. Overlapping uoORFs repress the clean CDS more than the flow model alone predicts: with
#'  \code{p_init_translon = 0.3}, 0.8 lowers the held-out RMSE (logit) to 0.93 and moves the uoORF effect (logit
#'  slope) from -0.65 to -1.01 (real -1.15). Not applied when \code{scan_coupling = 0} (decoupled features do not
#'  suppress the CDS); applied in full for any \code{scan_coupling > 0}.
#' @param translon_exempt genes that keep the start-codon table (\code{p_init}) for their leader translons although
#'  \code{p_init_translon} is set (no per-gene factor either). Default \code{"auto"}: when a condition changes
#'  \code{reinit_distance} (an ISR-type scenario), every gene with the delayed-reinitiation layout (a translated uORF
#'  followed by a uoORF that overlaps the CDS start: ATF4 / ATF5 / PPP1R15A-like) is exempt, so its CDS keeps the
#'  strong reinitiation response; genes with only a uORF (or only a uoORF) keep \code{p_init_translon}. Otherwise no
#'  gene is exempt. Also NULL (none), a character vector of transcript ids, or a function
#'  \code{function(gene, classes, ends, L)} returning TRUE for an exempt gene (classes / ends of its translated
#'  features, L = leader length). \code{simRDGflow()} stores the exempt genes in \code{metadata(result)$rdg_translon_exempt}.
#' @param conditions named list: per condition (as in the count table's
#'  \code{condition} column) a list of parameters that replace the defaults, or
#'  \code{p_init_scale}, a factor on all initiation probabilities. Default none:
#'  every condition uses the defaults. Example for an integrated stress response
#'  condition: \code{list(ISR = list(reinit_distance = 150, p_init_scale = 0.8))}.
#' @details
#' \strong{Graded reinitiation (\code{reinit_d0}).} In the genome-wide human translon panel (claude-megafst master
#'  classifier v4.3w; 691 genes with exactly one translated uORF and no uoORF, uORF reads without initiation-arrest
#'  libraries, uORF-to-CDS distance >= 45 nt), CDS density relative to uORF reads rose by +0.33 log2 per doubling of the
#'  intercistronic distance (se 0.12; adjusted for uORF cap distance, uORF length, start codon, tier, CDS length and number
#'  of starts), a graded rise that the hard step at \code{reinit_distance} cannot produce. Caveat: the estimate is
#'  confounded with leader length (leader length = cap distance + uORF length + distance, so the three cannot be separated:
#'  with leader length in the model the slope is +0.18, se 0.38), it weakens to +0.18 when the classifier probability P is
#'  added, and it is correlational. It supports the direction, not a value for \code{reinit_d0}; with the default
#'  \code{p_init_translon = 0.3} and \code{reinit_max = 0.6} the whole reinitiation route moves at most ~0.3 log2, so a
#'  slope of this size also needs stronger uORF initiation or reinitiation. Fit scripts and results (carina-claude,
#'  2026-11-26): \file{~/open_workspace/carina-claude/uorf_coupling/08_distance_clean.R} (README.md there, step 8).
#' @return a list of class "rdg_parameters"
#' @export
#' @examples
#' rdg_parameters(conditions = list(ISR = list(reinit_distance = 150)))
#' rdg_parameters(reinit_distance = 0, reinit_d0 = 100)   # graded reload
rdg_parameters <- function(p_init = c(ATG = 0.8, CTG = 0.12, GTG = 0.07, TTG = 0.05,
                                      ACG = 0.04),
                           p_init_other = 0.02, reinit_max = 0.6,
                           reinit_scale_codons = 30, reinit_distance = 50,
                           reinit_after_cds = 0.05, p_frameshift = 0.05,
                           p_readthrough = 0.02, scan_coupling = 1,
                           p_init_translon = 0.3, translon_classes = c("uORF", "uoORF", "NTE"),
                           translon_gene_sd = 0, uoorf_cds_factor = 0.8, translon_exempt = "auto",
                           conditions = list(), reinit_d0 = NULL) {
  params <- list(p_init = p_init, p_init_other = p_init_other, reinit_max = reinit_max,
                 reinit_scale_codons = reinit_scale_codons,
                 reinit_distance = reinit_distance, reinit_d0 = reinit_d0, reinit_after_cds = reinit_after_cds,
                 p_frameshift = p_frameshift, p_readthrough = p_readthrough,
                 scan_coupling = scan_coupling, p_init_translon = p_init_translon,
                 translon_classes = translon_classes, translon_gene_sd = translon_gene_sd, uoorf_cds_factor = uoorf_cds_factor,
                 translon_exempt = translon_exempt, p_init_scale = 1, conditions = conditions)
  probs <- c(p_init, p_init_other, reinit_max, reinit_after_cds, p_frameshift, p_readthrough, scan_coupling,
             p_init_translon)
  if (any(!is.finite(probs) | probs < 0 | probs > 1))
    stop("Probabilities in rdg_parameters must be within [0, 1]")
  if (!is.null(p_init_translon) && length(p_init_translon) != 1L)
    stop("p_init_translon must be NULL or one probability")
  if (length(translon_gene_sd) != 1L || !is.finite(translon_gene_sd) || translon_gene_sd < 0)
    stop("translon_gene_sd must be one number >= 0")
  if (length(uoorf_cds_factor) != 1L || !is.finite(uoorf_cds_factor) || uoorf_cds_factor <= 0 || uoorf_cds_factor > 1)
    stop("uoorf_cds_factor must be one number in (0, 1]")
  if (!(is.null(translon_exempt) || is.function(translon_exempt) || is.character(translon_exempt)))
    stop("translon_exempt must be \"auto\", NULL, transcript ids or a function")
  if (reinit_scale_codons <= 0 || reinit_distance < 0)
    stop("reinit_scale_codons must be > 0 and reinit_distance >= 0")
  rdg_check_reinit_d0(reinit_d0)
  for (o in conditions) if ("reinit_d0" %in% names(o)) rdg_check_reinit_d0(o$reinit_d0)
  structure(params, class = "rdg_parameters")
}

rdg_check_reinit_d0 <- function(x) {
  if (!is.null(x) && (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0))
    stop("reinit_d0 must be NULL or one number > 0")
}

# Parameters for one condition.
rdg_condition_parameters <- function(params, condition) {
  over <- params$conditions[[as.character(condition)]]
  if (is.null(over)) return(params)
  for (nm in names(over)) params[[nm]] <- over[[nm]]
  params
}

# Does any condition change reinit_distance or reinit_d0 (an ISR-type scenario)?
rdg_reinit_regulated <- function(params) {
  any(vapply(params$conditions, function(o) (!is.null(o$reinit_distance) &&
               !isTRUE(all.equal(o$reinit_distance, params$reinit_distance))) ||
               ("reinit_d0" %in% names(o) && !rdg_same_d0(o$reinit_d0, params$reinit_d0)), logical(1)))
}
rdg_same_d0 <- function(a, b) {
  if (is.null(a) || is.null(b)) return(is.null(a) && is.null(b))
  isTRUE(all.equal(as.numeric(a), as.numeric(b)))
}

# Which genes keep the start-codon table for their leader translons (translon_exempt)? classes / ends: one vector
# per gene (translated features), L: leader length per gene. Returns a named logical vector.
rdg_translon_exempt <- function(params, genes, classes, ends, L) {
  ex <- params$translon_exempt
  none <- setNames(rep(FALSE, length(genes)), genes)
  if (is.null(ex) || is.null(params$p_init_translon) || !length(genes)) return(none)
  out <- if (is.function(ex)) {
    vapply(seq_along(genes), function(i) isTRUE(ex(genes[[i]], classes[[i]], ends[[i]], L[[i]])), logical(1))
  } else if (identical(ex, "auto")) {
    rdg_reinit_regulated(params) & vapply(classes, function(cl) any(cl == "uORF") && any(cl == "uoORF"), logical(1))
  } else genes %in% ex
  setNames(out, genes)
}

# Ribosome load of the CDS and each translated feature of one transcript.
# starts/ends/classes/start_codons describe the translated extra features
# (transcript coordinates); L = leader length, C = CDS end (last stop base).
# gene_factor: the gene's factor on the initiation probabilities of its extra features (translon_gene_sd).
# exempt: TRUE keeps the start-codon table for the gene's translons (translon_exempt), ignoring p_init_translon and gene_factor.
rdg_gene_loads <- function(starts, ends, classes, start_codons, L, C, params,
                           cds_start_codon = "ATG", efficiency = NULL, gene_factor = 1, exempt = FALSE) {
  # Frameshift segments and readthrough extensions are fed by ribosomes that
  # elongate the CDS, not by scanning: handled after the scanning pass.
  continued <- classes %in% c("FS", "CTE")
  if (any(continued)) {
    inner <- rdg_gene_loads(starts[!continued], ends[!continued], classes[!continued],
                            start_codons[!continued], L, C, params, cds_start_codon,
                            gene_factor = gene_factor, exempt = exempt)
    eff <- if (is.null(efficiency)) rep(NA_real_, length(starts)) else efficiency
    default <- ifelse(classes == "FS", params$p_frameshift, params$p_readthrough)
    eff <- ifelse(is.na(eff), default, eff)
    initiations <- load <- numeric(length(starts))
    initiations[!continued] <- inner$initiations
    load[!continued] <- inner$load
    initiations[continued] <- inner$cds_initiations * eff[continued]
    load[continued] <- initiations[continued] * (ends[continued] - starts[continued] + 1L)
    # Ribosomes that shift frame leave the CDS frame at the shift site.
    fs <- classes == "FS"
    cds_load <- inner$cds_load - sum(initiations[fs] * pmax(0, C - starts[fs] + 1L))
    return(list(initiations = initiations, load = load,
                cds_initiations = inner$cds_initiations, cds_load = max(cds_load, 0)))
  }
  ids <- c("CDS", seq_along(starts))
  s <- c(L + 1L, starts)
  e <- c(C, ends)
  codon <- c(cds_start_codon, start_codons)
  p <- params$p_init[codon]
  p[is.na(p)] <- params$p_init_other
  # One initiation probability for the translon_classes features (position 1 is the CDS), and the per-gene factor.
  sel <- c(FALSE, classes %in% (if (is.null(params$translon_classes)) c("uORF", "uoORF", "NTE") else params$translon_classes))
  if (!exempt) {
    if (!is.null(params$p_init_translon)) p[sel] <- params$p_init_translon
    if (gene_factor != 1) p[sel] <- pmin(1, p[sel] * gene_factor)
  }
  p <- pmin(1, p * params$p_init_scale)
  len <- e - s + 1L
  # Reinitiation after an ORF depends on its length; the CDS uses its own value.
  # An NTE ends at the CDS stop like the CDS itself.
  reinit <- params$reinit_max * exp(-(len / 3) / params$reinit_scale_codons)
  reinit[ids == "CDS" | c(FALSE, classes == "NTE")] <- params$reinit_after_cds
  order_by_start <- order(s)
  initiations <- numeric(length(s))
  scanning <- 1
  pending_pos <- numeric(0); pending_amount <- numeric(0)
  d0 <- params$reinit_d0
  coupling <- if (is.null(params$scan_coupling)) 1 else params$scan_coupling
  # Extra repression of the CDS by every overlapping uoORF (uoorf_cds_factor). Skipped when scan_coupling == 0:
  # decoupled features do not suppress the CDS (see the scan_coupling documentation).
  n_uo <- sum(classes == "uoORF")
  cds_factor <- if (n_uo > 0L && coupling > 0 && !is.null(params$uoorf_cds_factor)) params$uoorf_cds_factor^n_uo else 1
  for (i in order_by_start) {
    joined <- pending_pos <= s[i]
    if (any(joined)) {
      if (is.null(d0)) {
        scanning <- scanning + sum(pending_amount[joined])
        pending_pos <- pending_pos[!joined]; pending_amount <- pending_amount[!joined]
      } else {
        # Graded reload: of the still unloaded ribosomes, 1 - exp(-x / d0) load over the next x nt (memoryless), so
        # the loaded share at distance d past the stop is 1 - exp(-(d - reinit_distance) / d0).
        load_now <- pending_amount[joined] * -expm1(-(s[i] - pending_pos[joined]) / d0)
        scanning <- scanning + sum(load_now)
        pending_amount[joined] <- pending_amount[joined] - load_now
        pending_pos[joined] <- s[i]
      }
    }
    ini <- p[i] * scanning
    # The CDS (i == 1) initiates less by cds_factor. The ribosomes it loses are not passed on to later starts (the
    # scanning flux below uses the unscaled value: a modelling choice, they are treated as lost), but only ribosomes
    # that really translated the CDS can reinitiate after it, so the reinitiation amount uses the scaled value.
    ini_used <- if (i == 1L) ini * cds_factor else ini
    initiations[i] <- ini_used
    scanning <- scanning - coupling * ini
    # Terminating ribosomes that resume scanning rejoin after re-acquiring a
    # ternary complex downstream of the stop.
    pending_pos <- c(pending_pos, e[i] + params$reinit_distance)
    pending_amount <- c(pending_amount, coupling * ini_used * reinit[i])
  }
  load <- initiations * len
  list(initiations = initiations[-1], load = load[-1],
       cds_initiations = initiations[1], cds_load = load[1])
}

#' Couple translated reads of every gene to its RDG with the ribosome flow model
#'
#' For genes built with \code{simGenome(architecture = )}, each library's
#' translated reads of a gene (its "cds" plus "uorf" counts) are split between
#' the CDS and its extra translons by their ribosome loads
#' (\code{\link{rdg_parameters}}), using the parameters of the library's
#' condition. Leader and trailer background are not changed. The per-library
#' share of every translon within its gene is stored in
#' \code{metadata(result)$rdg_feature_share} (translons x libraries, in the order
#' of \code{true_uORFs.rds}); \code{simNGScoverage()} uses it automatically.
#' Only RFP libraries are changed.
#' @param count_table_regions output of \code{simCountTablesRegions()}, with
#'  the regions "cds" and "uorf".
#' @param simGenome output of \code{simGenome(architecture = )}.
#' @param params \code{rdg_parameters()}.
#' @return the count table with new "cds" and "uorf" assays for RFP libraries
#' @export
simRDGflow <- function(count_table_regions, simGenome, params = rdg_parameters()) {
  stopifnot(is(count_table_regions, "SummarizedExperiment"), inherits(params, "rdg_parameters"))
  if (!all(c("cds", "uorf") %in% SummarizedExperiment::assayNames(count_table_regions)))
    stop("count_table_regions needs the regions 'cds' and 'uorf'")
  if (is.na(simGenome["features_table"]))
    stop("simGenome has no features table: build it with simGenome(architecture = )")
  features <- read_features_table(simGenome)[!is.na(read_group)]
  txdb <- ORFik::loadTxdb(simGenome[["txdb"]])
  leaders <- ORFik::loadRegion(txdb, "leaders")
  cds <- ORFik::loadRegion(txdb, "cds")
  genes <- rownames(count_table_regions)
  L <- setNames(rep(0L, length(genes)), genes)
  L[names(leaders)[names(leaders) %in% genes]] <- as.integer(sum(width(leaders[names(leaders) %in% genes])))
  C <- L + setNames(as.integer(sum(width(cds[genes]))), genes)
  cds_codon <- setNames(rep("ATG", length(genes)), genes)

  col <- SummarizedExperiment::colData(count_table_regions)
  libtype <- as.character(col$libtype)
  condition <- if ("condition" %in% names(col)) as.character(col$condition) else rep("", nrow(col))
  cds_counts <- SummarizedExperiment::assay(count_table_regions, "cds")
  orf_counts <- SummarizedExperiment::assay(count_table_regions, "uorf")
  share <- matrix(NA_real_, nrow(features), ncol(cds_counts),
                  dimnames = list(features$read_group, colnames(cds_counts)))
  by_gene <- split(seq_len(nrow(features)), features$transcript_id)
  # Only genes in this count table get shares; rows of other genes stay NA and
  # are dropped by simNGScoverage() together with their ranges.
  by_gene <- by_gene[names(by_gene) %in% genes]
  # Opt-in per-gene factor on the extra features' initiation (mean 1, log-normal), drawn once for all libraries.
  # No random numbers are drawn when translon_gene_sd is 0, so default runs keep their random stream.
  gene_factor <- setNames(rep(1, length(by_gene)), names(by_gene))
  sd_g <- if (is.null(params$translon_gene_sd)) 0 else params$translon_gene_sd
  if (sd_g > 0 && length(by_gene))
    gene_factor[] <- exp(stats::rnorm(length(by_gene), -sd_g^2 / 2, sd_g))
  # Genes that keep the start-codon table (translon_exempt; default: reinitiation-type genes in ISR-type scenarios).
  exempt <- rdg_translon_exempt(params, names(by_gene), lapply(by_gene, function(r) features$class[r]),
                                lapply(by_gene, function(r) features$tx_end[r]), L[names(by_gene)])
  for (cond in unique(condition)) {
    p <- rdg_condition_parameters(params, cond)
    libs <- which(condition == cond)
    gene_load <- lapply(names(by_gene), function(g) {
      rows <- by_gene[[g]]
      rdg_gene_loads(features$tx_start[rows], features$tx_end[rows], features$class[rows],
                     features$start_codon[rows], L[[g]], C[[g]], p, cds_codon[[g]],
                     efficiency = if ("efficiency" %in% names(features)) features$efficiency[rows],
                     gene_factor = gene_factor[[g]], exempt = exempt[[g]])
    })
    names(gene_load) <- names(by_gene)
    for (g in names(by_gene)) {
      rows <- by_gene[[g]]
      loads <- gene_load[[g]]
      total <- loads$cds_load + sum(loads$load)
      share[rows, libs] <- if (sum(loads$load) > 0) loads$load / sum(loads$load) else 1 / length(rows)
      for (j in libs[libtype[libs] == "RFP"]) {
        translated <- cds_counts[g, j] + orf_counts[g, j]
        if (translated <= 0 || total <= 0) next
        to_cds <- stats::rbinom(1L, translated, loads$cds_load / total)
        cds_counts[g, j] <- to_cds
        orf_counts[g, j] <- translated - to_cds
      }
    }
  }
  # Genes without translated extra features translate only their CDS.
  no_features <- setdiff(genes, names(by_gene))
  rfp <- which(libtype == "RFP")
  if (length(no_features) && length(rfp)) {
    cds_counts[no_features, rfp] <- cds_counts[no_features, rfp] + orf_counts[no_features, rfp]
    orf_counts[no_features, rfp] <- 0
  }
  SummarizedExperiment::assay(count_table_regions, "cds") <- cds_counts
  SummarizedExperiment::assay(count_table_regions, "uorf") <- orf_counts
  S4Vectors::metadata(count_table_regions)$rdg_feature_share <- share
  S4Vectors::metadata(count_table_regions)$rdg_parameters <- params
  if (sd_g > 0) S4Vectors::metadata(count_table_regions)$rdg_gene_factor <- gene_factor
  if (any(exempt)) S4Vectors::metadata(count_table_regions)$rdg_translon_exempt <- names(exempt)[exempt]
  count_table_regions
}

# Which translated features (rows of the features table, read_group order) belong
# to the given transcripts; used in tests and by callers that subset genes.
features_in_genes <- function(simGenome, genes) {
  f <- read_features_table(simGenome)[!is.na(read_group)]
  f$transcript_id %in% genes
}
