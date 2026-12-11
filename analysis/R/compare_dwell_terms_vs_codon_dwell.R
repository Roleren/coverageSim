# Compare the unified dwell model (dwell_terms, ORFik >= 1.29.33) with the existing S12 dwell atlas layer
# (inst/extdata/codon_dwell_human.csv: atlas_consensus = median of 367 study means, 2,960 libraries).
#
# Per offset (-10..+5 from the A site) x sense codon: codon effect = aa + syn of dwell_terms, re-centred unweighted
# (mean over the 61 codons = 0 per offset, the codon_dwell_human.csv convention; dwell_terms are frequency-weighted
# sum-to-zero), against atlas_consensus (also re-centred, a no-op up to rounding). Reports per offset Pearson /
# Spearman r, regression slope (dwell_terms on atlas) and sds. Not a test: needs a consensus table.
#
# Usage (from the package root):
#   Rscript analysis/R/compare_dwell_terms_vs_codon_dwell.R [dwell_terms path or version folder] [out.tsv]
# Without arguments: the shipped snapshot (load_dwell_terms("homo_sapiens")), output to stdout only.

suppressMessages({
  if (requireNamespace("devtools", quietly = TRUE) && file.exists("DESCRIPTION")) devtools::load_all(".", quiet = TRUE) else
    library(coverageSim)
  library(data.table)
})
args <- commandArgs(trailingOnly = TRUE)
dt <- if (length(args) >= 1 && nzchar(args[1])) load_dwell_terms("homo_sapiens", path = args[1]) else
  load_dwell_terms("homo_sapiens")
out <- if (length(args) >= 2) args[2] else NULL

x <- dt$terms[term_class %in% c("aa", "syn") & window == dt$window]
code <- Biostrings::GENETIC_CODE
sense <- names(code)[code != "*"]
grid <- CJ(offset = sort(unique(as.integer(x$offsets))), codon = sense)
grid[, aa := unname(code[codon])]
a <- x[term_class == "aa", .(offset = as.integer(offsets), aa = level1, est_aa = estimate)]
s <- x[term_class == "syn", .(offset = as.integer(offsets), codon = level1, est_syn = estimate)]
grid <- merge(merge(grid, a, by = c("offset", "aa"), all.x = TRUE), s, by = c("offset", "codon"), all.x = TRUE)
grid[is.na(est_aa), est_aa := 0][is.na(est_syn), est_syn := 0]
grid[, udm := est_aa + est_syn][, udm := udm - mean(udm), by = offset]

atlas <- fread(system.file("extdata", "codon_dwell_human.csv", package = "coverageSim"))
atlas[, atlas := atlas_consensus - mean(atlas_consensus), by = offset]
m <- merge(grid, atlas[, .(offset, codon, atlas, study_sd, library_sd)], by = c("offset", "codon"))

res <- m[, .(n = .N, pearson = cor(udm, atlas), spearman = cor(udm, atlas, method = "spearman"),
             slope = unname(coef(lm(udm ~ atlas))[2]), sd_udm = sd(udm), sd_atlas = sd(atlas),
             atlas_study_sd = mean(study_sd)), by = offset][order(offset)]
all <- m[, .(offset = NA_integer_, n = .N, pearson = cor(udm, atlas), spearman = cor(udm, atlas, method = "spearman"),
             slope = unname(coef(lm(udm ~ atlas))[2]), sd_udm = sd(udm), sd_atlas = sd(atlas),
             atlas_study_sd = mean(study_sd))]
res <- rbind(res, all)
cat("dwell_terms:", dt$model_version, basename(dt$source), "| scope", dt$scope, "| window", dt$window, "\n")
cat("codon_dwell_human.csv atlas_consensus vs aa + syn (re-centred unweighted); last row = all offsets pooled\n")
print(res[, lapply(.SD, function(v) if (is.numeric(v)) signif(v, 3) else v)])
top <- m[order(-abs(udm - atlas))][1:10, .(offset, codon, aa, udm = round(udm, 3), atlas = round(atlas, 3))]
cat("\nlargest differences (offset x codon):\n"); print(top)
if (!is.null(out)) fwrite(res, out, sep = "\t")
