# Build inst/extdata/rfp_geometry_bank_human.rds: per-library read geometry (CDS read-length shares, A-site
# offsets and frame leakage) of a few hundred public human Ribo-seq libraries, from the stored collection frame table
# (no reads are re-read). Run from the package root: Rscript analysis/geometry_bank/build_geometry_bank.R [min_frame0]
#   min_frame0 0.6 (default) -> inst/extdata/rfp_geometry_bank_human.rds (the original bank, unchanged);
#   min_frame0 0.4 -> inst/extdata/rfp_geometry_bank_human_wide.rds (rfp_geometry_bank(wide = TRUE): covers the real
#   frame-0 range p10-p90 0.43-0.75 of the source libraries, used by the frame_spread option).
#
# Source: ~/livemount/Bio_data/processed_data/all_samples-Homo_sapiens/QC_STATS/frames_per_library_length.fst
#   (one row per library x mapper x accepted read length: CDS P-site counts per frame after the library's own
#   per-length P-site shift, and that shift as `offset`). Unique mappers only.
# Per library and length l with P-site shift o (negative, 5' -> P site) and frame counts f0/f1/f2:
#   P(l) = CDS reads of l / CDS reads of the library (CDS reads, not all reads: whole-library length shares include
#          rRNA/ncRNA fragments, which made the single-library SRR12651187 geometry bimodal);
#   A-site offset a = -o + 3; frame-1 reads come from site offset a - 1, frame-2 reads from a + 1, so
#   P(l, a) = P(l) f0, P(l, a - 1) = P(l) f1, P(l, a + 1) = P(l) f2 (same convention as learn_fragment_geometry()).
# Codon-off shifts (2026-12-10): a library's P-site shift for one length can be a whole codon off (the frame counts
#   cannot show it: they are the same modulo 3), which moves that length's reads 3 nt at the start and stop codons.
#   Example: the 2026-12-02 bank had SRR24474729 at shift -11 for 25-30 nt and -14 for 31 nt (its P-shift then; now
#   -12 / -13), so simulations with that library put the 31 nt start peak 3 nt off the other lengths. A length whose
#   shift is >= 2 nt from the library's read-weighted modal shift is moved by whole codons to the frame-equivalent
#   shift nearest the mode (o + 3 * round((mode - o) / 3)); frame shares are unchanged.
# Selection: lengths 25-36 with a P-site shift of 8-16 nt (after the codon correction); libraries with >= 1e6 CDS reads in those lengths,
#   >= 6 such lengths and pooled frame 0 >= min_frame0; at most 2 libraries per study (seed 1).
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(TRUE)
min_frame0 <- if (length(args)) as.numeric(args[1]) else 0.6
# optional second argument: an earlier bank .rds whose library set is rebuilt (2026-12-10: the shipped banks were
# rebuilt with those of their 497 / 909 libraries that still pass the filters)
keep_from <- if (length(args) > 1) args[2] else NA_character_
out_file <- if (min_frame0 == 0.6) "inst/extdata/rfp_geometry_bank_human.rds" else "inst/extdata/rfp_geometry_bank_human_wide.rds"
src <- "~/livemount/Bio_data/processed_data/all_samples-Homo_sapiens/QC_STATS/frames_per_library_length.fst"
x <- fst::read_fst(path.expand(src), as.data.table = TRUE)[mapper == "unique" & read_length %in% 25:36]
stopifnot(!any(grepl("local", x$experiment)))
x[, n := frame0 + frame1 + frame2]
x <- x[n > 0]
x[, mode_offset := .SD[, .(w = sum(n)), by = offset][which.max(w), offset], by = Run]
x[, codon_moved := abs(offset - mode_offset) >= 2L]
x[codon_moved == TRUE, offset := offset + 3L * as.integer(round((mode_offset - offset) / 3))]
cat("lengths moved by whole codons:", x[, sum(codon_moved)], "of", nrow(x), "library x length pairs\n")
x <- x[offset <= -8 & offset >= -16]
lib <- x[, .(cds_reads = sum(n), frame0 = sum(frame0) / sum(n), n_lengths = .N,
             mode_length = read_length[which.max(n)]), by = .(study = experiment, run = Run)]
ok <- lib[cds_reads >= 1e6 & n_lengths >= 6 & frame0 >= min_frame0]
if (!is.na(keep_from)) {
  # rebuild the libraries of an earlier bank that still pass the filters (current shifts and frame counts)
  keep <- readRDS(keep_from)$libraries$run
  ok <- ok[run %in% keep]
  cat("kept", nrow(ok), "of", length(keep), "libraries of", keep_from, "\n")
} else {
  set.seed(1)
  ok <- ok[, .SD[sample(.N, min(.N, 2L))], by = study]
}
setorder(ok, study, run)
b <- x[ok[, .(run)], on = c(Run = "run")]
b[, p_len := n / sum(n), by = Run]
bank <- rbind(
  b[, .(study = experiment, run = Run, fragment_length = read_length, site_offset = -offset + 3L, probability = p_len * frame0 / n)],
  b[, .(study = experiment, run = Run, fragment_length = read_length, site_offset = -offset + 2L, probability = p_len * frame1 / n)],
  b[, .(study = experiment, run = Run, fragment_length = read_length, site_offset = -offset + 4L, probability = p_len * frame2 / n)])
bank <- bank[probability > 0, .(probability = sum(probability)), by = .(study, run, fragment_length, site_offset)]
bank[, probability := probability / sum(probability), by = run]
bank[, site_offset := as.integer(site_offset)]
setorder(bank, study, run, fragment_length, site_offset)

# Bank median: per length the median length share over libraries (renormalised), the most common (read-weighted)
# A-site offset and the median frame shares, spread like a library (a, a - 1, a + 1).
lp <- bank[, .(p = sum(probability)), by = .(run, fragment_length)]
lp <- CJ(run = unique(bank$run), fragment_length = sort(unique(bank$fragment_length)))[lp, p := i.p, on = .(run, fragment_length)]
lp[is.na(p), p := 0]
med_len <- lp[, .(p = median(p)), by = fragment_length][p > 0][, p := p / sum(p)]
b[, a := -offset + 3L]
mode_off <- b[, .(w = sum(n / sum(n))), by = .(read_length, a)][order(-w), .SD[1], by = read_length]
fr <- b[, .(f0 = median(frame0 / n), f1 = median(frame1 / n), f2 = median(frame2 / n)), by = read_length]
med <- merge(merge(med_len, mode_off[, .(fragment_length = read_length, a)], by = "fragment_length"),
             fr[, .(fragment_length = read_length, f0, f1, f2)], by = "fragment_length")
med[, s := f0 + f1 + f2]
median_dist <- rbind(med[, .(fragment_length, site_offset = a, probability = p * f0 / s)],
                     med[, .(fragment_length, site_offset = a - 1L, probability = p * f1 / s)],
                     med[, .(fragment_length, site_offset = a + 1L, probability = p * f2 / s)])
median_dist[, `:=`(site_offset = as.integer(site_offset), probability = probability / sum(probability))]
setorder(median_dist, fragment_length, site_offset)

out <- list(
  source = paste0("coverageSim analysis/geometry_bank/build_geometry_bank.R (", Sys.Date(), "): ",
                  nrow(ok), " public human Ribo-seq libraries from ", uniqueN(ok$study),
                  " studies (unique mappers, CDS reads per length after each library's own P-site shift, ",
                  "lengths 25-36, codon-off length shifts moved to the library's modal shift, >= 1e6 CDS reads, >= 6 lengths, frame 0 >= ", min_frame0, ", <= 2 libraries per study); ",
                  "A-site convention, frame-1/2 reads as offsets -1/+1"),
  site_reference = "a_site",
  bank = as.data.frame(bank),
  libraries = as.data.frame(ok),
  median = as.data.frame(median_dist))
saveRDS(out, out_file, compress = "xz")
cat(out$source, "\n")
print(med[, .(fragment_length, p = round(p, 3), a, f0 = round(f0 / s, 2))])
print(summary(ok))
