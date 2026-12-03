# Build inst/extdata/rfp_geometry_ultraperiodic_human.rds: the read geometry of the human ultraperiodic merged track
# (the library x read-length pairs with ~90%+ frame 0 that make up
# ~/livemount/Bio_data/processed_data/all_merged-Homo_sapiens_high_periodicity, listed in its
# ultraperiodic_manifest.csv: 293 pairs from 35 studies). Used by the "clean" preset (2026-12-03).
# Run from the package root: Rscript analysis/geometry_bank/build_ultraperiodic_geometry.R
#
# Source: the same stored collection frame table as build_geometry_bank.R (CDS P-site counts per frame after each
# library's own per-length P-site shift `offset`), restricted to the manifest pairs (their own mapper). Per length l,
# read-weighted over the pairs: P(l) = CDS reads of l / all CDS reads; for a pair with shift o the A-site offset
# a = -o + 3 gets its frame-0 reads, a - 1 frame 1, a + 1 frame 2 (same convention as the geometry bank). Lengths
# with < 1e5 reads are dropped.
suppressPackageStartupMessages(library(data.table))
B <- "~/livemount/Bio_data"
m <- fread(file.path(B, "processed_data/all_merged-Homo_sapiens_high_periodicity/ultraperiodic_manifest.csv"))
x <- fst::read_fst(path.expand(file.path(B, "processed_data/all_samples-Homo_sapiens/QC_STATS/frames_per_library_length.fst")),
                   as.data.table = TRUE)
y <- x[m[, .(experiment, Run, read_length = length, mapper)], on = .(experiment, Run, read_length, mapper), nomatch = NULL]
stopifnot(nrow(y) == nrow(m))
y[, n := frame0 + frame1 + frame2]
keep <- y[, .(n = sum(n)), by = read_length][n >= 1e5, read_length]
y <- y[read_length %in% keep]
d <- rbind(y[, .(fragment_length = read_length, site_offset = -offset + 3L, w = frame0)],
           y[, .(fragment_length = read_length, site_offset = -offset + 2L, w = frame1)],
           y[, .(fragment_length = read_length, site_offset = -offset + 4L, w = frame2)])
d <- d[w > 0, .(probability = sum(w)), by = .(fragment_length, site_offset)]
d[, `:=`(fragment_length = as.integer(fragment_length), site_offset = as.integer(site_offset),
         probability = probability / sum(probability))]
setorder(d, fragment_length, site_offset)
libs <- y[, .(cds_reads = sum(n), frame0 = sum(frame0) / sum(n), lengths = paste(sort(read_length), collapse = "/")),
          by = .(study = experiment, run = Run)]
out <- list(
  source = paste0("coverageSim analysis/geometry_bank/build_ultraperiodic_geometry.R (", Sys.Date(), "): human ",
                  "ultraperiodic merged track, ", nrow(y), " library x read-length pairs from ", uniqueN(y$Run),
                  " libraries / ", uniqueN(y$experiment), " studies; read-weighted, A-site convention, frame-1/2 reads ",
                  "as offsets -1/+1; lengths with >= 1e5 reads"),
  site_reference = "a_site",
  distribution = as.data.frame(d),
  libraries = as.data.frame(libs),
  frame0 = y[, sum(frame0) / sum(n)])
saveRDS(out, "inst/extdata/rfp_geometry_ultraperiodic_human.rds", compress = "xz")
cat(out$source, "\n"); cat("pooled frame 0", round(out$frame0, 3), "\n")
print(d[, .(share = round(sum(probability), 3)), by = fragment_length])
