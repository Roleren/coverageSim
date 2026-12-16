# Build the shipped unified dwell model snapshots (inst/extdata/dwell_terms_<organism>_<version>.csv.gz + .README and
# dwell_terms_spread_<organism>_<version>.csv.gz), the default codon-weight source of simNGScoverage(seq_bias = "AUTO")
# since the v2 default switch (2026-12-16). Run once on the shared server from the package root:
#   Rscript analysis/R/build_dwell_terms_snapshots.R
# Consensus rows only (scope consensus:<organism>; tech_* read-end rows dropped), the spread table as written by the
# atlas merge step (ORFik dwell_terms_spread(), study = BioProject). Both are aggregates over public libraries.
suppressMessages({library(data.table); library(fst)})
atlas <- "/home/rstudio/shared_workspace/hakon_playground/codon_dwell"
src <- list(
  homo_sapiens = list(version = "v2_20261211",
                      dir = "/home/rstudio/livemount/Bio_data/references/homo_sapiens/dwell_model/v2_20261211",
                      spread = file.path(atlas, "udm_atlas_v2_refresh_20261214/out/dwell_terms_spread.fst")),
  mus_musculus = list(version = "v2_20261214",
                      dir = file.path(atlas, "udm_atlas_v2_mus_musculus_20261214/out/dwell_model/mus_musculus/dwell_model",
                                      "v2_20261214"),
                      spread = file.path(atlas, "udm_atlas_v2_mus_musculus_20261214/out/dwell_terms_spread.fst")))
out <- "inst/extdata"
stopifnot(dir.exists(out))
now <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
for (org in names(src)) {
  s <- src[[org]]
  f <- file.path(s$dir, "dwell_terms.fst")
  x <- read_fst(f, as.data.table = TRUE)
  x <- x[x$scope == paste0("consensus:", org) & !startsWith(x$term_class, "tech")]
  stopifnot(nrow(x) > 0, length(unique(x$model_version)) == 1L)
  base <- file.path(out, paste0("dwell_terms_", org, "_", s$version))
  fwrite(x, paste0(base, ".csv.gz"))
  sp <- read_fst(s$spread, as.data.table = TRUE)
  stopifnot(all(c("window", "term_class", "term", "sd_study", "sd_library") %in% names(sp)))
  sfile <- file.path(out, paste0("dwell_terms_spread_", org, "_", s$version, ".csv.gz"))
  fwrite(sp, sfile)
  readme <- readLines(file.path(s$dir, "README"))
  writeLines(c(readme,
               paste0("snapshot: consensus:", org, " rows only, tech rows dropped; copied ", now, " from ", f, " (md5 ",
                      unname(tools::md5sum(f)), ")"),
               paste0("spread: ", basename(sfile), " from ", s$spread, " (md5 ", unname(tools::md5sum(s$spread)),
                      "; ORFik dwell_terms_spread() over the elong library fits, study = BioProject; ",
                      max(sp$n_lib, na.rm = TRUE), " libraries, ", max(sp$n_study, na.rm = TRUE), " studies)")),
             paste0(base, ".README"))
  cat(org, s$version, nrow(x), "rows,", nrow(sp), "spread rows\n")
}
