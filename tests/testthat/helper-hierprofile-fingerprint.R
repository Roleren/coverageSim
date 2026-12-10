# Tiny default simulation (simulated RPF fragments, default sequence bias, RNase kernel and DMN) with a fixed seed,
# reduced to one md5 of its reads; used to show that the opt-in layers of hierarchical_profile.R change nothing when
# they are off. The reference value was produced on origin/master 9a60d19 (before the layers existed).
hierprofile_fingerprint <- function(seed = 11, seq_bias = "AUTO") {
  set.seed(seed)
  root <- tempfile("hp-fp-"); dirs <- file.path(root, c("genome", "exp", "out"))
  for (d in dirs) dir.create(d, recursive = TRUE)
  sg <- suppressWarnings(simGenome(n = 4, out_dir = dirs[1], max_uorfs = 0, cds_length = rep(300, 4),
                                   leader_length = rep(60, 4), trailer_length = rep(90, 4), export_txdb = TRUE,
                                   debug_on = FALSE))
  cds <- ORFik::loadRegion(sg["txdb"], "cds")
  ct <- simCountTables(cds, libtypes = "RFP", print_statistics = FALSE, plot_PCA = FALSE, interceptMean = 7,
                       replicates = 2)
  rt <- simCountTablesRegions(ct, regionsToSample = c("leader", "cds", "trailer"))
  e <- suppressMessages(simNGScoverage(sg, rt, out_dir = dirs[3], exp_name = "fp", exp_save_dir = dirs[2],
                                       validate = FALSE, seq_bias = seq_bias))
  reads <- data.table::rbindlist(lapply(ORFik::filepath(e, "default"), function(f) {
    x <- data.table::as.data.table(ORFik::fimport(f))
    x[, file := basename(f)]
  }), fill = TRUE)
  data.table::setorderv(reads, names(reads))
  out <- tempfile(fileext = ".csv"); data.table::fwrite(reads, out)
  unname(tools::md5sum(out))
}
