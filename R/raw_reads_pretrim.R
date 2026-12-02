#' Turn simulated raw reads into a pre-trimmed upload
#'
#' Many public Ribo-seq runs were uploaded after adapter trimming: reads of
#' variable length, sometimes with the 3' UMI and barcode or a few adapter
#' bases left, sometimes with the 5' UMI still on. This cuts the reads of a
#' \code{\link{simulate_raw_reads}} library the way such an upload was cut and
#' writes a new FASTQ and truth table, so a detector can be tested on reads with
#' no adapter left to find. Read 1 only.
#'
#' @param out the return value of \code{\link{simulate_raw_reads}}.
#' @param out_prefix output path without extension.
#' @param keep3 what stays behind the insert: "umi" (the untemplated 3' base,
#'   poly(A) tail, spacer, 3' UMI and barcode: only the linker and adapter were
#'   removed), "polya" (the untemplated 3' base and the poly(A) tail) or "none"
#'   (only the untemplated 3' base).
#' @param keep5 TRUE (default) to leave the 5' UMI and barcode on; FALSE removes
#'   everything before the untemplated 5' bases.
#' @param residual adapter bases left behind the cut: weights named by the
#'   number of bases, default none.
#' @param min_length reads shorter than this after cutting are dropped (as a
#'   trimmer's length filter would), default 15.
#' @return invisibly the paths of the FASTQ and truth files. The truth table is
#'   the input one for the kept reads, with positions moved to the cut read and
#'   two more columns: \code{trim5} (bases cut from the 5' end) and
#'   \code{read_length_out}.
#' @export
raw_reads_pretrim <- function(out, out_prefix, keep3 = c("umi", "polya", "none"),
                              keep5 = TRUE, residual = c("0" = 1), min_length = 15L) {
  keep3 <- match.arg(keep3)
  fastq <- out$files[grep("^fastq", names(out$files))][1]
  residual_n <- suppressWarnings(as.integer(names(residual)))
  if (anyNA(residual_n) || any(residual_n < 0L) || any(residual < 0) || sum(residual) <= 0) {
    stop("residual must be weights named by numbers of adapter bases")
  }
  text <- c("umi5", "barcode5", "add5", "add3", "umi3", "barcode3", "seqname")
  truth <- data.table::fread(out$files[["truth"]], na.strings = "NA",
                             colClasses = list(character = text))
  for (column in intersect(c(text, "umi5b"), names(truth))) {
    truth[is.na(get(column)), (column) := ""]
  }
  lines <- readLines(fastq)
  index <- seq(1L, length(lines), by = 4L)
  if (length(index) != nrow(truth)) stop("FASTQ and truth table differ in read count")
  sequence <- lines[index + 1L]
  quality <- lines[index + 3L]
  width <- nchar(sequence)
  tail_start <- truth$insert_end_read + nchar(truth$add3) + 1L
  stop3 <- switch(keep3,
    umi = truth$adapter_start_read - 1L,
    polya = tail_start + truth$polya_len - 1L,
    none = tail_start - 1L)
  if (length(residual_n) > 1L) {
    stop3 <- stop3 + residual_n[sample.int(length(residual_n), length(stop3), replace = TRUE,
                                           prob = residual)]
  } else {
    stop3 <- stop3 + residual_n
  }
  stop3 <- pmin(stop3, width)
  start5 <- if (keep5) rep(1L, nrow(truth)) else truth$insert_start_read - nchar(truth$add5)
  kept <- stop3 - start5 + 1L >= min_length
  shift <- start5[kept] - 1L
  stop3 <- stop3[kept]
  start5 <- start5[kept]
  truth <- truth[kept]
  for (column in c("insert_start_read", "insert_end_read", "adapter_start_read")) {
    truth[, (column) := get(column) - shift]
  }
  truth[, `:=`(trim5 = shift, read_length_out = stop3 - start5 + 1L)]
  truth[, insert_complete := insert_end_read <= read_length_out]
  records <- rbind(lines[index[kept]], substr(sequence[kept], start5, stop3), "+",
                   substr(quality[kept], start5, stop3))
  dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)
  files <- c(fastq = paste0(out_prefix, ".fastq.gz"), truth = paste0(out_prefix, "_truth.csv.gz"))
  connection <- gzfile(files[["fastq"]], "w")
  writeLines(as.vector(records), connection)
  close(connection)
  data.table::fwrite(truth, files[["truth"]])
  invisible(files)
}
