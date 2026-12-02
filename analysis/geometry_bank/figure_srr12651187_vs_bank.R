# Read-length profile of SRR12651187 (all reads; legacy coverageSim geometry; CDS reads after P-shift) against the
# geometry bank (median and 10-90% band over 497 libraries). Usage: Rscript figure_srr12651187_vs_bank.R <out.png>
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
out <- commandArgs(TRUE)[1]
bd <- "~/livemount/Bio_data/processed_data/"
raw <- fread(path.expand(paste0(bd, "PRJNA663848-homo_sapiens/aligned/ofst/read_length_distribution/SRR12651187.csv")))
raw <- raw[read_length %in% 25:36, .(fragment_length = read_length, p = count / sum(count))]
leg <- as.data.table(readRDS("inst/extdata/realistic_rfp_geometry_SRR12651187.rds")$distribution)[
  , .(p = sum(probability)), by = fragment_length]
fr <- fst::read_fst(path.expand(paste0(bd, "all_samples-Homo_sapiens/QC_STATS/frames_per_library_length.fst")),
                    as.data.table = TRUE)[Run == "SRR12651187" & mapper == "unique" & read_length %in% 25:36]
cds <- fr[, .(fragment_length = read_length, p = (frame0 + frame1 + frame2) / sum(frame0 + frame1 + frame2))]
b <- readRDS("inst/extdata/rfp_geometry_bank_human.rds")
lp <- as.data.table(b$bank)[, .(p = sum(probability)), by = .(run, fragment_length)]
lp <- CJ(run = unique(lp$run), fragment_length = 25:36)[lp, p := i.p, on = .(run, fragment_length)][is.na(p), p := 0]
band <- lp[, .(lo = quantile(p, 0.1), hi = quantile(p, 0.9)), by = fragment_length]
med <- as.data.table(b$median)[, .(p = sum(probability)), by = fragment_length]
lines <- rbind(raw[, series := "SRR12651187 all reads (raw)"],
               leg[, series := "SRR12651187 legacy coverageSim table"],
               cds[, series := "SRR12651187 CDS reads after P-shift"],
               med[, series := "Bank median (497 libraries)"])
lines[, series := factor(series, levels = unique(series))]
cols <- c("#2a78d6", "#eb6834", "#1baf7a", "#6250d6")
g <- ggplot() +
  geom_ribbon(data = band, aes(fragment_length, ymin = lo, ymax = hi), fill = "#6250d6", alpha = 0.15) +
  geom_line(data = lines, aes(fragment_length, p, colour = series), linewidth = 0.9) +
  geom_point(data = lines, aes(fragment_length, p, colour = series), size = 2.2) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_x_continuous(breaks = 25:36) +
  labs(x = "Read length (nt)", y = "Share of reads (25-36 nt)",
       title = "SRR12651187 is bimodal only in all reads; CDS reads and the bank peak at 28-29 nt",
       subtitle = "Shaded: 10-90% of bank libraries per length. Lengths the P-shift did not accept are missing (CDS, bank).") +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom", panel.grid.minor = element_blank()) +
  guides(colour = guide_legend(nrow = 2))
ggsave(out, g, width = 9, height = 5.5, dpi = 150, bg = "white")
