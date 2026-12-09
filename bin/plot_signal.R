#!/usr/bin/env Rscript
# Profiles + heatmaps from deepTools computeMatrix output (ggplot2).
args <- commandArgs(TRUE)
lib <- file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "cutntag_lib.R")
source(lib)
tss <- args[1]; peaks_dir <- args[2]

plots <- list(tss = signal_plots(read_compute_matrix(tss), "TSS", centre_label = "TSS"))
for (f in sort(list.files(peaks_dir, pattern = "\\.peak_matrix\\.gz$", full.names = TRUE))) {
    key <- sub("\\.peak_matrix\\.gz$", "", basename(f))
    plots[[key]] <- signal_plots(read_compute_matrix(f), paste(key, "replicate-consensus peaks"), centre_label = "peak_center")
}
save_section(plot_section("Signal", plots), "02_signal.rds")
