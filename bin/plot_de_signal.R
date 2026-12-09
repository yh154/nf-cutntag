#!/usr/bin/env Rscript
# Signal heatmaps + profiles around differential-site summits, one set per contrast (<contrast>.matrix.gz).
args <- commandArgs(TRUE)
lib <- file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "cutntag_lib.R")
source(lib)
plots <- list()
for (f in sort(list.files(args[1], pattern = "\\.matrix\\.gz$", full.names = TRUE))) {
    key <- sub("\\.matrix\\.gz$", "", basename(f))
    plots[[key]] <- tag_group(de_signal_plots(read_compute_matrix(f), key), key)
}
save_section(plot_section("Differential binding: signal around summits", plots), "04_de_signal.rds")
