#!/usr/bin/env Rscript
# Replicate-consensus peak annotation (ChIPseeker tables) and HOMER known motifs, drawn with ggplot2.
args <- commandArgs(TRUE)
lib <- file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "cutntag_lib.R")
source(lib)
ann_dir <- args[1]; homer_dir <- args[2]

plots <- list()
fs <- list.files(ann_dir, pattern = "_annotated\\.csv$", full.names = TRUE)
ann <- do.call(rbind, lapply(fs, function(f) {
    x <- read.csv(f, stringsAsFactors = FALSE)
    if (nrow(x) == 0) return(NULL)
    data.frame(set = sub("_annotated\\.csv$", "", basename(f)), annotation = x$annotation,
               distanceToTSS = x$distanceToTSS, width = x$end - x$start0)
}))
if (!is.null(ann) && nrow(ann) > 0) {
    plots$consensus_n <- ggplot(as.data.frame(table(set = ann$set)), aes(set, Freq)) + geom_col(fill = "#4575b4") +
        coord_flip() + labs(title = "Replicate-consensus peaks per group",
             subtitle = "Per target_condition group: narrow = IDR-optimal replicate pair; broad = merged peaks found in >= consensus_min_reps replicates",
             x = NULL, y = "Peaks")
    plots$consensus_width <- ggplot(ann, aes(set, width)) + geom_violin(scale = "width", fill = "grey80") +
        scale_y_log10() + coord_flip() + labs(title = "Replicate-consensus peak width", x = NULL, y = "Width (bp, log10)")
    plots <- c(plots, annotation_plots(ann, group_col = "set", title_prefix = "Replicate-consensus peaks: "))
    for (s in unique(ann$set)) {
        plots[[paste0("pie_", s)]] <- annotation_pie(ann[ann$set == s, ], paste0(s, ": genomic features"))
    }
}

hs <- list.files(homer_dir, pattern = "_knownResults\\.txt$", full.names = TRUE)
for (f in hs) {
    k <- tryCatch(read.delim(f, check.names = FALSE, stringsAsFactors = FALSE), error = function(e) NULL)
    if (is.null(k) || nrow(k) == 0) next
    k <- head(k, 15)
    k$motif <- sub("/.*$", "", k[["Motif Name"]])
    k$motif <- factor(k$motif, levels = rev(unique(k$motif)))
    k$neglogp <- -k[["Log P-value"]] / log(10)
    k$target_pct <- as.numeric(sub("%", "", k[["% of Target Sequences with Motif"]]))
    key <- sub("_knownResults\\.txt$", "", basename(f))
    plots[[paste0("motif_", key)]] <- ggplot(k, aes(neglogp, motif, size = target_pct)) +
        geom_point(colour = "#d73027") +
        labs(title = paste(key, "- top HOMER known motifs"), x = "-log10 p-value", y = NULL, size = "% targets")
}
save_section(plot_section("Annotation and motifs", plots), "03_annotation.rds")
