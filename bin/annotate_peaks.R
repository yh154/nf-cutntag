#!/usr/bin/env Rscript
# ChIPseeker annotation of one consensus peak set -> CSV (coordinates + stats + annotation).
args <- commandArgs(TRUE)
lib <- file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "cutntag_lib.R")
source(lib)
consensus <- args[1]; peak_type <- args[2]; txdb <- args[3]; genes <- args[4]
up <- as.numeric(args[5]); down <- as.numeric(args[6]); out <- args[7]

cols <- if (peak_type == "narrow") {
    c("chr", "start0", "end", "name", "score", "strand", "signal", "neg_log10_p", "neg_log10_q",
      "summit_offset", "local_idr", "global_idr")
} else {
    c("chr", "start0", "end", "n_replicates")
}
x <- read_bed_safe(consensus, cols)
x$strand <- NULL
x$site_id <- site_id(x$chr, x$start0, x$end)
ann <- annotate_sites(x, txdb, genes, up, down)
ann <- ann[, c("site_id", setdiff(names(ann), "site_id"))]
write.csv(ann, out, row.names = FALSE)
