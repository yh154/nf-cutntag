#!/usr/bin/env Rscript
# One ChIPseeker annotation of the DiffBind consensus, joined to every contrast's results.
args <- commandArgs(TRUE)
lib <- file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "cutntag_lib.R")
source(lib)
consensus <- args[1]; res_dir <- args[2]; txdb <- args[3]; genes <- args[4]
up <- as.numeric(args[5]); down <- as.numeric(args[6])
fdr <- as.numeric(args[7]); lfc <- as.numeric(args[8])
sample_files <- args[9:length(args)]   # site_sample_info.csv + contrast_samples.csv, in any order
sample_info <- sample_files[basename(sample_files) == "site_sample_info.csv"]
contrast_samples <- read.csv(sample_files[basename(sample_files) == "contrast_samples.csv"], stringsAsFactors = FALSE)

x <- read_bed_safe(consensus, c("chr", "start0", "end", "site_id"))
ann <- annotate_sites(x, txdb, genes, up, down)
info <- read.csv(sample_info, stringsAsFactors = FALSE, check.names = FALSE)   # per-sample signal, called flags, width
ann <- merge(ann, info, by = "site_id", all.x = TRUE, sort = FALSE)
ann <- ann[order(ann$chr, ann$start0), ]
lead <- c("site_id", "chr", "start0", "end", setdiff(names(info), c("site_id", "width")), "width")
ann <- ann[, c(lead, setdiff(names(ann), lead))]
dir.create("overall", showWarnings = FALSE)
write.csv(ann, "overall/diffbind_sites_annotated.csv", row.names = FALSE)

contrast_pies <- list()
for (f in list.files(res_dir, pattern = "\\.csv$", full.names = TRUE)) {
    cname <- sub("\\.csv$", "", basename(f))
    r <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
    out <- merge(r, ann, by = "site_id", all.x = TRUE, sort = FALSE)
    out <- out[order(out$FDR, out$p_value), c(names(r), setdiff(names(ann), "site_id"))]
    # keep signal + called columns only for the samples of the two compared groups
    keep <- contrast_samples$sample[contrast_samples$contrast == cname]
    if (length(keep) == 0) stop("no samples recorded for contrast ", cname)
    all_s <- sub("_called$", "", grep("_called$", names(info), value = TRUE))
    out <- out[, !(names(out) %in% c(setdiff(all_s, keep), paste0(setdiff(all_s, keep), "_called")))]
    dir.create(file.path("contrasts", cname), recursive = TRUE, showWarnings = FALSE)
    write.csv(out, file.path("contrasts", cname, "all_tested_sites_annotated.csv"), row.names = FALSE)

    # genomic-feature pies for the significant sites of this contrast (same thresholds as the volcano)
    sig <- out[!is.na(out$FDR) & out$FDR <= fdr & abs(out$log2_fold) >= lfc, ]
    up_s <- sig[sig$log2_fold > 0, ]; down_s <- sig[sig$log2_fold < 0, ]
    contrast_pies[[cname]] <- tag_group(annotation_pie_row(sig, up_s, down_s, cname), cname)
}

plots <- c(list(pie = annotation_pie(ann, "DiffBind sites (MACS3 peaks merged across samples): genomic features")),
           annotation_plots(ann, title_prefix = "DiffBind sites: "))
save_section(plot_section("Differential binding: annotation", plots), "02_annotation.rds")
save_section(plot_section("Differential binding: contrasts (genomic features)", contrast_pies), "03b_contrast_annotation.rds")
