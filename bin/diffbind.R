#!/usr/bin/env Rscript
# DiffBind: consensus (>= min-overlap samples, re-centred on summits), count + normalise ONCE,
# one analysis per contrast (DESeq2 or edgeR), orientation checks, CSV/BED outputs, ggplot2 figures (signal heatmaps around up/down sites are made downstream: COMPUTEMATRIX_DE + plot_de_signal.R).
lib <- file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "cutntag_lib.R")
source(lib)
suppressPackageStartupMessages(library(DiffBind))

a <- commandArgs(TRUE)
opt <- setNames(a[seq(2, length(a), 2)], sub("^--", "", a[seq(1, length(a), 2)]))
as_bool <- function(x) toupper(x) %in% c("TRUE", "T", "1", "YES")
cores <- as.integer(opt[["cores"]]); min_overlap <- as.integer(opt[["min-overlap"]])
summits_opt <- toupper(trimws(opt[["summits"]]))
summits <- if (summits_opt == "FALSE") FALSE else as.integer(summits_opt)   # R needs FALSE in capitals; 0 stays the integer 0
if (!isFALSE(summits) && (is.na(summits) || summits < 0)) stop("--summits must be FALSE or a non-negative integer")
fdr <- as.numeric(opt[["fdr"]]); lfc <- as.numeric(opt[["lfc"]])
block <- as_bool(opt[["block-batch"]]); spikein <- as_bool(opt[["spikein"]])

sheet <- read.csv(opt[["sheet"]], stringsAsFactors = FALSE, colClasses = "character", na.strings = "")
contrasts <- read.csv(opt[["contrasts"]], stringsAsFactors = FALSE, colClasses = "character", strip.white = TRUE)
sheet$Replicate <- as.integer(sheet$Replicate)
if (all(is.na(sheet$bamControl))) sheet$ControlID <- sheet$bamControl <- NULL
spike_reads <- suppressWarnings(as.numeric(sheet$SpikeinReads))
sheet$SpikeinReads <- NULL
if (spikein && (any(is.na(spike_reads)) || any(spike_reads <= 0))) stop("spike-in fragment counts missing for some samples")
dir.create("overall", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

# ---------------- consensus + counts + normalisation (once) ----------------
dba_obj <- dba(sampleSheet = sheet, minOverlap = min_overlap, bRemoveM = FALSE, bRemoveRandom = FALSE)
# Counting runs serially: DiffBind's parallel paths (mclapply fork, BiocParallel SOCK) both fail on
# R 4.5 / Bioc 3.20 ("wrong args for environment subassignment" / "object 'fragments' not found").
# DiffBind's dba.biocparallel.lapply falls back to BiocParallel's default backend (MulticoreParam with
# every core of the node, forked) even with bParallel = FALSE, so pin a serial backend explicitly.
BiocParallel::register(BiocParallel::SerialParam(), default = TRUE)
dba_obj$config$bpparam <- BiocParallel::SerialParam()
dba_obj$config$cores <- 1
dba_obj$config$RunParallel <- FALSE
dba_obj <- dba.count(dba_obj, minOverlap = min_overlap, summits = summits, bParallel = FALSE)
norm <- switch(opt[["normalize"]], lib = DBA_NORM_LIB, RLE = DBA_NORM_RLE, TMM = DBA_NORM_TMM)
dba_obj <- if (spikein) {
    # Spike-in fragment counts (from the process run) as library sizes = DiffBind's spike-in scheme
    message("Spike-in library sizes: ", paste(sheet$SampleID, spike_reads, sep = "=", collapse = ", "))
    dba.normalize(dba_obj, normalize = norm, library = spike_reads)
} else {
    dba.normalize(dba_obj, normalize = norm, library = DBA_LIBSIZE_FULL)
}

# ---------------- contrasts: one analysis each ----------------
factor_col <- c(condition = "Condition", batch = "Treatment")
used <- unique(factor_col[contrasts$factor])
terms <- unique(c(if (block || "Treatment" %in% used) "Treatment", if ("Condition" %in% used) "Condition"))
design <- paste("~", paste(terms, collapse = " + "))
message("Design: ", design)
for (i in seq_len(nrow(contrasts))) {
    cn <- c(factor_col[[contrasts$factor[i]]], contrasts$numerator[i], contrasts$reference[i])
    dba_obj <- if (i == 1) dba.contrast(dba_obj, design = design, contrast = cn) else dba.contrast(dba_obj, contrast = cn)
}
method <- if (opt[["method"]] == "edger") DBA_EDGER else DBA_DESEQ2
analysed <- function(d) {
    key <- if (opt[["method"]] == "edger") "edgeR" else "DESeq2"
    all(vapply(d$contrasts, function(cn) !is.null(cn[[key]]), logical(1)))
}
if (opt[["method"]] == "deseq2") dba_obj$config$DESeq2$fitType <- opt[["fit-type"]]
dba_obj <- dba.analyze(dba_obj, method = method, bBlacklist = FALSE, bGreylist = FALSE)
if (!analysed(dba_obj) && opt[["method"]] == "deseq2" && opt[["fit-type"]] != "mean") {
    # local dispersion fit can fail on small site sets ("out of vertex space"); fall back loudly
    warning(sprintf("DESeq2 fitType='%s' failed on %d sites; retrying with fitType='mean'",
                    opt[["fit-type"]], nrow(dba.peakset(dba_obj, bRetrieve = TRUE, DataType = DBA_DATA_FRAME))),
            call. = FALSE, immediate. = TRUE)
    dba_obj$config$DESeq2$fitType <- "mean"
    dba_obj <- dba.analyze(dba_obj, method = method, bBlacklist = FALSE, bGreylist = FALSE)
}
if (!analysed(dba_obj)) stop("DiffBind analysis failed for at least one contrast (see messages above)")

# orientation: DiffBind's Group / Group2 must be exactly numerator / reference
cs <- dba.show(dba_obj, bContrasts = TRUE)
if (nrow(cs) != nrow(contrasts)) stop(sprintf("DiffBind holds %d contrasts, %d requested", nrow(cs), nrow(contrasts)))
for (i in seq_len(nrow(contrasts))) {
    if (cs$Group[i] != contrasts$numerator[i] || cs$Group2[i] != contrasts$reference[i]) {
        stop(sprintf("Contrast %s: DiffBind used %s vs %s, but %s vs %s was requested",
                     contrasts$contrast[i], cs$Group[i], cs$Group2[i], contrasts$numerator[i], contrasts$reference[i]))
    }
}

# ---------------- overall outputs ----------------
pk <- dba.peakset(dba_obj, bRetrieve = TRUE, DataType = DBA_DATA_FRAME, score = DBA_SCORE_NORMALIZED)
names(pk)[1:3] <- c("chr", "start", "end")
pk$start0 <- pk$start - 1
pk$site_id <- site_id(pk$chr, pk$start0, pk$end)
samples <- setdiff(names(pk), c("chr", "start", "end", "start0", "site_id"))
write.table(pk[, c("chr", "start0", "end", "site_id")], "diffbind_sites.bed", sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)
write.csv(pk[, c("site_id", samples)], "overall/normalized_counts.csv", row.names = FALSE)
# per-sample normalised signal + called flags (DiffBind's `called` slot: rows = consensus sites, cols = samples)
called <- dba_obj$called
if (is.null(called) || nrow(called) != nrow(pk) || ncol(called) != length(samples))
    stop("dba_obj$called is missing or does not match the consensus sites / samples")
if (!is.null(colnames(called)) && all(samples %in% colnames(called))) called <- called[, samples, drop = FALSE]
called <- 1L * as.matrix(called)
colnames(called) <- paste0(samples, "_called")
write.csv(cbind(pk[, c("site_id", samples)], called, width = pk$end - pk$start0),
          "site_sample_info.csv", row.names = FALSE)
saveRDS(dba_obj, "overall/dba_object.rds")

lc <- log2(as.matrix(pk[, samples, drop = FALSE]) + 1)
meta <- sheet[match(samples, sheet$SampleID), ]

pca_plot <- function(m, md, title) {
    if (ncol(m) < 3 || nrow(m) < 3) return(NULL)
    v <- apply(m, 1, var)
    top <- m[order(v, decreasing = TRUE)[seq_len(min(1000, length(v)))], , drop = FALSE]
    pc <- prcomp(t(top))
    ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
    d <- data.frame(sample = colnames(m), PC1 = pc$x[, 1], PC2 = pc$x[, 2],
                    condition = md$Condition, batch = md$Treatment)
    ggplot(d, aes(PC1, PC2, colour = condition, shape = batch)) + geom_point(size = 3) +
        geom_text(aes(label = sample), size = 2.5, vjust = -1, show.legend = FALSE) +
        labs(title = title, x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]))
}

cm <- cor(lc)
hc <- hclust(as.dist(1 - cm))
d <- data.frame(a = rep(colnames(cm), ncol(cm)), b = rep(colnames(cm), each = nrow(cm)), r = as.vector(cm))
d$a <- factor(d$a, levels = colnames(cm)[hc$order]); d$b <- factor(d$b, levels = colnames(cm)[hc$order])
overview <- list(
    correlation = ggplot(d, aes(a, b, fill = r)) + geom_tile() +
        geom_text(aes(label = sprintf("%.2f", r)), size = 2.5) +
        scale_fill_gradient(low = "white", high = "#b2182b") + rotate_x + coord_fixed() +
        labs(title = sprintf("Pearson correlation of normalised counts (%d DiffBind merged sites)", nrow(lc)),
             x = NULL, y = NULL),
    pca = pca_plot(lc, meta, "PCA, all samples (normalised counts)"))
save_section(plot_section("Differential binding: overview", overview), "01_overview.rds")

# ---------------- per contrast ----------------
contrast_plots <- list()
contrast_samples <- list()   # contrast -> the samples of its two compared levels (used to trim the per-contrast CSVs)
for (i in seq_len(nrow(contrasts))) {
    cname <- contrasts$contrast[i]; num <- contrasts$numerator[i]; ref <- contrasts$reference[i]
    rep <- dba.report(dba_obj, contrast = i, th = 1, DataType = DBA_DATA_FRAME)
    names(rep)[1:3] <- c("chr", "start", "end")
    conc_num <- rep[[paste0("Conc_", num)]]; conc_ref <- rep[[paste0("Conc_", ref)]]
    # second orientation check: Fold must follow numerator - reference on significant sites.
    # With one design term Fold and the raw group means agree on every site. With two (batch + condition)
    # Fold is adjusted for the other term while Conc_* are raw means, so an unbalanced design legitimately
    # disagrees on some sites; a swapped contrast would disagree on most, so only a majority is required there.
    sig <- !is.na(rep$FDR) & rep$FDR <= fdr & abs(rep$Fold) > 0
    min_agree <- if (length(terms) > 1) 0.5 else 0.9
    if (!is.null(conc_num) && !is.null(conc_ref) && sum(sig) >= 10) {
        agree <- mean(sign(rep$Fold[sig]) == sign(conc_num[sig] - conc_ref[sig]))
        if (agree < min_agree) stop(sprintf("Contrast %s: Fold sign disagrees with %s - %s on %.0f%% of significant sites (design %s)",
                                            cname, num, ref, 100 * (1 - agree), design))
        if (agree < 0.9) message(sprintf("Contrast %s: Fold sign differs from raw %s - %s on %.0f%% of significant sites (expected with design %s: Fold is adjusted for the other term)",
                                         cname, num, ref, 100 * (1 - agree), design))
    }
    rep$start0 <- rep$start - 1
    rep$site_id <- site_id(rep$chr, rep$start0, rep$end)
    out <- data.frame(site_id = rep$site_id, conc = rep$Conc, conc_numerator = conc_num, conc_reference = conc_ref,
                      log2FC = rep$Fold, p_value = rep[["p-value"]], FDR = rep$FDR)
    names(out)[3:4] <- c(paste0("conc_", num), paste0("conc_", ref))
    out <- out[order(out$FDR, out$p_value), ]
    write.csv(out, file.path("results", paste0(cname, ".csv")), row.names = FALSE)
    in_contrast <- sheet[[factor_col[[contrasts$factor[i]]]]] %in% c(num, ref)
    contrast_samples[[i]] <- data.frame(contrast = cname, sample = sheet$SampleID[in_contrast])

    dir.create(file.path("contrasts", cname), recursive = TRUE, showWarnings = FALSE)
    is_sig <- !is.na(rep$FDR) & rep$FDR <= fdr & abs(rep$Fold) >= lfc
    up <- rep[is_sig & rep$Fold > 0, ]; down <- rep[is_sig & rep$Fold < 0, ]
    bed <- function(x) data.frame(x$chr, x$start0, x$end, x$site_id, round(x$Fold, 3), rep(".", nrow(x)))   # 0 rows -> empty BED
    write.table(bed(up), file.path("contrasts", cname, "up.bed"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
    write.table(bed(down), file.path("contrasts", cname, "down.bed"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

    lab_ns <- sprintf("FDR > %g", fdr)
    lab_up <- sprintf("FDR <= %g; log2FC > 0", fdr)
    lab_down <- sprintf("FDR <= %g; log2FC < 0", fdr)
    rep$status <- ifelse(is_sig, ifelse(rep$Fold > 0, lab_up, lab_down), lab_ns)
    rep$status <- factor(rep$status, levels = c(lab_ns, lab_up, lab_down))
    cols <- setNames(c("grey70", "#d73027", "#4575b4"), c(lab_ns, lab_up, lab_down))
    ttl <- sprintf("%s (%s vs %s): %d up, %d down at FDR <= %g", cname, num, ref, nrow(up), nrow(down), fdr)
    p_vol <- ggplot(rep, aes(Fold, -log10(FDR), colour = status)) + geom_point(size = 0.6, alpha = 0.6) +
        geom_hline(yintercept = -log10(fdr), linetype = "dashed", colour = "grey40") +
        scale_colour_manual(values = cols, drop = FALSE) +
        labs(title = ttl,x = "log2 fold change", y = "-log10 FDR", colour = NULL)
    col_f <- factor_col[[contrasts$factor[i]]]
    in_c <- meta[[col_f]] %in% c(num, ref)
    p_pca <- pca_plot(lc[, in_c, drop = FALSE], meta[in_c, ], paste("PCA -", cname))
    contrast_plots[[cname]] <- tag_group(list(p_vol, p_pca), cname)
}
save_section(plot_section("Differential binding: contrasts", contrast_plots), "03_contrasts.rds")
write.csv(do.call(rbind, contrast_samples), "contrast_samples.csv", row.names = FALSE)
