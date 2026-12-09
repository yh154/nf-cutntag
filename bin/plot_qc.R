#!/usr/bin/env Rscript
# QC figures (ggplot2) + qc/summary.csv.
args <- commandArgs(TRUE)
lib <- file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "cutntag_lib.R")
source(lib)
stats_dir <- args[1]; fraglen_dir <- args[2]; preseq_dir <- args[3]
fingerprint <- args[4]; multibam <- args[5]; peaks_dir <- args[6]

read_all <- function(dir, pattern) {
    fs <- list.files(dir, pattern = pattern, full.names = TRUE)
    fs <- fs[file.info(fs)$size > 0]
    if (length(fs) == 0) return(NULL)
    do.call(rbind, lapply(fs, read.csv, stringsAsFactors = FALSE, na.strings = "NA"))
}

# ---- summary table ----
st <- read_all(stats_dir, "\\.stats\\.csv$")
fl <- read_all(fraglen_dir, "\\.fraglen\\.csv$")
if (!is.null(fl) && nrow(fl) > 0) {
    mode <- sapply(split(fl, fl$sample), function(d) d$length[which.max(d$count)])
    st$fragment_length_mode <- unname(mode[st$sample])
} else {
    st$fragment_length_mode <- NA
}
st <- st[order(st$target, st$condition, st$replicate), ]
write.csv(st, "summary.csv", row.names = FALSE)
st$sample <- factor(st$sample, levels = st$sample)

plots <- list()

# ---- sequencing / alignment ----
long <- rbind(
    data.frame(sample = st$sample, target = st$target, metric = "Read pairs (M)", value = st$total_pairs / 1e6),
    data.frame(sample = st$sample, target = st$target, metric = "Alignment rate (%)", value = st$alignment_rate_pct),
    data.frame(sample = st$sample, target = st$target, metric = "Duplication rate (%)", value = 100 * st$duplication_rate),
    data.frame(sample = st$sample, target = st$target, metric = "Filtered fragments (M)", value = st$filtered_fragments / 1e6))
plots$alignment <- ggplot(long, aes(sample, value, fill = target)) + geom_col() +
    facet_wrap(~metric, scales = "free_y") + rotate_x +
    labs(title = "Sequencing and alignment", x = NULL, y = NULL, fill = "Target")

# ---- spike-in (only when used) ----
if (any(!is.na(suppressWarnings(as.numeric(st$spikein_fragments))))) {
    sp <- rbind(
        data.frame(sample = st$sample, target = st$target, metric = "Spike-in fraction (%)", value = 100 * as.numeric(st$spikein_fraction)),
        data.frame(sample = st$sample, target = st$target, metric = "Scale factor", value = as.numeric(st$scale_factor)))
    plots$spikein <- ggplot(sp, aes(sample, value, fill = target)) + geom_col() +
        facet_wrap(~metric, scales = "free_y") + rotate_x +
        labs(title = "Spike-in", x = NULL, y = NULL, fill = "Target")
}

# ---- fragment size ----
if (!is.null(fl) && nrow(fl) > 0) {
    fl <- fl[fl$length <= 800, ]
    fl$prop <- ave(fl$count, fl$sample, FUN = function(x) x / sum(x))
    fl$target <- st$target[match(fl$sample, st$sample)]
    plots$fraglen <- ggplot(fl, aes(length, prop, colour = sample)) + geom_line(linewidth = 0.4) +
        facet_wrap(~target) +
        labs(title = "Fragment length distribution", x = "Fragment length (bp)", y = "Proportion", colour = NULL)
}

# ---- library complexity ----
pq <- list.files(preseq_dir, pattern = "\\.preseq\\.txt$", full.names = TRUE)
pq <- do.call(rbind, lapply(pq, function(f) {
    d <- tryCatch(read.table(f, header = TRUE, sep = "\t"), error = function(e) NULL)
    if (is.null(d) || nrow(d) == 0) return(NULL)
    data.frame(sample = sub("\\.preseq\\.txt$", "", basename(f)), total = d$TOTAL_READS, distinct = d$EXPECTED_DISTINCT)
}))
if (!is.null(pq) && nrow(pq) > 0) {
    plots$preseq <- ggplot(pq, aes(total / 1e6, distinct / 1e6, colour = sample)) + geom_line() +
        geom_abline(slope = 1, linetype = "dashed", colour = "grey60") +
        labs(title = "Library complexity (preseq lc_extrap)", x = "Total fragments (M)",
             y = "Expected distinct fragments (M)", colour = NULL)
}

# ---- peaks: counts, widths, FRiP ----
pk <- rbind(
    data.frame(sample = st$sample, caller = "MACS3", n = st$macs3_peaks, frip = st$frip_macs3),
    data.frame(sample = st$sample, caller = "SEACR", n = st$seacr_peaks, frip = st$frip_seacr))
pk <- pk[!is.na(pk$n), ]
if (nrow(pk) > 0) {
    plots$peak_counts <- ggplot(pk, aes(sample, n, fill = caller)) + geom_col(position = "dodge") + rotate_x +
        labs(title = "Peaks per sample", x = NULL, y = "Peaks", fill = NULL)
    plots$frip <- ggplot(pk, aes(sample, frip, fill = caller)) + geom_col(position = "dodge") + rotate_x +
        scale_y_continuous(labels = scales::percent) +
        labs(title = "Fraction of fragments in peaks (FRiP)", x = NULL, y = "FRiP", fill = NULL)
}
pf <- list.files(peaks_dir, full.names = TRUE)
pf <- pf[file.info(pf)$size > 0]
if (length(pf) > 0) {
    w <- do.call(rbind, lapply(pf, function(f) {
        x <- read.table(f, sep = "\t", header = FALSE, quote = "", comment.char = "")
        caller <- if (grepl("_seacr\\.bed$", f)) "SEACR" else "MACS3"
        s <- sub("(_seacr\\.bed|_peaks\\.(narrow|broad)Peak)$", "", basename(f))
        data.frame(sample = s, caller = caller, width = x[[3]] - x[[2]])
    }))
    plots$peak_width <- ggplot(w, aes(sample, width, fill = caller)) +
        geom_violin(scale = "width", linewidth = 0.2) + scale_y_log10() + rotate_x +
        labs(title = "Peak width", x = NULL, y = "Width (bp, log10)", fill = NULL)
}

# ---- replicate similarity: correlation + PCA on 5 kb bins ----
mb <- tryCatch(read.table(multibam, header = TRUE, sep = "\t", comment.char = "", quote = "'", check.names = FALSE),
               error = function(e) NULL)
if (!is.null(mb) && nrow(mb) > 1 && ncol(mb) > 4) {
    m <- log2(as.matrix(mb[, -(1:3)]) + 1)
    colnames(m) <- gsub("'", "", colnames(m))
    m <- m[rowSums(m) > 0, , drop = FALSE]
    for (method in c("pearson", "spearman")) {
        cm <- cor(m, method = method)
        hc <- hclust(as.dist(1 - cm))
        d <- data.frame(a = rep(colnames(cm), ncol(cm)), b = rep(colnames(cm), each = nrow(cm)), r = as.vector(cm))
        d$a <- factor(d$a, levels = colnames(cm)[hc$order]); d$b <- factor(d$b, levels = colnames(cm)[hc$order])
        plots[[paste0("cor_", method)]] <- ggplot(d, aes(a, b, fill = r)) + geom_tile() +
            geom_text(aes(label = sprintf("%.2f", r)), size = 2.5) +
            scale_fill_gradient(low = "white", high = "#b2182b") + rotate_x + coord_fixed() +
            labs(title = sprintf("Sample correlation (%s, log2 counts in 5 kb bins)", method), x = NULL, y = NULL, fill = "r")
    }
    v <- apply(m, 1, var)
    top <- m[order(v, decreasing = TRUE)[seq_len(min(5000, length(v)))], , drop = FALSE]
    if (ncol(top) >= 3) {
        pc <- prcomp(t(top))
        ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
        d <- data.frame(sample = rownames(pc$x), PC1 = pc$x[, 1], PC2 = pc$x[, 2])
        d$target <- st$target[match(d$sample, st$sample)]
        d$condition <- st$condition[match(d$sample, st$sample)]
        plots$pca <- ggplot(d, aes(PC1, PC2, colour = target, shape = condition)) + geom_point(size = 3) +
            geom_text(aes(label = sample), size = 2.5, vjust = -1, show.legend = FALSE) +
            labs(title = "PCA (top-variance 5 kb bins)", x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]))
    }
}

# ---- enrichment: fingerprint ----
fp <- tryCatch(read.table(fingerprint, header = TRUE, sep = "\t", comment.char = "#", quote = "'", check.names = FALSE),
               error = function(e) NULL)
if (!is.null(fp) && nrow(fp) > 0) {
    d <- do.call(rbind, lapply(colnames(fp), function(s) {
        x <- sort(fp[[s]])
        cs <- cumsum(x) / max(sum(x), 1)
        idx <- unique(round(seq(1, length(x), length.out = min(1000, length(x)))))
        data.frame(sample = gsub("'", "", s), rank = idx / length(x), cum = cs[idx])
    }))
    plots$fingerprint <- ggplot(d, aes(rank, cum, colour = sample)) + geom_line() +
        geom_abline(slope = 1, linetype = "dashed", colour = "grey60") +
        labs(title = "Fingerprint (cumulative coverage)", x = "Rank (fraction of bins)", y = "Fraction of total coverage", colour = NULL)
}

save_section(plot_section("Quality control", plots), "01_qc.rds")
