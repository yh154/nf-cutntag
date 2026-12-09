# Shared helpers for the pipeline's R scripts: ggplot2 theme, plot bundles, ChIPseeker annotation.
suppressPackageStartupMessages({
    library(ggplot2)
})

theme_set(theme_bw(base_size = 10) +
          theme(panel.grid.minor = element_blank(),
                strip.background = element_rect(fill = "grey92", colour = NA),
                plot.title = element_text(face = "bold"),
                legend.position = "right"))

# Distinctive categorical palette (Okabe-Ito based, extended); used by every discrete colour/fill scale
# that doesn't set its own. Beyond 12 levels the palette is interpolated.
cutntag_cols <- c("#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9",
                  "#6A3D9A", "#B2B200", "#E31A1C", "#00A5A8", "#8C564B", "#444444")
cutntag_pal <- function(n) {
    if (n <= length(cutntag_cols)) cutntag_cols[seq_len(n)]
    else grDevices::colorRampPalette(cutntag_cols)(n)
}
scale_colour_discrete <- function(...) discrete_scale("colour", palette = cutntag_pal, ...)
scale_fill_discrete <- function(...) discrete_scale("fill", palette = cutntag_pal, ...)

is_gg <- function(x) inherits(x, "ggplot") || inherits(x, "ggplot2::ggplot")

flatten_plots <- function(x) {
    if (is.null(x)) return(list())
    if (is_gg(x)) return(list(x))
    do.call(c, c(list(list()), lapply(unname(x), flatten_plots)))
}

# A plot bundle = one section of the final PDF (nested lists of ggplots are flattened).
plot_section <- function(title, plots) list(section = title, plots = flatten_plots(plots))

save_section <- function(section, file) saveRDS(section, file)

rotate_x <- theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

strip_version <- function(x) sub("\\.[0-9]+$", "", x)

site_id <- function(chr, start0, end) paste0(chr, ":", start0, "-", end)

read_bed_safe <- function(path, col_names) {
    if (!file.exists(path) || file.info(path)$size == 0) {
        return(setNames(data.frame(matrix(ncol = length(col_names), nrow = 0)), col_names))
    }
    x <- read.table(path, sep = "\t", header = FALSE, stringsAsFactors = FALSE, quote = "", comment.char = "")
    names(x)[seq_len(min(ncol(x), length(col_names)))] <- col_names[seq_len(min(ncol(x), length(col_names)))]
    x
}

# Collapse ChIPseeker labels such as "Intron (ENST..., intron 1 of 4)" to "Intron".
simplify_feature <- function(a) {
    a <- as.character(a)
    out <- ifelse(grepl("^Promoter", a), a, sub(" \\(.*$", "", a))
    out[is.na(out)] <- "Unannotated"
    out
}

distance_bin <- function(d) {
    cut(abs(d), breaks = c(-Inf, 1000, 3000, 5000, 10000, 100000, Inf),
        labels = c("0-1kb", "1-3kb", "3-5kb", "5-10kb", "10-100kb", ">100kb"))
}

# Annotate a data.frame with chr / start0 / end (BED coordinates) using ChIPseeker.
# Promoter = tssRegion c(-up, down); gene IDs are joined without version.
annotate_sites <- function(df, txdb_path, genes_csv, up, down) {
    suppressPackageStartupMessages({
        library(ChIPseeker)
        library(GenomicRanges)
    })
    if (nrow(df) == 0) {
        return(cbind(df, annotation = character(0), distanceToTSS = numeric(0), gene_id = character(0),
                     gene_name = character(0), gene_type = character(0), geneStrand = character(0)))
    }
    txdb <- AnnotationDbi::loadDb(txdb_path)
    gr <- GRanges(df$chr, IRanges(df$start0 + 1, df$end), site_id = df$site_id)
    an <- as.data.frame(annotatePeak(gr, TxDb = txdb, tssRegion = c(-up, down), verbose = FALSE))
    genes <- read.csv(genes_csv, stringsAsFactors = FALSE)
    an$gene_id <- strip_version(an$geneId)
    an <- merge(an, genes[, c("gene_id", "gene_name", "gene_type")], by = "gene_id", all.x = TRUE, sort = FALSE)
    keep <- c("site_id", "annotation", "distanceToTSS", "gene_id", "gene_name", "gene_type", "geneStrand")
    an <- an[, intersect(keep, names(an))]
    if ("geneStrand" %in% names(an)) an$geneStrand <- c("+", "-")[match(an$geneStrand, c(1, 2))]
    out <- merge(df, an, by = "site_id", all.x = TRUE, sort = FALSE)
    out[order(out$chr, out$start0), ]
}

annotation_plots <- function(ann, group_col = NULL, title_prefix = "") {
    if (nrow(ann) == 0) return(list())
    ann$feature <- simplify_feature(ann$annotation)
    ann$dist_bin <- distance_bin(ann$distanceToTSS)
    ann$side <- ifelse(ann$distanceToTSS < 0, "upstream", "downstream")
    if (is.null(group_col)) {
        ann$group <- "DiffBind sites"
    } else {
        ann$group <- ann[[group_col]]
    }
    feat <- as.data.frame(table(group = ann$group, feature = ann$feature))
    feat <- feat[feat$Freq > 0, ]
    feat$prop <- ave(feat$Freq, feat$group, FUN = function(x) x / sum(x))
    p_feat <- ggplot(feat, aes(x = group, y = prop, fill = feature)) +
        geom_col(width = 0.8) + coord_flip() +
        scale_y_continuous(labels = scales::percent) +
        labs(title = paste0(title_prefix, "Genomic features"), x = NULL, y = "Sites", fill = NULL)
    dist <- as.data.frame(table(group = ann$group, bin = ann$dist_bin, side = ann$side))
    dist$prop <- ave(dist$Freq, dist$group, FUN = function(x) x / sum(x))
    dist$prop <- ifelse(dist$side == "upstream", -dist$prop, dist$prop)
    p_dist <- ggplot(dist, aes(x = group, y = prop, fill = bin)) +
        geom_col(width = 0.8) + coord_flip() + geom_hline(yintercept = 0, colour = "grey30") +
        scale_y_continuous(labels = function(x) scales::percent(abs(x))) +
        scale_fill_brewer(palette = "YlGnBu", direction = -1) +
        labs(title = paste0(title_prefix, "Distance to TSS (left: upstream, right: downstream)"),
             x = NULL, y = "Sites", fill = "Distance")
    list(features = p_feat, distance = p_dist)
}

annotation_pie <- function(ann, title) {
    if (nrow(ann) == 0) return(NULL)
    f <- as.data.frame(table(feature = simplify_feature(ann$annotation)))
    f <- f[f$Freq > 0, ]
    f$label <- sprintf("%s (%.1f%%)", f$feature, 100 * f$Freq / sum(f$Freq))
    ggplot(f, aes(x = "", y = Freq, fill = label)) +
        geom_col(width = 1, colour = "white") + coord_polar(theta = "y") +
        theme_void(base_size = 10) + labs(title = title, fill = NULL)
}

# Tag plots so collect_plots.R prints everything of one group (e.g. a contrast) together.
tag_group <- function(plots, group) lapply(flatten_plots(plots), function(p) { attr(p, "group") <- group; p })

# Three pies of genomic features on one panel row: all / up / down sites (shared colours and legend).
annotation_pie_row <- function(all, up, down, cname) {
    sets <- list(all = all, up = up, down = down)
    labs <- vapply(names(sets), function(k) sprintf("%s sites (n = %d)", c(all = "All significant", up = "Up", down = "Down")[[k]], nrow(sets[[k]])), "")
    d <- do.call(rbind, lapply(names(sets), function(k) {
        a <- sets[[k]]
        f <- if (nrow(a) == 0) data.frame(feature = character(), Freq = integer())
             else as.data.frame(table(feature = simplify_feature(a$annotation)), responseName = "Freq")
        f <- f[f$Freq > 0, , drop = FALSE]
        if (nrow(f) == 0) f <- data.frame(feature = NA_character_, Freq = 0L)  # keeps an empty panel with its title
        f$panel <- labs[[k]]; f$pct <- if (sum(f$Freq) > 0) 100 * f$Freq / sum(f$Freq) else 0
        f
    }))
    d$panel <- factor(d$panel, levels = labs)
    # Label every slice: big ones inside the pie (white), small ones outside (dark, staggered so neighbours don't collide).
    # ymid mirrors ggplot's stacking (first fill level on top) so the labels sit on their slices.
    d$feature <- factor(d$feature, levels = sort(unique(stats::na.omit(d$feature))))
    d <- d[order(d$panel, d$feature), ]
    d$ymid <- ave(d$Freq, d$panel, FUN = function(x) sum(x) - (cumsum(x) - x / 2))
    d$small <- d$pct < 6
    # slices < 5% get no label at all (their share is in the legend)
    d$lab <- ifelse(d$Freq == 0 | d$pct < 5, "", sprintf("%.1f%%", d$pct))
    # push neighbouring outside labels apart (min. gap = 7% of the circle) so tiny slices stay readable
    d$ylab <- d$ymid
    for (k in unique(d$panel)) {
        idx <- which(d$panel == k & d$small & d$pct >= 5)
        idx <- idx[order(d$ymid[idx])]
        tot <- sum(d$Freq[d$panel == k]); gap <- min(0.07, 0.9 / max(length(idx), 1)) * tot
        for (n in seq_along(idx)[-1]) d$ylab[idx[n]] <- max(d$ymid[idx[n]], d$ylab[idx[n - 1]] + gap)
        d$ylab[idx] <- pmin(d$ylab[idx], tot - gap / 2)                     # stay on the circle (else the pie's scale stretches)
        for (n in rev(seq_along(idx))[-1]) d$ylab[idx[n]] <- min(d$ylab[idx[n]], d$ylab[idx[n + 1]] - gap)
    }
    d$xlab <- ifelse(d$small, 1.7, 1)
    # Shared legend: each feature with its share in the three panels (all / up / down)
    feats <- sort(unique(stats::na.omit(d$feature)))
    pct_of <- function(f, k) { v <- d$pct[!is.na(d$feature) & d$feature == f & d$panel == labs[[k]]]; if (length(v)) v else 0 }
    leg <- setNames(vapply(feats, function(f) sprintf("%s (%s)", f, paste(sprintf("%.1f%%", vapply(names(sets), function(k) pct_of(f, k), 0)), collapse = " / ")), ""), feats)
    ggplot(d, aes(x = 1, y = Freq, fill = feature)) +
        geom_col(width = 1, colour = "white") + coord_polar(theta = "y") +
        geom_text(aes(x = xlab, y = ylab, label = lab, colour = small), size = 2.3, show.legend = FALSE) +
        scale_colour_manual(values = c(`FALSE` = "white", `TRUE` = "grey20")) +
        scale_x_continuous(limits = c(0.5, 1.85)) +
        facet_wrap(~panel, nrow = 1, scales = "free_y") +
        scale_fill_discrete(na.translate = FALSE, labels = function(x) unname(leg[x])) +
        guides(fill = guide_legend(nrow = 3)) +
        theme_void(base_size = 10) +
        theme(legend.position = "bottom", plot.title = element_text(face = "bold", margin = margin(b = 14)),
              strip.text = element_text(face = "bold", margin = margin(b = 6)),
              panel.spacing = grid::unit(1.5, "lines"), plot.margin = margin(8, 8, 8, 8)) +
        labs(title = sprintf("%s: genomic features of significant sites", cname), fill = "Feature (all / up / down)")
}

# Parse a deepTools computeMatrix .gz into list(meta, samples = list(label = matrix)).
read_compute_matrix <- function(path) {
    con <- gzfile(path)
    header <- readLines(con, n = 1)
    close(con)
    if (length(header) == 0 || !startsWith(header, "@")) return(NULL)
    grab <- function(key) {
        m <- regmatches(header, regexpr(paste0('"', key, '":\\[[^]]*\\]'), header))
        if (length(m) == 0) return(NULL)
        v <- sub(paste0('"', key, '":\\['), "", sub("\\]$", "", m))
        trimws(gsub('"', "", strsplit(v, ",")[[1]]))
    }
    labels <- grab("sample_labels")
    bounds <- as.integer(grab("sample_boundaries"))
    up <- as.numeric(grab("upstream")[1])
    binsize <- as.numeric(grab("bin size")[1])
    x <- tryCatch(read.table(path, sep = "\t", skip = 1, header = FALSE, quote = "", comment.char = ""),
                  error = function(e) NULL)
    if (is.null(x) || nrow(x) == 0) return(NULL)
    vals <- as.matrix(x[, -(1:6), drop = FALSE])
    vals[is.na(vals)] <- 0
    samples <- lapply(seq_along(labels), function(i) vals[, (bounds[i] + 1):bounds[i + 1], drop = FALSE])
    names(samples) <- labels
    nb <- ncol(samples[[1]])
    gl <- grab("group_labels"); gb <- as.integer(grab("group_boundaries"))
    if (is.null(gl) || length(gb) != length(gl) + 1) { gl <- "all"; gb <- c(0L, nrow(vals)) }
    groups <- setNames(lapply(seq_along(gl), function(i) (gb[i] + 1):gb[i + 1]), gl)
    list(samples = samples, pos = -up + binsize * (seq_len(nb) - 0.5), groups = groups)
}

# Signal heatmaps + mean profiles for a multi-group matrix (e.g. up / down sites): rows = region groups,
# columns = samples; regions inside each group sorted by mean signal.
de_signal_plots <- function(mtx, title, max_rows = 1000, centre_label = "summit") {
    if (is.null(mtx)) return(list())
    sm <- names(mtx$samples); gl <- names(mtx$groups)
    prof <- do.call(rbind, lapply(gl, function(g) do.call(rbind, lapply(sm, function(s)
        data.frame(group = sprintf("%s (n=%d)", g, length(mtx$groups[[g]])), sample = s, pos = mtx$pos,
                   signal = colMeans(mtx$samples[[s]][mtx$groups[[g]], , drop = FALSE]))))))
    p_prof <- ggplot(prof, aes(pos, signal, colour = sample)) + geom_line() + facet_wrap(~group, nrow = 1) +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
        labs(title = paste(title, "- mean profile"), x = sprintf("Distance from %s (bp)", centre_label), y = "Mean signal", colour = NULL)
    total <- Reduce(`+`, lapply(mtx$samples, rowMeans))
    hm <- do.call(rbind, lapply(gl, function(g) {
        idx <- mtx$groups[[g]]; idx <- idx[order(total[idx], decreasing = TRUE)]
        idx <- idx[unique(round(seq(1, length(idx), length.out = min(max_rows, length(idx)))))]
        lab <- sprintf("%s (n=%d)", g, length(mtx$groups[[g]]))
        do.call(rbind, lapply(sm, function(s) {
            m <- mtx$samples[[s]][idx, , drop = FALSE]
            data.frame(group = lab, sample = s, row = rep(seq_along(idx), times = ncol(m)),
                       pos = rep(mtx$pos, each = length(idx)), signal = as.vector(m))
        }))
    }))
    hm$sample <- factor(hm$sample, levels = sm)
    hm$group <- factor(hm$group, levels = unique(hm$group))   # keep matrix order (up, then down), not alphabetical
    hm$signal <- pmin(hm$signal, quantile(hm$signal, 0.99, na.rm = TRUE))
    p_hm <- ggplot(hm, aes(pos, row, fill = signal)) + geom_raster() +
        facet_grid(group ~ sample, scales = "free_y", space = "free_y") + scale_y_reverse(expand = c(0, 0)) +
        scale_x_continuous(expand = expansion(mult = c(0, 0)), breaks = c(min(mtx$pos), 0, max(mtx$pos)),
                           labels = c(sprintf("-%gkb", round(-min(mtx$pos) / 1000, 1)), centre_label, sprintf("+%gkb", round(max(mtx$pos) / 1000, 1))),
                           guide = guide_axis(check.overlap = TRUE)) +
        scale_fill_gradient(low = "white", high = "#08306b") +
        labs(title = paste(title, "- signal heatmap (sites sorted by mean signal)"), x = NULL, y = "Differential sites", fill = "Signal") +
        theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.text.x = element_text(size = 6), panel.spacing.x = unit(0.8, "lines"))
    list(profile = p_prof, heatmap = p_hm)
}

signal_plots <- function(mtx, title, max_rows = 1500, centre_label = "0") {
    if (is.null(mtx)) return(list())
    prof <- do.call(rbind, lapply(names(mtx$samples), function(s)
        data.frame(sample = s, pos = mtx$pos, signal = colMeans(mtx$samples[[s]]))))
    p_prof <- ggplot(prof, aes(pos, signal, colour = sample)) + geom_line() +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
        scale_x_continuous(breaks = pretty(range(mtx$pos)),
                           labels = function(b) ifelse(b == 0, centre_label, format(b, trim = TRUE))) +
        labs(title = paste(title, "- mean profile"), x = "Distance (bp)", y = "Mean signal", colour = NULL)
    total <- Reduce(`+`, lapply(mtx$samples, rowMeans))
    ord <- order(total, decreasing = TRUE)
    keep <- ord[unique(round(seq(1, length(ord), length.out = min(max_rows, length(ord)))))]
    hm <- do.call(rbind, lapply(names(mtx$samples), function(s) {
        m <- mtx$samples[[s]][keep, , drop = FALSE]
        data.frame(sample = s, row = rep(seq_along(keep), times = ncol(m)),
                   pos = rep(mtx$pos, each = length(keep)), signal = as.vector(m))
    }))
    cap <- quantile(hm$signal, 0.99, na.rm = TRUE)
    hm$signal <- pmin(hm$signal, cap)
    p_hm <- ggplot(hm, aes(pos, row, fill = signal)) + geom_raster() +
        facet_wrap(~sample, nrow = 1) + scale_y_reverse(expand = c(0, 0)) +
        scale_x_continuous(expand = c(0, 0), breaks = c(min(mtx$pos), 0, max(mtx$pos)),
                           labels = c(sprintf("-%gkb", round(-min(mtx$pos) / 1000)), centre_label, sprintf("+%gkb", round(max(mtx$pos) / 1000)))) +
        scale_fill_gradient(low = "white", high = "#08306b") +
        labs(title = paste(title, "- heatmap (rows sorted by mean signal)"), x = "Distance (bp)",
             y = sprintf("Regions (%d shown)", length(keep)), fill = "Signal") +
        theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
    list(profile = p_prof, heatmap = p_hm)
}
