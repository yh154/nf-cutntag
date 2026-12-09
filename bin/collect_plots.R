#!/usr/bin/env Rscript
# Print every ggplot section (NN_<name>.rds, in file-name order) into one PDF.
args <- commandArgs(TRUE)
lib <- file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "cutntag_lib.R")
source(lib)
rds_dir <- args[1]; out <- args[2]; title <- args[3]

text_page <- function(main, sub = NULL, size = 9) {
    p <- ggplot() + theme_void() + xlim(0, 1) + ylim(0, 1) +
        annotate("text", x = 0.5, y = 0.6, label = main, size = size, fontface = "bold")
    if (!is.null(sub)) p <- p + annotate("text", x = 0.5, y = 0.45, label = sub, size = 4.5, colour = "grey30")
    p
}

# Fraction of the page (width, height) each figure occupies, centred; the page itself stays 11 x 8 in.
plot_frac <- c(w = 0.75, h = 0.75)
print_small <- function(p) {
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(width = plot_frac[["w"]], height = plot_frac[["h"]]))
    print(p, newpage = FALSE)
    grid::popViewport()
}

files <- sort(list.files(rds_dir, pattern = "\\.rds$", full.names = TRUE))
sections <- lapply(files, readRDS)
pdf(out, width = 11, height = 8, onefile = TRUE)  # 11 in wide x 8 in high
print(text_page(title, format(Sys.Date(), "%d %B %Y")))
grp <- function(p) { g <- attr(p, "group"); if (is.null(g)) NA_character_ else g }
grouped <- list()  # group -> plots, in section order, printed together after the ungrouped sections
for (s in sections) {
    if (length(s$plots) == 0) next
    g <- vapply(s$plots, grp, "")
    for (i in which(!is.na(g))) grouped[[g[i]]] <- c(grouped[[g[i]]], list(s$plots[[i]]))
    own <- s$plots[is.na(g)]
    if (length(own) == 0) next
    print(text_page(s$section, sprintf("%d figure(s)", length(own)), size = 8))
    for (p in own) print_small(p)
}
for (g in names(grouped)) {
    print(text_page(g, sprintf("%d figure(s)", length(grouped[[g]])), size = 8))
    for (p in grouped[[g]]) print_small(p)
}
invisible(dev.off())
