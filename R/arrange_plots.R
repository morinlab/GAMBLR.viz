# Multi-panel figure assembly, on cowplot rather than ggpubr.
#
# ggpubr was an Import for little more than ggarrange(), and it carries 39
# packages and 70 MB of statistics machinery (car, lme4, quantreg, mgcv,
# forecast, rstatix and the rest) that nothing in GAMBLR.viz uses. cowplot is
# already an Import and does the panel layout; the only thing it has no notion
# of is a legend shared across panels, which is what the helpers below add.
#
# arrange_plots() takes the same arguments as the ggarrange() calls it replaces:
# plots passed individually or as a plotlist, ncol/nrow, relative widths and
# heights, panel alignment, and one shared legend on a chosen side.

`%or%` <- function(x, y) if (is.null(x)) y else x

# The legend of the first panel that has one, drawn as it would sit on `side`
shared_legend <- function(plots, side) {
    for (p in plots) {
        if (!inherits(p, "ggplot")) next
        g <- tryCatch(
            suppressWarnings(cowplot::get_legend(p + theme(legend.position = side %or% "right"))),
            error = function(e) NULL
        )
        if (!is.null(g) && !inherits(g, "zeroGrob")) return(g)
    }
    NULL
}

without_legend <- function(p) {
    if (inherits(p, "ggplot")) p + theme(legend.position = "none") else p
}

# Give the legend exactly the space it asks for and the panels the rest, so a
# shared legend doesn't scale with the number of panels beside it.
with_legend <- function(panels, legend, side) {
    full <- grid::unit(1, "npc")
    lh <- sum(legend$height)
    lw <- sum(legend$width)
    arranged <- switch(
        side %or% "top",
        top    = gridExtra::arrangeGrob(legend, panels, ncol = 1,
                                        heights = grid::unit.c(lh, full - lh)),
        bottom = gridExtra::arrangeGrob(panels, legend, ncol = 1,
                                        heights = grid::unit.c(full - lh, lh)),
        left   = gridExtra::arrangeGrob(legend, panels, ncol = 2,
                                        widths  = grid::unit.c(lw, full - lw)),
        right  = gridExtra::arrangeGrob(panels, legend, ncol = 2,
                                        widths  = grid::unit.c(full - lw, lw)),
        return(panels)
    )
    cowplot::ggdraw() + cowplot::draw_grob(grid::grobTree(arranged))
}

arrange_plots <- function(...,
                          plotlist = NULL,
                          ncol = NULL,
                          nrow = NULL,
                          widths = NULL,
                          heights = NULL,
                          align = "none",
                          common.legend = FALSE,
                          legend = NULL) {

    plots <- c(list(...), plotlist)
    plots <- plots[!vapply(plots, is.null, logical(1))]
    if (length(plots) == 0) return(NULL)

    # ggarrange puts a shared legend on top unless told otherwise
    if (is.null(legend) && isTRUE(common.legend)) legend <- "top"

    legend_grob <- NULL
    if (isTRUE(common.legend)) {
        legend_grob <- shared_legend(plots, legend)
        plots <- lapply(plots, without_legend)
    } else if (!is.null(legend)) {
        plots <- lapply(plots, function(p) {
            if (inherits(p, "ggplot")) p + theme(legend.position = legend) else p
        })
    }

    panels <- cowplot::plot_grid(
        plotlist    = plots,
        ncol        = ncol,
        nrow        = nrow,
        rel_widths  = widths %or% 1,
        rel_heights = heights %or% 1,
        align       = align
    )

    if (is.null(legend_grob)) return(panels)
    with_legend(panels, legend_grob, legend)
}

# A bold title above a figure and a label in its top-left corner, replacing
# ggpubr::annotate_figure(top = text_grob(...), fig.lab = , fig.lab.pos = "top.left")
annotate_fig <- function(plot, title = NULL, label = NULL,
                         title_size = 12, label_size = 10) {
    out <- plot
    if (!is.null(title)) {
        header <- cowplot::ggdraw() +
            cowplot::draw_label(title, fontface = "bold", size = title_size)
        out <- cowplot::plot_grid(header, out, ncol = 1, rel_heights = c(0.06, 1))
    }
    if (!is.null(label)) {
        out <- cowplot::ggdraw(out) +
            cowplot::draw_label(label, x = 0.01, y = 0.99, hjust = 0, vjust = 1,
                                size = label_size)
    }
    out
}
