# The hotspot "comb" track drawn under a lollipop plot's protein domains: one lane per hotspot, a tick at each of its
# residues joined by a thin line (residues of a hotspot need not be contiguous: a 3D cluster joins residues close in the
# folded protein), coloured by status and labelled once.

# Default colours for the usual statuses (colour-blind safe); other statuses get a grey
default_hotspot_colours <- c("Known hotspot (literature)" = "#0072B2", "Curated" = "#D55E00", "Called" = "#7F7F7F")

# hotspot_df: one row per hotspot residue, columns hotspot, residue, and optionally status and label (one value per
# hotspot). Returns it checked, with status a factor and a label for every hotspot.
check_hotspot_df <- function(hotspot_df) {
    if (!is.data.frame(hotspot_df) || !all(c("hotspot", "residue") %in% colnames(hotspot_df))) {
        stop("hotspot_df must be a data frame with columns 'hotspot' and 'residue' (and optionally 'status', 'label')")
    }
    hotspot_df <- as.data.frame(hotspot_df)
    hotspot_df$residue <- suppressWarnings(as.numeric(hotspot_df$residue))
    hotspot_df <- hotspot_df[!is.na(hotspot_df$residue), , drop = FALSE]
    if (!"status" %in% colnames(hotspot_df)) hotspot_df$status <- "Hotspot"
    if (!"label" %in% colnames(hotspot_df)) hotspot_df$label <- hotspot_df$hotspot
    hotspot_df
}

# The most common protein change (HGVSp_Short, by patient) at each hotspot's residues, for the lollipop labels
hotspot_top_changes <- function(maf, hotspot_df) {
    aa <- suppressWarnings(as.numeric(sub("^p\\.[A-Z*]([0-9]+).*", "\\1", maf$HGVSp_Short)))
    patient <- if ("Tumor_Sample_Barcode" %in% colnames(maf)) maf$Tumor_Sample_Barcode else seq_len(nrow(maf))
    top <- unlist(lapply(split(hotspot_df$residue, hotspot_df$hotspot), function(r) {
        hit <- !is.na(aa) & aa %in% r & !is.na(maf$HGVSp_Short) & nzchar(maf$HGVSp_Short)
        if (!any(hit)) return(NULL)
        tab <- tapply(patient[hit], maf$HGVSp_Short[hit], function(v) length(unique(v)))
        names(tab)[which.max(tab)]
    }))
    unique(unname(top))
}

# The track as a ggplot on the protein axis xlim. Lanes are filled greedily by start position, leaving room for each
# label; with more than max_lanes lanes, the hotspots with the most residues keep theirs and the rest are counted in a
# caption.
draw_hotspot_track <- function(hotspot_df, xlim, colours = NULL, max_lanes = 8, label_size = 2.8, font = "sans") {
    width <- diff(xlim)
    spans <- do.call(rbind, lapply(split(hotspot_df, hotspot_df$hotspot), function(m)
        data.frame(hotspot = m$hotspot[1], xmin = min(m$residue), xmax = max(m$residue),
                   status = as.character(m$status[1]), label = as.character(m$label[1]), n_res = nrow(m),
                   stringsAsFactors = FALSE)))
    # labels go right of the hotspot, or left of it when they would run past the axis end
    label_width <- width * (0.012 * nchar(spans$label) + 0.01)
    spans$label_left <- spans$xmax + label_width > xlim[2]
    spans$label_x <- ifelse(spans$label_left, spans$xmin - width * 0.008, spans$xmax + width * 0.008)
    spans$label_start <- ifelse(spans$label_left, spans$xmin - label_width, spans$xmin)
    spans$label_end <- ifelse(spans$label_left, spans$xmax, spans$xmax + label_width)
    lanes <- function(s) {
        s <- s[order(s$label_start), , drop = FALSE]
        lane_end <- numeric(0)
        s$lane <- NA_integer_
        for (i in seq_len(nrow(s))) {
            free <- which(lane_end < s$label_start[i] - width * 0.01)
            l <- if (length(free)) free[1] else length(lane_end) + 1L
            s$lane[i] <- l
            lane_end[l] <- s$label_end[i]
        }
        s
    }
    spans <- lanes(spans)
    n_dropped <- 0
    if (max(spans$lane) > max_lanes) {
        keep <- spans$hotspot[order(-spans$n_res)][seq_len(max_lanes)]
        n_dropped <- nrow(spans) - length(keep)
        spans <- lanes(spans[spans$hotspot %in% keep, setdiff(colnames(spans), "lane"), drop = FALSE])
        hotspot_df <- hotspot_df[hotspot_df$hotspot %in% keep, , drop = FALSE]
    }
    hotspot_df$lane <- spans$lane[match(hotspot_df$hotspot, spans$hotspot)]
    statuses <- unique(c(intersect(names(default_hotspot_colours), spans$status), spans$status))
    pal <- if (is.null(colours)) default_hotspot_colours else colours
    pal <- c(pal, stats::setNames(rep("#7F7F7F", length(setdiff(statuses, names(pal)))), setdiff(statuses, names(pal))))
    pal <- pal[statuses]
    spans$status <- factor(spans$status, levels = statuses)
    hotspot_df$status <- factor(as.character(hotspot_df$status), levels = statuses)
    n_lanes <- max(spans$lane)
    track <- ggplot() +
        geom_segment(data = spans, aes(x = xmin, xend = xmax, y = -lane, yend = -lane, colour = status),
                     linewidth = 0.3) +
        geom_segment(data = hotspot_df, aes(x = residue, xend = residue, y = -lane - 0.22, yend = -lane + 0.22,
                                            colour = status), linewidth = 0.35) +
        geom_text(data = spans, aes(x = label_x, y = -lane, label = label, colour = status,
                                    hjust = ifelse(label_left, 1, 0)),
                  size = label_size, family = font, show.legend = FALSE) +
        scale_colour_manual(values = pal, name = "Hotspot", breaks = statuses) +
        scale_x_continuous(limits = xlim, expand = c(0, 0)) +
        scale_y_continuous(limits = c(-n_lanes - 0.6, -0.4)) +
        labs(caption = if (n_dropped) paste0(n_dropped, " more hotspot(s) not shown") else NULL) +
        theme_void(base_size = 10, base_family = font) +
        theme(legend.text = element_text(size = 8), plot.caption = element_text(size = 7),
              plot.margin = margin(2, 5.5, 2, 5.5))
    attr(track, "n_lanes") <- n_lanes
    track
}

# Relative height of a hotspot track with n lanes, next to lollipop panels of height 3
hotspot_track_height <- function(track) 0.3 + 0.28 * attr(track, "n_lanes")

# Panels stacked on one protein axis with the legends set beside them, so the panels align whatever legends they have
arrange_with_track <- function(panels, heights, legend_plots) {
    strip <- function(p) p + theme(legend.position = "none")
    column <- ggpubr::ggarrange(plotlist = lapply(panels, strip), ncol = 1, align = "v", heights = heights)
    legends <- Filter(Negate(is.null), lapply(legend_plots, function(p) {
        g <- tryCatch(suppressWarnings(cowplot::get_legend(p + theme(legend.position = "right"))),
                      error = function(e) NULL)
        if (is.null(g) || inherits(g, "zeroGrob")) NULL else g
    }))
    if (!length(legends)) return(column)
    side <- ggpubr::ggarrange(plotlist = legends, ncol = 1)
    ggpubr::ggarrange(column, side, ncol = 2, widths = c(5, 1))
}
