#' @title Genome-wide copy number frequency overview with labelled drivers
#'
#' @description A GISTIC-style overview of copy number across several
#' pathologies: the genome runs top to bottom (chromosome 1 at the top), one
#' column per pathology with the fraction of tumours with a loss to the left
#' and a gain to the right of each bin, and a column of labels on the left
#' pointing at the position of each driver (e.g. curated copy-number drivers).
#' A driver given for a pathology is also marked with a dashed line across
#' that pathology's column.
#'
#' @details The function draws what it is given and fetches nothing: compute
#' the frequencies first, e.g. with `GAMBLR.chat::genome_copy_number_frequency()`
#' (whose `result` has the columns needed), or from your own calls.
#'
#' @param cn_frequency Data frame with one row per pathology, direction and
#'   bin: `pathology`, `direction` ("gain" or "loss"), `chromosome` (with or
#'   without "chr"), `start`, `end` (grch37 bp) and `frequency` (0 to 1).
#'   Optional `n_samples`, shown in each column's title.
#' @param drivers Optional data frame of loci to label: `label`, `direction`
#'   ("gain" or "loss"; sets the colour), `chromosome`, `start`, `end`, and
#'   optional `pathology` (the column(s) to draw a dashed line in; NA or
#'   absent for a label only). A locus may have several rows, one per
#'   pathology; it is labelled once.
#' @param pathology_order Optional order (and subset) of the pathologies.
#'   Default: as they first appear in `cn_frequency`.
#' @param pathology_labels Optional named vector renaming pathologies in the
#'   column titles (e.g. `c(PMBCL = "PMBL")`); the names are the codes.
#' @param free_scale Set to TRUE to scale each column to its own highest
#'   frequency (symmetric about zero) instead of one scale for all. Default
#'   FALSE.
#' @param max_frequency With `free_scale = FALSE`, the axis limit (0 to 1).
#'   Default: the highest frequency in `cn_frequency`, rounded up to 10%.
#' @param gain_colour,loss_colour Colours for gains and losses. Default the
#'   GAMBL copy number colours for 4 and 0 copies.
#' @param pathology_colours Optional named vector of column title colours.
#'   Default `GAMBLR.helpers::get_gambl_colours("pathology")`.
#' @param chromosomes Chromosomes to show, in order. Default those in
#'   `cn_frequency`, in karyotype order.
#' @param chromosome_scaling How tall each chromosome is drawn: "none" (its
#'   length; the default), "sqrt" (the square root of its length, so chr22 is
#'   about half as tall as chr1 instead of a fifth) or "equal" (all the same).
#'   Positions within a chromosome stay proportional; this only makes
#'   arm-level events on small chromosomes easier to see.
#' @param label_width Width of the label column relative to one pathology
#'   column. Default 0.55.
#' @param label_size Text size of the labels. Default 2.8.
#' @param caption Optional caption under the figure.
#'
#' @return A ggplot object (the panels combined with cowplot).
#'
#' @import ggplot2
#' @export
#'
#' @examples
#' # made-up frequencies for two pathologies, chromosomes 1 and 2
#' bins <- data.frame(chromosome = rep(c("1", "2"), each = 25),
#'                    start = c(seq(1, 240e6, length.out = 25), seq(1, 240e6, length.out = 25)))
#' bins$end <- bins$start + 1e7
#' freq <- do.call(rbind, lapply(c("DLBCL", "FL"), function(p) rbind(
#'   data.frame(pathology = p, direction = "gain", bins, frequency = runif(50, 0, 0.3)),
#'   data.frame(pathology = p, direction = "loss", bins, frequency = runif(50, 0, 0.2)))))
#' drivers <- data.frame(label = c("REL", "TNFRSF14"), direction = c("gain", "loss"),
#'                       chromosome = c("2", "1"), start = c(60.9e6, 2.5e6), end = c(61e6, 2.6e6),
#'                       pathology = c("DLBCL", "FL"))
#' pretty_CN_frequency_overview(freq, drivers)
pretty_CN_frequency_overview <- function(cn_frequency,
                                         drivers = NULL,
                                         pathology_order = NULL,
                                         pathology_labels = NULL,
                                         free_scale = FALSE,
                                         max_frequency = NULL,
                                         gain_colour = NULL,
                                         loss_colour = NULL,
                                         pathology_colours = NULL,
                                         chromosomes = NULL,
                                         chromosome_scaling = c("none", "sqrt", "equal"),
                                         label_width = 0.55,
                                         label_size = 2.8,
                                         caption = NULL){
  chromosome_scaling <- match.arg(chromosome_scaling)
  need <- c("pathology", "direction", "chromosome", "start", "end", "frequency")
  missing_cols <- setdiff(need, colnames(cn_frequency))
  if(length(missing_cols)){
    stop("cn_frequency lacks column(s): ", paste(missing_cols, collapse = ", "))
  }
  fr <- as.data.frame(cn_frequency)
  fr$chromosome <- sub("^chr", "", as.character(fr$chromosome))
  if(is.null(chromosomes)){
    known <- c(as.character(1:22), "X", "Y")
    chromosomes <- c(intersect(known, unique(fr$chromosome)), setdiff(unique(fr$chromosome), known))
  }
  chromosomes <- sub("^chr", "", as.character(chromosomes))
  fr <- fr[fr$chromosome %in% chromosomes, , drop = FALSE]
  if(is.null(pathology_order)) pathology_order <- unique(as.character(fr$pathology))
  fr <- fr[fr$pathology %in% pathology_order, , drop = FALSE]
  if(!nrow(fr)) stop("no rows of cn_frequency left for these pathologies and chromosomes")

  cn_cols <- GAMBLR.helpers::get_gambl_colours("copy_number")
  if(is.null(gain_colour)) gain_colour <- unname(cn_cols["4"])
  if(is.null(loss_colour)) loss_colour <- unname(cn_cols["0"])
  dir_col <- c(gain = gain_colour, loss = loss_colour)
  if(is.null(pathology_colours)){
    pathology_colours <- tryCatch(GAMBLR.helpers::get_gambl_colours("pathology"), error = function(e) NULL)
  }
  title_of <- function(p) if(!is.null(pathology_labels) && p %in% names(pathology_labels)) pathology_labels[[p]] else p

  # one drawing coordinate down the genome (chromosome 1 first), from the bins' own extent: each chromosome gets a
  # height (its length, or a scaled one) and positions within it are stretched to fit
  chr_end <- vapply(chromosomes, function(ch) max(fr$end[fr$chromosome == ch]), numeric(1))
  chr_height <- switch(chromosome_scaling, none = chr_end, sqrt = sqrt(chr_end / max(chr_end)) * max(chr_end),
                       equal = rep(max(chr_end), length(chr_end)))
  names(chr_height) <- chromosomes
  offset <- stats::setNames(c(0, cumsum(chr_height)[-length(chr_height)]), chromosomes)
  stretch <- chr_height / chr_end
  to_y <- function(chrom, pos) offset[chrom] + pos * stretch[chrom]
  genome_length <- sum(chr_height)
  chr_end <- chr_height
  fr$g_start <- to_y(fr$chromosome, fr$start)
  fr$g_end <- to_y(fr$chromosome, fr$end)
  fr$x <- ifelse(fr$direction == "gain", fr$frequency, -fr$frequency)
  bands <- data.frame(ymin = offset, ymax = offset + chr_end, shade = seq_along(chromosomes) %% 2 == 0)
  chr_mid <- offset + chr_end / 2
  y_scale <- scale_y_reverse(limits = c(genome_length, 0), expand = c(0, 0), breaks = chr_mid, labels = chromosomes)

  loci <- NULL
  if(!is.null(drivers) && nrow(drivers)){
    drivers <- as.data.frame(drivers)
    dneed <- c("label", "direction", "chromosome", "start", "end")
    if(length(setdiff(dneed, colnames(drivers)))){
      stop("drivers lacks column(s): ", paste(setdiff(dneed, colnames(drivers)), collapse = ", "))
    }
    if(!"pathology" %in% colnames(drivers)) drivers$pathology <- NA_character_
    drivers$chromosome <- sub("^chr", "", as.character(drivers$chromosome))
    drivers <- drivers[drivers$chromosome %in% chromosomes, , drop = FALSE]
    drivers$g <- to_y(drivers$chromosome, (drivers$start + drivers$end) / 2)
    loci <- drivers[!duplicated(drivers[, c("label", "direction")]), c("label", "direction", "g"), drop = FALSE]
  }

  max_all <- max(fr$frequency, na.rm = TRUE)
  if(is.null(max_frequency)) max_frequency <- min(1, ceiling(max_all * 10) / 10)
  percent <- function(v) paste0(round(abs(v) * 100), "%")

  panel <- function(p, first){
    d <- fr[fr$pathology == p, , drop = FALSE]
    lim <- if(free_scale) max(0.05, ceiling(max(d$frequency, na.rm = TRUE) * 20) / 20) else max_frequency
    brk <- pretty(c(0, lim), n = 2)
    brk <- brk[brk <= lim]
    brk <- sort(unique(c(-brk, brk)))
    n_title <- if("n_samples" %in% colnames(d)) paste0(" (n = ", format(max(d$n_samples), big.mark = ","), ")") else ""
    col <- if(!is.null(pathology_colours) && p %in% names(pathology_colours)) pathology_colours[[p]] else "black"
    plt <- ggplot(d) +
      geom_rect(data = bands[bands$shade, , drop = FALSE], aes(ymin = ymin, ymax = ymax, xmin = -Inf, xmax = Inf),
                fill = "grey94", inherit.aes = FALSE)
    if(!is.null(drivers)){
      drv <- drivers[!is.na(drivers$pathology) & drivers$pathology == p, , drop = FALSE]
      if(nrow(drv)){
        plt <- plt + geom_hline(data = drv, aes(yintercept = g, colour = direction), linetype = "dashed", linewidth = 0.35)
      }
    }
    plt +
      geom_rect(aes(ymin = g_start, ymax = g_end, xmin = 0, xmax = x, fill = direction)) +
      geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.2) +
      scale_fill_manual(values = dir_col, guide = "none") +
      scale_colour_manual(values = dir_col, guide = "none") +
      y_scale +
      scale_x_continuous(limits = c(-lim, lim), breaks = brk, labels = percent, expand = c(0, 0)) +
      labs(title = paste0(title_of(p), n_title), x = "loss  |  gain") +
      theme_minimal(base_size = 9) +
      theme(panel.grid = element_blank(), axis.title.y = element_blank(),
            axis.title.x = element_text(size = 7, colour = "grey40"),
            axis.text.x = element_text(size = 6.5),
            plot.title = element_text(colour = col, face = "bold", hjust = 0.5, size = 10),
            axis.text.y = if(first) element_text(size = 7) else element_blank(),
            plot.margin = margin(5, 6, 5, 2))
  }
  panels <- lapply(seq_along(pathology_order), function(i) panel(pathology_order[i], i == 1))

  plots <- panels
  widths <- rep(1, length(panels))
  if(!is.null(loci) && nrow(loci)){
    # labels in their own column, spread along the genome and pointing at their positions; the empty title and x
    # axis keep the genome aligned with the panels
    lab <- ggplot(loci, aes(x = 1, y = g)) +
      ggrepel::geom_text_repel(aes(label = label, colour = direction), hjust = 1, direction = "y", nudge_x = -0.3,
                               segment.colour = "grey60", segment.size = 0.3, size = label_size, box.padding = 0.12,
                               min.segment.length = 0, max.overlaps = Inf, seed = 1) +
      geom_point(aes(colour = direction), size = 0.8) +
      scale_colour_manual(values = dir_col, guide = "none") +
      y_scale +
      scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
      labs(title = " ", x = " ") +
      theme_void(base_size = 9) +
      theme(plot.title = element_text(size = 10), axis.title.x = element_text(size = 7),
            plot.margin = margin(5, 0, 5, 2))
    plots <- c(list(lab), plots)
    widths <- c(label_width, widths)
  }
  out <- cowplot::plot_grid(plotlist = plots, nrow = 1, rel_widths = widths, align = "h", axis = "tb")
  if(!is.null(caption)){
    out <- cowplot::plot_grid(out, cowplot::ggdraw() + cowplot::draw_label(caption, x = 0.01, hjust = 0, size = 7),
                              ncol = 1, rel_heights = c(1, 0.04))
  }
  out
}
