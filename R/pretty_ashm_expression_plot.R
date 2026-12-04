#' @title Expression of an aSHM target by mutation in each of its regions
#'
#' @description Plots the result of GAMBLR.chat's `ashm_region_expression()`
#' for one gene in one or more pathologies: a forest plot of the difference in
#' expression when each aSHM region is mutated, and the expression of every
#' tumour by the number of the gene's regions mutated.
#'
#' @details Forest plot: one row per region (top to bottom in genome order),
#' one colour per pathology. Open squares are marginal differences (mutated vs
#' not in that region), filled squares the differences adjusted for the other
#' regions (and coding mutation, copy number and rearrangement when the
#' analysis included them). For an oncogene whose rearrangement was a
#' covariate, diamonds are the differences within tumours without a detected
#' rearrangement. Lines are 95% confidence intervals. Regions with too few
#' mutated tumours to test, and pathologies with no tested region, are left
#' out.
#'
#' Dose plot: one panel per pathology, a box per number of regions mutated
#' (0, 1, 2, 3 or more; groups of fewer than `min_group` tumours are drawn
#' faded) with each tumour as a point, coloured by rearrangement status for an
#' oncogene, and the trend (change per additional region mutated) in the panel.
#'
#' @param results A named list of `ashm_region_expression()` results, one per
#'   pathology (the names label the panels), all for the same gene.
#' @param gene The gene, for titles.
#' @param pathology_colours Optional named colours for the pathologies. Default
#'   `get_gambl_colours("pathology")`.
#' @param rearranged_colours Optional colours for rearranged / not rearranged
#'   tumours (names "POS", "NEG"). Default: `get_gambl_colours("pos_neg")`'s
#'   POS, and grey for not rearranged (its NEG is too close to POS among many
#'   points).
#' @param min_group Dose groups with fewer tumours than this are drawn faded.
#'   Default 5.
#' @param rel_widths Relative widths of the forest and dose panels.
#' @param trend_q Optional q-values for the dose trends, named by pathology
#'   (e.g. adjusted across a page's tests); shown instead of the trends' p.
#'
#' @return A cowplot grid of the two panels.
#'
#' @import ggplot2 dplyr
#' @export
#'
#' @examples
#' \dontrun{
#' res <- lapply(c(DLBCL = "DLBCL", FL = "FL"), function(p)
#'   GAMBLR.chat::ashm_region_expression("BCL2", p, copy_number = "gain"))
#' pretty_ashm_expression_plot(res, "BCL2")
#' }
pretty_ashm_expression_plot <- function(results, gene, pathology_colours = NULL, rearranged_colours = NULL,
                                        min_group = 5, rel_widths = c(1, 1.25), trend_q = NULL) {
  results <- Filter(Negate(is.null), results)
  if (!length(results) || is.null(names(results))) stop("results must be a named list of ashm_region_expression() results")
  ents <- names(results)
  if (is.null(pathology_colours)) {
    pathology_colours <- get_gambl_colours("pathology")
  }
  pathology_colours <- pathology_colours[ents]
  if (anyNA(pathology_colours)) pathology_colours[is.na(pathology_colours)] <- "grey40"
  names(pathology_colours) <- ents
  if (is.null(rearranged_colours)) rearranged_colours <- c(POS = unname(get_gambl_colours("pos_neg")["POS"]), NEG = "grey65")

  # forest: one row per pathology, region and estimate
  est <- function(r, prefix, label) {
    cols <- paste0(prefix, c("difference", "ci_lower", "ci_upper"))
    if (!all(cols %in% colnames(r))) return(NULL)
    data.frame(region = r$region, estimate = label, diff = r[[cols[1]]], lo = r[[cols[2]]], hi = r[[cols[3]]])
  }
  fr <- do.call(rbind, lapply(ents, function(e) {
    r <- results[[e]]$regions
    x <- rbind(est(r, "marginal_", "marginal"), est(r, "adjusted_", "adjusted"),
               est(r, "nonrearranged_", "without a detected rearrangement"))
    x$pathology <- e
    x
  }))
  fr <- fr[!is.na(fr$diff), , drop = FALSE]
  regions <- results[[1]]$regions$region
  fr$region <- factor(fr$region, levels = rev(regions[regions %in% fr$region]))
  fr$pathology <- factor(fr$pathology, levels = ents[ents %in% fr$pathology])
  estimates <- c("marginal", "adjusted", "without a detected rearrangement")
  fr$estimate <- factor(fr$estimate, levels = estimates[estimates %in% fr$estimate])
  fr$fill <- ifelse(fr$estimate == "marginal", NA, as.character(fr$pathology))
  dodge <- position_dodge(width = 0.8)
  forest <- ggplot(fr, aes(x = diff, y = region, colour = pathology, group = interaction(pathology, estimate))) +
    geom_vline(xintercept = 0, colour = "grey60", linetype = "dashed") +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, orientation = "y", position = dodge, linewidth = 0.5) +
    geom_point(aes(fill = fill, shape = estimate), size = 2.6, stroke = 0.8, position = dodge) +
    scale_shape_manual(values = c(marginal = 22, adjusted = 22, "without a detected rearrangement" = 23), name = NULL) +
    scale_fill_manual(values = pathology_colours, na.value = "white", guide = "none") +
    scale_colour_manual(values = pathology_colours, name = NULL) +
    guides(shape = guide_legend(override.aes = list(fill = c(marginal = "white", adjusted = "grey30",
                                                             "without a detected rearrangement" = "grey30")[levels(fr$estimate)],
                                                    colour = "grey30"))) +
    labs(x = "Difference in expression when the region is mutated\n(DESeq2 VST, ~log2; 95% CI)", y = NULL,
         title = paste(gene, "expression by aSHM region")) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom", legend.box = "vertical",
          legend.margin = margin(0, 0, 0, 0))

  # dose: expression by number of regions mutated
  oncogene <- any(vapply(results, function(x) !identical(x$rearrangement, "none"), logical(1)))
  dd <- do.call(rbind, lapply(ents, function(e) {
    d <- results[[e]]$data
    data.frame(pathology = e, dose = d$dose, value = d$value,
               rearranged = ifelse(d$rearranged %in% TRUE, "rearranged", "not rearranged"))
  }))
  dd$pathology <- factor(dd$pathology, levels = ents)
  n_dose <- dplyr::count(dd, pathology, dose, name = "n")
  dd <- dplyr::left_join(dd, n_dose, by = c("pathology", "dose"))
  dd$small <- dd$n < min_group
  trend <- do.call(rbind, lapply(ents, function(e) {
    t <- results[[e]]$trend
    q <- if (!is.null(trend_q) && e %in% names(trend_q)) trend_q[[e]] else NA
    data.frame(pathology = e, label = if (is.na(t$per_region)) "too few mutated to test" else
      if (!is.na(q)) sprintf("%+.2f per region, q = %.2g", t$per_region, q) else
        sprintf("%+.2f per region, p = %.2g", t$per_region, t$p_value))
  }))
  trend$pathology <- factor(trend$pathology, levels = ents)
  point_aes <- if (oncogene) aes(colour = rearranged) else aes(colour = pathology)
  point_scale <- if (oncogene) scale_colour_manual(values = c(rearranged = unname(rearranged_colours["POS"]),
                                                              "not rearranged" = unname(rearranged_colours["NEG"])),
                                                   name = NULL) else
    scale_colour_manual(values = pathology_colours, guide = "none")
  dose <- ggplot(dd, aes(x = dose, y = value)) +
    geom_boxplot(aes(alpha = small), outlier.shape = NA, fill = "grey92", colour = "grey35", width = 0.6,
                 show.legend = FALSE) +
    scale_alpha_manual(values = c("FALSE" = 1, "TRUE" = 0.3), guide = "none") +
    ggbeeswarm::geom_quasirandom(point_aes, width = 0.25, size = 1.2, alpha = 0.75) +
    point_scale +
    geom_text(data = trend, aes(x = 2.5, y = Inf, label = label), vjust = 1.5, size = 3, inherit.aes = FALSE) +
    facet_wrap(~pathology, nrow = 1, scales = "free_y") +
    scale_x_discrete(drop = FALSE) +
    labs(x = paste("Number of", gene, "aSHM regions mutated"), y = "Expression (DESeq2 VST)",
         title = "Expression by number of regions mutated") +
    theme_bw(base_size = 11) +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey95"), legend.position = "bottom")
  cowplot::plot_grid(forest, dose, nrow = 1, rel_widths = rel_widths, align = "h", axis = "b")
}
