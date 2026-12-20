#' @title Pathway heatmap across entities
#'
#' @description A gene by entity heatmap of how often each gene of a pathway is
#' hit, with genes grouped by module, each cell coloured by the gene's role
#' (blue loss of function, red gain of function, grey unknown, as copy number
#' losses and gains are coloured; a role known in any entity is used for the
#' gene in every entity), its percentage written in it,
#' and an outline where the entity is enriched against the others. A bar chart
#' above gives the share of each entity's samples with a hit in any of the
#' genes, and a panel on the right each gene's frequency in each entity with
#' its 95\% confidence interval. Known aSHM targets are marked with a dagger.
#'
#' @details The function draws the hits it is given: count them with \code{GAMBLR.utils::apply_hit_rules()} and summarise them with
#' \code{GAMBLR.utils::summarize_hit_rules()}. Cells for an entity where a gene
#' isn't counted (not on the entity's curated list) have a dotted outline. If
#' the hits were scored with \code{apply_hit_rules(uncounted = TRUE)}, these
#' cells show the gene's percentage in grey on a light grey fill (it isn't in
#' the any-gene bars or the enrichment tests); otherwise they are left blank,
#' so they aren't mistaken for 0\% (a 0 is written in the cell). With conservative
#' counting, genes of unknown role are counted but no mutation qualifies; their
#' cells are plain grey.
#'
#' aSHM targets are by default the genes of GAMBLR.data's reference database
#' flagged as aSHM targets in a curated gene list or named in its aSHM regions
#' (a gene-level flag, from DLBCL genomes: not aSHM in each entity).
#'
#' @param hit_summary The result of \code{GAMBLR.utils::summarize_hit_rules()}:
#'   a list with \code{genes} (entity, gene, role, n_samples, n_hit, frequency,
#'   q_value) and \code{any} (entity, n_samples, frequency).
#' @param genes Optional genes to show, in order: a character vector, or a data
#'   frame with \code{gene} and optional \code{module} (rows are grouped by
#'   module, in order of first appearance). Default: every gene in
#'   \code{hit_summary}, alphabetically.
#' @param entity_order Optional order (and subset) of the entities. Default:
#'   by sample count, largest first.
#' @param entity_groups Optional named vector giving each entity a group (e.g.
#'   \code{c(DLBCL = "Large B-cell", FL = "Follicular")}); entities are then
#'   drawn in separated blocks with the group as a heading.
#' @param entity_labels Optional named vector renaming entities on the axis.
#' @param compared_label What each column is compared with, in the legend:
#'   "entities" (default), or e.g. "LymphGen classes" when the columns are
#'   subgroups (\code{GAMBLR.utils::summarize_hit_rules(groups = )}).
#' @param q_threshold Cells with a q-value below this are outlined. Default
#'   0.05; NULL for no outlines.
#' @param max_frequency The frequency at which cell colours are darkest.
#'   Default: the highest frequency shown.
#' @param show_any Draw the bar chart of samples with any hit. Default TRUE.
#' @param show_n Add each entity's sample count to its axis label. Default
#'   TRUE.
#' @param min_samples Entities with fewer samples than this are left out (with
#'   a message). Default 20; 0 keeps every entity.
#' @param drop_uncounted Leave out genes with no value in any entity shown
#'   (no hit rule there, e.g. not on any curated list up to the tier cut-off,
#'   and not scored with \code{uncounted = TRUE}), with a message. Default
#'   TRUE; FALSE keeps them as blank rows.
#' @param entity_colours Named vector of bar colours. Default
#'   \code{GAMBLR.helpers::get_gambl_colours("pathology")}.
#' @param lof_colour,gof_colour,unknown_colour Darkest cell colours for loss of
#'   function, gain of function and unknown role.
#' @param nothing_colour Colour of cells where the gene is counted but no
#'   mutation qualifies (conservative counting of a gene whose role is
#'   unknown, an empty \code{rule} in \code{hit_summary}).
#' @param uncounted_colour Fill of cells scored for a gene not counted in the
#'   entity.
#' @param mark_ashm Mark aSHM targets with a dagger after the gene name.
#'   Default TRUE.
#' @param ashm_genes Optional aSHM target genes to mark. Default: read from
#'   GAMBLR.data's reference database (see Details).
#' @param side_panel Draw the panel of frequencies with 95\% confidence
#'   intervals (from \code{ci_lower} and \code{ci_upper} in
#'   \code{hit_summary}) on the right. Filled squares with solid lines are
#'   counted; hollow squares with dashed lines are genes not counted in the
#'   entity. Default TRUE; FALSE for figures with many entities.
#' @param module_labels Side of the module names: "left" or "right". Default
#'   "left" with the side panel, else "right".
#' @param title,caption Optional title and caption.
#' @param text_size Size of the cell text. Default 3.
#'
#' @return A ggplot object (panels combined with cowplot).
#'
#' @import ggplot2
#' @export
#'
#' @examples
#' # made-up summary for three genes in two entities
#' hs = list(
#'   genes = data.frame(entity = rep(c("DLBCL", "FL"), each = 3),
#'                      gene = rep(c("CREBBP", "EP300", "EZH2"), 2),
#'                      role = rep(c("lof", "lof", "gof"), 2),
#'                      n_samples = rep(c(400, 200), each = 3),
#'                      n_hit = c(60, 30, 40, 120, 20, 50),
#'                      q_value = c(1, 0.5, 1, 1e-6, 0.5, 1e-4)),
#'   any = data.frame(entity = c("DLBCL", "FL"), n_samples = c(400, 200), frequency = c(0.3, 0.75)))
#' hs$genes$frequency = hs$genes$n_hit / hs$genes$n_samples
#' pretty_pathway_heatmap(hs, genes = data.frame(gene = c("CREBBP", "EP300", "EZH2"),
#'                                               module = c("H3K27 acetylation", "H3K27 acetylation", "PRC2")))
pretty_pathway_heatmap = function(hit_summary,
                                  genes = NULL,
                                  entity_order = NULL,
                                  entity_groups = NULL,
                                  entity_labels = NULL,
                                  compared_label = "entities",
                                  q_threshold = 0.05,
                                  max_frequency = NULL,
                                  show_any = TRUE,
                                  show_n = TRUE,
                                  min_samples = 20,
                                  drop_uncounted = TRUE,
                                  entity_colours = GAMBLR.helpers::get_gambl_colours("pathology"),
                                  lof_colour = "#2166AC",
                                  gof_colour = "#B2182B",
                                  unknown_colour = "#636363",
                                  nothing_colour = "#D4D4D4",
                                  uncounted_colour = "#EDEDED",
                                  mark_ashm = TRUE,
                                  ashm_genes = NULL,
                                  side_panel = TRUE,
                                  module_labels = NULL,
                                  title = NULL,
                                  caption = NULL,
                                  text_size = 3){
  gs = as.data.frame(hit_summary$genes)
  an = as.data.frame(hit_summary$any)
  if(!all(c("entity", "gene", "role", "frequency") %in% colnames(gs))){
    stop("hit_summary$genes needs entity, gene, role and frequency (see GAMBLR.utils::summarize_hit_rules)")
  }
  gene_df = if(is.null(genes)) data.frame(gene = sort(unique(gs$gene))) else
    if(is.data.frame(genes)) as.data.frame(genes) else data.frame(gene = as.character(genes))
  if(!"module" %in% colnames(gene_df)) gene_df$module = ""
  gene_df$module[is.na(gene_df$module)] = ""
  gene_df = gene_df[!duplicated(gene_df$gene), , drop = FALSE]
  if(!"counted" %in% colnames(gs)) gs$counted = TRUE
  gs$counted = gs$counted %in% TRUE
  absent = setdiff(gene_df$gene, gs$gene)
  if(length(absent) && !drop_uncounted) message("No rows in hit_summary for: ", paste(absent, collapse = ", "),
                                                 " (shown as not counted)")
  if(is.null(entity_order)){
    sizes = if(nrow(an)) stats::setNames(an$n_samples, an$entity) else tapply(gs$n_samples, gs$entity, max)
    entity_order = names(sort(sizes, decreasing = TRUE))
  }
  entity_order = entity_order[entity_order %in% c(gs$entity, an$entity)]
  if(nrow(an) && min_samples > 0){
    small = entity_order[entity_order %in% an$entity[an$n_samples < min_samples]]
    if(length(small)){
      message("Left out (fewer than ", min_samples, " samples): ", paste(small, collapse = ", "))
      entity_order = setdiff(entity_order, small)
    }
  }
  if(drop_uncounted){
    uncounted = setdiff(gene_df$gene, gs$gene[gs$entity %in% entity_order])
    if(length(uncounted)){
      message("No value in any entity shown (no rule up to the tier cut-off), left out: ",
              paste(uncounted, collapse = ", "))
      gene_df = gene_df[!gene_df$gene %in% uncounted, , drop = FALSE]
    }
  }
  if(!nrow(gene_df) || !length(entity_order)) stop("nothing to draw: no gene is counted in any entity shown")
  if(is.null(module_labels)) module_labels = if(side_panel) "left" else "right"
  module_labels = match.arg(module_labels, c("left", "right"))
  ashm_set = character(0)
  if(mark_ashm){
    if(is.null(ashm_genes)) ashm_genes = .known_ashm_genes()
    is_ashm = vapply(gene_df$gene, function(g) any(GAMBLR.utils::expand_gene_aliases(g) %in% ashm_genes), TRUE)
    ashm_set = gene_df$gene[is_ashm]
  }
  gene_label = function(x) ifelse(x %in% ashm_set, paste0(x, "\u2020"), x)
  group_of = function(e) if(is.null(entity_groups)) rep("", length(e)) else {
    g = unname(entity_groups[e]); g[is.na(g)] = ""; g }
  group_levels = unique(group_of(entity_order))
  n_of = stats::setNames(an$n_samples, an$entity)
  lab = function(e){
    l = if(!is.null(entity_labels) && any(e %in% names(entity_labels))) ifelse(e %in% names(entity_labels), entity_labels[e], e) else e
    if(show_n) paste0(l, "\n(", n_of[e], ")") else l
  }
  x_levels = lab(entity_order)

  # every gene x entity cell, with the missing ones marked
  grid = expand.grid(gene = gene_df$gene, entity = entity_order, stringsAsFactors = FALSE)
  d = merge(grid, gs, by = c("gene", "entity"), all.x = TRUE)
  d$scored = !is.na(d$frequency)
  d$counted = d$scored & d$counted %in% TRUE
  d$uncounted_value = d$scored & !d$counted
  d$module = factor(gene_df$module[match(d$gene, gene_df$gene)], levels = unique(gene_df$module))
  d$gene = factor(d$gene, levels = rev(gene_df$gene))
  d$group = factor(group_of(d$entity), levels = group_levels)
  d$x = factor(lab(d$entity), levels = x_levels)
  if(is.null(max_frequency)) max_frequency = max(c(d$frequency[d$counted], 0.01), na.rm = TRUE)
  # one role per gene: a role known in some entities wins over "unknown" in others (colour only; counting is untouched).
  # Taken over every entity in hit_summary, so a gene's colour doesn't depend on which entities are drawn.
  norm_role = function(x) ifelse(startsWith(as.character(x), "lof"), "lof", ifelse(startsWith(as.character(x), "gof"), "gof", "unknown"))
  known = split(norm_role(gs$role), gs$gene)
  gene_role = vapply(known, function(r){ k = setdiff(unique(r), "unknown"); if(length(k) == 1) k else "mixed" }, "")
  gene_role[vapply(known, function(r) all(r == "unknown"), TRUE)] = "unknown"
  if(any(gene_role == "mixed")){
    message("Genes with conflicting known roles across entities, coloured by entity: ", paste(names(gene_role)[gene_role == "mixed"], collapse = ", "))
  }
  role = unname(gene_role[as.character(d$gene)])
  role[is.na(role) | role == "mixed"] = norm_role(d$role)[is.na(role) | role == "mixed"]
  ramp = function(col) grDevices::colorRamp(c("#F7F7F7", col))
  ramps = list(lof = ramp(lof_colour), gof = ramp(gof_colour), unknown = ramp(unknown_colour))
  shade = pmin(1, d$frequency / max_frequency)
  d$fill = "#FBFBFB"
  for(r in names(ramps)){
    k = d$counted & role == r
    if(any(k)) d$fill[k] = grDevices::rgb(ramps[[r]](shade[k]), maxColorValue = 255)
  }
  # counted, but no mutation qualifies (conservative counting of a gene whose role is unknown): plain grey, no number
  d$nothing_qualifies = d$counted & !is.na(d$rule) & d$rule == ""
  d$fill[d$nothing_qualifies] = nothing_colour
  pct = 100 * d$frequency
  # not counted but scored (uncounted = TRUE), with a rule that can be hit: number shown in grey
  show_uncounted = d$uncounted_value & !(!is.na(d$rule) & d$rule == "")
  d$label = ifelse(!(d$counted | show_uncounted) | d$nothing_qualifies, "",
                   ifelse(pct > 0 & pct < 1, "<1", sprintf("%.0f", pct)))
  d$text_colour = ifelse(d$counted & shade > 0.55, "white", ifelse(d$counted, "grey20", "grey45"))
  # q_threshold = NULL: no outlines (comparing with NULL would give a zero-length vector)
  d$enriched = if(is.null(q_threshold)) rep(FALSE, nrow(d)) else
    d$counted & !is.na(d$q_value) & d$q_value < q_threshold &
    !is.na(d$odds_ratio %||% NA) & (d$odds_ratio %||% Inf) > 1

  heat = ggplot(d, aes(x = x, y = gene)) +
    geom_tile(aes(fill = fill), colour = "white", linewidth = 0.8) +
    geom_tile(data = d[!d$counted, , drop = FALSE], aes(fill = ifelse(uncounted_value, uncounted_colour, "white")),
              colour = "grey55", linetype = "dotted", linewidth = 0.4, width = 0.94, height = 0.9) +
    geom_tile(data = d[d$enriched, , drop = FALSE], fill = NA, colour = "black", linewidth = 0.7,
              width = 0.92, height = 0.88) +
    geom_text(aes(label = label, colour = text_colour), size = text_size) +
    scale_fill_identity() + scale_colour_identity() +
    scale_y_discrete(labels = gene_label) +
    facet_grid(module ~ group, scales = "free", space = "free", labeller = labeller(module = label_wrap_gen(24)),
               switch = if(module_labels == "left") "y" else NULL) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(), axis.text.y = element_text(face = "italic", size = 10),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          strip.text.x = element_blank(), strip.placement = "outside",
          strip.text.y.right = element_text(angle = 0, hjust = 0, colour = "grey35"),
          strip.text.y.left = element_text(angle = 0, hjust = 1, colour = "grey35"),
          panel.spacing.x = unit(10, "pt"), panel.spacing.y = unit(6, "pt"))

  side = NULL
  if(side_panel){
    # every gene keeps its row (so rows line up with the heat); nothing is drawn where no mutation can count
    s = d[d$scored, , drop = FALSE]
    has_ci = all(c("ci_lower", "ci_upper") %in% colnames(s))
    s$pct = 100 * s$frequency
    s$lo = if(has_ci) 100 * s$ci_lower else s$pct
    s$hi = if(has_ci) 100 * s$ci_upper else s$pct
    s$pct[s$nothing_qualifies] = NA; s$lo[s$nothing_qualifies] = NA; s$hi[s$nothing_qualifies] = NA
    s$entity = factor(s$entity, levels = entity_order)
    ent_cols = entity_colours[entity_order]; ent_cols[is.na(ent_cols)] = "grey60"; names(ent_cols) = entity_order
    s$col = unname(ent_cols[as.character(s$entity)])
    s$pt_fill = ifelse(s$counted, s$col, "white")
    pd = position_dodge(width = 0.8, orientation = "y", reverse = TRUE)
    side = ggplot(s, aes(y = gene, group = entity)) +
      geom_linerange(aes(xmin = lo, xmax = hi, colour = col, linetype = ifelse(counted, "solid", "22")),
                     position = pd, linewidth = 0.45, orientation = "y", na.rm = TRUE) +
      geom_point(aes(x = pct, fill = pt_fill, colour = col), shape = 22, size = 2.2, stroke = 0.6, position = pd,
                 na.rm = TRUE) +
      scale_fill_identity() + scale_colour_identity() + scale_linetype_identity() +
      scale_x_continuous(limits = c(0, max(c(s$hi, 1), na.rm = TRUE) * 1.02), expand = expansion(mult = c(0, 0.02))) +
      scale_y_discrete(drop = TRUE) +
      facet_grid(module ~ ., scales = "free_y", space = "free_y") +
      labs(x = if(has_ci) "% of samples\n(95% CI)" else "% of samples", y = NULL) +
      theme_minimal(base_size = 11) +
      theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
            panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3),
            axis.text.y = element_blank(), axis.title.x = element_text(size = 9, colour = "grey30"),
            strip.text.y = element_blank(), panel.spacing.y = unit(6, "pt"),
            panel.border = element_rect(colour = "grey85", fill = NA, linewidth = 0.3))
  }

  legend = .pathway_heatmap_legend(lof_colour, gof_colour, unknown_colour, max_frequency, q_threshold,
                                   if(any(d$nothing_qualifies)) nothing_colour else NULL,
                                   if(any(show_uncounted)) uncounted_colour else NULL, length(ashm_set) > 0,
                                   any(!d$counted), compared_label)
  panels = list(heat, legend)
  n_keys = !is.null(q_threshold) + any(!d$counted) + any(d$nothing_qualifies) + (length(ashm_set) > 0)
  heights = c(max(2, 0.32 * length(gene_df$gene) + 0.25 * length(unique(gene_df$module))), 0.55 + 0.4 * max(0, n_keys - 2))
  if(show_any && nrow(an)){
    a = an[an$entity %in% entity_order, , drop = FALSE]
    a$x = factor(lab(a$entity), levels = x_levels)
    a$group = factor(group_of(a$entity), levels = group_levels)
    cols = entity_colours[a$entity]; cols[is.na(cols)] = "grey60"
    a$fill = cols
    bars = ggplot(a, aes(x = x, y = 100 * frequency)) +
      geom_col(aes(fill = fill), width = 0.8) +
      geom_text(aes(label = sprintf("%.0f", 100 * frequency)), vjust = -0.4, size = text_size) +
      scale_fill_identity() +
      scale_y_continuous(limits = c(0, 110), breaks = c(0, 50, 100), expand = c(0, 0)) +
      facet_grid(. ~ group, scales = "free_x", space = "free_x") +
      labs(x = NULL, y = "Any gene\nhit (%)") +
      theme_minimal(base_size = 11) +
      theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.line.y = element_line(),
            axis.ticks.y = element_line(), strip.text.x = element_text(hjust = 0, face = "bold"),
            panel.spacing.x = unit(10, "pt"))
    if(is.null(entity_groups)) bars = bars + theme(strip.text.x = element_blank())
    bars = bars + theme(plot.margin = margin(5, 5, 6, 5))
    panels = c(list(bars), panels)
    heights = c(1.6, heights)
  }
  if(is.null(side)){
    p = cowplot::plot_grid(plotlist = panels, ncol = 1, align = "v", axis = "lr", rel_heights = heights)
  }else{
    # heat and side panel share their rows; the bars above line up with the heat
    hs = cowplot::align_plots(heat, side, align = "h", axis = "tb")
    left_panels = panels
    left_panels[[length(panels) - 1]] = hs[[1]]
    left = cowplot::plot_grid(plotlist = left_panels, ncol = 1, align = "v", axis = "lr", rel_heights = heights)
    right_panels = rep(list(NULL), length(panels))
    right_panels[[length(panels) - 1]] = hs[[2]]
    right = cowplot::plot_grid(plotlist = right_panels, ncol = 1, rel_heights = heights)
    p = cowplot::plot_grid(left, right, nrow = 1, rel_widths = c(1, 0.32))
  }
  if(!is.null(title) || !is.null(caption)){
    p = cowplot::ggdraw(p) + labs(title = title, caption = caption) +
      theme(plot.title = element_text(size = 14), plot.caption = element_text(colour = "grey35", hjust = 0))
  }
  p
}

`%||%` = function(a, b) if(is.null(a)) b else a

# Genes GAMBLR.data's reference database flags as aSHM targets: in a curated gene list's aSHM column, or named in
# its aSHM regions. Empty (with a message) if the database can't be read.
.known_ashm_genes = function(){
  tryCatch({
    con = GAMBLR.data::gambl_reference_db()
    ge = dplyr::collect(dplyr::distinct(dplyr::select(dplyr::filter(dplyr::tbl(con, "gene_entity"),
                                                                     ashm %in% c("TRUE", "1")), gene)))
    ar = dplyr::collect(dplyr::distinct(dplyr::select(dplyr::filter(dplyr::tbl(con, "ashm_regions"),
                                                                     gene != "None"), gene)))
    unique(c(ge$gene, ar$gene))
  }, error = function(e){
    message("aSHM targets not marked: couldn't read GAMBLR.data's reference database (", conditionMessage(e), ")")
    character(0)
  })
}

# Legend for pretty_pathway_heatmap: a gradient strip per role, plus the outline and not-counted keys
.pathway_heatmap_legend = function(lof_colour, gof_colour, unknown_colour, max_frequency, q_threshold,
                                  nothing_colour = NULL, uncounted_colour = NULL, ashm = FALSE,
                                  not_counted = TRUE, compared_label = "entities"){
  steps = seq(0, 1, length.out = 12)
  cols = c(lof_colour, gof_colour, unknown_colour)
  names = c("Loss of function", "Gain of function", "Role unknown")
  left = (0:2) * 7
  strips = do.call(rbind, lapply(1:3, function(i) data.frame(
    x = left[i] + steps * 4.6 + 0.2, fill = grDevices::rgb(grDevices::colorRamp(c("#F7F7F7", cols[i]))(steps),
                                                         maxColorValue = 255))))
  ends = data.frame(x = c(left, left + 4.8), y = -0.95, hjust = rep(c(0, 1), each = 3),
                    label = rep(c("0%", sprintf("%.0f%%", 100 * max_frequency)), each = 3))
  titles = data.frame(x = left, y = 0.95, label = names)
  key_x = 22
  keys = data.frame(fill = character(0), colour = character(0), linetype = character(0), label = character(0))
  if(!is.null(q_threshold)) keys = rbind(keys, data.frame(fill = NA, colour = "black", linetype = "solid",
                                                          label = paste0("enriched vs. the other ", compared_label, " (q < ", q_threshold, ")")))
  if(not_counted) keys = rbind(keys, data.frame(fill = uncounted_colour %||% "white", colour = "grey55",
                                                linetype = "dotted",
                                                label = if(is.null(uncounted_colour)) "not counted in this entity" else
                                                  "not counted in this entity (% shown, not in totals)"))
  if(!is.null(nothing_colour)) keys = rbind(keys, data.frame(fill = nothing_colour, colour = NA, linetype = "solid",
                                                             label = "role unknown: no mutation counted"))
  if(ashm) keys = rbind(keys, data.frame(fill = NA, colour = NA, linetype = "solid",
                                         label = "\u2020 known aSHM target (DLBCL)"))
  keys$y = 1.05 - 1.25 * (seq_len(nrow(keys)) - 1)
  g = ggplot() +
    geom_tile(data = strips, aes(x = x, y = 0, fill = fill), width = 0.42, height = 0.8) +
    geom_text(data = ends, aes(x = x, y = y, label = label, hjust = hjust), size = 2.8, colour = "grey30") +
    geom_text(data = titles, aes(x = x, y = y, label = label), size = 3.2, hjust = 0) +
    geom_tile(data = keys, aes(x = key_x, y = y, fill = fill, colour = colour, linetype = linetype),
              linewidth = 0.5, width = 0.7, height = 0.7) +
    geom_text(data = keys, aes(x = key_x + 0.7, y = y, label = label), size = 3, hjust = 0) +
    scale_fill_identity() + scale_colour_identity() + scale_linetype_identity() +
    coord_cartesian(xlim = c(0, 34), ylim = c(min(-1.7, min(keys$y) - 0.5), 1.4), clip = "off") +
    theme_void()
  g
}
