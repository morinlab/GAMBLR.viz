#' @title Card map of a curated pathway
#'
#' @description Draws a curated pathway as a wiring diagram of "cards", one per
#' gene, laid out from the curated edges, with how often each gene is hit. With
#' one entity, each card has a bar for the share of that entity's patients with
#' a hit; with several, each card has a small bar per entity.
#'
#' @details
#' The layout is computed from the edges, with no manual placement:
#' \enumerate{
#'   \item genes of the same module with identical edges (same partners, effect
#'     and mechanism) are drawn as one shaded group fed by a single edge;
#'   \item feedback edges (those closing a cycle, chosen as the edge that runs
#'     furthest back in the curated gene order) are routed around the outside of
#'     the map; the other edges set the layers (longest path, then each gene
#'     slides towards the side with more edges);
#'   \item genes are ordered within layers with the Sugiyama method
#'     (\code{igraph::layout_with_sugiyama}); edges that skip layers run through
#'     lanes reserved between the cards, so they never cross one.
#' }
#' The layout depends only on the genes, the edges and which genes have data in
#' \code{hit_summary} (any entity), not on the entity drawn, so maps of the same
#' pathway for different entities line up card for card.
#'
#' Genes without data in \code{hit_summary} (e.g. not loaded by the data
#' source) are left out when nothing is lost (no edges, or a gene with data in
#' the same module has the same edges); otherwise they are kept as dashed,
#' label-only cards so the wiring stays intact. Genes that appear only in the
#' edges are context nodes, also drawn label-only.
#'
#' Card outlines and gene names are coloured by the gene's role (one role per
#' gene: a known role in any entity wins over unknown).
#'
#' @param hit_summary The result of \code{GAMBLR.utils::summarize_hit_rules()},
#'   or its \code{genes} element.
#' @param pathway_genes Data frame of the pathway's genes in drawing order,
#'   with columns \code{gene} and \code{module}, and optionally
#'   \code{protein} (the protein name, shown after the gene symbol where it
#'   differs). E.g. the rows of the reference database's \code{pathways} table
#'   for one pathway, ordered by \code{position}.
#' @param edges Data frame of the curated interactions with columns
#'   \code{source}, \code{target}, \code{effect} and \code{mechanism}. The
#'   effects drawn are \code{activates} (filled arrowhead), \code{inhibits}
#'   (dashed line with a T-bar), \code{binds} (plain line) and
#'   \code{required for} (open arrowhead, for a step the target needs rather
#'   than a signal that switches it on, e.g. ERAP1 trimming a peptide for
#'   HLA-A). Any other value is laid out but not drawn.
#' @param entities Entities to draw. One entity gives the single-entity cards;
#'   several give a bar per entity on each card. Default: every entity in
#'   \code{hit_summary}.
#' @param entity_colours Named vector of entity colours. Default
#'   \code{GAMBLR.helpers::get_gambl_colours("pathology")}.
#' @param orient \code{"v"} (layers top to bottom, default) or \code{"h"}
#'   (left to right).
#' @param scale_max Single entity only: the frequency (0-1) of a full bar.
#'   Default: the highest frequency of any pathway gene in any entity of
#'   \code{hit_summary}, so maps of different entities share one scale.
#' @param q_threshold Single entity only: genes enriched in the entity against
#'   the other entities pooled (\code{q_value} below this and
#'   \code{odds_ratio} above 1) get an asterisk. NULL for none.
#' @param protein_names Optional named vector of protein names (names are gene
#'   symbols) for genes not in \code{pathway_genes}, e.g. context nodes.
#' @param title,subtitle Plot title and subtitle. Default title: the entity and
#'   its share of patients with a hit in any pathway gene (single entity), or
#'   the gene, edge and entity counts.
#' @param legend Draw the legend below the map. Default TRUE.
#' @param lof_colour,gof_colour,unknown_colour Colours of the gene names and
#'   card outlines by role.
#'
#' @return A ggplot object. Its \code{"size"} attribute gives the width and
#'   height in inches at which cards have the same physical size in every map,
#'   e.g. \code{ggsave(file, p, width = attr(p, "size")[1], height =
#'   attr(p, "size")[2])}.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' con = GAMBLR.data::gambl_reference_db()
#' pg = DBI::dbGetQuery(con, "SELECT * FROM pathways WHERE slug = 'nf-kb-signalling' ORDER BY position")
#' ed = DBI::dbGetQuery(con, "SELECT * FROM pathway_edges WHERE slug = 'nf-kb-signalling'")
#' hits = GAMBLR.utils::apply_hit_rules(maf, meta, genes = pg$gene, hits = "all")
#' s = GAMBLR.utils::summarize_hit_rules(hits)
#' p = pathway_card_map(s, pg, ed, entities = "DLBCL")
#' ggplot2::ggsave("nfkb_dlbcl.svg", p, width = attr(p, "size")[1], height = attr(p, "size")[2])
#' }
pathway_card_map = function(hit_summary,
                            pathway_genes,
                            edges,
                            entities = NULL,
                            entity_colours = GAMBLR.helpers::get_gambl_colours("pathology"),
                            orient = c("v", "h"),
                            scale_max = NULL,
                            q_threshold = 0.05,
                            protein_names = NULL,
                            title = NULL,
                            subtitle = NULL,
                            legend = TRUE,
                            lof_colour = "#2166AC",
                            gof_colour = "#B2182B",
                            unknown_colour = "#636363"){
  for(p in c("ggforce", "igraph")){
    if(!requireNamespace(p, quietly = TRUE)) stop("pathway_card_map() needs the ", p, " package")
  }
  orient = match.arg(orient)
  hs = if(is.data.frame(hit_summary)) hit_summary else hit_summary$genes
  stopifnot(all(c("entity", "gene", "role", "frequency") %in% colnames(hs)))
  stopifnot(all(c("gene", "module") %in% colnames(pathway_genes)))
  stopifnot(all(c("source", "target", "effect", "mechanism") %in% colnames(edges)))
  if(!"counted" %in% colnames(hs)) hs$counted = TRUE
  if(is.null(entities)) entities = unique(hs$entity)
  single = length(entities) == 1
  ent_cols = unname(entity_colours[entities]); ent_cols[is.na(ent_cols)] = "grey60"
  ents = data.frame(entity = entities, colour = ent_cols)
  geo = .pcm_geometry(lof_colour, gof_colour, unknown_colour)

  # nodes: members in curated order, then context nodes (edge-only genes) next to their partners
  pg = as.data.frame(pathway_genes)
  if(!"protein" %in% colnames(pg)) pg$protein = NA_character_
  pg = pg[!duplicated(pg$gene), c("gene", "module", "protein")]
  pg$node_type = "member"
  pg$pos = seq_len(nrow(pg))
  ed = as.data.frame(edges)[, c("source", "target", "effect", "mechanism")]
  ctx = setdiff(unique(c(ed$source, ed$target)), pg$gene)
  if(length(ctx)){
    cpos = vapply(ctx, function(g){
      out = pg$pos[match(ed$target[ed$source == g], pg$gene)]
      inn = pg$pos[match(ed$source[ed$target == g], pg$gene)]
      if(any(!is.na(out))) min(out, na.rm = TRUE) - .5 else if(any(!is.na(inn))) max(inn, na.rm = TRUE) + .5 else nrow(pg) + 1
    }, 0)
    pg = rbind(pg, data.frame(gene = ctx, module = NA_character_, protein = NA_character_, node_type = "context", pos = cpos))
    pg = pg[order(pg$pos), ]
  }
  prot = stats::setNames(pg$protein, pg$gene)
  if(!is.null(protein_names)) prot[names(protein_names)] = ifelse(is.na(prot[names(protein_names)]), protein_names, prot[names(protein_names)])
  prot[!is.na(prot) & !nzchar(prot)] = NA
  # one role per gene: a known role in any entity wins over unknown
  roles = vapply(split(hs$role, hs$gene), function(r){ k = setdiff(unique(r), c("unknown", NA, "")); if(length(k)) k[1] else "unknown" }, "")
  nodes = data.frame(gene = pg$gene, role = unname(roles[pg$gene]), module = pg$module, node_type = pg$node_type,
                     has_data = pg$gene %in% hs$gene[!is.na(hs$frequency)])
  nodes$role[nodes$node_type == "context"] = NA

  pr = .pcm_prune_nodes(nodes, ed)
  # card width fits the longest title: gene (bold italic) + protein name + context tag
  lab_w = with(pr$nodes, nchar(gene) * .105 + ifelse(is.na(prot[gene]), 0, nchar(prot[gene]) * .095 + .12) +
                 ifelse(node_type == "context", .95, 0))
  geo$cw = max(1.5, max(lab_w) + .2)
  if(single) geo$ch = geo$ch_single
  lay = .pcm_layout(pr$nodes, pr$edges, orient, geo)
  V = lay$V
  ep = .pcm_edge_paths(V, lay$E, orient, geo)

  # cards
  cells = hs %>% dplyr::filter(entity %in% entities, gene %in% lay$cards$gene) %>%
    dplyr::mutate(pct = 100 * frequency)
  if(single){
    if(is.null(scale_max)){
      scale_max = suppressWarnings(max(hs$frequency[hs$gene %in% pg$gene & hs$counted], na.rm = TRUE))
      if(!is.finite(scale_max) || scale_max <= 0) scale_max = 1
    }
    cells$enriched = if(is.null(q_threshold) || !all(c("q_value", "odds_ratio") %in% colnames(cells))) FALSE else
      !is.na(cells$q_value) & cells$q_value < q_threshold & !is.na(cells$odds_ratio) & cells$odds_ratio > 1 & cells$counted
    cl = .pcm_cards_single(lay$cards, cells, ents, prot, scale_max, geo)
  }else{
    cl = .pcm_cards_multi(lay$cards, cells, ents, prot, geo)
  }
  gp = V %>% dplyr::filter(is_group) %>% dplyr::rowwise() %>%
    dplyr::reframe(gid, x = x + c(-w, w, w, -w)/2, y = y + c(-h, -h, h, h)/2)
  gl = V %>% dplyr::filter(is_group) %>% dplyr::mutate(lx = x - w/2 + .08, ly = y + h/2 - .06)
  pt = function(x) x/ggplot2::.pt
  ecol = geo$ecol
  g = ggplot() +
    ggforce::geom_shape(data = gp, aes(x, y, group = gid), fill = geo$group_fill, colour = NA, radius = unit(2, "mm")) +
    geom_text(data = gl, aes(lx, ly, label = label), hjust = 0, vjust = 1, size = pt(7), colour = geo$grey_txt) +
    geom_path(data = dplyr::filter(ep$path, effect == "activates"), aes(px, py, group = id), colour = ecol, linewidth = .35,
              arrow = arrow(type = "closed", length = unit(1.3, "mm"), angle = 25)) +
    geom_path(data = dplyr::filter(ep$path, effect == "inhibits"), aes(px, py, group = id), colour = ecol, linewidth = .35, linetype = "22") +
    geom_path(data = dplyr::filter(ep$path, effect == "binds"), aes(px, py, group = id), colour = ecol, linewidth = .35) +
    geom_path(data = dplyr::filter(ep$path, effect == "required for"), aes(px, py, group = id), colour = ecol, linewidth = .35,
              arrow = arrow(type = "open", length = unit(1.6, "mm"), angle = 25)) +
    geom_segment(data = ep$tbar, aes(x = x, xend = xend, y = y, yend = yend), colour = ecol, linewidth = .45)
  g = .pcm_add_cards(g, cl, geo, single)
  xmin = min(V$x - V$w/2, ep$path$px); xmax = max(V$x + V$w/2, ep$path$px)
  ymin = min(V$y - V$h/2, ep$path$py); ymax = max(V$y + V$h/2, ep$path$py)
  kw = xmax; kbottom = ymin - .1
  if(legend){
    lg = .pcm_legend(g, ents, hit_summary, xmin, ymin - .55, geo, single = single, scale_max = scale_max,
                     has_hollow = any(!cells$counted), has_enriched = single && any(cells$enriched),
                     has_binds = any(lay$E$effect == "binds"), has_required = any(lay$E$effect == "required for"),
                     has_back = any(lay$E$back), has_groups = any(V$is_group))
    g = lg$g; kw = lg$right; kbottom = lg$bottom
  }
  if(is.null(title)){
    n_gene = sum(lay$nodes$node_type == "member"); n_ctx = sum(lay$nodes$node_type == "context")
    any_row = if(!is.data.frame(hit_summary) && !is.null(hit_summary$any)) hit_summary$any[hit_summary$any$entity %in% entities, ] else NULL
    title = if(single && !is.null(any_row) && nrow(any_row)){
      sprintf("%s: %.0f%% of %s patients have a hit in at least one of the %d genes", entities, 100 * any_row$frequency[1],
              format(any_row$n_samples[1], big.mark = ","), n_gene)
    }else{
      sprintf("%d genes%s, %d interactions, %d entities", n_gene, ifelse(n_ctx > 0, sprintf(" (+%d context)", n_ctx), ""),
              nrow(pr$edges), nrow(ents))
    }
  }
  g = g + scale_fill_identity() + scale_colour_identity() +
    coord_fixed(clip = "off", xlim = c(xmin - .1, max(xmax, kw) + .1), ylim = c(kbottom, ymax + .1), expand = FALSE) +
    theme_void(base_size = 9) +
    labs(title = title, subtitle = subtitle) +
    theme(plot.title = element_text(size = 9), plot.subtitle = element_text(size = 8, colour = geo$grey_txt),
          plot.margin = margin(6, 6, 6, 6))
  attr(g, "size") = c(width = (max(xmax, kw) - xmin + .2) * geo$in_per_unit + .2,
                      height = (ymax - kbottom + .2) * geo$in_per_unit + if(is.null(subtitle)) .35 else .5)
  g
}

# ---- geometry and colours (plot units; one unit = in_per_unit inches) ----
.pcm_geometry = function(lof, gof, unknown){
  list(cw = 1.5, ch = .84, ch_single = .6, chl = .34, gpad = .12, ghead = .28, ggap = .12, vgap = .32, hgap = .3,
       gutter = 1.0, gutter_v = .75, dummy_w = .18, lane_gap = .16, in_per_unit = .55, cap = .5,
       role_cols = c(lof = lof, gof = gof, unknown = unknown),
       role_border = c(lof = lof, gof = gof, unknown = "#A8A8A8"),
       ecol = "#6E6E6E", grey_txt = "#6B6B6B", group_fill = "#F1F1EE", track = "#E6E6E6")
}

.pcm_edge_sig = function(g, edges){
  paste(sort(c(with(edges[edges$source == g, ], paste("out", target, effect, mechanism)),
               with(edges[edges$target == g, ], paste("in", source, effect, mechanism)))), collapse = "|")
}

# genes without data: dropped when nothing is lost, else kept label-only; context nodes are always label-only
.pcm_prune_nodes = function(nodes, edges){
  nodes$sig = vapply(nodes$gene, .pcm_edge_sig, "", edges = edges)
  covered = nodes %>% dplyr::filter(has_data, node_type == "member") %>% dplyr::distinct(module, sig)
  drop = nodes$node_type == "member" & !nodes$has_data &
    (nodes$sig == "" | paste(nodes$module, nodes$sig) %in% paste(covered$module, covered$sig))
  if(any(drop)) message("No data in hit_summary, edges covered by a gene with data; not drawn: ", paste(nodes$gene[drop], collapse = ", "))
  keep = nodes$gene[!drop]
  list(nodes = nodes[!drop, ] %>% dplyr::select(-sig) %>% dplyr::mutate(label_only = !has_data | node_type == "context"),
       edges = edges %>% dplyr::filter(source %in% keep, target %in% keep))
}

.pcm_make_groups = function(nodes, edges){
  nodes = nodes %>% dplyr::mutate(module = ifelse(is.na(module), "(context)", module), .ord = dplyr::row_number())
  nodes$sig = vapply(nodes$gene, .pcm_edge_sig, "", edges = edges)
  mod_n = table(nodes$module)
  nodes %>% dplyr::group_by(module, sig) %>%
    dplyr::mutate(gid = if(dplyr::n() >= 2 && dplyr::first(sig) != "" && all(node_type == "member") && !any(label_only))
                    paste0("G", dplyr::cur_group_id()) else gene,
                  whole_module = dplyr::n() == mod_n[dplyr::first(module)]) %>% dplyr::ungroup()
}

.pcm_group_label = function(members, nodes, edges){
  past = c(activates = "activated", inhibits = "inhibited", binds = "bound")
  m = nodes %>% dplyr::filter(gene %in% members); mod = m$module[1]
  if(all(m$whole_module)) return(mod)
  e = edges %>% dplyr::filter(target == members[1])
  if(nrow(e) && e$effect[1] == "required for") sprintf("%s: requires %s (%s)", mod, e$source[1], e$mechanism[1])
  else if(nrow(e)) sprintf("%s: %s by %s (%s)", mod, past[e$effect[1]], e$source[1], e$mechanism[1])
  else { e = edges %>% dplyr::filter(source == members[1]); sprintf("%s: %s %s", mod, e$effect[1], e$target[1]) }
}

# feedback: while there is a cycle, set aside the cycle edge that runs furthest back in curated order
.pcm_mark_feedback = function(E, ord){
  E$back = FALSE
  reach = function(a, b, EE){
    seen = a; fr = a
    while(length(fr)){ nx = setdiff(EE$to[EE$from %in% fr], seen); if(b %in% nx) return(TRUE); seen = c(seen, nx); fr = nx }
    a == b
  }
  repeat{
    F = E[!E$back, ]
    cyc = vapply(seq_len(nrow(F)), function(k) reach(F$to[k], F$from[k], F), TRUE)
    if(!any(cyc)) break
    jump = ord[F$from] - ord[F$to]; jump[!cyc] = -Inf
    E$back[E$id == F$id[which.max(jump)]] = TRUE
  }
  E
}

.pcm_compact_layers = function(Lr, EF, gids){
  for(it in 1:50){
    moved = FALSE
    for(g in gids){
      p = EF$from[EF$to == g]; s = EF$to[EF$from == g]
      lo = if(length(p)) max(Lr[p]) + 1 else 0; hi = if(length(s)) min(Lr[s]) - 1 else Inf
      new = if(length(s) > length(p) && is.finite(hi)) hi else if(length(p) > length(s)) lo else Lr[g]
      new = min(max(new, lo), hi)
      if(new != Lr[g]){ Lr[g] = new; moved = TRUE }
    }
    if(!moved) break
  }
  Lr - min(Lr)
}

# layers, Sugiyama ordering with dummy lanes, packing
.pcm_layout = function(nodes, edges, orient, geo){
  cw = geo$cw; ch = geo$ch; chl = geo$chl; ggap = geo$ggap; gpad = geo$gpad; ghead = geo$ghead
  nodes = .pcm_make_groups(nodes, edges)
  V = nodes %>% dplyr::group_by(gid) %>%
    dplyr::summarise(members = list(gene), n = dplyr::n(), module = dplyr::first(module), ord = min(.ord), .groups = "drop") %>%
    dplyr::mutate(is_group = n > 1) %>% dplyr::arrange(ord)
  V$label = vapply(seq_len(nrow(V)), function(i) if(V$is_group[i]) .pcm_group_label(V$members[[i]], nodes, edges) else "", "")
  gmap = stats::setNames(nodes$gid, nodes$gene)
  E = edges %>% dplyr::mutate(from = gmap[source], to = gmap[target]) %>%
    dplyr::group_by(from, to, effect, mechanism) %>% dplyr::summarise(n_bundled = dplyr::n(), .groups = "drop") %>%
    dplyr::mutate(id = dplyr::row_number())
  E = .pcm_mark_feedback(E, stats::setNames(V$ord, V$gid))
  EF = E[!E$back, ]
  Lr = stats::setNames(rep(0, nrow(V)), V$gid)
  for(it in seq_len(nrow(V))){
    ch_ = FALSE
    for(k in seq_len(nrow(EF))) if(Lr[EF$to[k]] < Lr[EF$from[k]] + 1){ Lr[EF$to[k]] = Lr[EF$from[k]] + 1; ch_ = TRUE }
    if(!ch_) break
  }
  Lr = .pcm_compact_layers(Lr, EF, V$gid)
  V$layer = unname(Lr[V$gid])
  lab_only = stats::setNames(nodes$label_only, nodes$gene)
  V$label_only = vapply(V$members, function(m) all(lab_only[m]), TRUE)
  V = V %>% dplyr::mutate(ncol = ifelse(n <= 3, n, ceiling(sqrt(n))), nrow = ceiling(n / ncol),
                          w = ifelse(is_group, ncol*cw + (ncol - 1)*ggap + 2*gpad, cw),
                          h = ifelse(is_group, nrow*ch + (nrow - 1)*ggap + 2*gpad + ghead, ifelse(label_only, chl, ch)))
  vi = stats::setNames(seq_len(nrow(V)), V$gid)
  G = igraph::add_edges(igraph::make_empty_graph(nrow(V)), as.vector(rbind(vi[EF$from], vi[EF$to])))
  sg = igraph::layout_with_sugiyama(G, layers = V$layer, maxiter = 200)
  # igraph's y may be flipped relative to the layer index: map it through the real vertices
  fit = if(length(unique(sg$layout[, 2])) > 1) stats::lm(V$layer ~ sg$layout[, 2]) else NULL
  to_layer = function(y) if(is.null(fit)) rep(0, length(y)) else round(stats::coef(fit)[1] + stats::coef(fit)[2]*y)
  nd = if(is.null(sg$layout.dummy)) 0 else nrow(sg$layout.dummy)
  items = tibble::tibble(key = c(V$gid, if(nd) paste0(".d", seq_len(nd))), sx = c(sg$layout[, 1], if(nd) sg$layout.dummy[, 1]),
                         layer = c(V$layer, if(nd) to_layer(sg$layout.dummy[, 2])), dummy = c(rep(FALSE, nrow(V)), rep(TRUE, nd)),
                         spos = c(if(orient == "v") V$w else V$h, rep(geo$dummy_w, nd)))
  unit_ = (if(orient == "v") cw + geo$hgap else ch + geo$vgap) * .75
  items = items %>% dplyr::arrange(layer, sx) %>% dplyr::group_by(layer) %>%
    dplyr::mutate(want = sx * unit_,
                  gapn = ifelse(dummy | dplyr::lag(dummy, default = FALSE), geo$lane_gap, if(orient == "v") geo$hgap else geo$vgap),
                  p = { q = want; for(i in seq_along(q)[-1]) q[i] = max(q[i], q[i-1] + (spos[i-1] + spos[i])/2 + gapn[i]); q },
                  p = p - mean(p - want)) %>% dplyr::ungroup()
  P = stats::setNames(items$p, items$key)
  if(orient == "v"){
    rowh = V %>% dplyr::group_by(layer) %>% dplyr::summarise(rh = max(h), .groups = "drop") %>%
      dplyr::right_join(tibble::tibble(layer = 0:max(items$layer)), by = "layer") %>%
      dplyr::mutate(rh = ifelse(is.na(rh), .3, rh)) %>% dplyr::arrange(layer) %>%
      dplyr::mutate(rtop = -cumsum(dplyr::lag(rh + geo$gutter_v, default = 0)))
    V = V %>% dplyr::left_join(rowh, by = "layer") %>% dplyr::mutate(x = P[gid], y = rtop - rh/2)
  }else{
    rowh = V %>% dplyr::group_by(layer) %>% dplyr::summarise(cwid = max(w), .groups = "drop") %>%
      dplyr::right_join(tibble::tibble(layer = 0:max(items$layer)), by = "layer") %>%
      dplyr::mutate(cwid = ifelse(is.na(cwid), .3, cwid)) %>% dplyr::arrange(layer) %>%
      dplyr::mutate(left = cumsum(dplyr::lag(cwid + geo$gutter, default = 0)))
    V = V %>% dplyr::left_join(rowh, by = "layer") %>% dplyr::mutate(x = left + cwid/2, y = -P[gid])
  }
  # dummy chains: follow each forward edge through the extended graph
  xe = igraph::as_edgelist(sg$extd_graph, names = FALSE); n0 = nrow(V)
  dpos = items %>% dplyr::filter(dummy) %>% dplyr::mutate(idx = n0 + as.integer(sub(".d", "", key, fixed = TRUE)))
  chains = list(); used = integer()
  for(k in seq_len(nrow(xe))) if(xe[k, 1] <= n0 && !(k %in% used)){
    path = integer(); cur = k
    while(xe[cur, 2] > n0){ path = c(path, xe[cur, 2]); used = c(used, cur); cur = which(xe[, 1] == xe[cur, 2])[1] }
    used = c(used, cur); chains[[length(chains) + 1]] = list(from = V$gid[xe[k, 1]], to = V$gid[xe[cur, 2]], dummies = path)
  }
  E$route = vector("list", nrow(E)); taken = rep(FALSE, length(chains))
  for(i in which(!E$back)){
    j = which(!taken & vapply(chains, function(c) c$from == E$from[i] && c$to == E$to[i], TRUE))[1]
    d = if(is.na(j)) integer() else { taken[j] = TRUE; chains[[j]]$dummies }
    if(length(d)){
      dd = dpos[match(d, dpos$idx), ] %>% dplyr::left_join(rowh, by = "layer")
      E$route[[i]] = if(orient == "v") tibble::tibble(px = rep(dd$p, each = 2), py = as.vector(rbind(dd$rtop, dd$rtop - dd$rh)))
                     else tibble::tibble(px = as.vector(rbind(dd$left, dd$left + dd$cwid)), py = rep(-dd$p, each = 2))
    }else E$route[[i]] = tibble::tibble(px = numeric(), py = numeric())
  }
  cards = V %>% dplyr::select(gid, members, is_group, x, y, w, h, ncol) %>%
    tidyr::unnest_longer(members, values_to = "gene", indices_to = "k") %>%
    dplyr::mutate(ci = (k - 1) %% ncol, ri = (k - 1) %/% ncol,
                  xc = ifelse(is_group, x - w/2 + gpad + cw/2 + ci*(cw + ggap), x),
                  yc = ifelse(is_group, y + h/2 - ghead - gpad - ch/2 - ri*(ch + ggap), y)) %>%
    dplyr::left_join(nodes %>% dplyr::select(gene, role, has_data, node_type, module, label_only), by = "gene")
  list(V = V, E = E, cards = cards, nodes = nodes)
}

# piecewise cubic through the waypoints, tangents along the layer axis
.pcm_smooth_route = function(pts, orient, npt = 24){
  t = seq(0, 1, length.out = npt); out = list()
  for(i in seq_len(nrow(pts) - 1)){
    a = pts[i, ]; b = pts[i + 1, ]
    if(orient == "v"){
      d = abs(a$py - b$py) * .5
      out[[i]] = tibble::tibble(px = (1-t)^3*a$px + 3*(1-t)^2*t*a$px + 3*(1-t)*t^2*b$px + t^3*b$px,
                                py = (1-t)^3*a$py + 3*(1-t)^2*t*(a$py - d) + 3*(1-t)*t^2*(b$py + d) + t^3*b$py)
    }else{
      d = abs(b$px - a$px) * .5
      out[[i]] = tibble::tibble(px = (1-t)^3*a$px + 3*(1-t)^2*t*(a$px + d) + 3*(1-t)*t^2*(b$px - d) + t^3*b$px,
                                py = (1-t)^3*a$py + 3*(1-t)^2*t*a$py + 3*(1-t)*t^2*b$py + t^3*b$py)
    }
  }
  dplyr::bind_rows(out)
}

.pcm_route_edges = function(V, E, orient){
  if(!nrow(E)) return(list(path = tibble::tibble(), tbar = tibble::tibble()))
  Vg = V %>% dplyr::select(gid, x, y, w, h)
  e = E %>% dplyr::left_join(Vg %>% dplyr::rename_with(~paste0(.x, "_f"), -gid), by = c(from = "gid")) %>%
    dplyr::left_join(Vg %>% dplyr::rename_with(~paste0(.x, "_t"), -gid), by = c(to = "gid"))
  first_pt = function(r, alt) if(nrow(r)) (if(orient == "v") r$px[1] else r$py[1]) else alt
  last_pt = function(r, alt) if(nrow(r)) (if(orient == "v") r$px[nrow(r)] else r$py[nrow(r)]) else alt
  e$nxt = mapply(first_pt, e$route, if(orient == "v") e$x_t else e$y_t)
  e$prv = mapply(last_pt, e$route, if(orient == "v") e$x_f else e$y_f)
  one = function(i, a, b) .pcm_smooth_route(dplyr::bind_rows(a, e$route[[i]], b), orient) %>%
    dplyr::mutate(id = e$id[i], effect = e$effect[i], t = seq_len(dplyr::n()))
  if(orient == "v"){
    spread = function(n, w){ span = min(w*.6, .3*(n - 1)); if(n == 1) 0 else seq(-span/2, span/2, length.out = n) }
    e = e %>% dplyr::group_by(from) %>% dplyr::arrange(nxt, .by_group = TRUE) %>% dplyr::mutate(ox = x_f + spread(dplyr::n(), dplyr::first(w_f))) %>%
      dplyr::group_by(to) %>% dplyr::arrange(prv, .by_group = TRUE) %>% dplyr::mutate(ix = x_t + spread(dplyr::n(), dplyr::first(w_t))) %>%
      dplyr::ungroup() %>% dplyr::mutate(y0 = y_f - h_f/2 - .03, y3 = y_t + h_t/2 + ifelse(effect == "inhibits", .05, .04))
    path = dplyr::bind_rows(lapply(seq_len(nrow(e)), function(i)
      one(i, tibble::tibble(px = e$ox[i], py = e$y0[i]), tibble::tibble(px = e$ix[i], py = e$y3[i]))))
    tbar = e %>% dplyr::filter(effect == "inhibits") %>% dplyr::transmute(x = ix - .09, xend = ix + .09, y = y3, yend = y3)
  }else{
    spread = function(n, h){ span = min(h*.6, .22*(n - 1)); if(n == 1) 0 else seq(span/2, -span/2, length.out = n) }
    e = e %>% dplyr::group_by(from) %>% dplyr::arrange(dplyr::desc(nxt), .by_group = TRUE) %>% dplyr::mutate(oy = y_f + spread(dplyr::n(), dplyr::first(h_f))) %>%
      dplyr::group_by(to) %>% dplyr::arrange(dplyr::desc(prv), .by_group = TRUE) %>% dplyr::mutate(iy = y_t + spread(dplyr::n(), dplyr::first(h_t))) %>%
      dplyr::ungroup() %>% dplyr::mutate(x0 = x_f + w_f/2 + .03, x3 = x_t - w_t/2 - ifelse(effect == "inhibits", .05, .04))
    path = dplyr::bind_rows(lapply(seq_len(nrow(e)), function(i)
      one(i, tibble::tibble(px = e$x0[i], py = e$oy[i]), tibble::tibble(px = e$x3[i], py = e$iy[i]))))
    tbar = e %>% dplyr::filter(effect == "inhibits") %>% dplyr::transmute(x = x3, xend = x3, y = iy - .09, yend = iy + .09)
  }
  list(path = path, tbar = tbar)
}

# feedback edges: orthogonal, in the gutters and around the outside, one lane each
.pcm_back_paths = function(V, E, orient, geo){
  if(!nrow(E)) return(list(path = tibble::tibble(), tbar = tibble::tibble()))
  out = lapply(seq_len(nrow(E)), function(k){
    f = V[V$gid == E$from[k], ]; t = V[V$gid == E$to[k], ]; lane = .14 * (k - 1); inh = E$effect[k] == "inhibits"
    if(orient == "v"){
      xm = max(V$x + V$w/2) + .35 + lane
      sx = f$x + f$w/2 - .18; tx = t$x + t$w/2 - .18 - lane
      gy_f = f$rtop - f$rh - geo$gutter_v*.5 + lane*.6; gy_t = t$rtop + geo$gutter_v*.5 - lane*.6
      ey = t$y + t$h/2 + ifelse(inh, .05, .04)
      p = tibble::tibble(px = c(sx, sx, xm, xm, tx, tx), py = c(f$y - f$h/2 - .03, gy_f, gy_f, gy_t, gy_t, ey))
      tb = tibble::tibble(x = tx - .09, xend = tx + .09, y = ey, yend = ey)
    }else{
      ym = min(V$y - V$h/2) - .35 - lane
      sy = f$y - f$h/2 + .14; ty = t$y - t$h/2 + .14 + lane
      gx_f = f$left + f$cwid + geo$gutter*.5 - lane*.6; gx_t = t$left - geo$gutter*.5 + lane*.6
      ex = t$x - t$w/2 - ifelse(inh, .05, .04)
      p = tibble::tibble(px = c(f$x + f$w/2 + .03, gx_f, gx_f, gx_t, gx_t, ex), py = c(sy, sy, ym, ym, ty, ty))
      tb = tibble::tibble(x = ex, xend = ex, y = ty - .09, yend = ty + .09)
    }
    list(path = p %>% dplyr::mutate(id = E$id[k], effect = E$effect[k], t = seq_len(dplyr::n())), tbar = if(inh) tb else tibble::tibble())
  })
  list(path = dplyr::bind_rows(lapply(out, `[[`, "path")), tbar = dplyr::bind_rows(lapply(out, `[[`, "tbar")))
}

.pcm_edge_paths = function(V, E, orient, geo){
  if(!nrow(E)) return(list(path = tibble::tibble(px = numeric(), py = numeric(), id = integer(), effect = character()),
                           tbar = tibble::tibble(x = numeric(), xend = numeric(), y = numeric(), yend = numeric())))
  fw = .pcm_route_edges(V, E[!E$back, ], orient)
  bk = .pcm_back_paths(V, E[E$back, ], orient, geo)
  list(path = dplyr::bind_rows(fw$path, bk$path), tbar = dplyr::bind_rows(fw$tbar, bk$tbar))
}

# card outlines and titles, shared by both card styles
.pcm_card_frames = function(cards, prot, geo){
  w = geo$cw
  rect = cards %>% dplyr::select(gene, xc, yc, role, has_data, node_type, label_only) %>%
    dplyr::mutate(h = ifelse(label_only, geo$chl, geo$ch), dashed = label_only)
  rpoly = rect %>% dplyr::mutate(border = ifelse(is.na(role) | label_only, "#B5B5B5", geo$role_border[role])) %>%
    dplyr::rowwise() %>% dplyr::reframe(gene, dashed, border, x = xc + c(-w, w, w, -w)/2, y = yc + c(-h, -h, h, h)/2)
  txt = rect %>% dplyr::mutate(name_col = ifelse(is.na(role) | label_only, "#8A8A8A", geo$role_cols[role]),
                               prot = unname(prot[gene]),
                               # plotmath: gene in bold italic, protein name (where given) and context tag in plain text
                               name = sprintf("bolditalic('%s')%s%s", gene,
                                              ifelse(is.na(prot), "", sprintf("~plain('(%s)')", prot)),
                                              ifelse(node_type == "context", "~~plain('(context)')", "")),
                               nx = xc - w/2 + .07, ny = ifelse(label_only, yc, yc + h/2 - .05), nv = ifelse(label_only, .5, 1))
  list(rect = rect, rpoly = rpoly, txt = txt)
}

# one entity: a horizontal bar on a grey track (full track = scale_max), with the percentage
.pcm_cards_single = function(cards, cells, ents, prot, scale_max, geo){
  fr = .pcm_card_frames(cards, prot, geo)
  w = geo$cw; labw = .52
  full = fr$rect %>% dplyr::filter(!label_only) %>%
    dplyr::mutate(tx0 = xc - w/2 + .09, tx1 = xc + w/2 - .09 - labw, ty0 = yc - h/2 + .1, ty1 = ty0 + .15)
  bars = full %>% dplyr::inner_join(cells %>% dplyr::select(gene, pct, counted, enriched), by = "gene") %>%
    dplyr::mutate(col = ents$colour[1], hollow = !counted,
                  bx1 = tx0 + (tx1 - tx0) * pmin(pct/100/scale_max, 1),
                  lab = paste0(ifelse(pct > 0 & pct < 1, "<1", sprintf("%.0f", pct)), "%", ifelse(enriched, "*", "")),
                  face = ifelse(enriched, "bold", "plain"))
  nolab = full %>% dplyr::filter(!gene %in% bars$gene) %>% dplyr::mutate(lab = "no data", face = "plain")
  list(rpoly = fr$rpoly, txt = fr$txt, track = full, bars = bars, labs = dplyr::bind_rows(bars, nolab), single = TRUE)
}

# several entities: a mini bar per entity (sqrt height, saturating at geo$cap), hollow where not counted
.pcm_cards_multi = function(cards, cells, ents, prot, geo){
  fr = .pcm_card_frames(cards, prot, geo)
  w = geo$cw; E = nrow(ents); bw = (w - 2*.07)/E; ch = geo$ch; cap = geo$cap
  full = fr$rect %>% dplyr::filter(!label_only)
  base = full %>% dplyr::transmute(gene, x0 = xc - w/2 + .07, x1 = xc + w/2 - .07, y = yc - h/2 + .22)
  bars = full %>% dplyr::select(gene, xc, yc, h) %>% dplyr::inner_join(cells, by = "gene") %>%
    dplyr::mutate(k = match(entity, ents$entity), col = ents$colour[k], hollow = !counted,
                  x0 = xc - w/2 + .07 + (k - 1)*bw + .012, x1 = x0 + bw - .024, y0 = yc - h/2 + .22,
                  y1 = y0 + (ch - .48)*sqrt(pmin(pct/100, cap)/cap)) %>%
    dplyr::filter(pct > 0)
  top = cells %>% dplyr::filter(counted) %>% dplyr::group_by(gene) %>% dplyr::slice_max(pct, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>% dplyr::transmute(gene, toplab = sprintf("%s %s%%", entity, ifelse(pct < 1, "<1", sprintf("%.0f", pct))))
  bottom = full %>% dplyr::left_join(top, by = "gene") %>%
    dplyr::mutate(lab = ifelse(is.na(toplab), "not counted", toplab), bx = xc - w/2 + .07, by = yc - h/2 + .04)
  list(rpoly = fr$rpoly, txt = fr$txt, base = base, bars = bars, bottom = bottom, single = FALSE)
}

.pcm_add_cards = function(g, cl, geo, single){
  pt = function(x) x/ggplot2::.pt
  g = g + ggforce::geom_shape(data = dplyr::filter(cl$rpoly, !dashed), aes(x, y, group = gene, colour = border), fill = "white",
                              linewidth = .6, radius = unit(.8, "mm")) +
    ggforce::geom_shape(data = dplyr::filter(cl$rpoly, dashed), aes(x, y, group = gene), fill = "white", colour = "#A0A0A0",
                        linewidth = .3, linetype = "22", radius = unit(.8, "mm")) +
    geom_text(data = cl$txt, aes(nx, ny, label = name, colour = name_col, vjust = nv), hjust = 0, size = pt(7), parse = TRUE)
  if(single){
    g + geom_rect(data = cl$track, aes(xmin = tx0, xmax = tx1, ymin = ty0, ymax = ty1), fill = geo$track, colour = NA) +
      geom_rect(data = dplyr::filter(cl$bars, !hollow, pct > 0), aes(xmin = tx0, xmax = bx1, ymin = ty0, ymax = ty1, fill = col), colour = NA) +
      geom_rect(data = dplyr::filter(cl$bars, hollow, pct > 0), aes(xmin = tx0, xmax = bx1, ymin = ty0, ymax = ty1, colour = col),
                fill = "white", linewidth = .3) +
      geom_text(data = cl$labs, aes(tx1 + .06, (ty0 + ty1)/2, label = lab, fontface = face), hjust = 0, vjust = .5, size = pt(7),
                colour = "#333333")
  }else{
    g + geom_segment(data = cl$base, aes(x = x0, xend = x1, y = y, yend = y), colour = "#C8C8C8", linewidth = .25) +
      geom_rect(data = dplyr::filter(cl$bars, !hollow), aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = col), colour = NA) +
      geom_rect(data = dplyr::filter(cl$bars, hollow), aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1, colour = col), fill = "white", linewidth = .3) +
      geom_text(data = cl$bottom, aes(bx, by, label = lab), hjust = 0, vjust = 0, size = pt(7), colour = geo$grey_txt)
  }
}

# legend below the map: rows for the bars, card outlines and edges (and entity colours, several entities)
.pcm_legend = function(g, ents, hit_summary, x0, y0, geo, single, scale_max, has_hollow, has_enriched,
                       has_binds, has_required, has_back, has_groups){
  pt = function(x) x/ggplot2::.pt
  tw = function(s) nchar(s) * .1
  dy = .36; sw = .16; ecol = geo$ecol
  txt = function(x, y, s, ...) annotate("text", x = x, y = y, label = s, hjust = 0, vjust = .5, size = pt(7), ...)
  rows = 0; right = x0
  row_y = function() y0 - rows*dy
  if(!single){   # entity colours
    y = row_y(); x = x0
    g = g + txt(x, y, "Entity:", colour = geo$grey_txt); x = x + tw("Entity:") + .15
    for(i in seq_len(nrow(ents))){
      g = g + annotate("rect", xmin = x, xmax = x + sw, ymin = y - sw/2, ymax = y + sw/2, fill = ents$colour[i]) + txt(x + sw + .06, y, ents$entity[i])
      x = x + sw + .06 + tw(ents$entity[i]) + .25
    }
    right = max(right, x); rows = rows + 1
  }
  # bars
  y = row_y(); x = x0
  g = g + txt(x, y, "Bars:", colour = geo$grey_txt); x = x + tw("Bars:") + .15
  if(single){
    g = g + annotate("rect", xmin = x, xmax = x + .5, ymin = y - .075, ymax = y + .075, fill = geo$track) +
      annotate("rect", xmin = x, xmax = x + .3, ymin = y - .075, ymax = y + .075, fill = ents$colour[1])
    x = x + .6
    lab = sprintf("%% of %s patients with a hit (full bar = %.0f%%)", ents$entity[1], 100*scale_max)
    g = g + txt(x, y, lab); x = x + tw(lab) + .3
    if(has_enriched){ lab = "* enriched against the other entities (q < 0.05)"; g = g + txt(x, y, lab); x = x + tw(lab) + .3 }
  }else{
    g = g + annotate("rect", xmin = x, xmax = x + .1, ymin = y - .12, ymax = y + .1, fill = "#4D4D4D"); x = x + .18
    lab = "% of patients with a hit"; g = g + txt(x, y, lab); x = x + tw(lab) + .3
    lab = "height = sqrt(%), capped at 50%"; g = g + txt(x, y, lab, colour = geo$grey_txt); x = x + tw(lab) + .3
  }
  if(has_hollow){
    g = g + annotate("rect", xmin = x, xmax = x + .1, ymin = y - .12, ymax = y + .1, fill = "white", colour = "#4D4D4D", linewidth = .3)
    x = x + .18; lab = "hollow: not counted in that entity"; g = g + txt(x, y, lab); x = x + tw(lab)
  }
  right = max(right, x); rows = rows + 1
  # card outlines
  y = row_y(); x = x0
  box = function(g, x, col, lt = "solid", lw = .6) g + annotate("rect", xmin = x, xmax = x + .32, ymin = y - .1, ymax = y + .1,
                                                                  fill = "white", colour = col, linetype = lt, linewidth = lw)
  g = g + txt(x, y, "Card outline:", colour = geo$grey_txt); x = x + tw("Card outline:") + .15
  for(k in list(c(geo$role_border["gof"], "gain of function"), c(geo$role_border["lof"], "loss of function"),
                c(geo$role_border["unknown"], "unknown role"))){
    g = box(g, x, k[1]); x = x + .4; g = g + txt(x, y, k[2]); x = x + tw(k[2]) + .3
  }
  g = box(g, x, "#A0A0A0", "22", .3); x = x + .4; lab = "no data, or context node"
  g = g + txt(x, y, lab); right = max(right, x + tw(lab)); rows = rows + 1
  # edges
  y = row_y(); x = x0
  g = g + txt(x, y, "Edges:", colour = geo$grey_txt); x = x + tw("Edges:") + .15
  g = g + annotate("segment", x = x, xend = x + .45, y = y, yend = y, colour = ecol, linewidth = .35,
                   arrow = arrow(type = "closed", length = unit(1.2, "mm"), angle = 25)) + txt(x + .55, y, "activates")
  x = x + .55 + tw("activates") + .3
  g = g + annotate("segment", x = x, xend = x + .45, y = y, yend = y, colour = ecol, linewidth = .35, linetype = "22") +
    annotate("segment", x = x + .45, xend = x + .45, y = y - .08, yend = y + .08, colour = ecol, linewidth = .45) + txt(x + .55, y, "inhibits")
  x = x + .55 + tw("inhibits") + .3
  if(has_binds){ g = g + annotate("segment", x = x, xend = x + .45, y = y, yend = y, colour = ecol, linewidth = .35) + txt(x + .55, y, "binds"); x = x + .55 + tw("binds") + .3 }
  if(has_required){ lab = "required for"
    g = g + annotate("segment", x = x, xend = x + .45, y = y, yend = y, colour = ecol, linewidth = .35,
                     arrow = arrow(type = "open", length = unit(1.6, "mm"), angle = 25)) + txt(x + .55, y, lab)
    x = x + .55 + tw(lab) + .3 }
  if(has_back){ lab = "feedback (routed outside)"
    g = g + annotate("path", x = x + c(0, 0, .45, .45), y = y + c(-.1, .08, .08, -.1), colour = ecol, linewidth = .35) + txt(x + .55, y, lab)
    x = x + .55 + tw(lab) + .3 }
  if(has_groups){ lab = "shaded box: genes with the same edges"
    g = g + annotate("rect", xmin = x, xmax = x + .32, ymin = y - .1, ymax = y + .1, fill = geo$group_fill) + txt(x + .4, y, lab)
    x = x + .4 + tw(lab) }
  right = max(right, x); bottom = y - .25
  # several entities: the any-hit bars beside the rows
  anyhit = if(!is.data.frame(hit_summary)) hit_summary$any else NULL
  if(!single && !is.null(anyhit)){
    ah = anyhit %>% dplyr::filter(entity %in% ents$entity) %>% dplyr::mutate(k = match(entity, ents$entity), col = ents$colour[k]) %>% dplyr::arrange(k)
    ax = right + .8; abw = .34; base = y + -.1; top = y0 + .05
    ah = ah %>% dplyr::mutate(x0 = ax + (k - 1)*abw, x1 = x0 + abw*.8, y0 = base, y1 = base + (top - base - .25)*frequency)
    g = g + geom_rect(data = ah, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = col), colour = NA) +
      annotate("segment", x = ax, xend = ax + nrow(ents)*abw, y = base, yend = base, colour = "#C8C8C8", linewidth = .25) +
      geom_text(data = ah, aes((x0 + x1)/2, y1 + .03, label = sprintf("%.0f", 100*frequency)), vjust = 0, size = pt(6.5)) +
      annotate("text", x = ax, y = top + .2, label = "% of patients with ≥1 hit", hjust = 0, vjust = 0, size = pt(7), colour = geo$grey_txt)
    right = ax + nrow(ents)*abw
  }
  list(g = g, right = right, bottom = bottom)
}
