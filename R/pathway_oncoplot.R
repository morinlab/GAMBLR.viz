#' @title Oncoplot of a curated pathway
#'
#' @description A thin wrapper around \code{\link{prettyOncoplot}} for one
#' curated pathway: it looks up the pathway's genes and modules, keeps only the
#' alterations the curated hit rules count, and calls \code{prettyOncoplot}
#' with the genes in pathway order and grouped by module.
#'
#' @details
#' Genes, their order and their modules come from the \code{pathways} table of
#' GAMBLR.data's reference database, unless \code{pathway_genes} is given.
#'
#' With \code{counted_only = TRUE} (default), each sample's alterations are
#' scored with \code{GAMBLR.utils::apply_hit_rules()} (or taken from
#' \code{hit_status}), so the plot agrees with the pathway's other figures
#' (e.g. \code{\link{pretty_pathway_heatmap}}):
#' \itemize{
#'   \item a gene's mutations are drawn only in samples where they count as a
#'     hit. Where only truncating mutations count, only those are drawn;
#'     where hotspots count, the gene's other non-silent mutations in that
#'     sample are drawn too.
#'   \item copy number changes are drawn (as one CNV layer) where a copy
#'     number term of the rule is hit. They need \code{seg_data}.
#'   \item mutations in curated non-coding driver regions (e.g. the NFKBIZ
#'     3' UTR) are drawn through prettyOncoplot's \code{include_noncoding},
#'     labelled "Non-coding" in the legend.
#'   \item rearrangement hits aren't drawn (prettyOncoplot has no per-gene
#'     rearrangement layer); a message names them.
#' }
#' Every sample in \code{these_samples_metadata} is a column, hit or not.
#' The plot uses prettyOncoplot's simplified annotation (missense, truncating,
#' splice site and CNV layers), the only mode in which it draws copy number.
#'
#' Pooling entities can make genes look mutually exclusive only because they
#' belong to different entities, so plot one entity at a time or split the
#' columns (\code{split_by}). A sorted oncoplot looks mutually exclusive even
#' for independent genes; with \code{show_multi_hit = TRUE} the title gives,
#' per column group, the number of tumours with two or more of the pathway's
#' genes hit, and the number expected if each gene were hit independently at
#' its observed frequency in that group. Fewer than expected hints at mutual
#' exclusivity, more at co-occurrence; it is a summary, not a test.
#'
#' @param pathway Pathway name or slug, e.g. "NF-κB signalling" or
#'   "nf-kb-signalling".
#' @param maf_df MAF data of the samples (e.g. from \code{get_ssm_by_regions}
#'   or \code{get_all_coding_ssm}).
#' @param these_samples_metadata Metadata of the samples to plot: one row per
#'   sample.
#' @param noncoding_maf Optional MAF with non-coding mutations (e.g. from
#'   \code{get_ssm_by_regions}), for curated non-coding driver regions such as
#'   the NFKBIZ 3' UTR. Default: the non-coding rows of \code{maf_df} (a
#'   coding-only MAF has none). Calls from genomes and exomes are used together
#'   (exome capture covers these regions), so include both: GAMBLR.open's
#'   \code{get_ssm_by_regions()} returns one seq_type per call (see the
#'   example), while GAMBLR.results' takes them from the metadata.
#' @param seg_data Optional segmented copy number data, for copy number hits.
#' @param sv_data Optional SV calls, passed to \code{apply_hit_rules}.
#' @param hit_status Optional result of \code{GAMBLR.utils::apply_hit_rules()}
#'   (the list, or its \code{status} table) to use instead of scoring here.
#' @param hits "all" (default) or "conservative", as for
#'   \code{apply_hit_rules}.
#' @param hit_rule_args Optional named list of further arguments for
#'   \code{apply_hit_rules} (e.g. \code{list(entity_column = "lymphgen")}).
#' @param counted_only Draw only the alterations the hit rules count (default
#'   TRUE). FALSE draws every non-silent mutation of the pathway's genes, plus
#'   counted copy number changes.
#' @param pathway_genes Optional data frame with \code{gene} and \code{module}
#'   (in plotting order) to use instead of the reference database.
#' @param split_by Optional metadata column to split the columns by (passed as
#'   \code{splitColumnName}).
#' @param show_modules Group the genes by module (default TRUE).
#' @param show_multi_hit Add the observed and expected numbers of samples with
#'   two or more hit genes to the title (default TRUE).
#' @param title Optional title; the multi-hit summary is added below it.
#' @param ... Further arguments for \code{\link{prettyOncoplot}}; they override
#'   the ones set here.
#'
#' @return Invisibly, the multi-hit table (per column group: the number of
#'   samples, the samples with two or more hit genes, and the number
#'   expected); when \code{prettyOncoplot} returns a value (e.g. with
#'   \code{return_inputs = TRUE}), that value with the table as attribute
#'   \code{multi_hit}.
#'
#' @import dplyr
#' @export
#'
#' @examples
#' \dontrun{
#' meta = GAMBLR.open::get_gambl_metadata() %>%
#'   dplyr::filter(pathology == "DLBCL", COO_consensus %in% c("ABC", "GCB"))
#' maf = GAMBLR.open::get_all_coding_ssm(meta)
#' segs = GAMBLR.open::get_cn_segments(these_samples_metadata = meta)
#' # non-coding calls in the curated NFKBIZ 3' UTR region, genomes and exomes
#' utr = dplyr::bind_rows(lapply(c("genome", "capture"), function(st)
#'   as.data.frame(GAMBLR.open::get_ssm_by_regions(
#'     these_samples_metadata = meta, regions_list = "3:101578214-101578365",
#'     this_seq_type = st, streamlined = FALSE))))
#' pathway_oncoplot("NF-κB signalling", maf, meta, noncoding_maf = utr,
#'                  seg_data = segs,
#'                  split_by = "COO_consensus",
#'                  metadataColumns = "COO_consensus")
#' }
pathway_oncoplot = function(pathway,
                            maf_df,
                            these_samples_metadata,
                            noncoding_maf = NULL,
                            seg_data = NULL,
                            sv_data = NULL,
                            hit_status = NULL,
                            hits = "all",
                            hit_rule_args = list(),
                            counted_only = TRUE,
                            pathway_genes = NULL,
                            split_by = NULL,
                            show_modules = TRUE,
                            show_multi_hit = TRUE,
                            title = NULL,
                            ...){
  meta = as.data.frame(these_samples_metadata)
  members = .pathway_members(pathway, pathway_genes)
  genes = members$gene

  # ---- hits ----
  if(is.null(hit_status)){
    hit_status = do.call(GAMBLR.utils::apply_hit_rules,
                         utils::modifyList(list(maf_data = maf_df, these_samples_metadata = meta, genes = genes, noncoding_maf = noncoding_maf,
                                                seg_data = seg_data, sv_data = sv_data, hits = hits),
                                           hit_rule_args))
  }
  status = if(is.data.frame(hit_status)) hit_status else hit_status$status
  status = status[status$sample_id %in% meta$sample_id & status$gene %in% genes, , drop = FALSE]
  counted = status[status$counted %in% TRUE, , drop = FALSE]
  never = setdiff(genes, counted$gene)
  if(length(never)){
    message("Not counted in any of these samples' entities: ", paste(never, collapse = ", "))
  }
  hit = counted[counted$hit, , drop = FALSE]
  terms = strsplit(hit$hit_by, ";", fixed = TRUE)
  key = function(s, g) paste(s, g, sep = "\r")
  has = function(f) key(hit$sample_id, hit$gene)[vapply(terms, f, logical(1))]
  sv_hits = has(function(t) any(startsWith(t, "SV=")))
  if(length(sv_hits)){
    message("Rearrangement hits not drawn: ",
            paste(unique(hit$gene[key(hit$sample_id, hit$gene) %in% sv_hits]), collapse = ", "))
  }

  # ---- mutations ----
  # MAF symbols may be aliases of the rule's gene (as apply_hit_rules allows)
  alias_map = unlist(lapply(genes, function(g){
    a = GAMBLR.utils::expand_gene_aliases(g); stats::setNames(rep(g, length(a)), a) }))
  nonsyn = GAMBLR.helpers::vc_nonSynonymous
  trunc = c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site")
  maf = dplyr::filter(maf_df, Tumor_Sample_Barcode %in% meta$sample_id, Hugo_Symbol %in% names(alias_map),
                      Variant_Classification %in% nonsyn)
  maf = dplyr::mutate(maf, Hugo_Symbol = unname(alias_map[as.character(Hugo_Symbol)]))
  if(counted_only){
    any_mut = has(function(t) any(t %in% c("MUT", "MUT=HOTSPOT")))
    trunc_only = setdiff(has(function(t) "MUT=TRUNC" %in% t), any_mut)
    k = key(maf$Tumor_Sample_Barcode, maf$Hugo_Symbol)
    maf = maf[k %in% any_mut | (k %in% trunc_only & maf$Variant_Classification %in% trunc), , drop = FALSE]
  }

  # ---- non-coding driver regions (curated regions whose classes are all non-coding, as apply_hit_rules counts them) ----
  regions = as.data.frame(GAMBLR.utils::get_driver_coordinates(GAMBLR.utils::get_genome_build(maf_df) %||% "grch37"))
  regions = regions[regions$class == "region" & regions$Hugo_Symbol %in% names(alias_map), , drop = FALSE]
  rcls = strsplit(as.character(regions$classes), "|", fixed = TRUE)
  keep_region = vapply(rcls, function(x) length(x) > 0 && !any(x %in% nonsyn), logical(1))
  regions = regions[keep_region, , drop = FALSE]; rcls = rcls[keep_region]
  nc = NULL; include_noncoding = list()
  if(nrow(regions)){
    src = as.data.frame(if(is.null(noncoding_maf)) maf_df else noncoding_maf)
    src = src[src$Tumor_Sample_Barcode %in% meta$sample_id & src$Hugo_Symbol %in% names(alias_map) &
                !src$Variant_Classification %in% nonsyn, , drop = FALSE]
    src$Hugo_Symbol = unname(alias_map[as.character(src$Hugo_Symbol)])
    chr = function(x) sub("^chr", "", as.character(x))
    inr = rep(FALSE, nrow(src))
    for(i in seq_len(nrow(regions))){
      inr = inr | (src$Hugo_Symbol == alias_map[[regions$Hugo_Symbol[i]]] & chr(src$Chromosome) == chr(regions$chrom[i]) &
                     src$Start_Position >= regions$start[i] & src$Start_Position <= regions$end[i] &
                     src$Variant_Classification %in% rcls[[i]])
    }
    nc = src[inr, , drop = FALSE]
    if(counted_only) nc = nc[key(nc$Tumor_Sample_Barcode, nc$Hugo_Symbol) %in% has(function(t) any(t %in% c("MUT", "MUT=HOTSPOT"))), , drop = FALSE]
    for(g in unique(nc$Hugo_Symbol)) include_noncoding[[g]] = unique(nc$Variant_Classification[nc$Hugo_Symbol == g])
  }
  if(!is.null(nc) && nrow(nc)){
    maf = dplyr::bind_rows(as.data.frame(maf), nc[, intersect(colnames(nc), colnames(maf)), drop = FALSE])
  }

  # ---- copy number (one CNV layer: samples by genes, 1 = counted change) ----
  cn_keys = has(function(t) any(t %in% c("GAIN", "AMP", "LOSS", "HOMDEL")))
  gene_cnv_df = NULL
  if(length(cn_keys)){
    cn = hit[key(hit$sample_id, hit$gene) %in% cn_keys, c("sample_id", "gene"), drop = FALSE]
    cn_genes = intersect(genes, cn$gene)
    gene_cnv_df = matrix(0, nrow = nrow(meta), ncol = length(cn_genes), dimnames = list(meta$sample_id, cn_genes))
    gene_cnv_df[cbind(match(cn$sample_id, meta$sample_id), match(cn$gene, cn_genes))] = 1
    gene_cnv_df = as.data.frame(gene_cnv_df)
  }

  # ---- genes shown: drawn ones, in pathway order ----
  drawn = intersect(genes, c(unique(maf$Hugo_Symbol), colnames(gene_cnv_df)))
  quiet = setdiff(intersect(genes, counted$gene), drawn)
  if(length(quiet)) message("Counted but not hit in these samples: ", paste(quiet, collapse = ", "))
  if(!length(drawn)) stop("no alterations of ", pathway, " genes to draw in these samples")
  if(!nrow(maf)){
    # prettyOncoplot needs at least one mutation row
    stop("no counted mutations of ", pathway, " genes in these samples")
  }

  # ---- multi-hit summary (counted genes only) ----
  group = if(is.null(split_by)) rep("all", nrow(meta)) else as.character(meta[[split_by]])
  group[is.na(group)] = "NA"
  # same order as prettyOncoplot's column groups: factor levels, else sorted
  group_order = if(!is.null(split_by) && is.factor(meta[[split_by]])) intersect(levels(meta[[split_by]]), group) else sort(unique(group))
  multi = .pathway_multi_hit(counted, meta$sample_id, group, group_order)
  if(show_multi_hit){
    # e.g. "Tumours with 2 or more of these genes hit (expected if genes were hit independently)
    #       ABC 210 of 548 (expected 210); GCB 127 of 482 (expected 118)"
    line = paste0("Tumours with 2 or more of these genes hit (expected if genes were hit independently)\n",
                  paste(sprintf("%s%d of %d (expected %.0f)",
                                ifelse(multi$group == "all", "", paste0(multi$group, " ")),
                                multi$observed, multi$n, multi$expected), collapse = "; "))
    title = if(is.null(title)) line else paste0(title, "\n", line)
  }

  args = list(maf_df = maf, these_samples_metadata = meta, genes = drawn, keepGeneOrder = TRUE,
              minMutationPercent = 0, removeNonMutated = FALSE,
              # prettyOncoplot draws gene_cnv_df only in its simplified mode
              simplify_annotation = TRUE)
  if(!is.null(gene_cnv_df)) args$gene_cnv_df = gene_cnv_df
  if(show_modules){
    args$splitGeneGroups = stats::setNames(members$module[match(drawn, members$gene)], drawn)
  }
  if(!is.null(split_by)) args$splitColumnName = split_by
  if(!is.null(title)) args$globalTitle = title
  if(length(include_noncoding)) args$include_noncoding = include_noncoding
  args = utils::modifyList(args, list(...))
  out = do.call(prettyOncoplot, args)
  if(is.null(out)) return(invisible(multi))
  attr(out, "multi_hit") = multi
  invisible(out)
}

# Members of a pathway, in curated order: gene and module. From pathway_genes if given, else the reference database.
.pathway_members = function(pathway, pathway_genes = NULL){
  if(!is.null(pathway_genes)){
    pg = as.data.frame(pathway_genes)
    if(!"gene" %in% colnames(pg)) stop("pathway_genes needs a gene column")
    if(!"module" %in% colnames(pg)) pg$module = ""
    return(pg[!duplicated(pg$gene), c("gene", "module")])
  }
  con = GAMBLR.data::gambl_reference_db()
  pw = as.data.frame(dplyr::collect(dplyr::tbl(con, "pathways")))
  pw = pw[pw$pathway == pathway | pw$slug == pathway, , drop = FALSE]
  if(!nrow(pw)){
    all_pw = unique(as.data.frame(dplyr::collect(dplyr::distinct(dplyr::tbl(con, "pathways"), pathway)))$pathway)
    stop("unknown pathway: ", pathway, ". Available: ", paste(all_pw, collapse = ", "))
  }
  pw = pw[order(pw$position), , drop = FALSE]
  pw[!duplicated(pw$gene), c("gene", "module")]
}

# Samples with two or more hit genes per group, observed and expected if genes were hit independently at their
# frequencies in the group (Poisson binomial). Denominator: every sample of the group.
.pathway_multi_hit = function(counted, samples, group, group_order = unique(group)){
  dplyr::bind_rows(lapply(group_order, function(g){
    s = samples[group == g]
    st = counted[counted$sample_id %in% s, , drop = FALSE]
    n_hit = table(factor(st$sample_id[st$hit], levels = s))
    p = vapply(split(st$hit, st$gene), function(h) sum(h) / length(s), numeric(1))
    q = 1 - p
    p0 = prod(q)
    p1 = sum(vapply(seq_along(p), function(i) p[i] * prod(q[-i]), numeric(1)))
    data.frame(group = g, n = length(s), observed = sum(n_hit >= 2), expected = length(s) * (1 - p0 - p1))
  }))
}
