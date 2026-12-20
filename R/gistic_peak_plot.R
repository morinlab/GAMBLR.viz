# Helpers for reading GISTIC2 output files, shared by gistic_peak_plot().

# The peak rows of a GISTIC all_lesions file (or an equivalent data frame),
# with the narrow and wide limits parsed out. The file repeats every peak in
# a second half holding per-sample CN values ("... - CN values"); only the
# first half is kept.
.gistic_peak_table = function(lesions){
  if(inherits(lesions, "data.frame")){
    d = as.data.frame(lesions, check.names = FALSE)
  }else{
    if(length(lesions) != 1 || !is.character(lesions)){
      stop("lesions must be one file path or a data frame")
    }
    path = path.expand(lesions)
    if(!file.exists(path)) stop("GISTIC lesions file not found: ", lesions)
    d = utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  }
  need = c("Unique Name", "Descriptor", "Wide Peak Limits", "Peak Limits",
           "q values")
  missing_cols = setdiff(need, colnames(d))
  if(length(missing_cols)){
    stop("this does not look like a GISTIC all_lesions table; missing column(s): ",
         paste(missing_cols, collapse = ", "))
  }
  d = d[grepl("Peak[[:space:]]+[0-9]+$", trimws(d$`Unique Name`)), , drop = FALSE]
  if(!nrow(d)) stop("no peak rows found in the GISTIC lesions table")
  parse_limits = function(x){
    x = trimws(sub("\\(probes.*", "", x))
    data.frame(
      chrom = gsub("^chr", "", sub("^([^:]+):.*", "\\1", x)),
      start = suppressWarnings(as.numeric(sub(".*:([0-9]+)-.*", "\\1", x))),
      end = suppressWarnings(as.numeric(sub(".*-([0-9]+)$", "\\1", x))),
      stringsAsFactors = FALSE)
  }
  narrow = parse_limits(d$`Peak Limits`)
  wide = parse_limits(d$`Wide Peak Limits`)
  name = trimws(d$`Unique Name`)
  out = data.frame(
    name = name,
    cytoband = trimws(d$Descriptor),
    kind = ifelse(grepl("^Amp", name, ignore.case = TRUE), "amp", "del"),
    q = suppressWarnings(as.numeric(d$`q values`)),
    chrom = narrow$chrom,
    start = narrow$start,
    end = narrow$end,
    wide_start = wide$start,
    wide_end = wide$end,
    stringsAsFactors = FALSE)
  out[!is.na(out$start) & !is.na(out$end), , drop = FALSE]
}

# One peak from that table, by Unique Name ("Deletion Peak 5") or by cytoband
# ("12q15"), the latter optionally narrowed with kind ("amp"/"del").
.select_gistic_peak = function(pk, peak, kind = NULL){
  choices = paste0("  ", pk$name, "  (", pk$cytoband, ", ", pk$kind, ", q = ",
                   signif(pk$q, 3), ")")
  if(is.null(peak)){
    stop("give peak, one of:\n", paste(choices, collapse = "\n"))
  }
  hit = which(tolower(pk$name) == tolower(peak))
  if(!length(hit)){
    hit = which(pk$cytoband == peak)
    if(!is.null(kind)){
      kind = match.arg(tolower(kind), c("amp", "del"))
      hit = hit[pk$kind[hit] == kind]
    }
  }
  if(!length(hit)){
    stop("no peak matched \"", peak, "\"", if(!is.null(kind)) paste0(" (", kind, ")"),
         ". Available:\n", paste(choices, collapse = "\n"))
  }
  if(length(hit) > 1){
    stop("\"", peak, "\" matched ", length(hit), " peaks; use the Unique Name, ",
         "or set kind. Matches:\n", paste(choices[hit], collapse = "\n"))
  }
  pk[hit, , drop = FALSE]
}

# The scores.gistic table (or an equivalent data frame), normalised.
.gistic_scores_table = function(scores){
  if(inherits(scores, "data.frame")){
    s = as.data.frame(scores, check.names = FALSE)
  }else{
    path = path.expand(scores)
    if(!file.exists(path)) stop("GISTIC scores file not found: ", scores)
    s = utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  }
  need = c("Type", "Chromosome", "Start", "End", "G-score")
  missing_cols = setdiff(need, colnames(s))
  if(length(missing_cols)){
    stop("this does not look like a GISTIC scores table; missing column(s): ",
         paste(missing_cols, collapse = ", "))
  }
  s$Type = trimws(s$Type)
  s$Chromosome = gsub("^chr", "", trimws(as.character(s$Chromosome)))
  s
}

# Generic segmented data -> ID, chrom, start, end, CN, log.ratio, dummy_segment.
.normalise_seg = function(seg_data){
  s = as.data.frame(seg_data, stringsAsFactors = FALSE)
  pick = function(...){
    for(nm in c(...)) if(nm %in% colnames(s)) return(nm)
    NULL
  }
  id = pick("ID", "id", "sample_id", "Sample", "Tumor_Sample_Barcode")
  ch = pick("chrom", "chromosome", "Chromosome", "chr")
  st = pick("start", "Start", "loc.start", "start_position")
  en = pick("end", "End", "loc.end", "end_position")
  if(is.null(id) || is.null(ch) || is.null(st) || is.null(en)){
    stop("seg_data needs ID, chrom, start and end columns")
  }
  out = data.frame(
    ID = as.character(s[[id]]),
    chrom = gsub("^chr", "", as.character(s[[ch]])),
    start = as.numeric(s[[st]]),
    end = as.numeric(s[[en]]),
    stringsAsFactors = FALSE)
  cn = pick("CN", "cn", "total_cn")
  lr = pick("log.ratio", "log_ratio", "seg.mean", "logratio")
  out$CN = if(is.null(cn)) NA_real_ else as.numeric(s[[cn]])
  out$log.ratio = if(is.null(lr)) NA_real_ else as.numeric(s[[lr]])
  out$dummy_segment = if("dummy_segment" %in% colnames(s))
    suppressWarnings(as.numeric(s$dummy_segment)) else 0
  out
}


#' @title Plot a GISTIC peak against genes and per-sample segments
#'
#' @description Show one peak from a GISTIC2 run in its genomic context: the
#' G-score profile around it, GISTIC's narrow and wide peak limits, the genes
#' they cover, and the copy number segments of the samples driving it. This is
#' the view for asking whether a peak sits on the gene you expect, which a
#' cytoband label alone cannot answer: a peak reported as "12q15" may or may
#' not cover MDM2.
#'
#' @details \strong{Inputs.} `lesions` is GISTIC's `all_lesions.conf_90.txt`
#' (path or data frame), which carries both the narrow ("Peak Limits") and
#' wide ("Wide Peak Limits") boundaries. `scores` is `scores.gistic`, used for
#' the G-score track; without it that track is skipped. `seg_data` is the
#' segmented copy number data the run was built from (columns ID, chrom,
#' start, end and CN and/or log.ratio), used for the per-sample track; without
#' it that track is skipped too, leaving peak limits over a gene track.
#'
#' \strong{Which samples are shown.} Only samples with a segment overlapping
#' the narrow peak whose copy number runs in the peak's direction (gain for an
#' amplification peak, loss for a deletion peak) relative to `neutral_CN`.
#' They are ordered by segment length, shortest first, so the most focal
#' events (the ones that localise the peak) are at the top. Filler rows
#' (`dummy_segment == 1`, as flagged by `GAMBLR.results::get_cn_segments`) are
#' never shown. If more than `max_samples` qualify, the shortest `max_samples`
#' are kept and the rest reported with a message.
#'
#' \strong{Relationship to other functions.} This plot is anchored on a GISTIC
#' peak. For a cohort view of a region that is not tied to a GISTIC run - with
#' event classification, group splitting and a minimal common region computed
#' from the data - use [plot_cohort_CN_region]. For the whole run at once, use
#' [prettyChromoplot]. The tracks here are built with the same window and
#' x-scale machinery ([region_window], [plot_region_genes],
#' [stack_region_tracks]) so they can be stacked with those.
#'
#' @param lesions GISTIC `all_lesions.conf_90.txt`, as a file path or a data
#' frame read from one.
#' @param peak Which peak to plot: a GISTIC Unique Name ("Deletion Peak 5") or
#' a cytoband ("12q15"). With no value, the available peaks are listed in the
#' error. A cytoband matching both an amplification and a deletion peak needs
#' `kind`.
#' @param kind Restrict a cytoband given in `peak` to "amp" or "del". Ignored
#' when `peak` is a Unique Name.
#' @param scores GISTIC `scores.gistic`, as a file path or a data frame, for
#' the G-score track. Default NULL (no G-score track).
#' @param seg_data Segmented copy number data for the per-sample track
#' (columns ID, chrom, start, end and CN and/or log.ratio). Default NULL (no
#' sample track). This function never retrieves it for you; use the
#' appropriate GAMBLR accessor (e.g. `GAMBLR.results::get_cn_segments`).
#' @param these_samples_metadata Optional metadata. When given, segments from
#' samples that are not in it are dropped, with a message.
#' @param window Which peak limits the window is built from before `flank`:
#' "narrow" (default) or "wide". The default follows the narrow peak because
#' a wide peak can be tens of Mb - GISTIC's best focal guess within a broad
#' event - which leaves a gene track unreadable. The wide peak is still drawn,
#' clipped to the window and labelled when it extends beyond it.
#' @param flank Base pairs shown either side of the peak chosen by `window`.
#' Default 5e5. Widen it to bring a nearby candidate gene into view.
#' @param neutral_CN The copy number treated as neutral when deciding which
#' samples have an event. Default 2.
#' @param log_ratio_threshold When colouring by log.ratio, how far from 0 a
#' segment must be to count as an event. Default 0.2, as in
#' [plot_cohort_CN_region].
#' @param max_genes The most genes drawn in the gene track. The narrow peak's
#' genes are always kept; the rest are filled in from those nearest the peak.
#' Default 30.
#' @param max_samples The most samples drawn in the sample track. Default 50.
#' @param max_CN Copy number at which the fill scale is capped. Default 6.
#' @param colour_by What colours the sample segments: "CN" (default, GAMBL's
#' standard copy number colours) or "log.ratio" (a continuous scale). "CN"
#' falls back to "log.ratio" when `seg_data` has no CN column.
#' @param show_wide Draw the wide peak limits as well as the narrow ones.
#' Default TRUE.
#' @param genes,label_genes,gene_models,other_genes,genes_show_isoforms Passed
#' to [plot_region_genes] for the gene track. By default every gene in the
#' window is drawn and the ones inside the narrow peak are labelled.
#' @param gene_track Set to FALSE to leave out the gene track.
#' @param genome_build Genome build the GISTIC run used, for locating genes.
#' Default "grch37".
#' @param base_size Base font size. Default 9.
#' @param rel_heights Relative heights of the tracks, excluding the gene
#' track. Default weights the sample track by how many samples it holds.
#' @param verbose Set to FALSE to suppress messages. Default TRUE.
#' @param return_data Set to TRUE to return a list instead of the plot.
#'
#' @return The combined plot (cowplot). With `return_data = TRUE`, a list:
#' \itemize{
#'   \item `plot`: the combined plot.
#'   \item `peak`: the one-row peak table (narrow and wide limits, q).
#'   \item `region`: the window shown, as "chrN:start-end".
#'   \item `genes`: the genes overlapping the narrow and wide peaks.
#'   \item `segments`: the sample segments drawn (NULL without `seg_data`).
#' }
#'
#' @import ggplot2
#' @import dplyr
#' @export
#'
#' @examples
#' lesions = system.file("extdata", "all_lesions.conf_90.txt",
#'                       package = "GAMBLR.viz")
#' scores = system.file("extdata", "scores.gistic", package = "GAMBLR.viz")
#'
#' # the 2p16.1 amplification peak: is it on REL?
#' gistic_peak_plot(lesions, peak = "2p16.1", kind = "amp", scores = scores)
#'
#' \dontrun{
#' # with the segments the run was built from
#' seg = GAMBLR.results::get_cn_segments(these_samples_metadata = fl_meta)
#' gistic_peak_plot(lesions, peak = "12q15", scores = scores, seg_data = seg)
#' }
#'
gistic_peak_plot = function(lesions,
                            peak = NULL,
                            kind = NULL,
                            scores = NULL,
                            seg_data = NULL,
                            these_samples_metadata = NULL,
                            window = "narrow",
                            flank = 5e5,
                            neutral_CN = 2,
                            log_ratio_threshold = 0.2,
                            max_genes = 30,
                            max_samples = 50,
                            max_CN = 6,
                            colour_by = "CN",
                            show_wide = TRUE,
                            genes = NULL,
                            label_genes = NULL,
                            gene_models = NULL,
                            other_genes = "auto",
                            genes_show_isoforms = NULL,
                            gene_track = TRUE,
                            genome_build = "grch37",
                            base_size = 9,
                            rel_heights = NULL,
                            verbose = TRUE,
                            return_data = FALSE){

  colour_by = match.arg(colour_by, c("CN", "log.ratio"))
  say = function(...) if(verbose) message(...)

  ## the peak ----------------------------------------------------------------
  pk_all = .gistic_peak_table(lesions)
  pk = .select_gistic_peak(pk_all, peak, kind)
  chrom = pk$chrom
  window = match.arg(window, c("narrow", "wide"))
  # the window follows the narrow peak by default: wide peaks can be tens of
  # Mb (a broad event's best focal guess), which makes a gene track useless
  if(window == "wide" && is.finite(pk$wide_start)){
    win_start = max(0, pk$wide_start - flank)
    win_end = pk$wide_end + flank
  }else{
    win_start = max(0, pk$start - flank)
    win_end = pk$end + flank
  }
  region = paste0("chr", chrom, ":", format(round(win_start), scientific = FALSE,
                                            trim = TRUE),
                  "-", format(round(win_end), scientific = FALSE, trim = TRUE))
  say("peak: ", pk$name, " (", pk$cytoband, ", ", pk$kind, ", q = ",
      signif(pk$q, 3), ")")
  say("  narrow ", round((pk$end - pk$start) / 1e3), " kb, wide ",
      round((pk$wide_end - pk$wide_start) / 1e3), " kb; window ", region)

  up = pk$kind == "amp"
  peak_colour = if(up) "#bd0000" else "#2e5096"
  mb = function(x) x / 1e6
  x_scale = scale_x_continuous(limits = c(win_start, win_end) / 1e6,
                               expand = c(0, 0), labels = .mb_labels)

  ## genes in the peak -------------------------------------------------------
  all_genes = as.data.frame(GAMBLR.data::grch37_gene_coordinates)
  if(genome_build != "grch37"){
    bb = paste0(genome_build, "_gene_coordinates")
    if(bb %in% ls(getNamespace("GAMBLR.data"))){
      all_genes = as.data.frame(get(bb, envir = getNamespace("GAMBLR.data")))
    }
  }
  keep = which(all_genes$chromosome == chrom &
               all_genes$end >= win_start & all_genes$start <= win_end &
               !is.na(all_genes$hugo_symbol) & nzchar(all_genes$hugo_symbol))
  in_peak = all_genes[keep, , drop = FALSE]
  in_peak = in_peak[!duplicated(in_peak$hugo_symbol), , drop = FALSE]
  in_peak$in_narrow = in_peak$end >= pk$start & in_peak$start <= pk$end
  # cap how many are drawn: the narrow peak's genes always, then the nearest
  # others, so a wide window cannot bury the track in labels
  if(nrow(in_peak) > max_genes){
    mid = (pk$start + pk$end) / 2
    dist = pmax(0, pmax(in_peak$start - mid, mid - in_peak$end))
    ord = order(!in_peak$in_narrow, dist)
    dropped = nrow(in_peak) - max_genes
    in_peak = in_peak[sort(ord[seq_len(max_genes)]), , drop = FALSE]
    say("  ", dropped, " further genes in the window are not drawn ",
        "(max_genes = ", max_genes, ")")
  }
  # by default the narrow peak's genes are the indexed (darker) ones and the
  # rest of the wide peak's genes are drawn alongside them, so a peak sitting
  # beside - rather than on - its presumed target is visible
  as_bed = function(d) data.frame(gene = d$hugo_symbol, chrom = chrom,
                                  start = d$start, end = d$end,
                                  stringsAsFactors = FALSE)
  if(is.null(genes) && any(in_peak$in_narrow)){
    genes = as_bed(in_peak[in_peak$in_narrow, , drop = FALSE])
  }
  if(is.null(label_genes) && any(!in_peak$in_narrow)){
    label_genes = as_bed(in_peak[!in_peak$in_narrow, , drop = FALSE])
  }
  say("  genes in the narrow peak: ",
      if(any(in_peak$in_narrow))
        paste(in_peak$hugo_symbol[in_peak$in_narrow], collapse = ", ") else "none")

  tracks = list()
  heights = c()

  ## G-score track -----------------------------------------------------------
  if(!is.null(scores)){
    sc = .gistic_scores_table(scores)
    ty = if(up) "Amp" else "Del"
    sc = sc[sc$Type == ty & sc$Chromosome == chrom &
            sc$End >= win_start & sc$Start <= win_end, , drop = FALSE]
    if(nrow(sc)){
      # scores.gistic does not tile the genome: its rows are bounded by marker
      # positions, so with sparse markers (e.g. pseudo-markers from segment
      # boundaries) much of a window has no row. Drawing only the reported
      # rows would render those stretches as G-score 0, which they are not, so
      # each row is held until the next one starts.
      sc = sc[order(sc$Start), , drop = FALSE]
      filled_to = c(sc$Start[-1], Inf)
      sc$End = pmax(sc$End, pmin(filled_to, win_end))
      sc$xmin = pmax(sc$Start, win_start) / 1e6
      sc$xmax = pmin(sc$End, win_end) / 1e6
      g = ggplot(sc) +
        geom_rect(aes(xmin = .data$xmin, xmax = .data$xmax, ymin = 0,
                      ymax = .data$`G-score`), fill = peak_colour) +
        x_scale +
        scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
        labs(x = NULL, y = "G-score") +
        theme_classic(base_size = base_size) +
        theme(legend.position = "none")
      tracks = c(tracks, list(g))
      heights = c(heights, 1)
    }else{
      say("  no G-score rows in the window; skipping that track")
    }
  }

  ## peak limits track -------------------------------------------------------
  lim = data.frame(
    what = "narrow", y = 1,
    xmin = pk$start / 1e6, xmax = pk$end / 1e6, stringsAsFactors = FALSE)
  wide_clipped = FALSE
  if(show_wide && is.finite(pk$wide_start)){
    wide_clipped = pk$wide_start < win_start || pk$wide_end > win_end
    lim = rbind(lim, data.frame(what = "wide", y = 2.4,
                                xmin = max(pk$wide_start, win_start) / 1e6,
                                xmax = min(pk$wide_end, win_end) / 1e6,
                                stringsAsFactors = FALSE))
  }
  lim$label = ifelse(
    lim$what == "narrow",
    paste0("narrow peak (", round((pk$end - pk$start) / 1e3), " kb)  q = ",
           signif(pk$q, 3)),
    paste0("wide peak (", round((pk$wide_end - pk$wide_start) / 1e3), " kb",
           if(wide_clipped) ", extends beyond the window" else "", ")"))
  pl = ggplot(lim) +
    geom_rect(aes(xmin = .data$xmin, xmax = .data$xmax,
                  ymin = .data$y - 0.28, ymax = .data$y + 0.28,
                  alpha = .data$what), fill = peak_colour) +
    geom_text(aes(x = (.data$xmin + .data$xmax) / 2, y = .data$y,
                  label = .data$label), size = base_size / 3.2,
              vjust = -1.1, colour = "grey15") +
    scale_alpha_manual(values = c(narrow = 1, wide = 0.35)) +
    x_scale +
    scale_y_continuous(limits = c(0.55, max(lim$y) + 1.1), expand = c(0, 0)) +
    labs(x = NULL, y = NULL) +
    # theme_classic rather than theme_void: this track is the last one (and so
    # keeps the x axis) whenever seg_data is not given
    theme_classic(base_size = base_size) +
    theme(legend.position = "none",
          axis.line.y = element_blank(), axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          plot.margin = margin(2, 5.5, 2, 5.5))
  tracks = c(tracks, list(pl))
  heights = c(heights, 0.45)

  ## per-sample segment track ------------------------------------------------
  seg_shown = NULL
  if(!is.null(seg_data)){
    sg = .normalise_seg(seg_data)
    if(!is.null(these_samples_metadata)){
      meta_ids = as.character(these_samples_metadata$sample_id)
      drop_n = sum(!sg$ID %in% meta_ids)
      if(drop_n){
        say("  dropping ", drop_n, " segment rows from samples not in ",
            "these_samples_metadata")
        sg = sg[sg$ID %in% meta_ids, , drop = FALSE]
      }
    }
    sg = sg[!sg$dummy_segment %in% 1, , drop = FALSE]
    sg = sg[sg$chrom == chrom & sg$end >= pk$start & sg$start <= pk$end, ,
            drop = FALSE]
    if(colour_by == "CN" && all(is.na(sg$CN))){
      say("  seg_data has no CN values; colouring by log.ratio")
      colour_by = "log.ratio"
    }
    # keep only segments running in the peak's direction
    if(colour_by == "CN"){
      evt = if(up) sg$CN > neutral_CN else sg$CN < neutral_CN
    }else{
      evt = if(up) sg$log.ratio > log_ratio_threshold
            else sg$log.ratio < -log_ratio_threshold
    }
    sg = sg[which(evt), , drop = FALSE]
    if(nrow(sg)){
      # one row per sample: its shortest overlapping segment
      sg$len = sg$end - sg$start
      sg = sg[order(sg$len), , drop = FALSE]
      sg = sg[!duplicated(sg$ID), , drop = FALSE]
      n_all = nrow(sg)
      if(n_all > max_samples){
        say("  ", n_all, " samples have an event; showing the ", max_samples,
            " most focal (set max_samples to change)")
        sg = sg[seq_len(max_samples), , drop = FALSE]
      }
      sg$row = rev(seq_len(nrow(sg)))
      sg$xmin = pmax(sg$start, win_start) / 1e6
      sg$xmax = pmin(sg$end, win_end) / 1e6
      say("  samples with an event over the narrow peak: ", n_all)

      if(colour_by == "CN"){
        sg$fill_value = factor(pmin(round(sg$CN), max_CN),
                               levels = seq(0, max_CN))
        cn_cols = GAMBLR.helpers::get_gambl_colours("copy_number")
        cn_cols = cn_cols[names(cn_cols) %in% levels(sg$fill_value)]
        fill_scale = scale_fill_manual(values = cn_cols, drop = FALSE,
                                       name = paste0("CN (capped at ", max_CN, ")"))
      }else{
        sg$fill_value = sg$log.ratio
        fill_scale = scale_fill_gradient2(low = "#2e5096", mid = "#ede4c7",
                                          high = "#bd0000", midpoint = 0,
                                          name = "log ratio")
      }
      sp = ggplot(sg) +
        geom_rect(aes(xmin = .data$xmin, xmax = .data$xmax,
                      ymin = .data$row - 0.42, ymax = .data$row + 0.42,
                      fill = .data$fill_value)) +
        fill_scale +
        x_scale +
        scale_y_continuous(limits = c(0.4, nrow(sg) + 0.6), expand = c(0, 0)) +
        labs(x = paste0("chr", chrom, " (Mb)"),
             y = paste0(nrow(sg), " samples")) +
        theme_classic(base_size = base_size) +
        theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
              legend.position = "right")
      tracks = c(tracks, list(sp))
      heights = c(heights, max(1, min(4, nrow(sg) / 12)))
      seg_shown = sg
    }else{
      say("  no samples have an event over the narrow peak; skipping that track")
    }
  }

  # the bottom track keeps the x axis; give it the axis title
  if(length(tracks)){
    tracks[[length(tracks)]] = tracks[[length(tracks)]] +
      labs(x = paste0("chr", chrom, " (Mb)")) +
      theme(axis.title.x = element_text())
  }

  ## gene track and assembly -------------------------------------------------
  gt = NULL
  if(gene_track){
    gt = plot_region_genes(region = region, genes = genes,
                           label_genes = label_genes, gene_models = gene_models,
                           genes_show_isoforms = genes_show_isoforms,
                           other_genes = other_genes, shade_genes = FALSE,
                           genome_build = genome_build, base_size = base_size,
                           return_data = TRUE)
  }
  if(!is.null(rel_heights)){
    if(length(rel_heights) != length(tracks)){
      stop("rel_heights must have one value per track (", length(tracks),
           " here, excluding the gene track)")
    }
    heights = rel_heights
  }
  p = stack_region_tracks(tracks, gene_track = gt, rel_heights = heights)

  if(!return_data) return(p)
  list(plot = p, peak = pk, region = region, genes = in_peak,
       segments = seg_shown)
}
