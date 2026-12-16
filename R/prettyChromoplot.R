#' @title Chromosome Plot
#'
#' @description Use GISTIC2.0 scores output to reproduce maftools::chromoplot with more flexibility.
#'
#' @details This function uses GISTIC2.0 scores to create a chromosome plot, based on a similar plotting function from `maftools`.
#' The only required parameter for this function is `scores`, which is the path to a file with GISTIC2.0 scores.
#' Other parameters are all optional. For a detailed explanation of how to use these, refer to the parameter descriptions.
#'
#' Two runs can share one figure by naming them (see `scores_df`): one above
#' the other when `orientation` is horizontal, side by side when it is
#' vertical. They are drawn against a shared y axis, so a peak in one
#' cohort can be read against the same peak in the other; the chromosome
#' drawing and the x axis are shared down each column. Assembling two
#' separate figures afterwards cannot do this, and repeats every label in
#' both panels -- a `dataset` column on `labels_bed` is what pins a label to
#' the cohort it belongs to.
#'
#' @param scores_path Output file scores.gistic from the run of GISTIC2.0. A named character vector of paths stacks one run per row, e.g. `c(FL = "fl/scores.gistic", DLBCL = "dlbcl/scores.gistic")`.
#' @param scores_df Optional. Instead of specifying scores_path pass a pre-loaded scores file as a data frame using scores_df. This also accepts the bundled peak scores from `GAMBLR.data::get_gistic_scores()`, e.g. `get_gistic_scores("FL")`, which needs no GISTIC output directory. To stack runs as rows give a named list, e.g. `list(FL = get_gistic_scores("FL"), DLBCL = get_gistic_scores("DLBCL"))`, or one data frame carrying a `dataset` column; a bundled table holding more than one run is split on its `entity` column automatically. The names, or the column's values, become the row labels and set the row order.
#' @param labels_bed Optional. A bed_data object specifying the regions to apply labels. An optional `dataset` column restricts each label to one row of a stacked figure, naming one of the rows; rows without the column, or with `NA`, are labelled wherever their region is significant, which is what a feature shared by both cohorts wants. An optional `direction` column restricts each label to one side of the plot: give "gain"/"amp"/"amplification" to label a region only where it is amplified, or "loss"/"del"/"deletion" only where it is deleted (case is ignored, and `NA` leaves that row unrestricted). Without the column a region is labelled on whichever side the scores file reaches first, which puts a curated deletion on the amplification side wherever both directions are significant.
#' @param orientation Optional. "horizontal" (default) lays the chromosomes out across the page with the G-score profile running up for amplifications and down for deletions. "vertical" transposes the whole figure into GISTIC's own layout: the chromosomes run DOWN the page with chr1 at the top and the p arm at the top of each one, amplifications go right and deletions left, the chromosome name sits in a strip on the left, and labels read straight across instead of rotated. Two runs become side-by-side columns rather than stacked rows. Panel extent tracks chromosome length in both.
#' @param chromosomes Optional. Restrict the plot to these chromosomes, e.g. `6`, `c(1, 6, 9)` or `"chr6"`; the chr prefix is optional and is matched to the genome build. Panels are drawn in the order given. Drawing one chromosome at a time is the way to read a crowded run: the panel gets the whole figure width, so labels that `max_overlaps` would have thinned at genome scale have room, and the x axis is then labelled in Mb so a peak can be read off against a coordinate. Raise `max_overlaps` to take advantage of the extra room. Default: every autosome.
#' @param genome_build Defines the chr prefix and the coordinates of the default genes to label if `genes_to_label` is not provided.
#' Automatically set if labels_bed is provided
#' @param cutoff Optional. Used to determine which regions to color as aberrant. Must be float in the range between 0 and 1. The higher the number, the less regions will be considered as aberrant. The default is 0.5.
#' @param ideogram Optional. How to draw the chromosome at y = 0: "bands" (default) for a Giemsa-banded ideogram with a pinched centromere, taken from the cytoband table's stain column; "plain" for one uniform grey bar per chromosome; "coloured" for one colour per chromosome from `get_gambl_colours("chromosome")`.
#' @param ideogram_height Optional. Total height of the ideogram as a fraction of the G-score range, so it keeps its proportions whatever the scores look like. Default 0.06.
#' @param label_offset Optional. Where the row of labels sits, as a fraction of the G-score range beyond the highest amplification and lowest deletion. Every label in a row shares one y, so leader lines are short and comparable. Default 0.04.
#' @param label_room Optional. Vertical room a 20-character label needs, as a fraction of the G-score range. Each side of the plot is padded from its own longest label, so a long deletion label doesn't squash the amplification side. Raise it if labels are clipped. Default 0.3.
#' @param label_size Optional. The font size for the gene label to be displayed. Default 3.
#' @param max_overlaps Optional. Passed to ggrepel as `max.overlaps`. Default 10 (ggrepel's own), which thins a crowded set and warns about what it dropped. Set it to Inf to draw every label you asked for, accepting that a dense region such as the chr6 MHC can become unreadable.
#' @param arrow_head Optional. Arrowhead on the leader line: "none" (default), "open" or "closed". Arrowheads are drawn tangent to the leader, so they only point sensibly when `segment.curvature` is 0.
#' @param segment_colour Optional. Colour of the leader lines. Default "grey35".
#' @param force_pull Optional. How strong the gene name label will be pulled towards a data point. Default 0 (no pulling).
#' @param segment.curvature Optional. Indicates whether the leader to the data point should be curved. Accepts numeric value, where negative is for left-hand and positive for right-hand curves, and 0 for straight lines. Default 0 (straight).
#' @param segment.ncp Optional. Indicates number of control points to make a smoother curve. Higher value allows for more flexibility for the curve. Only used when `segment.curvature` is not 0. Default 4.
#' @param segment.angle Optional. Numeric value in the range 0-180, where less than 90 skews control points of the leader from label to data point toward the start point. Only used when `segment.curvature` is not 0. Default 25.
#' @param hide_neutral Optional. Set to TRUE to hide all neutral (insignificant) regions instead of plotting them in grey
#' @param adjust_amps,adjust_dels Deprecated and ignored. Labels are now placed on a shared row set by `label_offset` instead of being nudged by a multiple of the most extreme G-score.
#' @param verbose
#' @return plot
#'
#' @import dplyr ggplot2 ggrepel readr GAMBLR.helpers GAMBLR.utils
#' @export
#'
#' @examples
#' cat("Running example for function: prettyChromoplot\n")
#' suppressPackageStartupMessages(library(GAMBLR.open))
#' 
#' # Bundled output from a GISTIC run using grch37 results
#' gistic_scores = system.file("extdata",
#'   "scores.gistic",
#'   package="GAMBLR.viz")
#' 
#' suppressMessages(
#'   suppressWarnings({
#' # Automatic labeling of gene sets for a given pathology
#' prettyChromoplot(scores_path = gistic_scores,
#'                  default_gene_set = "FL",
#'                  genome_build = "grch37")
#' 
#'}))
#' 
#' ## Specifying your own gene list for labeling
#' genes = c(
#'   "MYC","FCGR2B","TNFRSF14","FAS","PTEN","B2M",
#'   "RB1","TCL1A","CD70","TOX","PRAME","CD38",
#'   "BCL2","KLHL14","TCF4","REL","BCL6",
#'   "SMARCA4","CDKN2A","RHOA","HIST1H1C",
#'   "TNFAIP3","TP53","CDK14","RELN","ETS1",
#'   "MDM1","MIR17HG","CD58","HNRNPD"
#'   )
#' gene_bed = dplyr::select(GAMBLR.data::grch37_gene_coordinates,-1) %>%
#' #remove ensembl ID column
#'   dplyr::filter(hugo_symbol %in% genes) %>% 
#' #keep genes of interest
#'   dplyr::mutate(length = end - start,mid = start + length/2) %>%
#'   dplyr::mutate(start = mid,end=start+1) %>%
#'   unique() %>%
#' #convert to bed_data format
#'  GAMBLR.utils::create_bed_data(genome_build = "grch37")
#' 
#' suppressMessages(
#'   suppressWarnings({
#' 
#' prettyChromoplot(scores_path = gistic_scores,
#'                  labels_bed = gene_bed)
#' 
#'}))
#' #NOTE: genome build is inferred from gene_bed
#' \dontrun{
#'  # GISTIC run using hg38 data
#' prettyChromoplot(scores_path=gistic_scores,
#'                    cutoff = 0.9,
#'                    label_size=2,
#'                    label_offset = 0.04,
#'                    genome_build="hg38",
#'                    hide_neutral = TRUE)
#'
#' # A plain grey chromosome, or one colour per chromosome, instead of bands
#' prettyChromoplot(scores_path = gistic_scores,
#'                    default_gene_set = "FL",
#'                    genome_build = "grch37",
#'                    ideogram = "coloured")
#'
#' # Two cohorts stacked, FL above DLBCL, on one chromosome
#' prettyChromoplot(
#'   scores_df = list(FL = GAMBLR.data::get_gistic_scores("FL"),
#'                    DLBCL = GAMBLR.data::get_gistic_scores("DLBCL")),
#'   genome_build = "grch37",
#'   chromosomes = 1,
#'   default_gene_set = "FL")
#'
#' # GISTIC's own layout: chromosomes down the page, gains right, losses left
#' prettyChromoplot(scores_path = gistic_scores,
#'                    default_gene_set = "FL",
#'                    genome_build = "grch37",
#'                    orientation = "vertical")
#' }
prettyChromoplot <- function(scores_path,
                             scores_df,
                             labels_bed,
                             default_gene_set = "oncogenes",
                             genome_build,
                             cutoff = 0.5,
                             ideogram = c("bands", "plain", "coloured"),
                             ideogram_height = 0.06,
                             label_offset = 0.04,
                             label_room = 0.3,
                             label_size = 3,
                             max_overlaps = 10,
                             arrow_head = c("none", "open", "closed"),
                             segment_colour = "grey35",
                             force_pull = 0,
                             segment.curvature = 0,
                             segment.ncp = 4,
                             segment.angle = 25,
                             hide_neutral = FALSE,
                             chromosomes = NULL,
                             orientation = c("horizontal", "vertical"),
                             adjust_amps = NULL,
                             adjust_dels = NULL,
                             verbose = FALSE) {
  ideogram <- match.arg(ideogram)
  arrow_head <- match.arg(arrow_head)
  orientation <- match.arg(orientation)
  vertical <- orientation == "vertical"
  if (!is.null(adjust_amps) || !is.null(adjust_dels)) {
    message(
      "adjust_amps/adjust_dels are deprecated and ignored: labels now share ",
      "one row per direction. Use label_offset to move that row, and ",
      "label_room if long labels are clipped."
    )
  }
  # Both routes go through the shared reader, which takes a scores.gistic file
  # path, a data frame of that file, or the table bundled in GAMBLR.data
  # (GAMBLR.data::get_gistic_scores()), and normalises to GISTIC's own column
  # names and an unprefixed Chromosome.
  #
  # Several runs stack as rows of one figure: pass a named list of any of
  # those inputs, a named character vector of paths, or one data frame
  # carrying a `dataset` column (or `entity`, which is what
  # GAMBLR.data::get_gistic_scores() calls it when it returns more than one
  # run). Everything downstream is written against a `dataset` column that is
  # a constant in the single-run case, so one code path serves both.
  if (!missing(scores_path)) {
    src <- scores_path
  } else if (!missing(scores_df)) {
    src <- scores_df
  } else {
    stop("give one of scores_path or scores_df")
  }
  if (is.data.frame(src)) {
    by <- if ("dataset" %in% names(src)) {
      "dataset"
    } else if ("entity" %in% names(src) &&
               dplyr::n_distinct(src$entity) > 1) {
      "entity"
    } else {
      NULL
    }
    if (is.null(by)) {
      src <- list(src)
    } else {
      lev <- if (is.factor(src[[by]])) {
        levels(droplevels(src[[by]]))
      } else {
        unique(as.character(src[[by]]))
      }
      src <- split(src, factor(as.character(src[[by]]), levels = lev))[lev]
    }
  } else if (!is.list(src)) {
    src <- as.list(src)
  }
  if (!length(src)) {
    stop("no scores to plot")
  }
  stacked <- length(src) > 1
  if (stacked && (is.null(names(src)) || any(!nzchar(names(src))))) {
    stop("name every run when stacking, e.g. list(FL = ..., DLBCL = ...): ",
         "the names become the row labels and the row order")
  }
  ds_levels <- if (is.null(names(src))) "" else names(src)
  scores <- dplyr::bind_rows(lapply(seq_along(src), function(i) {
    d <- .gistic_scores_table(src[[i]])
    d$dataset <- ds_levels[i]
    d
  }))
  # G-score is drawn downward for deletions
  scores <- scores %>%
    dplyr::mutate(`G-score` = ifelse(Type == "Amp", `G-score`, -1 * `G-score`)) %>%
    dplyr::relocate(Type, .after = frequency) %>%
    mutate(
      Chromosome = as.character(Chromosome),
      dataset = factor(dataset, levels = ds_levels)
    )

  # annotate each region with direction of changes - used for coloring
  scores$fill <- ifelse(scores$Type == "Amp" &
      scores$`-log10(q-value)` > cutoff, "up",
    ifelse(scores$Type == "Del" &
             scores$`-log10(q-value)` > cutoff, "down", "neutral")
  )
  # drop all neutral to avoid genes being dropped when
  # a del and amp peak both overlap
  if (hide_neutral) {
    scores_labeling <- dplyr::filter(scores, fill != "neutral")
  } else {
    scores_labeling <- scores
  }

  # colors to plot
  cnv_palette <- c("up" = "#bd0000",
                   "down" = "#2e5096",
                   "neutral" = "#D2D2D389")

  if (missing(labels_bed)) {
    if (missing(genome_build)) {
      stop("genome_build is required when labels_bed is not used")
    }
    if(default_gene_set=="oncogenes"){
      if (genome_build == "grch37") {
        genes_to_label <- GAMBLR.utils::create_bed_data(GAMBLR.data::grch37_oncogene)
      } else {
        genes_to_label <- GAMBLR.utils::create_bed_data(GAMBLR.data::hg38_oncogene)
      }
    }else if(default_gene_set %in% c("DLBCL","FL","BL","MCL")){
      genes = dplyr::filter(GAMBLR.data::lymphoma_genes,
      !!sym(default_gene_set)==TRUE) %>% pull(Gene)

      if (genome_build == "grch37") {
        all_genes = GAMBLR.data::grch37_gene_coordinates
      } else {
        all_genes = GAMBLR.data::hg38_gene_coordinates
      }
      genes_to_label <- dplyr::filter(all_genes,hugo_symbol %in% genes) %>%
        mutate(length = end - start,mid = start + length/2) %>%
        mutate(start = mid,end=start+1) %>%
        dplyr::filter(!grepl("PATCH",chromosome)) %>%
        dplyr::select(-ensembl_gene_id,-gene_name) %>%
        group_by(hugo_symbol) %>%
        slice_head(n=1) %>%
        GAMBLR.utils::create_bed_data(genome_build=genome_build)
    }
  } else {
    if (!"bed_data" %in% class(labels_bed)) {
      stop("labels_bed must be a bed_data object. ?create_bed_data for more details")
    }
    genome_build <- get_genome_build(labels_bed)
    genes_to_label <- labels_bed %>%
      # drop the X chromosome since GISTIC runs without sex chromosmes
      dplyr::filter(!grepl("X", chrom)) %>%
      dplyr::mutate(across(c(start, end), as.integer)) %>%
      strip_genomic_classes()
    # an optional direction column pins a label to one side. Normalise the
    # spellings people actually use to the scores file's own Amp/Del, so the
    # comparison below is a plain string match.
    if ("direction" %in% names(genes_to_label)) {
      d <- tolower(trimws(as.character(genes_to_label$direction)))
      norm <- ifelse(d %in% c("gain", "amp", "amplification"), "Amp",
              ifelse(d %in% c("loss", "del", "deletion"), "Del",
              ifelse(is.na(d), NA_character_, NA_character_)))
      bad <- unique(d[!is.na(d) & is.na(norm)])
      if (length(bad)) {
        stop("labels_bed$direction must be one of gain/amp/amplification or ",
             "loss/del/deletion (or NA). Unrecognised: ",
             paste(bad, collapse = ", "))
      }
      genes_to_label$direction <- norm
    }
    # an optional dataset column pins a label to one row of a stacked figure,
    # which is the whole reason to stack in one plot rather than assemble two.
    # Without the column a label is drawn in every row where its region is
    # significant, which is what you want for a feature the cohorts share.
    if ("dataset" %in% names(genes_to_label)) {
      lab_ds <- as.character(genes_to_label$dataset)
      unknown <- setdiff(unique(lab_ds[!is.na(lab_ds)]), ds_levels)
      if (length(unknown)) {
        stop("labels_bed$dataset names rows that are not in this figure: ",
             paste(unknown, collapse = ", "), ". The rows are: ",
             paste(ds_levels, collapse = ", "))
      }
      # renamed before the overlap below, which would otherwise collide with
      # the scores table's own dataset column
      genes_to_label$label_dataset <- lab_ds
      genes_to_label$dataset <- NULL
    }
  }
  # if no file is provided, annotate with oncogenes in GAMBLR package
  if (genome_build == "grch37") {
    chromord <- c(1:22) %>% as.character()
    cytobands <- GAMBLR.data::cytobands_grch37
  } else {
    chromord <- paste0("chr", c(1:22))
    cytobands <- GAMBLR.data::cytobands_hg38
    if (!any(grepl("chr", scores$Chromosome))) {
      if (verbose) {
        print("adding chr prefix")
      }

      scores <- mutate(scores, Chromosome = paste0("chr", Chromosome))
      scores_labeling <- mutate(scores_labeling, Chromosome = paste0("chr", Chromosome))
    }
  }

  cytobands <- dplyr::filter(cytobands, !grepl("X", cb.chromosome)) %>%
    dplyr::filter(!grepl("Y", cb.chromosome))

  # --- optional per-chromosome restriction ---------------------------------
  # Subsetting the scores alone is not enough: the facet layout is computed
  # from every layer, so the cytoband rects would still open a panel for each
  # of the 22 autosomes and leave 21 of them holding an ideogram and nothing
  # else. chromord drives both the factor levels and the panel order, so the
  # restriction has to happen here, with the ideogram going the same way.
  single_chrom <- FALSE
  if (!is.null(chromosomes)) {
    want <- sub("^chr", "", as.character(chromosomes))
    want <- if (genome_build == "grch37") want else paste0("chr", want)
    not_there <- setdiff(want, chromord)
    if (length(not_there)) {
      stop("chromosomes not among this genome build's autosomes: ",
           paste(not_there, collapse = ", "),
           ". GISTIC runs without the sex chromosomes, so only 1-22 can be drawn.")
    }
    chromord <- want
    scores <- dplyr::filter(scores, Chromosome %in% chromord)
    scores_labeling <- dplyr::filter(scores_labeling, Chromosome %in% chromord)
    cytobands <- dplyr::filter(cytobands, cb.chromosome %in% chromord)
    if (!nrow(scores)) {
      stop("the scores file has no rows on ", paste(chromord, collapse = ", "))
    }
    single_chrom <- length(chromord) == 1
  }
  # overlap scores with genes to annotate
  scores <- cool_overlaps(
    scores_labeling,
    genes_to_label,
    columns1 = c("Chromosome", "Start", "End"),
    columns2 = c("chrom", "start", "end"),
    type = "any",
    nomatch = TRUE
  )
  if(verbose){
    print(scores)
    print(genes_to_label)
  }
  
  # a label carrying a direction belongs only on that side. This runs before
  # the de-duplication below, so a region significant in both directions keeps
  # its label on the curated side instead of on whichever row came first.
  if ("direction" %in% names(scores)) {
    scores <- dplyr::mutate(scores,
      name = ifelse(!is.na(name) & !is.na(direction) & direction != Type,
                    NA, name))
  }
  # a label carrying a dataset belongs only to that row
  if ("label_dataset" %in% names(scores)) {
    scores <- dplyr::mutate(scores,
      name = ifelse(!is.na(name) & !is.na(label_dataset) &
                      label_dataset != as.character(dataset), NA, name))
  }
  scores <- scores %>%
    # if gene to annotate is provided, but it is in region with no CNV, do not label it
    dplyr::mutate(name = ifelse(!is.na(name) & fill == "neutral", NA, name)) %>%
    # if gene is covering multiple adjacent regions, label only once. The
    # grouping carries dataset so a feature significant in both cohorts is
    # still labelled once per row rather than once in the whole figure.
    dplyr::group_by(dataset, name) %>%
    dplyr::mutate(newcol = ifelse(!is.na(name) & !duplicated(name), name, NA), name = newcol) %>%
    dplyr::select(-newcol) %>%
    dplyr::ungroup()
  scores <- mutate(scores,
    Chromosome = factor(Chromosome, levels = chromord),
    # labels anchor on the middle of the interval they came from, not its left
    # edge, so a leader points at the peak rather than at its start
    Mid = (Start + End) / 2
  )
  # get coordinates to label chromosome numbers

  cytobands <- mutate(cytobands, cb.chromosome = factor(cb.chromosome, levels = chromord))

  # --- geometry shared by the ideogram and the label rows -------------------
  # Everything vertical is expressed as a fraction of the G-score range, so the
  # figure keeps its proportions whatever the scores look like. The old code
  # used absolute offsets (an ideogram of +/-0.05 G-score, labels nudged by a
  # multiple of the most extreme peak), which made the ideogram a hairline on
  # runs with large G-scores and threw the deletion labels three times further
  # from the profile than the deepest peak.
  y_hi <- max(scores$`G-score`, 0, na.rm = TRUE)
  y_lo <- min(scores$`G-score`, 0, na.rm = TRUE)
  y_span <- y_hi - y_lo
  if (!is.finite(y_span) || y_span == 0) y_span <- 1
  ideo_half <- ideogram_height * y_span / 2
  amp_band <- y_hi + label_offset * y_span
  del_band <- y_lo - label_offset * y_span

  # --- ideogram -------------------------------------------------------------
  # The cytoband table already carries the Giemsa stain in `label`, so a real
  # banded ideogram with a pinched centromere needs no extra dependency: one
  # rect per band, two triangles for the acen rows, and a per-arm outline so
  # the chromosome's extent stays legible where the profile is drawn over it.
  stain_cols <- c(
    gneg = "#F7F7F7", gpos25 = "#D9D9D9", gpos50 = "#A6A6A6",
    gpos75 = "#6B6B6B", gpos100 = "#3D3D3D", gvar = "#E8E8E8",
    stalk = "#8FA2B5", acen = "#C0504D"
  )
  cyto <- cytobands %>%
    dplyr::rename(Chromosome = cb.chromosome) %>%
    dplyr::filter(!is.na(Chromosome)) %>%
    dplyr::mutate(arm = substr(cb.name, 1, 1))
  chrom_len <- cyto %>%
    dplyr::group_by(Chromosome) %>%
    dplyr::summarise(End = max(cb.end), Mid = End / 2, .groups = "drop")

  band_fill <- switch(ideogram,
    bands = unname(stain_cols[cyto$label]),
    plain = rep("#4D4D4D", nrow(cyto)),
    coloured = unname(GAMBLR.helpers::get_gambl_colours("chromosome",
      verbose = FALSE
    )[paste0("chr", sub("^chr", "", as.character(cyto$Chromosome)))])
  )
  band_fill[is.na(band_fill)] <- "#C8C8C8"
  cyto$band_fill <- band_fill
  bands <- dplyr::filter(cyto, label != "acen")
  acen <- dplyr::filter(cyto, label == "acen")

  # acen comes as two rows per chromosome, named p.. and q..; each becomes a
  # triangle with its base on the outside of the centromere and its apex on
  # the midline, which is what gives the ideogram its waist.
  tri <- do.call(rbind, lapply(seq_len(nrow(acen)), function(i) {
    r <- acen[i, ]
    on_p <- r$arm == "p"
    data.frame(
      Chromosome = r$Chromosome,
      grp = paste0(as.character(r$Chromosome), "_", r$cb.name),
      x = if (on_p) {
        c(r$cb.start, r$cb.start, r$cb.end)
      } else {
        c(r$cb.end, r$cb.end, r$cb.start)
      },
      y = c(-ideo_half, ideo_half, 0),
      band_fill = if (ideogram == "bands") unname(stain_cols["acen"]) else r$band_fill,
      stringsAsFactors = FALSE
    )
  }))

  cen <- acen %>%
    dplyr::group_by(Chromosome) %>%
    dplyr::summarise(
      cen_start = min(cb.start), cen_end = max(cb.end),
      .groups = "drop"
    ) %>%
    dplyr::left_join(chrom_len, by = "Chromosome")
  outline <- rbind(
    data.frame(Chromosome = cen$Chromosome, xmin = 0, xmax = cen$cen_start),
    data.frame(Chromosome = cen$Chromosome, xmin = cen$cen_end, xmax = cen$End)
  )

  # The same chromosome is drawn in every row, so the ideogram frames are
  # repeated once per run. ggplot would replicate a layer whose data lacks the
  # faceting variable, which is nearly enough -- but the band and centromere
  # colours are passed as bare vectors rather than through a scale (the one
  # fill scale is already spent on the profile), and a bare vector is not
  # replicated with the data. Repeating the rows here keeps colour and row in
  # step.
  if (stacked) {
    per_row <- function(d) {
      out <- dplyr::bind_rows(lapply(ds_levels, function(k) {
        d$dataset <- k
        d
      }))
      out$dataset <- factor(out$dataset, levels = ds_levels)
      out
    }
    bands <- per_row(bands)
    tri <- per_row(tri)
    outline <- per_row(outline)
  }

  # --- labels ---------------------------------------------------------------
  # Pinning every label in a direction to one y turns the leader into a short
  # drop from the row to the peak, and ylim stops ggrepel pulling a label back
  # between the row and the profile -- crowded labels stack outward instead.
  # angle = 90 means hjust runs along the rotated text, so hjust = 0 grows a
  # label up and away from the amplification row and hjust = 1 grows it down
  # and away from the deletion row.
  amps <- subset(scores, !is.na(name) & Type == "Amp")
  dels <- subset(scores, !is.na(name) & Type == "Del")
  # Rotated labels need vertical room, but the two sides rarely need the same
  # amount, and padding both to the longest label squashes the profile. Size
  # each side from its own longest label instead.
  n_amp <- if (nrow(amps)) max(nchar(amps$name), na.rm = TRUE) else 0
  n_del <- if (nrow(dels)) max(nchar(dels$name), na.rm = TRUE) else 0
  room_amp <- label_offset + label_room * n_amp / 20
  room_del <- label_offset + label_room * n_del / 20
  seg_arrow <- if (arrow_head == "none") {
    NULL
  } else {
    arrow(length = unit(0.04, "inches"), type = arrow_head)
  }
  # --- orientation ----------------------------------------------------------
  # The vertical layout is a transpose, not a coord_flip(). coord_flip() turns
  # the marks inside a panel but leaves the facet layout alone, and the facet
  # layout is what makes a panel's extent track its chromosome's length:
  # space = "free_x" sizes panel WIDTHS from the x scale whatever the coord
  # does, so a flipped figure would run the chromosomes down the page and keep
  # sizing them across it. Every layer is therefore written once, in the
  # horizontal sense, and A() swaps the aesthetic names when the figure is
  # transposed. The scores need no change: G-score is already negative for
  # deletions, so losses go left and gains right on their own.
  A <- if (vertical) {
    swap <- c(x = "y", y = "x", xmin = "ymin", xmax = "ymax",
              ymin = "xmin", ymax = "xmax", xend = "yend", yend = "xend")
    function(...) {
      m <- aes(...)
      nm <- names(m)
      names(m) <- ifelse(nm %in% names(swap), swap[nm], nm)
      m
    }
  } else {
    function(...) aes(...)
  }

  repel_args <- list(
    size = label_size,
    max.overlaps = max_overlaps,
    # horizontal: labels are rotated and stack away from the profile. vertical:
    # they read straight across, which is the point of the layout.
    angle = if (vertical) 0 else 90,
    segment.size = 0.3,
    segment.color = segment_colour,
    min.segment.length = 0,
    force_pull = force_pull,
    arrow = seg_arrow,
    segment.curvature = segment.curvature,
    segment.ncp = segment.ncp,
    segment.angle = segment.angle
  )

  # main plotting
  p <- ggplot(scores, A(x = Mid, y = `G-score`, color = fill, label = name)) +
    # One rect per scores row, spanning Start to End. geom_bar() only ever saw
    # Start and took its width from resolution(Start) -- 187 bp on chr1 -- so
    # the profile was drawn as needles covering ~0.01% of an axis whose
    # intervals actually tile ~80% of it.
    # The rects give the filled profile, but GISTIC's tallest peaks sit in
    # intervals of a few kb -- 405 of the FL run's 4,479 rows have zero width --
    # and a few kb is far under one pixel at genome scale, so those rects
    # vanish. A linerange at each interval's midpoint is always drawn at least
    # one pixel wide, so no peak is lost to the device resolution.
    geom_rect(
      data = dplyr::filter(scores, fill == "neutral"), inherit.aes = FALSE,
      A(xmin = Start, xmax = End, ymin = 0, ymax = `G-score`, fill = fill),
      colour = NA
    ) +
    geom_linerange(
      data = dplyr::filter(scores, fill == "neutral"),
      A(x = Mid, ymin = 0, ymax = `G-score`), linewidth = 0.2
    ) +
    geom_rect(
      data = dplyr::filter(scores, fill != "neutral"), inherit.aes = FALSE,
      A(xmin = Start, xmax = End, ymin = 0, ymax = `G-score`, fill = fill),
      colour = NA
    ) +
    geom_linerange(
      data = dplyr::filter(scores, fill != "neutral"),
      A(x = Mid, ymin = 0, ymax = `G-score`), linewidth = 0.2
    ) +
    # The ideogram is drawn after the profile: a run whose neutral regions fill
    # the panel (the bundled example) buried it completely when it went first.
    # On top it stays legible and masks only |G-score| < ideogram_height / 2.
    geom_rect(
      data = bands, inherit.aes = FALSE,
      A(xmin = cb.start, xmax = cb.end, ymin = -ideo_half, ymax = ideo_half),
      fill = bands$band_fill, colour = NA
    ) +
    geom_polygon(
      data = tri, inherit.aes = FALSE,
      A(x = x, y = y, group = grp), fill = tri$band_fill, colour = NA
    ) +
    geom_rect(
      data = outline, inherit.aes = FALSE,
      A(xmin = xmin, xmax = xmax, ymin = -ideo_half, ymax = ideo_half),
      fill = NA, colour = "grey20", linewidth = 0.25
    ) +
    (if (vertical) xlab("G-score") else ylab("G-score")) +
    do.call(ggrepel::geom_text_repel, c(
      list(data = amps, hjust = 0),
      if (vertical) {
        list(nudge_x = amp_band - amps$`G-score`, xlim = c(amp_band, NA))
      } else {
        list(nudge_y = amp_band - amps$`G-score`, ylim = c(amp_band, NA))
      },
      repel_args
    )) +
    do.call(ggrepel::geom_text_repel, c(
      list(data = dels, hjust = 1),
      if (vertical) {
        list(nudge_x = del_band - dels$`G-score`, xlim = c(NA, del_band))
      } else {
        list(nudge_y = del_band - dels$`G-score`, ylim = c(NA, del_band))
      },
      repel_args
    )) +
    # the G-score axis carries the label rows, so the expansion goes on
    # whichever axis it has ended up on
    (if (vertical) {
      scale_x_continuous(expand = expansion(mult = c(room_del, room_amp)))
    } else {
      scale_y_continuous(expand = expansion(mult = c(room_del, room_amp)))
    }) +
    scale_fill_manual(values = cnv_palette) +
    # space = "free" on the position axis is what makes a panel's extent track
    # its chromosome's length. Without it every panel is drawn the same size,
    # so chr22 (51 Mb) is stretched to match chr1 (249 Mb) and the ideogram
    # misstates every chromosome. The G-score axis stays shared, which is what
    # lets one peak be read against another.
    #
    # Horizontal: chromosomes across, a second run becomes a second ROW.
    # Vertical: chromosomes DOWN with chr1 at the top (facet_grid draws the
    # first factor level in the first row), and a second run becomes a second
    # COLUMN, which is the only place left for it.
    facet_grid(
      if (vertical) {
        if (stacked) Chromosome ~ dataset else Chromosome ~ .
      } else {
        if (stacked) dataset ~ Chromosome else . ~ Chromosome
      },
      scales = if (vertical) "free_y" else "free_x",
      space = if (vertical) "free_y" else "free_x",
      switch = if (vertical) "y" else NULL
    ) +
    scale_color_manual(values = cnv_palette) +
    theme_bw() +
    theme(
      axis.title.x = element_blank(), axis.text.x = element_blank(), axis.text.y = element_text(size = 16, colour = "black"),
      axis.ticks.x = element_blank(), axis.ticks.y = element_line(colour = "black"), legend.position = "none",
      panel.spacing.x = unit(0.1, "lines"), panel.border = element_blank(), text = element_text(size = 16, colour = "black"),
      # The chromosome number used to sit inside the ideogram in white. A
      # banded ideogram is mostly pale, so it moves to the facet strip, where
      # it is readable whatever the bands underneath it look like.
      strip.background = element_blank(),
      strip.text.x = element_text(size = 11, colour = "black", margin = margin(b = 2)),
      panel.grid = element_blank()
    )

  # The transpose. Position now runs down the page, so it is reversed: the
  # p arm belongs at the top of its panel, not the bottom. Coordinates stay
  # unlabelled at genome scale for the same reason they do horizontally --
  # 22 panels of them is noise -- and the chromosome name moves to a strip on
  # the left, where GISTIC's own figures put it.
  if (vertical) {
    p <- p +
      scale_y_reverse(
        # scale_y_reverse() can hand the formatter a break outside the
        # data range, which comes through as NA and would print "NA Mb"
        labels = if (single_chrom) {
          function(x) ifelse(is.na(x), NA_character_, paste0(round(x / 1e6), " Mb"))
        } else {
          waiver()
        },
        expand = expansion(mult = 0.01)
      ) +
      theme(
        axis.title.x = element_text(size = 16, colour = "black"),
        axis.title.y = element_blank(),
        axis.text.x = element_text(size = 12, colour = "black"),
        axis.ticks.x = element_line(colour = "black"),
        axis.text.y = if (single_chrom) {
          element_text(size = 11, colour = "black")
        } else {
          element_blank()
        },
        axis.ticks.y = if (single_chrom) {
          element_line(colour = "black")
        } else {
          element_blank()
        },
        panel.spacing.y = unit(0.1, "lines"),
        # with runs side by side a label sits at the very edge of its
        # column, so the columns need real separation or it reads as the
        # neighbour's
        panel.spacing.x = unit(if (stacked) 1.6 else 0.1, "lines"),
        strip.text.x = element_text(size = 13, colour = "black", margin = margin(b = 3)),
        strip.text.y.left = element_text(size = 11, colour = "black", angle = 0,
                                         margin = margin(r = 3))
      )
  }

  # The row label names the run. Give the rows a little air as well: the top
  # row's deletion labels and the bottom row's amplification labels grow
  # toward each other. Vertical figures put the runs side by side instead, so
  # this does not apply to them.
  if (stacked && !vertical) {
    p <- p + theme(
      strip.text.y = element_text(size = 13, colour = "black", angle = -90),
      panel.spacing.y = unit(0.8, "lines")
    )
  }

  # With one chromosome in the figure the x axis finally means something you
  # can look up, so label it. At genome scale it is suppressed because 22
  # panels of coordinates is noise.
  if (single_chrom && !vertical) {
    p <- p +
      scale_x_continuous(
        labels = function(x) ifelse(is.na(x), NA_character_, paste0(round(x / 1e6), " Mb")),
        expand = expansion(mult = 0.01)
      ) +
      theme(
        axis.text.x = element_text(size = 11, colour = "black"),
        axis.ticks.x = element_line(colour = "black")
      )
  }
  p
}
