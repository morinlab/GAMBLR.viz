#' Pretty stacked oncoplot
#'
#' @param these_samples_metadata A metadata data frame with sample_id as
#' a column. The order of sample IDs in the rows of this data frame will
#' dictate the order of samples in the oncoplot.
#' @param maf_data A data frame with maf data that will be used to populate
#' the oncoplot. Required parameter.
#' @param metadataColumns A character vector of column names that specifies
#' which columns from these_samples_metadata will be displayed below the
#' oncoplot.
#' @param sortByMetadataColumns Optional vector specifying which metadata columns to
#'   sort samples by.
#' @param seg_data CNV segment data (only used if `cn_state_matrix` is missing).
#' @param sortByPGA If TRUE, sort by PGA.
#' @param cn_state_matrix Optional CN state matrix for CN plots/sorting.
#' @param ashm_matrix Optional ASHM matrix for `secondPlotType="prettyMutationDensity"`.
#' @param regions_bed Optional BED regions for mutation density plot.
#' @param genes Genes to include in the oncoplot.
#' @param second_oncoplot_genes Optional genes for a second oncoplot when
#'   `secondPlotType="prettyOncoplot"`.
#' @param sortByGenes Genes used to order samples by mutation/CN status.
#' @param genes_CN_thresh Named numeric vector of CN thresholds for genes.
#' @param gene_cn_states Optional data frame or matrix of ad hoc, pre-computed
#'   per-gene CN status: rows named by sample_id, columns named by Hugo gene
#'   symbol, values encoded as -2 (homozygous deletion), -1 (deletion), 0 (no
#'   change), 1 (gain) or 2 (amplification). When supplied, this is used
#'   directly for CN-based sorting and for the CN marks on the oncoplot,
#'   bypassing `genes_CN_thresh`/`get_cnv_and_ssm_status()` and the specific
#'   bin-labeled `cn_state_matrix` format they require. `cn_state_matrix` is
#'   still needed if you also want the accompanying genome-wide CN heatmap
#'   panel; `gene_cn_states` only replaces the per-gene status used for
#'   sorting/annotation.
#' @param secondPlotType Defaults to pretty_CN_heatmap, which is currently
#' the only option tested with this function.
#' @param oncoplot_location "top" or "bottom" placement of the oncoplot.
#' @param cluster_samples If TRUE, cluster samples by mutation status.
#' @param secondPlotArgs List of arguments passed to the secondary plot function.
#' @param oncoplotArgs List of arguments passed to the oncoplot.
#' @param returnEverything If TRUE, return plots and intermediate matrices.
#' @param plot_width Optional plot width (cm) for ComplexHeatmap.
#' @param oncoplotHeight Height of the oncoplot (cm).
#' @param secondPlotHeight Height of the second plot (cm).
#' @param verbose Set to TRUE for ultra chatty mode.
#' @param row_names_side Side for row names in ComplexHeatmap.
#' @param pctFontSize Font size for percent labels.
#' @param heatmap_legend_side Side for heatmap legend.
#'
#' @return A `Heatmap` object when `returnEverything=FALSE`, otherwise a list
#'   containing plots and intermediate matrices.
#' 
#' @import GAMBLR.helpers GAMBLR.utils
#' @export
#'
#' @examples
#' cat("Running example for function: prettyStackedOncoplot\n")
#' suppressMessages(
#'   suppressWarnings({
#' 
#' suppressPackageStartupMessages(library(GAMBLR.open))
#' 
#' # Prepare some metadata
#'  dlbcl_genome_meta = get_gambl_metadata() %>% 
#'   dplyr::filter(pathology=="DLBCL",
#'                 seq_type=="genome") %>%
#'   check_and_clean_metadata(.,duplicate_action="keep_first")
#' 
#' # Get CN segments for these samples
#' dlbcl_seg = get_cn_segments(dlbcl_genome_meta)
#' 
#' # Prepare CN matrix
#' cn_mat = segmented_data_to_cn_matrix(dlbcl_seg,
#'                                      these = dlbcl_genome_meta,
#'                                      adjust_for_ploidy = TRUE)
#' 
#' dlbcl_maf = get_coding_ssm(these_samples_metadata = dlbcl_genome_meta)
#' 
#' }))
#'
#' genes=c("KMT2D","BCL2","CREBBP","EZH2","MYD88","CD79B","TP53",
#'         "PIM1","CARD11","SGK1","SOCS1",'TET2',"SPEN",
#'         "ETV6","CD83","B2M","S1PR2","GNA13","BTG1",
#'         "BTG2","DDX3X","KLHL6","HIST1H1E","TBL1XR1","SMARCA4")
#' 
#' # we will only sort on the mutation status of these
#' # genes and in this order
#' sortGenes = c("TP53","KMT2D","BCL2","EZH2","MYD88","CD79B")
#' 
#' 
#'  CN_thresh = c("REL"=4,
#'               "CDKN2A"=1,
#'               "MIR17HG"=4,
#'               "TP53"=1,
#'               "TNFRSF14"=1,
#'               "TNFAIP3"=1)
#' 
#' # oncoplot on top with column order dicted by the mutation status
#' # of sortGenes (in the order of the genes appearance in that vector)
#' 
#' suppressMessages(
#'   suppressWarnings({
#' prettyStackedOncoplot(these_samples_metadata = dlbcl_genome_meta,  
#'                         maf_data = dlbcl_maf,
#'                         metadataColumns = c("pathology","lymphgen"),
#'                         sortByMetadataColumns = c("pathology","lymphgen"),
#'                         cn_state_matrix = cn_mat,
#'                         genes_CN_thresh = CN_thresh,
#'                         genes = genes,
#'                         sortByGenes = sortGenes)
#' 
#' }))
#' # oncoplot on top. Clustering of mutations is used to order the columns.
#' suppressMessages(
#'   suppressWarnings({
#' prettyStackedOncoplot(these_samples_metadata = dlbcl_genome_meta,  
#'                       maf_data = dlbcl_maf,
#'                       metadataColumns = c("pathology","lymphgen"),
#'                       cluster_samples = TRUE,
#'                       cn_state_matrix = cn_mat,
#'                       genes_CN_thresh = CN_thresh,
#'                       genes = genes)
#' 
#' }))
#' # make a list of arguments for the second (here, the upper) plot
#' # cn_mat was built with adjust_for_ploidy = TRUE, so no scale_by_sample
#' CN_args = list("keep_these_chromosomes"=c("2"))
#' suppressMessages(
#'   suppressWarnings({
#' 
#' prettyStackedOncoplot(these_samples_metadata = dlbcl_genome_meta,
#'                      maf_data = dlbcl_maf,
#'                      sortByGenes = "REL",
#'                      metadataColumns = c("pathology","lymphgen"),
#'                      oncoplot_location = "bottom",
#'                      secondPlotArgs = CN_args,
#'                      cn_state_matrix = cn_mat,
#'                      genes_CN_thresh = CN_thresh,
#'                      genes = genes,
#'                      oncoplotHeight = 8,
#'                      secondPlotHeight=3)
#' 
#' }))
#' # make a list of arguments for the second (here, the upper) plot
#' CN_args = list(
#'               "hide_these_chromosomes" = "X")
#' 
#' # Specifying sortByGenes automatically ensures those genes
#' # are sorted by their CN status then mutation status when
#' # oncoplot_location is "bottom".
#' # The order in the upper plot restricts the order of the lower plot.
#' 
#' suppressMessages(
#'   suppressWarnings({
#' prettyStackedOncoplot(these_samples_metadata = dlbcl_genome_meta,
#'                      maf_data = dlbcl_maf,
#'                      sortByGenes = "TP53",
#'                      metadataColumns = c("pathology","lymphgen"),
#'                      oncoplot_location = "bottom",
#'                      secondPlotArgs = CN_args,
#'                      cn_state_matrix = cn_mat,
#'                      genes_CN_thresh = CN_thresh,
#'                      genes = genes,
#'                      secondPlotHeight=9)
#' }))
#' 
#' # Provide ad hoc, pre-computed per-gene CN states directly instead of
#' # deriving them from cn_state_matrix + genes_CN_thresh via
#' # get_cnv_and_ssm_status(). Encoding: -2 = homozygous deletion,
#' # -1 = deletion, 0 = no change, 1 = gain, 2 = amplification.
#' # cn_state_matrix is still supplied here because it drives the
#' # accompanying genome-wide CN heatmap panel; gene_cn_states only
#' # replaces genes_CN_thresh for per-gene sorting/annotation.
#' suppressMessages(
#'   suppressWarnings({
#' set.seed(123)
#' cn_genes = c("TP53","CDKN2A","MYC")
#' gene_cn_states = matrix(
#'   sample(c(-2,-1,0,1,2), size = nrow(dlbcl_genome_meta) * length(cn_genes),
#'          replace = TRUE, prob = c(0.05,0.15,0.6,0.15,0.05)),
#'   nrow = nrow(dlbcl_genome_meta),
#'   dimnames = list(dlbcl_genome_meta$sample_id, cn_genes)
#' )
#'
#' prettyStackedOncoplot(these_samples_metadata = dlbcl_genome_meta,
#'                      maf_data = dlbcl_maf,
#'                      metadataColumns = c("pathology","lymphgen"),
#'                      sortByGenes = c("TP53","CDKN2A"),
#'                      cn_state_matrix = cn_mat,
#'                      gene_cn_states = gene_cn_states,
#'                      genes = genes)
#' }))
#'
#' some_regions = create_bed_data(GAMBLR.data::grch37_ashm_regions,
#'                               fix_names = "concat",
#'                               concat_cols = c("gene","region"),sep="-")
#'
#' suppressMessages(
#'   suppressWarnings({
#' 
#'simple_ashm_mat <-
#'  get_ashm_count_matrix(some_regions,
#'                        these_samples_metadata = dlbcl_genome_meta)
#'
#'
#'
#'prettyStackedOncoplot(these_samples_metadata = dlbcl_genome_meta,
#'                      maf_data = dlbcl_maf,
#'                      regions_bed= some_regions,
#'                      metadataColumns = c("pathology","lymphgen"),
#'                      oncoplot_location = "bottom",
#'                      ashm_matrix = simple_ashm_mat,
#'                     secondPlotType = "prettyMutationDensity",
#'                      secondPlotArgs = list("merge_genes"=TRUE,
#'                                            region_fontsize=3),
#'                      genes = genes,
#'                     cluster_samples = TRUE,
#'                     secondPlotHeight = 9)
#'
#' }))
#'
prettyStackedOncoplot <- function(these_samples_metadata,
                                  maf_data,
                                  metadataColumns = c("pathology","lymphgen"),
                                  sortByMetadataColumns,
                                  seg_data,
                                  sortByPGA = FALSE,
                                  cn_state_matrix = NULL,
                                  ashm_matrix,
                                  regions_bed,
                                  genes,
                                  second_oncoplot_genes,
                                  sortByGenes,
                                  genes_CN_thresh,
                                  gene_cn_states,
                                  secondPlotType = "pretty_CN_heatmap", #also allowed: prettyMutationDensity, prettyOncoplot
                                  oncoplot_location = "top",
                                  cluster_samples = FALSE,
                                  secondPlotArgs,
                                  oncoplotArgs,
                                  returnEverything = FALSE,
                                  plot_width = NULL,
                                  oncoplotHeight = 6,
                                  secondPlotHeight = 6,
                                  verbose = FALSE,
                                  row_names_side = "right",
                                  pctFontSize = 0,
                                  heatmap_legend_side = "bottom") {
  #### Required for both top and bottom scenarios ####
  plot_flavour = NULL
    if (missing(maf_data)) {
    stop("maf_data must be provided")
  } else {
    maf_samples <- unique(maf_data$Tumor_Sample_Barcode)
  }
  # one set of annotation colours for both panels: map_metadata_to_colours() picks random colours for columns without a
  # GAMBL palette, so mapping them separately per panel gives the same track different colours
  shared_colours <- map_metadata_to_colours(metadataColumns, these_samples_metadata, verbose = FALSE)[metadataColumns]
  used_gene_cn_states = !missing(gene_cn_states)
  if(used_gene_cn_states){
    if(is.null(rownames(gene_cn_states))){
      stop("gene_cn_states must have sample_id as rownames")
    }
    gene_cn_states = as.data.frame(gene_cn_states)
    if(!all(sapply(gene_cn_states, is.numeric))){
      stop("gene_cn_states must be entirely numeric (e.g. -2, -1, 0, 1, 2)")
    }
    if(!missing(genes_CN_thresh)){
      message("Both gene_cn_states and genes_CN_thresh were provided. ",
              "gene_cn_states takes precedence and genes_CN_thresh will be ignored.")
    }
  }
  if(grepl("CN",secondPlotType)){
    plot_flavour = "CN"
    # get sample_id that actually have CN data
    if (!missing(cn_state_matrix)) {
      other_samples <- rownames(cn_state_matrix)
    } else {
      print("seg_data will be used. To avoid this, provide cn_state_matrix next time")
      stop()
    }
  }else if(secondPlotType=="prettyMutationDensity"){
    plot_flavour = "mutation"
    if (!missing(ashm_matrix)) {
      other_samples <- rownames(ashm_matrix)
    } else {
      print("ashm_matrix will be generated for you To avoid this, provide ashm_matrix next time")
      stop()
    }
  }else if(secondPlotType=="prettyOncoplot"){
    plot_flavour = "oncoplot"
    other_samples = maf_samples
  }


  other_samples <- dplyr::filter(
      these_samples_metadata,
      sample_id %in% other_samples) %>% 
      pull(sample_id)
    if(verbose){
        print(paste(length(other_samples), "samples with", plot_flavour, "data"))
    }
  
  maf_samples <- dplyr::filter(these_samples_metadata,
                               sample_id %in% maf_samples) %>% pull(sample_id)
  if(verbose){
    print(paste(length(maf_samples), "samples with SSM data"))
  }


  # intersect
  core_samples <- maf_samples[maf_samples %in% other_samples]
  if(verbose){
     print(paste("proceeding with", length(core_samples), "core samples"))
  }
  if(!missing(cn_state_matrix)){
    if(missing(genes_CN_thresh) && !used_gene_cn_states){
      stop("you must provide genes_CN_thresh or gene_cn_states along with cn_state_matrix")
    }
  }
  these_samples_metadata <- dplyr::filter(these_samples_metadata, 
                                          sample_id %in% core_samples)

  ### Oncoplot on TOP scenario ###
  if (oncoplot_location == "top") {
    if(!missing(sortByGenes) || !missing(genes_CN_thresh) || used_gene_cn_states){
      if(used_gene_cn_states){
        if(verbose){
          print("using user-provided gene_cn_states for CN status")
        }
        cn_state_mat = gene_cn_states[rownames(gene_cn_states) %in%
                                         these_samples_metadata$sample_id, ,
                                       drop = FALSE]
        if(!missing(sortByGenes)){
          #assume no CN change if not specified
          missing_g = sortByGenes[!sortByGenes %in% colnames(cn_state_mat)]
          if(length(missing_g)){
            cn_state_mat[missing_g] = 0
          }
        }
        old_names = colnames(cn_state_mat)
        cn_name = sapply(old_names,function(x){paste0(x,"_cn")})
        if(!missing(sortByGenes)){
          sort_cn_name = sapply(sortByGenes,function(x){paste0(x,"_cn")})
        }
        colnames(cn_state_mat) = cn_name
        cn_state_mat = rownames_to_column(cn_state_mat,"sample_id")
        if(verbose){
          print(head(cn_state_mat))
        }
      } else if(!missing(genes_CN_thresh)){
        if(verbose){
          print("getting CN status for sorting")
        }

        if(!missing(sortByGenes)){
          #assume diploid if not specified
          missing_g = sortByGenes[!sortByGenes %in% names(genes_CN_thresh)]
          if(length(missing_g)){
            genes_CN_thresh[missing_g] = 2
          }
        }
        cn_thresh = data.frame(gene_id = names(genes_CN_thresh),
                               cn_thresh = genes_CN_thresh)
        cn_state_mat = get_cnv_and_ssm_status(genes_and_cn_threshs = cn_thresh,
                              #seg_data=dlbcl_seg,
                              cn_matrix = cn_state_matrix,
                              these_samples_metadata = these_samples_metadata,
                              maf_df = maf_data,
                              only_cnv="all")

        old_names= colnames(cn_state_mat)
        cn_name = sapply(old_names,function(x){paste0(x,"_cn")})
        if(!missing(sortByGenes)){
          sort_cn_name = sapply(sortByGenes,function(x){paste0(x,"_cn")})
        }

        colnames(cn_state_mat) = c(cn_name)
        cn_state_mat = rownames_to_column(cn_state_mat,"sample_id")
        if(verbose){
          print(head(cn_state_mat))
        }
      } else{
        if(!missing(sortByGenes)){
          if(verbose){
            print("making fake CN status for completeness")
          }
          if(plot_flavour=="CN"){
              cn_state_mat = data.frame(sample_id = these_samples_metadata$sample_id,
                             matrix(0,nrow=length(these_samples_metadata$sample_id),
                                    ncol=length(sortByGenes)))
            cn_name = sapply(sortByGenes,function(x){paste0(x,"_cn")})
            colnames(cn_state_mat) = c("sample_id",cn_name)
            sort_cn_name = sapply(sortByGenes,function(x){paste0(x,"_cn")})
          }
        }
      }
    }
    if(plot_flavour=="CN"){
      these_samples_metadata = left_join(these_samples_metadata,
                                            cn_state_mat) 
    }
    if(!missing(sortByGenes)){
      if(verbose){
        print("getting mutation status for sorting")
      }
          
      ssm_state_mat = get_coding_ssm_status(gene_symbols = sortByGenes,
                                              maf_data = maf_data,
                                              these = these_samples_metadata,
                                              include_hotspots = FALSE)

      these_samples_metadata = these_samples_metadata %>%
                                  left_join(.,ssm_state_mat)
      if(plot_flavour == "CN" && used_gene_cn_states){
              # rank by magnitude of alteration (either direction) so the
              # strongest events (amp/homdel) sort ahead of weaker ones (gain/del)
              these_samples_metadata = these_samples_metadata %>%
                  arrange(across(any_of(sortByGenes),desc),
                          across(any_of(sort_cn_name), ~desc(abs(.x))))
      } else if(plot_flavour == "CN"){
              these_samples_metadata = these_samples_metadata %>%
                  arrange(across(any_of(sortByGenes),desc),across(any_of(sort_cn_name),desc))
      } else{
              these_samples_metadata = these_samples_metadata %>%
                  arrange(across(any_of(sortByGenes),desc))
      }
    }
    if(plot_flavour=="CN"){
        cnv_df = select(these_samples_metadata,sample_id,all_of(cn_name))
        cnv_df = column_to_rownames(cnv_df,"sample_id")

        colnames(cnv_df) = gsub("_cn","",colnames(cnv_df))
        if(used_gene_cn_states){
          # prettyOncoplot's gene_cnv_df only marks an exact value of 1 as
          # "altered"; collapse the signed encoding to presence/absence for
          # the mark (the signed values were already used above to prioritize
          # the strongest events when sorting)
          cnv_df[] = as.integer(abs(as.matrix(cnv_df)) > 0)
        }
    }
    if(verbose){
      print("making oncoplot")  
    }

    oncoplot_args <- list(
      hideSideBarplot = TRUE,
      maf_df = maf_data,
      these_samples_metadata = these_samples_metadata,
      keepSampleOrder = FALSE,
      cluster_cols = cluster_samples,
      #plot_width = plot_width,
      simplify_annotation = TRUE,
      return_inputs = TRUE,
      custom_colours = shared_colours,
      row_names_side = row_names_side,
      pctFontSize = pctFontSize
    )
    if(pctFontSize==0){
      oncoplot_args[["show_pct"]] = FALSE
    }

    if (!missing(genes)) {
      oncoplot_args[["genes"]] <- genes
    }
    oncoplot_args[["plot_height"]] = oncoplotHeight
    if(!is.null(plot_width)){
      oncoplot_args[["plot_width"]] = plot_width
    }
    if (plot_flavour=="CN") {
      oncoplot_args[['gene_cnv_df']] = cnv_df
    }
    if(!missing(sortByGenes)){
      if(verbose){
        print("sortByGenes provided, setting cluster_samples to FALSE")
      }

      oncoplot_args[["cluster_cols"]] <- FALSE
      oncoplot_args[["keepSampleOrder"]] <- TRUE  #test
    } else if (!missing(sortByMetadataColumns)) {
      if(verbose){
        print("sortByMetadataColumns provided, setting cluster_samples to FALSE, sortByColumns")
      }
        
        oncoplot_args[["cluster_cols"]] <- FALSE
        oncoplot_args[["sortByColumns"]] <- sortByMetadataColumns
        oncoplot_args[["metadataColumns"]] <- metadataColumns
    } else {
      oncoplot_args[["cluster_cols"]] <- cluster_samples
    }
    if (!missing(oncoplotArgs)) {
      oncoplot_args <- lapply(
        split(
          c(oncoplot_args, oncoplotArgs),
          names(c(oncoplot_args, oncoplotArgs))
        ),
        function(x) {
          # an argument given once (e.g. a named list of colours) is kept as it is; only duplicates are merged
          if (length(x) == 1) return(x[[1]])
          if (any(sapply(x, is.data.frame))) {
            # If any element is a data frame, keep only the first data frame.
            df_indices <- which(sapply(x, is.data.frame))
            return(x[[df_indices[1]]])
          } else {
            # Otherwise, merge the atomic vectors.
            return(unlist(x, use.names = FALSE))
          }
        }
      ) 
    }
    if(verbose){
      print("ARGS:")
      print(names(oncoplot_args))
    }
    oncoplot_out <- do.call("prettyOncoplot", oncoplot_args)
    onco_heatmap <- oncoplot_out$Heatmap

    samples_order <- onco_heatmap@column_names_param$labels
    if(verbose){
      print(head(samples_order))
      print("reordering samples based on prettyOncoplot Heatmap")
    }
 
 
    these_samples_metadata = dplyr::filter(these_samples_metadata,sample_id %in% samples_order)
    
    metadata_df <- column_to_rownames(these_samples_metadata, "sample_id")
    

    metadata_df <- metadata_df[order(match(rownames(metadata_df), 
                               samples_order)), , drop = FALSE]
   
    if(verbose){
      print(dim(metadata_df))
      print(length(samples_order))
    }

    # order of oncoplot will dictate sample order
    these_samples_metadata <- rownames_to_column(metadata_df, "sample_id")
    if(verbose){
      print("making other plot")
      print("NOT clustering columns")
    }
    if(plot_flavour == "CN"){
      second_plot_args <- list(
        cn_state_matrix = cn_state_matrix[samples_order, ],
        these_samples_metadata = these_samples_metadata,
        hide_annotations = "chromosome",
        metadataColumns = metadataColumns,
        rotate = TRUE,
        sortByPGA = F,
        cluster_columns = FALSE,
        cluster_rows = FALSE,
        return_data = T,
        width = plot_width,
        height = secondPlotHeight
      )
    } else if (plot_flavour == "mutation") {
      second_plot_args <- list(
        mut_freq_matrix = ashm_matrix[core_samples, ],
        regions_bed = regions_bed,
        these_samples_metadata = these_samples_metadata,
        metadataColumns = metadataColumns,
        orientation = "sample_cols",
        width = plot_width,
        height = secondPlotHeight,
        backgroundColour = "white",
        returnEverything = TRUE,
        # the oncoplot's annotation colours (prettyOncoplot maps them from the same metadata), so both panels' tracks
        # match the one legend
        customColours = shared_colours
      )
    }else if (plot_flavour == "oncoplot"){
      second_plot_args <- list(
        
        metadataColumns = metadataColumns,
        plot_width = plot_width,
        genes = second_oncoplot_genes,
        keepSampleOrder = TRUE,
        removeNonMutated = FALSE,
        plot_height = secondPlotHeight,
        simplify_annotation = TRUE,
        return_inputs = TRUE
      )

      second_plot_args[["maf_df"]] = maf_data
      second_plot_args[["these_samples_metadata"]] = these_samples_metadata

    }
    if (!missing(secondPlotArgs)) {
      second_plot_args <- lapply(
        split(
          c(second_plot_args, secondPlotArgs),
          names(c(second_plot_args, secondPlotArgs))
        ),
        function(x) {
          # an argument given once (e.g. a named list of colours) is kept as it is; only duplicates are merged
          if (length(x) == 1) return(x[[1]])
          if (any(sapply(x, is.data.frame))) {
            # If any element is a data frame, keep only the first data frame.
            df_indices <- which(sapply(x, is.data.frame))
            return(x[[df_indices[1]]])
          } else {
            # Otherwise, merge the atomic vectors.
            return(unlist(x, use.names = FALSE))
          }
        }
      )
      if(verbose){
        print(names(second_plot_args))
      }
    }
    # disable sortByGenes for the second plot because it will break the linkage if we try to re-sort again
    if(plot_flavour=="CN"){
      second_plot_args[['sortByGenes']] = NULL
    }
 
    pcn <- do.call(secondPlotType, second_plot_args)
    if(plot_flavour=="oncoplot"){
      second_heatmap = pcn$Heatmap
    }else{
      second_heatmap <- pcn$heatmap_object
    }
    
    ht_list <- onco_heatmap %v% second_heatmap
    if(!returnEverything){
      if(!is.null(plot_width)){
        pw = unit(plot_width, "cm")
      }else{
        pw = NULL
      }
      draw(ht_list,
          heatmap_legend_side = heatmap_legend_side,
          merge_legend = TRUE,
          width=pw)
    }else{
      return(list(heatmap_list = ht_list, 
                oncoplot = onco_heatmap,
                second_plot = second_heatmap))
    }

  } else { 
    ### Oncoplot on BOTTOM scenario ###
    # the other heatmap will specify the sample order
    # get a basic mutation status matrix to allow ordering of samples to be 
    # driven by information in both plot types
    #print(paste("BOTTOM",plot_flavour))
    if(!missing(sortByGenes) | !missing(genes_CN_thresh) | used_gene_cn_states){
      if(plot_flavour == "CN"){
        if(used_gene_cn_states){
          if(verbose){
            print("using user-provided gene_cn_states for CN status")
          }
          cn_state_mat = gene_cn_states[rownames(gene_cn_states) %in%
                                           these_samples_metadata$sample_id, ,
                                         drop = FALSE]
          if(!missing(sortByGenes)){
            #assume no CN change if not specified
            missing_g = sortByGenes[!sortByGenes %in% colnames(cn_state_mat)]
            if(length(missing_g)){
              cn_state_mat[missing_g] = 0
            }
          }
          old_names = colnames(cn_state_mat)
          cn_name = sapply(old_names,function(x){paste0(x,"_cn")})
          if(!missing(sortByGenes)){
            sort_cn_name = sapply(sortByGenes,function(x){paste0(x,"_cn")})
          }
          cn_state_mat = rownames_to_column(cn_state_mat,"sample_id")
          colnames(cn_state_mat) = c("sample_id",cn_name)

          these_samples_metadata = left_join(these_samples_metadata,
                                              cn_state_mat)
        } else if(!missing(genes_CN_thresh)){
        if(verbose){
            print("getting CN status for sorting")
          }

          if(!missing(sortByGenes)){
            #assume diploid if not specified
            missing_g = sortByGenes[!sortByGenes %in% names(genes_CN_thresh)]
            if(length(missing_g)){
              genes_CN_thresh[missing_g] = 2
            }
          }

        cn_thresh = data.frame(gene_id=names(genes_CN_thresh),
                               cn_thresh = genes_CN_thresh)
        cn_state_mat = get_cnv_and_ssm_status(genes_and_cn_threshs = cn_thresh,
                              #seg_data=dlbcl_seg,
                              cn_matrix = cn_state_matrix,
                              these_samples_metadata = these_samples_metadata,
                              maf_df = maf_data,
                              only_cnv="all") 
        old_names= colnames(cn_state_mat)
        cn_name = sapply(old_names, function(x){paste0(x, "_cn")})
        if(!missing(sortByGenes)){
          sort_cn_name = sapply(sortByGenes,
                                function(x){paste0(x,"_cn")})
        }
        
        cn_state_mat = rownames_to_column(cn_state_mat,"sample_id")
        colnames(cn_state_mat) = c("sample_id",cn_name)
        if(!missing(sortByGenes)){
          sort_cn_name = sapply(sortByGenes,function(x){paste0(x,"_cn")})
        }

        these_samples_metadata = left_join(these_samples_metadata,
                                            cn_state_mat)

        }
      }
    }else{
        if(!missing(sortByGenes)){
          if(plot_flavour == "CN"){
            if(verbose){
              print("making fake CN status for completeness")
            }
          
            cn_state_mat = data.frame(sample_id = these_samples_metadata$sample_id,
                             matrix(0,nrow=length(these_samples_metadata$sample_id),
                                    ncol=length(sortByGenes)))
            #print(head(colnames(cn_state_mat)))
            cn_name = sapply(sortByGenes,function(x){paste0(x,"_cn")})
            cn_state_mat = rownames_to_column(cn_state_mat,"sample_id")
            colnames(cn_state_mat) = c("sample_id",cn_name)
            sort_cn_name = sapply(sortByGenes,function(x){paste0(x,"_cn")})
          
          these_samples_metadata = left_join(these_samples_metadata,
                                            cn_state_mat) 

        }
      }
    }
    if(!missing(sortByGenes)){
      if(verbose){
            print("getting mutation status for sorting")
        }

        ssm_state_mat = get_coding_ssm_status(gene_symbols = sortByGenes,
                                              maf_data = maf_data,
                                              these = these_samples_metadata,
                                              include_hotspots = FALSE)

        these_samples_metadata = these_samples_metadata %>%
                                  left_join(.,ssm_state_mat)
      if(plot_flavour == "CN" && used_gene_cn_states){
        # rank by magnitude of alteration (either direction) so the
        # strongest events (amp/homdel) sort ahead of weaker ones (gain/del)
        these_samples_metadata = these_samples_metadata %>%
                                  arrange(across(any_of(sort_cn_name), ~desc(abs(.x))),
                                  across(any_of(sortByGenes),desc))
      } else if(plot_flavour == "CN"){

        these_samples_metadata = these_samples_metadata %>%
                                  arrange(across(any_of(sort_cn_name),desc),
                                  across(any_of(sortByGenes),desc))
      }else{
                        these_samples_metadata = these_samples_metadata %>%
                                  arrange(across(any_of(sortByGenes),desc))
      }
    }

    if(plot_flavour == "CN"){
       cnv_df = select(these_samples_metadata,
                       sample_id,all_of(cn_name)
                       )
       cnv_df = column_to_rownames(cnv_df, "sample_id")
       colnames(cnv_df) = gsub("_cn","",colnames(cnv_df))
       if(used_gene_cn_states){
         # prettyOncoplot's gene_cnv_df only marks an exact value of 1 as
         # "altered"; collapse the signed encoding to presence/absence for
         # the mark (the signed values were already used above to prioritize
         # the strongest events when sorting)
         cnv_df[] = as.integer(abs(as.matrix(cnv_df)) > 0)
       }
       if(verbose){
         print(head(cnv_df))
       }
    }

    if(verbose){
      print(paste("making CN heatmap, clustering:",cluster_samples))
    }
    if(plot_flavour == "CN"){
        second_plot_args <- list(
          hide_annotations = "chromosome",
          metadataColumns = metadataColumns,
          rotate = TRUE,
          # scale_by_sample = TRUE,
          "sortByPGA" = sortByPGA,
          cluster_columns = FALSE,
          cluster_rows = FALSE,
          return_data = T,
          width = plot_width,
          height = secondPlotHeight
        )
    }else if(plot_flavour == "mutation"){
        second_plot_args <- list(
        mut_freq_matrix = ashm_matrix[core_samples, ],
        regions_bed = regions_bed,
        these_samples_metadata = these_samples_metadata,
        metadataColumns = metadataColumns,
        orientation = "sample_cols",
        width = plot_width,
        height = secondPlotHeight,
        backgroundColour = "white",
        returnEverything = TRUE,
        # the oncoplot's annotation colours (prettyOncoplot maps them from the same metadata), so both panels' tracks
        # match the one legend
        customColours = shared_colours
      )
    }
    if(!missing(sortByGenes)){
      second_plot_args[["keep_sample_order"]] <- TRUE
    } else if (cluster_samples) {
      if(plot_flavour=="CN"){
        second_plot_args[["cluster_rows"]] <- TRUE #seems a sane default
      }
    } else if (!missing(sortByMetadataColumns)) {
      second_plot_args[["sortByMetadataColumns"]] <- sortByMetadataColumns
    }

    if(plot_flavour == "mutation"){
        second_plot_args[["cluster_samples"]] <- cluster_samples
    }

    if(verbose){
      print(second_plot_args)
    }
        # disable sortByGenes for the second plot because it will break the linkage
    if(plot_flavour=="CN"){
      second_plot_args[['cn_state_matrix']] = cn_state_matrix[core_samples, ]
      second_plot_args[['these_samples_metadata']] = these_samples_metadata
    }


    if (!missing(secondPlotArgs)) {
      # heatmap_args <- lapply(split(c(pretty_CN_heatmap_args, heatmap_args), names(c(pretty_CN_heatmap_args, heatmap_args))), function(x) unlist(x, use.names = FALSE))
      second_plot_args <- lapply(
        split(
          c(second_plot_args, secondPlotArgs),
          names(c(second_plot_args, secondPlotArgs))
        ),
        function(x) {
          # an argument given once (e.g. a named list of colours) is kept as it is; only duplicates are merged
          if (length(x) == 1) return(x[[1]])
          if (any(sapply(x, is.data.frame))) {
            # If any element is a data frame, keep only the first data frame.
            df_indices <- which(sapply(x, is.data.frame))
            return(x[[df_indices[1]]])
          } else {
            # Otherwise, merge the atomic vectors.
            return(unlist(x, use.names = FALSE))
          }
        }
      )

    }
    if(verbose){
      print(second_plot_args)
    }
    pcn <- do.call(secondPlotType, second_plot_args)
    second_heatmap <- pcn$heatmap_object
    samples_order <- second_heatmap@column_names_param$labels
    if(plot_flavour=="mutation"){
      ashm_processed = pcn$mutmat
    }
    
    if(verbose){
      print("reordering samples")
    }
    metadata_df <- column_to_rownames(these_samples_metadata, "sample_id")
    metadata_df <- metadata_df[order(match(rownames(metadata_df), samples_order)), , drop = FALSE]
    if(verbose){
      print("making oncoplot")
    }
    
    these_samples_metadata <- rownames_to_column(metadata_df, "sample_id")
    
    oncoplot_args = list("maf_df" = maf_data,
                          "these_samples_metadata" = these_samples_metadata,
                          "genes" = genes,
                          "keepSampleOrder" = TRUE,
                          "cluster_cols" = cluster_samples,
                          "plot_width" = plot_width,
                          "plot_height" = oncoplotHeight,
                          "simplify_annotation" = TRUE,
                          "return_inputs" = TRUE,
                          "custom_colours" = shared_colours,
                          pctFontSize = pctFontSize
    )
    if(pctFontSize==0){
      oncoplot_args[["show_pct"]] = FALSE
    }
    if(plot_flavour == "CN"){
      oncoplot_args[["gene_cnv_df"]] = cnv_df
    }
    if (!missing(oncoplotArgs)) {
      oncoplot_args <- lapply(
        split(
          c(oncoplot_args, oncoplotArgs),
          names(c(oncoplot_args, oncoplotArgs))
        ),
        function(x) {
          # an argument given once (e.g. a named list of colours) is kept as it is; only duplicates are merged
          if (length(x) == 1) return(x[[1]])
          if (any(sapply(x, is.data.frame))) {
            # If any element is a data frame, keep only the first data frame.
            df_indices <- which(sapply(x, is.data.frame))
            return(x[[df_indices[1]]])
          } else {
            # Otherwise, merge the atomic vectors.
            return(unlist(x, use.names = FALSE))
          }
        }
      )

    }
    if(verbose){
      print(names(oncoplot_args))
    }
    oncoplot_out <- do.call("prettyOncoplot", oncoplot_args)

    onco_heatmap <- oncoplot_out$Heatmap

    ht_list <- second_heatmap %v% onco_heatmap
    if(!returnEverything){
      if(is.null(plot_width)){
        pw = NULL
      }
      draw(ht_list,
           heatmap_legend_side = "bottom",
           merge_legend = TRUE,
           width = pw )
    }
    
  }
  if(plot_flavour=="CN"){
    cn_val <- pcn$data
    cn_val[cn_val != 2] <- 1
    cn_val[cn_val == 2] <- 0
  }
  
  if(returnEverything){
    to_return = list(
      second_heatmap = second_heatmap,
      oncoplot_heatmap = onco_heatmap,
      ordered_metadata = these_samples_metadata,
      oncoplot_mut_status = oncoplot_out$mut_status
    )
    if(plot_flavour=="CN"){
      to_return[["CN_values"]] = pcn$data
      to_return[["CN_status"]] = cn_val
      to_return[["cnv_df"]] = cnv_df
      # make a combined status data frame for convenience
      combined_df = oncoplot_out$mut_status
      for(gene in colnames(cnv_df)){
        combined_df[cnv_df[,gene]==1,gene] = 1
      }
      to_return[["combined_mut_status"]] = combined_df
    }
    if(plot_flavour == "mutation"){
      to_return[["ashm_raw"]] = ashm_matrix[core_samples, ]
      to_return[["ashm_processed"]] = ashm_processed
    }
    return(to_return)
  }
}
