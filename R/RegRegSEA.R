#' Prepare LOLA Database for RegRegSEA Analysis
#'
#' This function loads and processes LOLA databases, combining core and extended
#' databases while filtering out specified collections.
#'
#' @param lola_core_path Path to LOLA core database
#' @param lola_ext_path Path to LOLA extended database
#' @param collections_to_exclude Character vector of collection names to exclude
#' @return List containing processed LOLA database with regionGRL, regionAnno, and collectionAnno
#' @export
#' @importFrom LOLA loadRegionDB
#' @examples
#' \dontrun{
#' lola_db <- prepareLolaDatabase(
#'   lola_core_path = "path/to/lola/core",
#'   lola_ext_path = "path/to/lola/ext",
#'   collections_to_exclude = c("roadmap_epigenomics", "encode_segmentation")
#' )
#' }
prepareLolaDatabase <- function(lola_core_path, lola_ext_path, 
                               collections_to_exclude = c("roadmap_epigenomics", 
                                                         "encode_segmentation", 
                                                         "sheffield_dnase", 
                                                         "ucsc_features", 
                                                         "cistrome_epigenome")) {
  
  # Load LOLA databases
  lola_core <- loadRegionDB(lola_core_path)
  lola_ext <- loadRegionDB(lola_ext_path)
  
  # Combine databases
  combined_regionGRL <- c(lola_core$regionGRL, lola_ext$regionGRL)
  combined_regionAnno <- rbind(lola_core$regionAnno, lola_ext$regionAnno)
  combined_collectionAnno <- rbind(lola_core$collectionAnno, lola_ext$collectionAnno)
  
  lola_db_combined <- list(
    regionGRL = combined_regionGRL, 
    regionAnno = combined_regionAnno, 
    collectionAnno = combined_collectionAnno
  )
  lola_db_combined$regionAnno$index <- rownames(lola_db_combined$regionAnno)
  
  # Filter out specified collections
  filtered_regionAnno <- lola_db_combined$regionAnno[
    !lola_db_combined$regionAnno$collection %in% collections_to_exclude, 
  ]
  filtered_regionGRL <- lola_db_combined$regionGRL[as.numeric(filtered_regionAnno$index)]
  filtered_collectionAnno <- lola_db_combined$collectionAnno[
    !lola_db_combined$collectionAnno$collectionname %in% collections_to_exclude, 
  ]
  
  lola_db <- list(
    regionGRL = filtered_regionGRL, 
    regionAnno = filtered_regionAnno, 
    collectionAnno = filtered_collectionAnno
  )
  
  # Process JASPAR motif names
  jaspar_indices <- which(lola_db$regionAnno$collection == "jaspar_motifs")
  if (length(jaspar_indices) > 0) {
    tf_names <- sub("\\.bed$", "", lola_db$regionAnno$filename[jaspar_indices])
    lola_db$regionAnno$antibody[jaspar_indices] <- tf_names
  }
  
  return(lola_db)
}

#' Create DMR Rankings for RegRegSEA
#'
#' This function processes differential methylation regions (DMRs) and creates
#' ranked vectors for enrichment analysis.
#'
#' @param dmrs List of GenomicRanges objects containing DMR data
#' @return List containing ranked vectors for each cell type
#' @export
#' @importFrom GenomicRanges seqnames start end mcols
#' @examples
#' \dontrun{
#' rankings <- createDMRRankings(dmrs)
#' }
createDMRRankings <- function(dmrs) {
  
  # Validate input
  for (comp in dmrs) {
    if (min(mcols(comp)$pval) == 0.0) {
      stop("Small p-values need to be offset from 0.")
    }
    if (sum(is.na(mcols(comp)$pval)) > 0) {
      stop("p-values contain missing values.")
    }
    if (sum(is.na(mcols(comp)$beta)) > 0) {
      stop("Beta differences contain missing values.")
    }
  }
  
  # Create identifiers and calculate ranking score for DMRs
  dmrs_processed <- lapply(dmrs, function(gr) {
    names(gr) <- paste0(seqnames(gr), ":", start(gr), "-", end(gr))
    gr$rank_score <- gr$beta * (-log10(gr$pval))
    gr
  })
  
  # Create ranked vectors for fgsea
  rankings <- lapply(dmrs_processed, function(gr) {
    ranked_vector <- gr$rank_score
    names(ranked_vector) <- names(gr)
    sort(ranked_vector, decreasing = TRUE)
  })
  
  return(rankings)
}

#' Run RegRegSEA Analysis
#'
#' This function performs regulatory region set enrichment analysis (RegRegSEA)
#' on differential methylation regions using LOLA databases.
#'
#' @param dmrs List of GenomicRanges objects containing DMR data with pval and beta columns
#' @param lola_db LOLA database object (from prepareLolaDatabase)
#' @param nPermSimple Number of permutations for fgsea (default: 10000)
#' @param nproc Number of processors for parallel processing (default: 1)
#' @param padj_threshold Adjusted p-value threshold for significance (default: 0.05)
#' @return List containing enrichment results for each cell type
#' @export
#' @importFrom GenomicRanges findOverlaps queryHits
#' @importFrom fgsea fgseaMultilevel
#' @importFrom data.table as.data.table
#' @importFrom dplyr %>% filter arrange
#' @examples
#' \dontrun{
#' results <- runRegRegSEA(dmrs, lola_db, nPermSimple = 10000, nproc = 4)
#' }
runRegRegSEA <- function(dmrs, lola_db, nPermSimple = 10000, nproc = 1, padj_threshold = 0.05) {
  
  # Create rankings
  rankings <- createDMRRankings(dmrs)
  
  # Map DMRs to region sets
  lola_pathways <- lapply(dmrs, function(gr) {
    names(gr) <- paste0(seqnames(gr), ":", start(gr), "-", end(gr))
    gr$rank_score <- gr$beta * (-log10(gr$pval))
    
    lapply(seq_along(lola_db$regionGRL), function(i) {
      lola_regions <- lola_db$regionGRL[[i]]
      overlaps <- findOverlaps(gr, lola_regions, minoverlap = 1)
      unique(names(gr)[queryHits(overlaps)])
    })
  })
  
  lola_pathways <- lapply(lola_pathways, function(x) {
    names(x) <- lola_db$regionAnno$filename
    x[sapply(x, length) > 0]
  })
  
  # Run fgsea
  fgsea_results <- list()
  for (celltype in names(rankings)) {
    fgsea_results[[celltype]] <- fgseaMultilevel(
      lola_pathways[[celltype]], 
      rankings[[celltype]],
      nPermSimple = nPermSimple, 
      nproc = nproc
    )
  }
  
  # Process and annotate results
  fgsea_results <- lapply(fgsea_results, function(results) {
    results <- as.data.table(results)
    results[, description := lola_db$regionAnno$description[match(pathway, lola_db$regionAnno$filename)]]
    results[, collection := lola_db$regionAnno$collection[match(pathway, lola_db$regionAnno$filename)]]
    results[, tissue := lola_db$regionAnno$tissue[match(pathway, lola_db$regionAnno$filename)]]
    results[, dataSource := lola_db$regionAnno$dataSource[match(pathway, lola_db$regionAnno$filename)]]
    results[, antibody := lola_db$regionAnno$antibody[match(pathway, lola_db$regionAnno$filename)]]
    results[, cellType := lola_db$regionAnno$cellType[match(pathway, lola_db$regionAnno$filename)]]
    results[, treatment := lola_db$regionAnno$treatment[match(pathway, lola_db$regionAnno$filename)]]
    results
  })
  
  # Filter for significance
  sig_results <- lapply(fgsea_results, function(x) {
    x %>% filter(padj < padj_threshold) %>% arrange(NES)
  })
  
  return(list(
    results = sig_results,
    rankings = rankings,
    pathways = lola_pathways
  ))
}
