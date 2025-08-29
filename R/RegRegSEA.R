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
  
  withCallingHandlers({
    # Load LOLA databases
    lola_core <- loadRegionDB(lola_core_path)
    lola_ext <- loadRegionDB(lola_ext_path)
    
    # Combine databases
    combined_regionGRL <- c(lola_core$regionGRL, lola_ext$regionGRL)
    combined_regionAnno <- rbind(lola_core$regionAnno, lola_ext$regionAnno)
    combined_collectionAnno <- rbind(lola_core$collectionAnno, lola_ext$collectionAnno)
  }, warning=function(w) {
    if (startsWith(conditionMessage(w), "Each of the 2 combined objects has sequence levels not in the other:"))
      invokeRestart("muffleWarning")
  })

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



#' Create Ranking for RegRegSEA
#'
#' This function processes differential methylation regions (DMRs) and creates
#' a ranked vector for enrichment analysis.
#'
#' @param gr GenomicRanges object containing DMR data (dmrseq output format)
#' @param rankBy Statistic that should be used for ranking (either "effect size and p-value" or "effect size only")
#' @return Named and sorted vector of DMRs with ranking score
#' @export
#' @importFrom GenomicRanges seqnames start end mcols
#' @examples
#' \dontrun{
#' ranking <- createRanking(gr)
#' }
createRanking <- function(gr, rankBy = c("effect size and p-value", "effect size only")) {

  # Validate input and args
  if (min(mcols(gr)$pval) == 0.0) {
    stop("Small p-values need to be offset from 0.")
  }
  if (sum(is.na(mcols(gr)$pval)) > 0) {
    stop("p-values contain missing values.")
  }
  if (sum(is.na(mcols(gr)$beta)) > 0) {
    stop("Beta differences contain missing values.")
  }
  rankBy <- match.arg(rankBy)

  # Create identifiers
  names(gr) <- paste0(seqnames(gr), ":", start(gr), "-", end(gr))
  
  # Calculate ranking scores
  if (rankBy == "effect size and p-value")
    gr$rank_score <- gr$beta * (-log10(gr$pval))
  if (rankBy == "effect size only")
    gr$rank_score <- gr$beta

  # Create ranked vector for fgsea
  ranked_vector <- gr$rank_score
  names(ranked_vector) <- names(gr)
  ranking <- sort(ranked_vector, decreasing = TRUE)
  
  return(ranking)
}



#' Map GRanges object to LOLA Region Sets
#'
#' This function maps genomic ranges to LOLA database region sets.
#'
#' @param gr GRanges object
#' @param lola_db LOLA database object (from prepareLolaDatabase)
#' @param minoverlap Minimum overlap for region intersection (default: 1L)
#' @param maxgap Maximum gap for region intersection (default: -1L)
#' @return List containing region sets mapped to ranges from gr
#' @export
#' @importFrom GenomicRanges findOverlaps seqnames start end
#' @importFrom S4Vectors queryHits
#' @examples
#' \dontrun{
#' region_sets <- mapGRangesToRegionSets(gr, lola_db)
#' }
mapGRangesToRegionSets <- function(gr, lola_db, minoverlap = 1L, maxgap = -1L) {
  
  # Input validation
  if (length(gr) == 0) {
    stop("GRanges object is empty")
  }
  
  # Create identifiers if not present
  if (is.null(names(gr))) {
    names(gr) <- paste0(seqnames(gr), ":", start(gr), "-", end(gr))
  }
  
  # Map genomic ranges to database region sets
  region_sets <- lapply(seq_along(lola_db$regionGRL), function(i) {
    lola_regions <- lola_db$regionGRL[[i]]
    overlaps <- findOverlaps(gr, lola_regions, 
                             minoverlap = minoverlap, 
                             maxgap = maxgap)
    unique(names(gr)[queryHits(overlaps)])
  })
  
  # Set names and filter empty sets
  names(region_sets) <- lola_db$regionAnno$filename
  region_sets <- region_sets[sapply(region_sets, length) > 0]
  
  # Log summary
  message(sprintf("Mapped %d genomic ranges to %d/%d region sets", 
                 length(gr), 
                 length(region_sets), 
                 length(lola_db$regionGRL)))
  
  return(region_sets)
}



#' Run RegRegSEA Analysis
#'
#' This function performs regulatory region set enrichment analysis (RegRegSEA)
#' on genomic regions using pre-mapped region sets.
#'
#' @param ranking Named and sorted vector of genomic regions and their ranking score
#' @param region_sets List of region sets (from mapGRangesToRegionSets)
#' @param lola_db LOLA database object for annotation (from prepareLolaDatabase)
#' @param nPermSimple Number of permutations (default: 10000)
#' @param nproc Number of processors for parallel processing (default: 1)
#' @return Data frame with enrichment results
#' @export
#' @importFrom fgsea fgseaMultilevel
#' @importFrom data.table as.data.table
#' @importFrom dplyr rename %>%
#' @examples
#' \dontrun{
#' # Step 1: Create ranking and get scored DMRs
#' ranking <- createRanking(gr)
#' 
#' # Step 2: Map DMRs to region sets
#' region_sets <- mapGRangesToRegionSets(gr, lola_db)
#' 
#' # Step 3: Run enrichment analysis
#' results <- RegRegSEA(ranking, region_sets, lola_db)
#' }
RegRegSEA <- function(ranking, region_sets, lola_db, nPermSimple = 10000, nproc = 1) {
  
  # Input validation
  if (length(ranking) == 0) {
    stop("Ranking vector is empty")
  }
  if (length(region_sets) == 0) {
    stop("No region sets provided - check mapGRangesToRegionSets output")
  }
  
  # Run fgsea enrichment analysis
  message("Running enrichment analysis...")
  results <- fgseaMultilevel(
    pathways = region_sets, 
    stats = ranking,
    nPermSimple = nPermSimple, 
    nproc = nproc
  )
  
  # Convert to data.table for annotation
  results <- as.data.table(results)
  
  # Add LOLA database annotations
  results[, description := lola_db$regionAnno$description[match(pathway, lola_db$regionAnno$filename)]]
  results[, collection := lola_db$regionAnno$collection[match(pathway, lola_db$regionAnno$filename)]]
  results[, tissue := lola_db$regionAnno$tissue[match(pathway, lola_db$regionAnno$filename)]]
  results[, dataSource := lola_db$regionAnno$dataSource[match(pathway, lola_db$regionAnno$filename)]]
  results[, antibody := lola_db$regionAnno$antibody[match(pathway, lola_db$regionAnno$filename)]]
  results[, cellType := lola_db$regionAnno$cellType[match(pathway, lola_db$regionAnno$filename)]]
  results[, treatment := lola_db$regionAnno$treatment[match(pathway, lola_db$regionAnno$filename)]]
  
  # Rename pathway column for clarity
  results <- results %>% rename("regionSet" = "pathway")
  
  message(sprintf("Analysis complete: %d region sets tested", nrow(results)))
  
  return(results)
}



#' Complete RegRegSEA Analysis
#'
#' Convenience wrapper function that runs the complete RegRegSEA analysis pipeline
#' including ranking, region mapping, and enrichment analysis.
#'
#' @param gr GenomicRanges object containing DMR data
#' @param lola_db LOLA database object (from prepareLolaDatabase)
#' @param rankBy Statistic for ranking (default: "effect size and p-value")
#' @param nPermSimple Number of permutations for fgsea (default: 10000)
#' @param nproc Number of processors for parallel processing (default: 1)
#' @param minoverlap Minimum overlap for region intersection (default: 1L)
#' @param maxgap Maximum gap for region intersection (default: -1L)
#' @return List containing enrichment results, region sets, and ranking
#' @export
#' @examples
#' \dontrun{
#' analysis <- runRegRegSEA(gr, lola_db)
#' }
runRegRegSEA <- function(gr, lola_db, 
                         rankBy = c("effect size and p-value", "effect size only"),
                         nPermSimple = 10000, nproc = 1,
                         minoverlap = 1L, maxgap = -1L) {
  
  # Step 1: Create ranking
  message("Creating ranking...")
  ranking <- createRanking(gr, rankBy)
  
  # Step 2: Map DMRs to region sets
  message("Mapping genomic ranges to region sets...")
  region_sets <- mapGRangesToRegionSets(gr, lola_db, minoverlap, maxgap)
  
  # Step 3: Run enrichment analysis
  results <- RegRegSEA(ranking, region_sets, lola_db, nPermSimple, nproc)
  
  # Return results
  return(list(
    results = results,
    region_sets = region_sets,
    ranking = ranking
  ))
}
