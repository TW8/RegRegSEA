#' Load LOLA Database for RegRegSEA
#'
#' This function loads and processes LOLA databases. It always loads the core database
#' and optionally combines it with the ext database if a path is provided.
#' By default, it keeps all collections, but can filter for specific ones if requested.
#'
#' @param lola_core_path Path to LOLA core database.
#' @param lola_ext_path Path to LOLA extended database (optional, default is NULL).
#' @param collections_to_include Character vector of collection names to include.
#' If NULL (default), all collections are kept. If provided, the database is filtered
#' to only contain these collections. If a requested collection is missing, an error is thrown.
#' @return A list containing three elements:
#' \describe{
#'   \item{regionGRL}{A \code{\link[GenomicRanges]{GRangesList}} object containing the genomic regions, split by region set.}
#'   \item{regionAnno}{A \code{\link[data.table]{data.table}} containing metadata for each region set (name, TF, cell type, etc.).}
#'   \item{collectionAnno}{A \code{\link[data.table]{data.table}} containing summary information about the collection.}
#' }
#' @export
#' @importFrom LOLA loadRegionDB
#' @examples
#' \dontrun{
#' # Load all collections
#' lola_db <- prepareLolaDatabase("path/to/lola/core")
#'
#' # Load specific collections (throws error if "invalid_col" doesn't exist)
#' lola_db <- prepareLolaDatabase(
#'   lola_core_path = "path/to/lola/core",
#'   collections_to_include = c("codex", "encode_tfbs")
#' )
#' }
prepareLolaDatabase <- function(lola_core_path, 
                                lola_ext_path = NULL, 
                                collections_to_include = NULL) {
  
  withCallingHandlers({
    # Load LOLA Core database (always required)
    lola_db_combined <- loadRegionDB(lola_core_path)
    
    # Load and combine LOLA Extended database (only if path is provided)
    if (!is.null(lola_ext_path)) {
      lola_ext <- loadRegionDB(lola_ext_path)
      
      # Combine databases
      combined_regionGRL <- c(lola_db_combined$regionGRL, lola_ext$regionGRL)
      combined_regionAnno <- rbind(lola_db_combined$regionAnno, lola_ext$regionAnno)
      combined_collectionAnno <- rbind(lola_db_combined$collectionAnno, lola_ext$collectionAnno)
      
      lola_db_combined <- list(
        regionGRL = combined_regionGRL, 
        regionAnno = combined_regionAnno, 
        collectionAnno = combined_collectionAnno
      )
    }
  }, warning=function(w) {
    if (startsWith(conditionMessage(w), "Each of the 2 combined objects has sequence levels not in the other:"))
      invokeRestart("muffleWarning")
  })

  # Ensure row indices are tracked for proper subsetting later
  lola_db_combined$regionAnno$index <- rownames(lola_db_combined$regionAnno)
  
  # Filter logic: Only filter if collections_to_include is NOT null
  if (!is.null(collections_to_include)) {
    
    # 1. Validation: Check if all requested collections exist
    available_collections <- unique(lola_db_combined$regionAnno$collection)
    missing_collections <- setdiff(collections_to_include, available_collections)
    
    if (length(missing_collections) > 0) {
      stop(sprintf(
        "The following requested collections were not found in the LOLA database: %s. Available collections are: %s",
        paste(missing_collections, collapse = ", "),
        paste(available_collections, collapse = ", ")
      ))
    }
    
    # 2. Filter regionAnno
    filtered_regionAnno <- lola_db_combined$regionAnno[
      lola_db_combined$regionAnno$collection %in% collections_to_include, 
    ]
    
    # 3. Filter regionGRL using numeric indices
    filtered_regionGRL <- lola_db_combined$regionGRL[as.numeric(filtered_regionAnno$index)]
    
    # 4. Filter collectionAnno
    filtered_collectionAnno <- lola_db_combined$collectionAnno[
      lola_db_combined$collectionAnno$collectionname %in% collections_to_include, 
    ]
    
    # Reassemble filtered list
    lola_db <- list(
      regionGRL = filtered_regionGRL, 
      regionAnno = filtered_regionAnno, 
      collectionAnno = filtered_collectionAnno
    )
    
  } else {
    # If no filtering requested, use the combined DB as is
    lola_db <- lola_db_combined
  }
  
  # Process JASPAR motif names if present (this step applies regardless of filtering)
  jaspar_indices <- which(lola_db$regionAnno$collection == "jaspar_motifs")
  if (length(jaspar_indices) > 0) {
    tf_names <- sub("\\.bed$", "", lola_db$regionAnno$filename[jaspar_indices])
    lola_db$regionAnno$antibody[jaspar_indices] <- tf_names
  }
  
  lola_db$regionAnno$regionSet <- lola_db$regionAnno$filename

  return(lola_db)
}



#' Load UniBind BED file for RegRegSEA
#'
#' Parses an UniBind BED file into a list structure compatible with RegRegSEA
#'
#' @param bed_file Character string. Path to the UniBind BED file.
#' @param collection_name Character string. Name of the collection (default: "UniBind").
#' @return A list containing three elements:
#' \describe{
#'   \item{regionGRL}{A \code{\link[GenomicRanges]{GRangesList}} object containing the genomic regions, split by region set.}
#'   \item{regionAnno}{A \code{\link[data.table]{data.table}} containing metadata for each region set (name, TF, cell type, etc.).}
#'   \item{collectionAnno}{A \code{\link[data.table]{data.table}} containing summary information about the collection.}
#' }
#' @details 
#' The function assumes the BED file follows the UniBind naming convention:
#' \code{EXPID_BiosampleString_TFName_MotifID}.
#' @export
#' @importFrom data.table fread rbindlist data.table
#' @importFrom GenomicRanges makeGRangesFromDataFrame
#' @importFrom stringr str_split
#' @examples
#' \dontrun{
#' # Load UniBind Robust collection
#' db <- prepareUniBindDatabase("path/to/unibind_robust.bed", "UniBind_Robust")
#' }
prepareUniBindDatabase <- function(bed_file, collection_name = "UniBind") {
  
  # Read relevant BED columns
  dt <- fread(bed_file, header = FALSE, 
              select = 1:4, 
              col.names = c("seqnames", "start", "end", "name"))
  
  unique_names <- unique(dt$name)
  
  parse_metadata <- function(x) {
    parts <- str_split(x, "_")[[1]]
    n_parts <- length(parts)
    
    exp_id <- parts[1]
    motif_id <- parts[n_parts]
    tf_name <- parts[n_parts - 1]
    
    # Cell line String (Indices 2 through N-2)
    bio_indices <- 2:(n_parts - 2)
    biosample_raw <- paste(parts[bio_indices], collapse = "_")
    
    cell_val <- gsub("-", " ", biosample_raw)
    cell_val <- trimws(cell_val)
    
    return(list(
      regionSet = x,
      collection = collection_name,
      dataSource = "UniBind",
      antibody = tf_name,
      cellType = cell_val,
      tissue = NA_character_,
      treatment = NA_character_,
      description = motif_id
    ))
  }
  
  parsed_list <- lapply(unique_names, parse_metadata)
  regionAnno <- rbindlist(parsed_list)
  
  gr <- makeGRangesFromDataFrame(dt, keep.extra.columns = TRUE)
  regionGRL <- split(gr, dt$name)
  
  # Reorder regionAnno to match regionGRL order
  regionAnno <- regionAnno[match(names(regionGRL), regionAnno$regionSet), ]
  
  collectionAnno <- data.table(
    collectionname = collection_name,
    description = "Parsed from UniBind BED"
  )
  
  return(list(
    regionGRL = regionGRL,
    regionAnno = regionAnno,
    collectionAnno = collectionAnno
  ))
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
#' @param db Region set database object (from prepareLolaDatabase or prepareUniBindDatabase)
#' @param minoverlap Minimum overlap for region intersection (default: 1L)
#' @param maxgap Maximum gap for region intersection (default: -1L)
#' @return List containing region sets mapped to ranges from gr
#' @export
#' @importFrom GenomicRanges findOverlaps seqnames start end
#' @importFrom S4Vectors queryHits
#' @examples
#' \dontrun{
#' region_sets <- mapGRangesToRegionSets(gr, db)
#' }
mapGRangesToRegionSets <- function(gr, db, minoverlap = 1L, maxgap = -1L) {
  
  # Input validation
  if (length(gr) == 0) {
    stop("GRanges object is empty")
  }
  
  # Create identifiers if not present
  if (is.null(names(gr))) {
    names(gr) <- paste0(seqnames(gr), ":", start(gr), "-", end(gr))
  }
  
  # Map genomic ranges to database region sets
  region_sets <- lapply(seq_along(db$regionGRL), function(i) {
    regions <- db$regionGRL[[i]]
    overlaps <- findOverlaps(gr, regions, 
                             minoverlap = minoverlap, 
                             maxgap = maxgap)
    unique(names(gr)[queryHits(overlaps)])
  })
  
  # Set names and filter empty sets
  names(region_sets) <- db$regionAnno$regionSet
  region_sets <- region_sets[sapply(region_sets, length) > 0]
  
  # Log summary
  message(sprintf("Mapped %d genomic ranges to %d/%d region sets", 
                 length(gr), 
                 length(region_sets), 
                 length(db$regionGRL)))
  
  return(region_sets)
}



#' RegRegSEA Analysis
#'
#' This function performs regulatory region set enrichment analysis (RegRegSEA)
#' on genomic regions using pre-mapped region sets.
#'
#' @param ranking Named and sorted vector of genomic regions and their ranking score
#' @param region_sets List of region sets (from mapGRangesToRegionSets)
#' @param db Region set database object (from prepareLolaDatabase)
#' @param nPermSimple Number of permutations (default: 10000)
#' @param nproc Number of processors for parallel processing (default: 1)
#' @return Data frame with RegRegSEA enrichment results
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
#' region_sets <- mapGRangesToRegionSets(gr, db)
#' 
#' # Step 3: Run enrichment analysis
#' results <- RegRegSEA(ranking, region_sets, db)
#' }
RegRegSEA <- function(ranking, region_sets, db, nPermSimple = 10000, nproc = 1, seed = 42) {
  
  # Input validation
  if (length(ranking) == 0) {
    stop("Ranking vector is empty")
  }
  if (length(region_sets) == 0) {
    stop("No region sets provided - check mapGRangesToRegionSets output")
  }
  
  # Seed for reproducible permutations
  set.seed(seed)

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
  results[, description := db$regionAnno$description[match(pathway, db$regionAnno$regionSet)]]
  results[, collection := db$regionAnno$collection[match(pathway, db$regionAnno$regionSet)]]
  results[, tissue := db$regionAnno$tissue[match(pathway, db$regionAnno$regionSet)]]
  results[, dataSource := db$regionAnno$dataSource[match(pathway, db$regionAnno$regionSet)]]
  results[, antibody := db$regionAnno$antibody[match(pathway, db$regionAnno$regionSet)]]
  results[, cellType := db$regionAnno$cellType[match(pathway, db$regionAnno$regionSet)]]
  results[, treatment := db$regionAnno$treatment[match(pathway, db$regionAnno$regionSet)]]
  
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
#' @param db Region set database object (from prepareLolaDatabase)
#' @param rankBy Statistic for ranking (default: "effect size and p-value")
#' @param nPermSimple Number of permutations for fgsea (default: 10000)
#' @param nproc Number of processors for parallel processing (default: 1)
#' @param minoverlap Minimum overlap for region intersection (default: 1L)
#' @param maxgap Maximum gap for region intersection (default: -1L)
#' @return List containing enrichment results, region sets, and ranking
#' @export
#' @examples
#' \dontrun{
#' analysis <- runRegRegSEA(gr, db)
#' }
runRegRegSEA <- function(gr, db, 
                         rankBy = c("effect size and p-value", "effect size only"),
                         nPermSimple = 10000, nproc = 1,
                         minoverlap = 1L, maxgap = -1L) {
  
  # Step 1: Create ranking
  message("Creating ranking...")
  ranking <- createRanking(gr, rankBy)
  
  # Step 2: Map DMRs to region sets
  message("Mapping genomic ranges to region sets...")
  region_sets <- mapGRangesToRegionSets(gr, db, minoverlap, maxgap)
  
  # Step 3: Run enrichment analysis
  results <- RegRegSEA(ranking, region_sets, db, nPermSimple, nproc)
  
  # Return full analysis object with results
  return(list(
    results = results,
    region_sets = region_sets,
    ranking = ranking
  ))
}
