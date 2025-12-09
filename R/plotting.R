#' Plot Running Enrichment Score
#'
#' Creates a two-panel plot showing the running enrichment score and 
#' ranked statistic for a specific region set.
#'
#' @param ranking Named and sorted vector of genomic regions and their ranking score
#' @param region_sets List of region sets (from mapGRangesToRegionSets)  
#' @param region_set_name Name of the region set to plot
#' @param title Plot title (optional, defaults to region set name)
#' @param color Color for enrichment score curve (default: "grey40")
#' @return ggplot object with running enrichment score plot
#' @export
#' @importFrom fgsea plotEnrichmentData
#' @importFrom ggplot2 ggplot aes geom_line geom_segment geom_hline geom_tile
#' @importFrom ggplot2 labs theme_classic theme element_blank element_text
#' @importFrom ggplot2 coord_cartesian scale_y_continuous scale_fill_gradient2
#' @importFrom ggplot2 scale_x_continuous guides guide_colorbar margin unit
#' @importFrom patchwork plot_layout
#' @importFrom scales pretty_breaks
#' @examples
#' \dontrun{
#' # Plot running enrichment score for specific region set
#' p <- plotRunningES(ranking, region_sets, "encode_tfbs_CTCF_hg19.bed")
#' print(p)
#' }
plotRunningES <- function(ranking, region_sets, region_set_name, 
                         title = NULL, color = "grey40") {
  
  # Input validation
  if (!region_set_name %in% names(region_sets)) {
    stop(sprintf("Region set '%s' not found in region_sets", region_set_name))
  }
  
  # Get the specific region set
  pathway <- region_sets[[region_set_name]]
  
  # Generate plot data using fgsea's function
  plot_data <- plotEnrichmentData(
    pathway = pathway,
    stats = ranking,
    gseaParam = 1
  )
  
  # Set title
  if (is.null(title)) {
    title <- region_set_name
  }
  
  # Calculate plot limits
  y_min <- min(plot_data$curve$ES) - abs(min(plot_data$curve$ES)) * 0.1 - 0.07
  y_max <- max(plot_data$curve$ES) + abs(max(plot_data$curve$ES)) * 0.1
  
  # Calculate statistic limits for consistent color scaling
  stat_limits <- c(min(ranking), max(ranking))
  
  # Main enrichment score plot
  main_plot <- ggplot() +
    # Enrichment score curve
    geom_line(data = plot_data$curve, 
              aes(x = rank, y = ES), 
              color = color, size = 1.4) +
    
    # Gene hit ticks at bottom
    geom_segment(data = plot_data$ticks, 
                aes(x = rank, 
                    y = y_min - (y_max - y_min) * 0.04, 
                    xend = rank, 
                    yend = y_min + (y_max - y_min) * 0.05), 
                color = "black", size = 0.3) +
    
    # Reference line at zero
    geom_hline(yintercept = 0, color = "black", 
               size = 0.5, linetype = "dashed", alpha = 0.7) +
    
    # Styling
    labs(y = "Enrichment Score", x = NULL, title = title) +
    theme_classic() +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      plot.margin = margin(5, 5, 0, 5),
      panel.grid = element_blank(),
      plot.title = element_text(size = 16, hjust = 0.5),
      axis.title.y = element_text(size = 14),
      axis.text.y = element_text(size = 12)
    ) +
    coord_cartesian(ylim = c(y_min, y_max)) +
    scale_y_continuous(breaks = pretty_breaks(n = 5))
  
  # Bottom panel - ranked statistics heatmap
  # Create bins for smoother visualization
  n_bins <- min(100, length(ranking))
  bin_indices <- round(seq(1, length(ranking), length.out = n_bins))
  stats_binned <- data.frame(
    rank = bin_indices,
    stat = ranking[bin_indices]
  )
  
  stats_heatmap <- ggplot(stats_binned, aes(x = rank, y = 1)) +
    geom_tile(aes(fill = stat), height = 1) +
    scale_fill_gradient2(
      low = "blue", 
      mid = "white", 
      high = "red",
      midpoint = 0,
      limits = stat_limits,
      name = "Ranked\nStatistic"
    ) +
    theme_classic() +
    theme(
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      plot.margin = margin(0, 5, 5, 5),
      legend.position = "right",
      legend.key.size = unit(0.4, "cm"),
      axis.title.x = element_text(size = 14),
      axis.text.x = element_text(size = 12)
    ) +
    labs(x = "Rank in Ordered Regions") +
    scale_x_continuous(breaks = pretty_breaks(n = 6)) +
    guides(fill = guide_colorbar(barwidth = 0.8, barheight = 3))
  
  # Combine panels with appropriate height ratio
  final_plot <- main_plot / stats_heatmap + 
    plot_layout(heights = c(7, 1))
  
  return(final_plot)
}



#' Plot Top Enriched Region Sets
#'
#' Filters and plots the top significantly enriched region sets from enrichment results.
#'
#' @param results A data frame containing enrichment results (analysis$results). Must contain columns:
#'   \code{padj}, \code{antibody}, \code{NES}, and \code{description}.
#' @param n Integer. The number of top region sets to display. Default is 20.
#' @param filter_by_TF Logical. If \code{TRUE}, selects only the single top region set
#'   (by absolute NES) for each unique TF/antibody and plots TF/antibody names instead of region set names.
#'   Default is \code{FALSE}.
#' @param FDR_cutoff Numeric. The adjusted p-value cutoff for significance.
#'   Default is 0.05.
#' @param only_pos Logical. If \code{TRUE}, filters for only positive Normalized
#'   Enrichment Scores (NES > 0). Default is \code{FALSE}.
#' @return A \code{ggplot} object representing the bar plot of normalized enrichment scores.
#' @export
#' @importFrom dplyr %>% filter group_by slice_max ungroup arrange desc slice_head mutate
#' @importFrom ggplot2 ggplot aes geom_bar coord_flip scale_fill_manual labs theme_minimal theme element_text
#' @importFrom stringr str_wrap
#' @importFrom rlang .data
#' @examples
#' # Mock data
#' df <- data.frame(
#'   antibody = c("TF_A", "TF_B", "TF_A"),
#'   NES = c(2.5, -1.8, 1.2),
#'   padj = c(0.001, 0.04, 0.001),
#'   description = c("Promoter Region A", "Enhancer Region B", "Promoter Region C")
#' )
#'
#' # Plot top 10 sets
#' plotTopRegionSets(df, n = 10)
#'
plotTopRegionSets <- function(results, n = 20, filter_by_TF = FALSE, FDR_cutoff = 0.05, only_pos = FALSE) {

  # Filter for significant region sets
  results <- results %>%
    filter(.data$padj < FDR_cutoff)

  if (dim(results)[1] == 0) {
    stop(sprintf("No significantly enriched region sets found at FDR_cutoff = '%s'", FDR_cutoff))
  }

  # Filter for the top set for each TF/antibody (Optional)
  if (filter_by_TF) {
    results <- results %>%
      group_by(.data$antibody) %>%
      slice_max(order_by = abs(.data$NES), n = 1, with_ties = FALSE) %>%
      ungroup()
  }

  # Filter for only positive NES values (Optional)
  if (only_pos) {
    results <- results %>%
      filter(.data$NES > 0)
  }

  # Filter top n region sets and arrange for plotting
  results <- results %>%
    arrange(desc(abs(.data$NES))) %>%
    slice_head(n = n) %>%
    arrange(.data$NES)

  # If filtering by TF, use TF names for plot labels
  if (filter_by_TF) {
    results <- results %>%
      mutate(plot_label = .data$antibody)
  } else {
    results <- results %>%
      mutate(plot_label = str_wrap(.data$regionSet, width = 40))
  }

  # Set factor levels to match the current order and add sign
  results <- results %>%
    mutate(
      plot_label = factor(plot_label, levels = unique(plot_label)),
      NES_sign = ifelse(.data$NES > 0, "pos. NES", "neg. NES")
    )

  # Plotting
  plot <- ggplot(results, aes(x = .data$plot_label, y = .data$NES, fill = .data$NES_sign)) +
    geom_bar(stat = "identity", width = 0.7) +
    coord_flip() +
    scale_fill_manual(
      values = c("pos. NES" = "#E57373", "neg. NES" = "#64B5F6"),
      drop = FALSE
    ) +
    labs(
      x = "",
      y = "Normalized Enrichment Score (NES)",
      fill = ""
    ) +
    theme_minimal() +
    theme(
      axis.text.y = element_text(size = 12, face = "bold"),
      axis.text.x = element_text(size = 11),
      axis.title = element_text(size = 12),
      legend.text = element_text(size = 11),
      legend.position = "top"
    )

  return(plot)
}
