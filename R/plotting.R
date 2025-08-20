#' Plot Running Enrichment Score
#'
#' This function creates running enrichment score plots for RegRegSEA results,
#' showing the enrichment profile and ranked statistics.
#'
#' @param plot_data Plot data object from fgsea::plotEnrichmentData
#' @param stat_limits Numeric vector of length 2 with min and max limits for color scale
#' @param celltype Character string specifying cell type for plot title
#' @param color Character string specifying line color (default: "black")
#' @return ggplot object containing the running enrichment score plot
#' @export
#' @importFrom ggplot2 ggplot aes geom_line geom_segment geom_hline geom_tile
#' @importFrom ggplot2 labs theme_classic theme element_blank element_text
#' @importFrom ggplot2 coord_cartesian scale_fill_gradient2 scale_x_continuous
#' @importFrom ggplot2 scale_y_continuous guides guide_colorbar margin unit
#' @importFrom patchwork plot_layout
#' @importFrom scales pretty_breaks
#' @examples
#' \dontrun{
#' # Assuming you have plot_data from fgsea::plotEnrichmentData
#' plot <- plotRunningEnrichmentScore(plot_data, c(-2, 2), "CD4", "red")
#' }
plotRunningEnrichmentScore <- function(plot_data, stat_limits, celltype, color = "black") {
  
  # Main enrichment score plot with properly positioned gene hits
  main_plot <- with(plot_data, {
    # Get plot limits for proper tick positioning
    y_min <- min(curve$ES) - abs(min(curve$ES)) * 0.1 - 0.07
    y_max <- max(curve$ES) + abs(max(curve$ES)) * 0.1
    
    # Pretty cell type labels
    celltype_label <- switch(celltype,
      "CD4" = expression("CD4"^"+"~" T"),
      "CD8" = expression("CD8"^"+"~" T"),
      "CD19" = "B",
      celltype
    )
    
    ggplot() +
      # Enrichment score curve
      geom_line(data = curve, aes(x = rank, y = ES), 
                color = color, size = 1.4) +
      
      # Gene hit ticks - positioned at bottom of plot area
      geom_segment(data = ticks, 
                   aes(x = rank, y = y_min - (y_max - y_min) * 0.04, 
                       xend = rank, yend = y_min + (y_max - y_min) * 0.05), 
                   color = "black", size = 0.3) +
      
      # Reference line
      geom_hline(yintercept = 0, color = "black", size = 0.5, 
                 linetype = "dashed", alpha = 0.7) +
      
      # Styling
      labs(y = "Enrichment Score", x = NULL, title = celltype_label) +
      theme_classic() +
      theme(
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        plot.margin = margin(5, 5, 0, 5),
        panel.grid = element_blank(),
        plot.title = element_text(size = 16, hjust = 0.5),
        axis.title.y = element_text(size = 16),
        axis.text.y = element_text(size = 12) 
      ) +
      coord_cartesian(ylim = c(y_min, y_max)) +
      scale_y_continuous(breaks = pretty_breaks(n = 5))
  })
  
  # Bottom panel - ranked statistics heatmap
  stats_heatmap <- with(plot_data, {
    # Create bins for smoother visualization
    n_bins <- min(50, nrow(stats))
    stats_binned <- stats[seq(1, nrow(stats), length.out = n_bins), ]
    
    ggplot(stats_binned, aes(x = rank, y = 1)) +
      geom_tile(aes(fill = stat), height = 1) +
      scale_fill_gradient2(
        low = "blue", 
        mid = "white", 
        high = "red",
        midpoint = 0,
        limits = stat_limits,
        name = "Ranked\\nStatistic"
      ) +
      theme_classic() +
      theme(
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.y = element_blank(),
        plot.margin = margin(0, 5, 5, 5),
        legend.position = "none",
        legend.key.size = unit(0.4, "cm"),
        axis.title.x = element_text(size = 16),
        axis.text.x = element_text(size = 12)
      ) +
      labs(x = "Rank in Ordered Candidate DMRs") +
      scale_x_continuous(breaks = pretty_breaks(n = 6)) +
      guides(fill = guide_colorbar(barwidth = 0.8, barheight = 3))
  })
  
  # Combine with appropriate height ratio
  final_plot <- main_plot / stats_heatmap + 
    plot_layout(heights = c(7, 1))
  
  return(final_plot)
}

#' Create Multiple Running Enrichment Score Plots
#'
#' This function creates multiple running enrichment score plots for different
#' cell types and comparisons, with a shared color scale.
#'
#' @param regregsea_results List of RegRegSEA results
#' @param rankings List of ranked statistics for each cell type
#' @param tf_name Character string specifying transcription factor name
#' @param celltypes Named list of cell types for each comparison
#' @param colors Named vector of colors for each comparison
#' @return List containing combined plot and legend
#' @export
#' @importFrom fgsea plotEnrichmentData
#' @importFrom ggplot2 ggplot theme_void theme guides guide_colorbar
#' @importFrom ggplot2 scale_fill_gradient2 geom_tile aes
#' @importFrom patchwork wrap_plots plot_layout
#' @importFrom cowplot get_legend
#' @examples
#' \dontrun{
#' plots <- createMultipleRunningESPlots(results, rankings, "SUZ12", celltypes, colors)
#' }
createMultipleRunningESPlots <- function(regregsea_results, rankings, tf_name, 
                                        celltypes, colors) {
  
  # Calculate global color scale limits
  all_rankings <- unlist(rankings)
  global_limits <- c(min(all_rankings), max(all_rankings))
  
  # Create plots for each comparison and cell type
  all_plots <- list()
  
  for (comparison in names(celltypes)) {
    for (celltype in celltypes[[comparison]]) {
      # Get combined region set for this TF
      tf_results <- regregsea_results[[comparison]][[celltype]]
      tf_results <- tf_results[grep(tf_name, tf_results$antibody), ]
      
      if (nrow(tf_results) > 0) {
        # Create plot data
        plot_data <- plotEnrichmentData(
          pathway = tf_results$pathway[1],  # Use first matching pathway
          stats = rankings[[paste(celltype, comparison, sep = "_")]]
        )
        
        # Create plot
        plot <- plotRunningEnrichmentScore(
          plot_data, 
          global_limits, 
          celltype, 
          color = colors[comparison]
        )
        
        all_plots[[paste(comparison, celltype, sep = "_")]] <- plot
      }
    }
  }
  
  # Create shared legend
  legend_plot <- ggplot(data.frame(
    x = 1:100, 
    y = seq(global_limits[1], global_limits[2], length.out = 100)
  )) +
    geom_tile(aes(x = x, y = 1, fill = y)) +
    scale_fill_gradient2(
      low = "blue", mid = "white", high = "red",
      midpoint = 0, limits = global_limits,
      name = expression(atop("Ranked Statistic", Delta*beta%*%"-log"[10]*"(pval)"))
    ) +
    theme_void() +
    theme(
      legend.position = "right",
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 10)
    ) +
    guides(fill = guide_colorbar(barwidth = 1, barheight = 4))
  
  # Extract legend
  legend_only <- get_legend(legend_plot)
  
  # Combine plots
  final_plot <- wrap_plots(all_plots, ncol = 2) + 
    plot_layout(guides = "collect")
  
  return(list(plot = final_plot, legend = legend_only))
}
