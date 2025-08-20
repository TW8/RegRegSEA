# RegRegSEA: Regulatory Region Set Enrichment Analysis

RegRegSEA is an R package for performing regulatory region set enrichment analysis on differential methylation regions (DMRs) using transcription factor binding site databases.

## Installation

```r
# Install from GitHub (once uploaded)
# devtools::install_github("example/RegRegSEA")

# Or install locally
devtools::install_local("path/to/RegRegSEA")
```

## Features

- **Regulatory Region Enrichment**: Analyze DMRs for enrichment in transcription factor binding sites
- **LOLA Database Integration**: Works with LOLA core and extended databases
- **Visualization Tools**: Create running enrichment score plots
- **Parallel Processing**: Support for multi-core processing
- **Flexible Input**: Accepts GenomicRanges objects with methylation data

## Quick Start

```r
library(RegRegSEA)

# Prepare LOLA database
lola_db <- prepareLolaDatabase(
  lola_core_path = "path/to/lola/core",
  lola_ext_path = "path/to/lola/ext"
)

# Run RegRegSEA analysis
results <- runRegRegSEA(
  dmrs = your_dmr_list,
  lola_db = lola_db,
  nPermSimple = 10000,
  nproc = 4
)

# Create visualization
plot <- plotRunningEnrichmentScore(
  plot_data = results$plot_data,
  stat_limits = c(-2, 2),
  celltype = "CD4",
  color = "red"
)
```

## Input Data Format

DMRs should be provided as a list of GenomicRanges objects with metadata columns:
- `pval`: P-values for differential methylation
- `beta`: Beta differences (effect sizes)

## Citation

If you use RegRegSEA in your research, please cite:

[Citation information to be added]

## License

MIT License - see LICENSE file for details.