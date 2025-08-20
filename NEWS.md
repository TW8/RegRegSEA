# RegRegSEA 1.0.0

## Initial Release

- Initial implementation of RegRegSEA (Regulatory Region Set Enrichment Analysis)
- Core functions for DMR enrichment analysis using LOLA databases
- Visualization tools for running enrichment score plots
- Support for parallel processing
- Integration with fgsea for gene set enrichment analysis
- Comprehensive documentation and examples

### Functions Added

- `prepareLolaDatabase()`: Load and process LOLA databases
- `createDMRRankings()`: Create ranked vectors from DMR data
- `runRegRegSEA()`: Main enrichment analysis function
- `plotRunningEnrichmentScore()`: Create running enrichment score plots
- `createMultipleRunningESPlots()`: Create multiple comparison plots

### Features

- CRAN-ready package structure
- Comprehensive documentation with roxygen2
- Example data and vignettes
- MIT license
- Support for Bioconductor packages (GenomicRanges, LOLA)
- Integration with tidyverse (dplyr) and ggplot2 for data manipulation and visualization