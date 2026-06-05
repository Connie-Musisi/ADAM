# ADAM — Adaptive Differential Abundance Method

An R package for adaptive differential abundance analysis of microbiome data.
Instead of committing to a single test, ADAM evaluates a panel of methods on
labelled pseudo-taxa and selects the one with the best sensitivity under an FDR
constraint.

## Installation

```r
# Bioconductor dependencies
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c(
  "phyloseq", "microbiome", "ALDEx2",
  "ANCOMBC", "DESeq2", "GUniFrac", "ADAPT"
))

# ADAM from source (in the package directory)
devtools::install(".")
```

## Quick start

```r
library(ADAM)

result <- ADAM_main(my_ps, B = 100, seed = 42)

result$best_method       # e.g. "ANCOM-BC2"
result$training_summary  # per-method bootstrap metrics
head(result$test_result) # final DA results
```

## Package structure

```
R/
  ADAM-package.R   — package-level documentation
  helpers.R        — internal helper functions (.safe, .get_otu_mat, ...)
  methods.R        — individual DA test wrappers
  pipeline.R       — core pipeline steps (thresholds → perm_boot → best_method)
  ADAM_main.R      — main entry point
tests/
  testthat/        — unit tests
vignettes/
  getting-started.Rmd
```

## Candidate methods

| Method | R package |
|---|---|
| Wilcoxon (TSS) | base R |
| Wilcoxon (CLR) | microbiome |
| ALDEx2 | ALDEx2 |
| ANCOM-BC2 | ANCOMBC |
| DESeq2 | DESeq2 |
| ZicoSeq | GUniFrac |
| ADAPT | ADAPT |

## Development

```r
# Re-generate documentation
devtools::document()

# Run tests
devtools::test()

# Check the package
devtools::check()
```
