## Update 1.3.0

This release adds a new layout algorithm and fixes several bugs:

* added `layout_with_spx()`, a stress layout with an additional penalty for edge crossings
* `layout_with_sparse_stress()` supports edge weights; `layout_with_pmds()` and `layout_with_sparse_stress()` support disconnected graphs
* fixed bugs in `layout_as_backbone()`, `layout_with_centrality()` and `layout_with_fixed_coords()`
* replaced the deprecated `ggplot2::aes_()` and `igraph::as_adj()`
* faster stress majorization and sparse stress
* the package no longer depends on RcppArmadillo

## R CMD check results

0 errors | 0 warnings | 0 notes

* local macOS 27.2 (aarch64-apple-darwin20), R 4.5.3

## Reverse dependencies

We checked 10 reverse dependencies (9 from CRAN + 1 from Bioconductor), comparing R CMD check results across the CRAN and dev versions of this package.

* We saw 0 new problems
* We failed to check 1 package (CBNplot, its Bioconductor dependencies could not be installed)
