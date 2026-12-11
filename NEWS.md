# graphlayouts 1.3.1

* replaced functions deprecated in igraph and removed in igraph 3.0.0 (#112). Requires igraph >= 2.1.0

# graphlayouts 1.3.0

## New features

* added `layout_with_spx()` and `layout_igraph_spx()`, a stress layout with an additional penalty for edge crossings ("Stress-Plus-X", Devkota et al. 2019) (#79)
* `layout_with_sparse_stress()` supports edge weights (interpreted as edge lengths, as in `layout_with_stress()`)
* `layout_with_pmds()` and `layout_with_sparse_stress()` support disconnected graphs (new argument `bbox`)
* `layout_with_sparse_stress()` gains a `tol` argument and stops when the stress converges

## Changes in layout results

* `layout_as_backbone()`: fixed the max-prefix Jaccard reweighting, which ignored each node's top-ranked neighbour and produced wrong edge weights. Backbones and backbone layouts differ from earlier versions. `backbone` edge ids are returned as integers
* `layout_with_centrality()`: the radial constraint was weighted n-1 times too strongly during optimization. Layouts differ from earlier versions
* `layout_with_sparse_stress()`: the old stopping rule ignored nodes with negative coordinates and usually ran all `iter` iterations. The layout is now centred at the origin
* `layout_with_pmds()` and `layout_with_sparse_stress()` sample pivots with a fixed seed, so layouts are reproducible; the user's RNG state is restored
* the initial MDS layout of small graphs (n <= 100) in stress layouts now uses the weighted distances

## Bug fixes

* fixed `layout_with_fixed_coords()`, which moved the fixed coordinates and never updated the free ones
* stress layouts give an informative error for zero edge weights instead of returning `NaN` coordinates
* fixed a spurious warning for stress layouts of graphs with two nodes
* fixed the `layout_igraph_*()` functions failing for graphs without vertex attributes
* `layout_igraph_pmds()` now passes `D` on to `layout_with_pmds()`
* `draw_circle()` and `annotate_circle()` no longer use the deprecated `ggplot2::aes_()`, which triggered deprecation warnings (#103)
* `layout_with_sparse_stress()` no longer triggers igraph's `as_adj()` deprecation warning

## Performance

* stress majorization is 2-6x faster: all stress layouts now share one C++ kernel that reads matrices in memory order and computes stress during the update step
* `layout_with_sparse_stress()` is much faster on large graphs: computing the pivot weights is no longer quadratic in the number of nodes (100,000 nodes: 55s -> 1.6s)
* `layout_as_backbone()` is considerably faster: neighbour ranking and the union of maximum spanning trees are now computed in C++

## Dependencies

* graphlayouts no longer depends on RcppArmadillo

# graphlayouts 1.2.5

* added `layout_as_tree_unrooted()` for unrooted tree/phylogeny layouts with equal-angle, equal-daylight, and patristic-stress algorithms (#102)

# graphlayouts 1.2.4

* fixed a bug where `weights = NA` did not ignore the `weight` edge attribute for connected graphs in stress layouts (#101)

# graphlayouts 1.2.3

* use air formatter
* refactoring C++ code regarding stress majorization

# graphlayouts 1.2.2

* fixed a bug in multilevel layouts that prevented proper handling of layouts in lists

# graphlayouts 1.2.1

* moves oaqc back to suggested packages and removed ported code

# graphlayouts 1.2.0

* ported relevant code from archived R package oaqc (#83)
* fixed igraph deprecation warnings and require igraph >= 2.0.0 
* removed vignette and point to tutorial
* removed dependency of ggraph

# graphlayouts 1.1.1

* fixed bug in disconnected layouts #80

# graphlayouts 1.1.0

* `layout_with_constrained_stress()` and `layout_with_constrained_stress3D()`
  work for disconnected graphs
* internal code refactoring
* added `layout_as_metromap()`
* added `layout_with_fixed_coords()`
* removed deprecated igraph calls

# graphlayouts 1.0.2

* fixed bug with weighted disconnected graphs (#71) h/t @gi0na 

# graphlayouts 1.0.1

* removed the use of `%u%` (#70)

# graphlayouts 1.0.0

* added install of oaqc to readme(#52)
* fixed grammar in Description (#53)
* made dynamic layout example reproducible (#54)
* replaced 1:length with seq_along (#55)
* added contributing guide (#56)
* added more tests (#60)

# graphlayouts 0.8.4

* added more unit tests
* added package level description

# graphlayouts 0.8.3

* fixed error for disconnected graphs with an explicit weights vector (#47)
* added proper citation

# graphlayouts 0.8.2

* fixed error for very large graphs (#45)
* added `layout_with_focus_group()` and `layout_with_centrality_group()` (#46)

# graphlayouts 0.8.1

* added warning in `layout_as_backbone()` if graph is disconnected and contains isolates

# graphlayouts 0.8.0

* added `layout_with_umap()`

# graphlayouts 0.7.2

* fixed description of `bbox` in `layout_with_stress`
* fixed bug in `layout_with_stress3D` which only produced a 2D layout

# graphlayouts 0.7.1

* restoring old seed after using stress layout

# graphlayouts 0.7.0

* added `layout_as_multilevel()` for multilevel networks
* added `layout_with_stress3D()` and `layout_with_constrained_stress3D()` for 3D layouts
* fixed  crash in `layout_as_backbone()` when the graph has loops (#32)

# graphlayouts 0.6.0

* added `layout_with_constrained_stress()`
* added fixed random seed for stress (stress is deterministic and produces same layout up to translation/rotation)
* speedup of `layout_with_sparse_stress()` and `layout_with_pmds()` by "smarter" distance calculation
* speedup of `layout_with_sparse_stress()` by using precomputed distances in `layout_with_pmds()`
* speedup of `layout_with_stress()` by dynamically switching to `layout_with_pmds()` during initialisation for large graphs


# graphlayouts 0.5.0

* **BREAKING CHANGE**: removed `qgraph()`. Now part of `ggraph`.
* **POSSIBLE BREAKING CHANGE**: `layout_with_focus()` now also returns the distance to the focus node
* changed filenames (doesn't have any effect on functionality)
* added `layout_as_dynamic()` for longitudinal network data
* removed `gbp`and `scales` dependency and moved `oaqc` to suggest
* edge weights are now supported in `layout_with_stress()` and `layout_with_focus()`
* added `layout_with_pmds()` (Pivot MDS for large graphs)
* added `layout_with_sparse_stress()` ("stress for large graphs")

# graphlayouts 0.2.0

* added checks for multiple and directed edges in `layout_as_backbone()`
* faster implementation of reweighting for `layout_as_backbone()`
* minor bug fixes in "stress" calculation

# graphlayouts 0.1.0

* added more examples and documentation

# graphlayouts 0.0.5.9000

* changed name from `smglr` to `graphlayouts` (sorry)
* added `layout_with_eigen()`
* layouts can now be used directly in ggraph, e.g. `ggraph(g,layout="stress")+...`
* added documentation, examples and references

# smglr 0.0.4.9000

* added `layout_with_centrality()`
* added `layout_with_focus()`
* added `reorder_edges()` to reorder an edgelist to control the order of plotting edges

# smglr 0.0.3.9000

* added `layout_as_backbone()`

# smglr 0.0.2.9000

* added functions to rotate/mirror layouts
* `stress_majorization()` is now deprecated. Use `layout_with_stress()` instead

# smglr 0.0.1.9000

* added support for unconnected networks via external library

# smglr 0.0.0.9000

* added a `NEWS.md` file to track changes to the package.
* basic implementation


