
# phylosupport

A practice R package for the phylorug MSc project. Tarasov Lab, LUOMUS,
University of Helsinki.

## What it does

`get_node_support()` parses the node labels of a `phylo` tree object
into a tidy data frame. It handles three real-world support value
formats:

- IQ-TREE bootstrap proportions (`"95"`)
- Bayesian posterior probabilities (`"0.98"`)
- ASTRAL local posterior slash format (`"0.98/95"`)

## Installation

``` r
devtools::install_github("YOUR_GITHUB_USERNAME/phylosupport")
```

## Example

``` r
library(phylosupport)
library(ape)

set.seed(1)
tree <- rtree(10)

# IQ-TREE style
tree$node.label <- sample(50:100, tree$Nnode, replace = TRUE)
tree$node.label <- as.character(tree$node.label)
get_node_support(tree)

# ASTRAL style
tree$node.label <- paste0(
  round(runif(tree$Nnode, 0.5, 1), 2), "/",
  sample(50:100, tree$Nnode, replace = TRUE)
)
get_node_support(tree)
```
