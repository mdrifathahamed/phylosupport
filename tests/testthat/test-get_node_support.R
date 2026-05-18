# tests/testthat/test-get_node_support.R

# ---- Helper -----------------------------------------------------------------

# Builds a small tree with no labels — we add labels per test
make_tree <- function(n = 5, seed = 1) {
  set.seed(seed)
  tree <- ape::rtree(n)
  tree$node.label <- NULL
  tree
}

# ---- Input validation -------------------------------------------------------

test_that("stops when tree is not class phylo", {
  expect_error(
    get_node_support("a string"),
    "must be a phylogenetic tree"
  )
})

test_that("stops when tree is a list, not phylo", {
  expect_error(
    get_node_support(list(Nnode = 4)),
    "must be a phylogenetic tree"
  )
})

test_that("stops when round is not a single numeric", {
  tree <- make_tree()
  tree$node.label <- c("95", "72", "88", "91")

  expect_error(get_node_support(tree, round = "two"), "single integer")
  expect_error(get_node_support(tree, round = c(1, 2)), "single integer")
})

# ---- Output structure -------------------------------------------------------

test_that("returns a data frame", {
  tree <- make_tree()
  tree$node.label <- c("95", "72", "88", "91")
  result <- get_node_support(tree)

  expect_s3_class(result, "data.frame")
})

test_that("returned data frame has exactly two columns named support_1 and support_2", {
  tree <- make_tree()
  tree$node.label <- c("95", "72", "88", "91")
  result <- get_node_support(tree)

  expect_named(result, c("support_1", "support_2"))
})

test_that("returned data frame has one row per internal node", {
  tree <- make_tree(n = 5)    # 5-tip tree has 4 internal nodes
  tree$node.label <- c("95", "72", "88", "91")
  result <- get_node_support(tree)

  expect_equal(nrow(result), tree$Nnode)
})

# ---- NULL labels ------------------------------------------------------------

test_that("returns all-NA data frame when node.label is NULL", {
  tree <- make_tree()
  tree$node.label <- NULL
  result <- get_node_support(tree)

  expect_equal(nrow(result), tree$Nnode)
  expect_true(all(is.na(result$support_1)))
  expect_true(all(is.na(result$support_2)))
})

# ---- Single-value format (IQ-TREE / Bayesian) -------------------------------

test_that("parses IQ-TREE bootstrap values into support_1, support_2 is NA", {
  tree <- make_tree()
  tree$node.label <- c("100", "95", "72", "88")
  result <- get_node_support(tree)

  expect_equal(result$support_1, c(100, 95, 72, 88))
  expect_true(all(is.na(result$support_2)))
})

test_that("parses Bayesian posterior probabilities (values 0-1)", {
  tree <- make_tree()
  tree$node.label <- c("1.0", "0.98", "0.72", "0.88")
  result <- get_node_support(tree)

  expect_equal(result$support_1, c(1.0, 0.98, 0.72, 0.88))
  expect_true(all(is.na(result$support_2)))
})

# ---- Slash format (ASTRAL) --------------------------------------------------

test_that("parses ASTRAL slash format into both support columns", {
  tree <- make_tree()
  tree$node.label <- c("1/100", "0.98/95", "0.72/72", "0.88/88")
  result <- get_node_support(tree)

  expect_equal(result$support_1, c(1.00, 0.98, 0.72, 0.88))
  expect_equal(result$support_2, c(100, 95, 72, 88))
})

# ---- Mixed and edge cases ---------------------------------------------------

test_that("handles empty string labels as NA", {
  tree <- make_tree()
  tree$node.label <- c("95", "", "88", "91")
  result <- get_node_support(tree)

  expect_true(is.na(result$support_1[2]))
})

test_that("pads label vector with NA when shorter than Nnode", {
  tree <- make_tree()           # 4 internal nodes
  tree$node.label <- c("95")   # only one label — happens when root is unlabelled
  result <- get_node_support(tree)

  expect_equal(nrow(result), tree$Nnode)
  expect_equal(result$support_1[1], 95)
  expect_true(all(is.na(result$support_1[2:4])))
})

# ---- Rounding ---------------------------------------------------------------

test_that("round argument rounds support_1 correctly", {
  tree <- make_tree()
  tree$node.label <- c("0.9812", "0.7653", "0.5001", "0.9999")
  result <- get_node_support(tree, round = 2)

  expect_equal(result$support_1, c(0.98, 0.77, 0.50, 1.00))
})

test_that("round = NULL leaves values unrounded", {
  tree <- make_tree()
  tree$node.label <- c("0.9812", "0.7653")
  # pad to Nnode
  tree$node.label <- c(tree$node.label,
                       rep(NA_character_, tree$Nnode - length(tree$node.label)))
  result <- get_node_support(tree, round = NULL)

  expect_equal(result$support_1[1], 0.9812)
})
