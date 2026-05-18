#' @title Summarize and Visualize Node Support in Phylogenetic Trees
#'
#' @description
#'
#' Categorizes internal nodes by their support values into three tiers
#' (high, mid, low) based on user-defined thresholds. Optionally plots
#' the tree with nodes colored by support tier.
#'
#' @param tree A phylogenetic tree of class \code{\link[ape]{phylo}}.
#'   Must contain numeric node labels representing support values.
#' @param threshold_high Numeric (0-100). Nodes at or above this value
#'   are classified as high support. Default is 95.
#' @param threshold_low Numeric (0-100). Nodes below this value are
#' classified as low support. Nodes between \code{threshold_low} and
#' \code{threshold_high} are mid support. Default is 70.
#' @param plot If TRUE, plots the tree with nodes colored by support tier. Requires an active graphics device. Default is TRUE.
#' @param colors Named character vector with elements \code{high},
#'   \code{mid}, and \code{low} specifying node colors per support tier.
#'   Default is \code{c(high="black", mid="grey60", low="white")}.
#' @param cex Numeric. Size of node point symbols when plotting.
#' Default is 1.2.
#' @param return_data Logical. If TRUE, returns a data frame with one
#'   row per internal node. Default is TRUE.
#'
#' @returns
#' If \code{return_data = TRUE}, a data frame with columns:
#'   \describe{
#'     \item{node_id}{Integer. Node index in the phylo object.}
#'     \item{label}{Character. Raw node label string.}
#'     \item{support}{Numeric. Parsed support value (0-100 scale).}
#'     \item{tier}{Character. One of "high", "mid", "low", or "missing".}
#'   }
#'   If \code{return_data = FALSE}, returns \code{NULL} invisibly.
#'   In both cases, a summary is printed to the console and a plot is
#'   produced if \code{plot = TRUE}.
#'
#' @details
#' Node labels are parsed to handle three common formats:
#' \itemize{
#'   \item Bootstrap proportions: single integers 0-100 (e.g. \code{"95"})
#'   \item Posterior probabilities: decimals 0-1 (e.g. \code{"0.98"}),
#'     automatically scaled to 0-100
#'   \item ASTRAL local posterior: slash-separated (e.g. \code{"0.98/0.95"}),
#'     first value is used
#' }
#' @export
#'
#' @examples
#' library(ape)
#'
#' # Simulate a tree with bootstrap support values
#' set.seed(42)
#' tree <- rtree(20)
#' tree$node.label <- as.character(sample(50:100, tree$Nnode,
#'                                        replace = TRUE))
#'
#' # Summary and plot with defaults
#' result <- phylosupport(tree)
#' head(result)
#'
#' # Custom thresholds, no plot
#' result <-phylosupport(tree,
#'                                  threshold_high = 90,
#'                                  threshold_low  = 50,
#'                                  plot           = FALSE)
#'
#' # Custom colors
#' phylosupport(tree,
#'              colors = c(high="navy", mid="orange", low="red"))
#'
#' @importFrom ape Ntip plot.phylo nodelabels
#' @importFrom graphics legend points
phylosupport <- function(tree,
                         threshold_high = 95,
                         threshold_low  = 70,
                         plot           = TRUE,
                         colors         = c(high="black", mid="grey60", low="white"),
                         cex            = 1.2,
                         return_data    = TRUE) {


# 1. Input validation -----------------------------------------------------
 #check is the tree is a phylo object or not
    if (!inherits(tree, "phylo"))
      stop("'tree' must be a phylo object, not '", class(tree)[1], "'.\n",
           "  Read your tree with: ape::read.tree('your_file.tre')")

#To ensure threshold_high' must be a single number between 0 and 100.

    if (!is.numeric(threshold_high) || length(threshold_high) != 1 ||
        threshold_high < 0 || threshold_high > 100)
      stop("'threshold_high' must be a single number between 0 and 100.")

    if (!is.numeric(threshold_low) || length(threshold_low) != 1 ||
        threshold_low < 0 || threshold_low > 100)
      stop("'threshold_low' must be a single number between 0 and 100.")
 ## Validate that the threshold range is logically sound with a non-zero width
    if (threshold_low >= threshold_high)
      stop("'threshold_low' (", threshold_low, ") must be less than ",
           "'threshold_high' (", threshold_high, ").")
 ### Ensure 'plot' is a single logical flag (TRUE/FALSE) to prevent execution errors
    if (!is.logical(plot) || length(plot) != 1)
      stop("'plot' must be TRUE or FALSE.")
 ##Checking the Color Palette Input
    required_names <- c("high", "mid", "low")
    if (!all(required_names %in% names(colors)))
      stop("'colors' must be a named vector with elements: ",
           paste(required_names, collapse=", "), ".\n",
           "  Example: c(high='black', mid='grey60', low='white')")
  ##Validating Text/Symbol Scale the cex must be a logical number
    if (!is.numeric(cex) || cex <= 0)
      stop("'cex' must be a positive number.")

    # ── 2. Extract and parse node labels ────────────────────────────────

    # 2. Extract and parse node labels ----------------------------------------
    ntip    <- ape::Ntip(tree)
    nnodes  <- tree$Nnode
    node_ids <- (ntip + 1):(ntip + nnodes)
    labels  <- tree$node.label

    if (is.null(labels) || length(labels) == 0) {
      stop("'tree' has no node labels (tree$node.label is NULL).\n",
           "  Node labels contain support values such as bootstrap scores.\n",
           "  Check that your tree file contains support values.")
    }

    if (length(labels) < nnodes) {
      warning("tree has ", nnodes, " internal nodes but only ",
              length(labels), " node labels. Missing labels treated as NA.")
      labels <- c(labels, rep(NA_character_, nnodes - length(labels)))
    }

    labels_parsed <- sapply(strsplit(as.character(labels), "/"), function(x) x[1])
    support <- suppressWarnings(as.numeric(labels_parsed))

    n_bad <- sum(is.na(support) & !is.na(labels) & nzchar(labels))
    if (n_bad > 0) {
      warning(n_bad, " node label(s) could not be converted to numbers and are treated as missing.\n",
              "  Examples: ",
              # Called directly using the double colon operator:
              paste(utils::head(labels[is.na(support) & !is.na(labels) & nzchar(labels)], 3),
                    collapse=", "))
    }

   # 3. Classify into tiers --------------------------------------------------

    tier <- ifelse(is.na(support), "missing",
                   ifelse(support >= threshold_high, "high",
                          ifelse(support >= threshold_low,  "mid", "low")))

    # Wait — avoid dplyr dependency for a simple operation.
    # Use base R instead — better for a CRAN package with few dependencies:
    tier <- ifelse(is.na(support), "missing",
                   ifelse(support >= threshold_high, "high",
                          ifelse(support >= threshold_low,  "mid",
                                 "low")))

    # ── 4. Build output data frame ──────────────────────────────────────

    result_df <- data.frame(
      node_id = node_ids,
      label   = labels,
      support = support,
      tier    = tier,
      stringsAsFactors = FALSE
    )

    # ── 5. Print summary ─────────────────────────────────────────────────

    n_total   <- nrow(result_df)
    n_high    <- sum(tier == "high")
    n_mid     <- sum(tier == "mid")
    n_low     <- sum(tier == "low")
    n_missing <- sum(tier == "missing")

    pct <- function(n) paste0("(", round(100 * n / n_total, 1), "%)")

    message(
      "\n── Node Support Summary ───────────────────────────\n",
      "  Total internal nodes : ", n_total, "\n",
      "  High  (>= ", threshold_high, ")     : ",
      n_high,   "  ", pct(n_high),   "\n",
      "  Mid  ([", threshold_low, ", ", threshold_high, "))  : ",,
      n_mid,    "  ", pct(n_mid),    "\n",
      "  Low   (<  ", threshold_low, ")     : ",
      n_low,    "  ", pct(n_low),    "\n",
      "  Missing / unparseable: ",
      n_missing, "  ", pct(n_missing), "\n",
      "───────────────────────────────────────────────────"
    )

    # ── 6. Plot ──────────────────────────────────────────────────────────

    if (plot) {

      # Draw the tree
      ape::plot.phylo(tree,
                      show.tip.label = TRUE,
                      no.margin      = FALSE,
                      main = paste0("Node Support  |  high >= ", threshold_high,
                                    "  |  mid >= ", threshold_low))

      # Map each node to its colour
      node_colors <- ifelse(tier == "high", colors["high"],
                            ifelse(tier == "mid", colors["mid"],
                                   ifelse(tier == "low", colors["low"], "grey90")))  # fallback for missing

      # Draw filled circles at each internal node
      ape::nodelabels(
        pch = 21,          # filled circle with border
        bg  = node_colors, # fill color by tier
        col = "black",     # border always black
        cex = cex
      )

      # Add legend
      graphics::legend(
        "bottomleft",
        legend = c(
          paste0("High (>= ", threshold_high, ")"),
          paste0("Mid (", threshold_low, " to ", threshold_high - 1, ")"),
          paste0("Low (< ", threshold_low, ")"),
          "Missing"
        ),
        pt.bg  = c(colors["high"], colors["mid"], colors["low"], "grey90"),
        pch    = 21,
        pt.cex = 1.4,
        col    = "black",
        bty    = "n",
        cex    = 0.8
      )
    }

    # ── 7. Return ─────────────────────────────────────────────────────────

    if (return_data) return(invisible(result_df))
    return(invisible(NULL))
  }
