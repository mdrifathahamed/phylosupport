#' Summarize and Visualize Node Support in Phylogenetic Trees
#' Categorizes internal nodes by their support values into three tiers
#' (high, mid, low) based on user-defined thresholds. Optionally plots
#' the tree with nodes colored by support tier.
#' @param A phylogenetic tree of class \code{\link[ape]{phylo}} or s3 class
#' Must contain numeric node labels representing support values.
#' @param threshold_high threshold_high Numeric (0-100). Nodes at or above this value
#' are classified as high support. Default is 95.
#' @param threshold_low Numeric (0-100). Nodes below this value are
#' classified as low support. Nodes between \code{threshold_low} and
#' \code{threshold_high} are mid support. Default is 70.
#' @param plot If TRUE, plots the tree with nodes colored by
#'  support tier. Requires an active graphics device. Default is TRUE.
#' @param colors  Named character vector with three elements: \code{high},
#' @param cex Numeric. Size of node point symbols when plotting.
#' Default is 1.2.
#' @param return_data Logical. If TRUE, returns a data frame with one
#'   row per internal node. Default is TRUE.
#'
#' @returns
#' @export
#'
#' @examples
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

    ntip   <- ape::Ntip(tree)
    nnodes <- tree$Nnode
    node_ids <- (ntip + 1):(ntip + nnodes)
    labels <- tree$node.label

    # Handle missing node labels entirely
    if (is.null(labels) || length(labels) == 0) {
      stop("'tree' has no node labels (tree$node.label is NULL).\n",
           "  Node labels contain support values such as bootstrap scores.\n",
           "  Check that your tree file contains support values.")
    }

    # Pad if shorter than Nnode
    if (length(labels) < nnodes) {
      warning("tree has ", nnodes, " internal nodes but only ",
              length(labels), " node labels. Missing labels treated as NA.")
      labels <- c(labels, rep(NA_character_, nnodes - length(labels)))
    }

    # Parse ASTRAL slash format — take first value
    labels_parsed <- sapply(strsplit(as.character(labels), "/"),
                            function(x) x[1])

    # Convert to numeric
    support <- suppressWarnings(as.numeric(labels_parsed))

    # Warn about unparseable labels
    n_bad <- sum(is.na(support) & !is.na(labels) & nzchar(labels))
    if (n_bad > 0)
      warning(n_bad, " node label(s) could not be converted to numbers ",
              "and are treated as missing.\n",
              "  Examples: ",
              paste(head(labels[is.na(support) &
                                  !is.na(labels) &
                                  nzchar(labels)], 3),
                    collapse=", "))

    # Detect scale: posterior probabilities (0-1) vs bootstrap (0-100)
    non_na <- support[!is.na(support)]
    if (length(non_na) > 0 && max(non_na) <= 1.0) {
      support  <- support * 100
      message("Note: support values appear to be on a 0-1 scale ",
              "(posterior probabilities). Scaled to 0-100.")
    }

    # ── 3. Classify into tiers ──────────────────────────────────────────

    tier <- dplyr::case_when(
      is.na(support)              ~ "missing",
      support >= threshold_high   ~ "high",
      support >= threshold_low    ~ "mid",
      TRUE                        ~ "low"
    )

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
      "  Mid   (", threshold_low, " to ", threshold_high - 1, ")  : ",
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
      node_colors <- colors[tier]
      node_colors[is.na(node_colors)] <- "grey90"  # fallback for missing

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
