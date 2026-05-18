#' Parse Node Support Labels from a Phylogenetic Tree
#'
#'
#' Extracts and parses the node labels stored in a `phylo` object's
#' `$node.label` vector into a tidy data frame. Handles three common
#' formats: single-value bootstrap proportions or posterior probabilities,
#' and the slash-separated format used by ASTRAL, which stores two support
#' values per node (e.g. `"0.98/95"`).
#'
#'
#' @param tree A phylogenetic tree of class \code{"phylo"} (from the \code{ape} package).
#'   The \code{node.label} element can be \code{NULL}, partially populated, or
#'   contain a mix of the supported formatting styles.
#'
#' @param round An integer specifying the number of decimal places, or \code{NULL}.
#'   If an integer is supplied, both support columns are rounded using
#'   \code{\link[base]{round}}. Defaults to \code{NULL}, performing no rounding.
#'
#' @return A data frame with \code{tree$Nnode} rows and two columns:
#' \describe{
#'   \item{\code{support_1}}{Numeric. The first (or only) support value for
#'     each internal node. \code{NA} if the label is missing or empty.}
#'   \item{\code{support_2}}{Numeric. The second support value, present only
#'     in slash-separated formats (e.g., ASTRAL). \code{NA} for all other formats.}
#' }
#' Rows correspond exactly to the internal nodes in the order they appear in
#' \code{tree$node.label}.
#'
#' @export
#'
#' @examples
#'
#' library(ape)
#'
#' # --- Example 1: IQ-TREE bootstrap values (single number per node)
#' set.seed(1)
#' tree <- rtree(5)
#' tree$node.label <- c("100", "95", "72", "88")
#'
#' get_node_support(tree)
#'
#' # --- Example 2: ASTRAL slash format (two numbers per node)
#' tree$node.label <- c("1/100", "0.98/95", "0.72/72", "0.88/88")
#'
#' get_node_support(tree)
#'
#' # --- Example 3: Tree with no node labels (all NA returned)
#' tree$node.label <- NULL
#'
#' get_node_support(tree)
#'
#' # --- Example 4: Round to 2 decimal places
#' tree$node.label <- c("0.9812", "0.7653", "0.5001", "0.9999")
#'
#' get_node_support(tree, round = 2)
get_node_support <- function(tree, round = NULL) {
  # ---- Input validation -------------------------------------------------------
  # Check 1: is tree actually a tree?
  if (!inherits(tree, "phylo")) {
    stop(
      "`tree` must be a phylogenetic tree of class \"phylo\".",
      call. = FALSE
    )
  }
  # Check 2: is round a valid number?
  if (!is.null(round) && (!is.numeric(round) || length(round) != 1)) {
    stop(
      "`round` must be a single integer or NULL.",
      call. = FALSE
    )
  }

  # ---- Extract labels ---------------------------------------------------------

  lbl <- tree$node.label

  # No labels at all — return a data frame of NAs, one row per internal node
  if (is.null(lbl)) {
    return(
      data.frame(
        support_1 = rep(NA_real_, ape::Nnode(tree)),
        support_2 = rep(NA_real_, ape::Nnode(tree))
      )
    )
  }

  # Pad with NA if the label vector is shorter than the number of internal nodes
  # (can happen when the root label is omitted)
  if (length(lbl) < ape::Nnode(tree)) {
    lbl <- c(lbl, rep(NA_character_, ape::Nnode(tree) - length(lbl)))
  }

  # ---- Parse labels -----------------------------------------------------------

  # Split each label on "/" — "95" stays as list("95"), "0.98/95" becomes list("0.98", "95")
  spl <- strsplit(lbl, "/", fixed = TRUE)

  # vapply is used instead of sapply for type safety — it always returns numeric(2)
  supp_mat <- t(
    vapply(
      spl, function(x) {
        # Remove empty strings that result from NA or "" labels
        x <- x[nzchar(x) & !is.na(x)]

        if (length(x) == 0) {
          return(c(NA_real_, NA_real_)) # empty or NA label
        }
        if (length(x) == 1) {
          return(c(as.numeric(x[[1]]), NA_real_)) # single value (IQ-TREE / Bayesian)
        }
        as.numeric(x[1:2]) # slash format (ASTRAL)
      },
      numeric(2)
    )
  )

  # ---- Build output data frame ------------------------------------------------

  result <- data.frame(
    support_1 = supp_mat[, 1],
    support_2 = supp_mat[, 2]
  )

  # ---- Optional rounding ------------------------------------------------------

  if (!is.null(round)) {
    result$support_1 <- round(result$support_1, round)
    result$support_2 <- round(result$support_2, round)
  }

  result
}
