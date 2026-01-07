#' Sequence Alignment
#'
#' Performs sequence alignment on two sequences by a user specified alignment method.
#' Supports both global alignment (Needleman-Wunsch) and local alignment (Smith-Waterman).
#'
#' @details
#' For \code{method = "smith-waterman"}, this package is designed for the common case where the target
#' sequence is much longer than the query (\eqn{n \gg m}). Key optimizations include:
#' \itemize{
#'   \item A C++/Rcpp implementation of the dynamic programming (DP) core to reduce overhead.
#'   \item Column-wise DP with only two numeric DP columns kept in memory when you request a single
#'     deterministic traceback (\code{backtrace = "one"}) and do not request the full score matrix
#'     (\code{return_value_mat = FALSE}). This reduces DP numeric memory from \eqn{O(mn)} to \eqn{O(m)}.
#'   \item When enumerating multiple optimal paths (\code{backtrace = "all"}), ties are represented with a
#'     predecessor bitmask and paths are generated with a bounded DFS capped by \code{max_paths} to limit
#'     combinatorial explosion.
#' }
#'
#' @param seq1 First sequence to align.
#' @param seq2 Second sequence to align.
#' @param d Gap penalty, should be negative.
#' @param mismatch Mismatch penalty, should be negative.
#' @param match Match score, should be positive.
#' @param method Name of alignment algorithm. Options: "needleman" for global alignment,
#'   "smith-waterman" for local alignment (optimized for n >> m cases).
#' @param ... Additional algorithm-specific parameters passed as a named list or individual arguments:
#'   \describe{
#'     \item{return_value_mat}{Logical; whether to compute and return the full value matrix 
#'       for visualization (default: TRUE for smith-waterman, TRUE for needleman). 
#'       Set to FALSE to reduce memory usage when \code{backtrace = "one"} and plotting is not needed.
#'       Note: \code{backtrace = "all"} requires the full score matrix to enumerate paths.}
#'     \item{backtrace}{Character; either "one" for a single deterministic backtrace or
#'       "all" to enumerate all possible backtraces (default: "all" for smith-waterman, 
#'       "one" for needleman). Note: "all" may be expensive for large inputs.}
#'     \item{max_paths}{Integer; when backtrace="all", this caps the number of enumerated
#'       backtrace paths returned (default: 100). Use smaller values for large inputs 
#'       to avoid exponential blowup.}
#'   }
#'
#' @return Object of class \code{alignment} representing the alignment result.
#' This object can be utilized with the \code{\link{plot.alignment}} function to visualize
#' the alignment matrix and the \code{\link{print.alignment}} function to display alignments
#' in the console.
#'
#' @references
#' For more details on the Needleman-Wunsch algorithm, see the \href{https://en.wikipedia.org/wiki/Needleman-Wunsch_algorithm}{wikipedia page}.
#' For more details on the Smith-Waterman algorithm, see the \href{https://en.wikipedia.org/wiki/Smith-Waterman_algorithm}{wikipedia page}.
#'
#' @examples
#' seq1 <- "GCATGCG"
#' seq2 <- "GATTACA"
#' # Run the Needleman-Wunsch algorithm (global alignment)
#' align_sequences(seq1, seq2, d = -1, mismatch = -1, match = 1, method = "needleman")
#'
#' # Run the Smith-Waterman algorithm (local alignment) in a fast n >> m setting.
#' # Here seq1 is a short query (m) and seq2 is a longer target (n).
#' seq1 <- "ACGTACGT"  # m = 8
#' seq2 <- paste0(rep("TTTACGTACGTA", 10), collapse = "")  # n = 120 (n >> m)
#' align_sequences(
#'   seq1, seq2,
#'   d = -1, mismatch = -1, match = 2,
#'   method = "smith-waterman",
#'   backtrace = "one",
#'   return_value_mat = FALSE,
#'   max_paths = 1
#' )
#'
#' @export
#'
align_sequences <- function(seq1, seq2, d, mismatch, match, method = "needleman", ...) {
  # Extract additional parameters from ...
  args <- list(...)
  
  test_input <- function(value, type, name) {
    if ((type == "numeric" && (!is.numeric(value) || length(value) != 1)) ||
        (type == "character" && (!is.character(value) || length(value) != 1))) {
      stop(paste(name, "must be a single", type))
    }
  }

  # Test input
  test_input(seq1, "character", "seq1")
  test_input(seq2, "character", "seq2")
  test_input(d, "numeric", "d")
  test_input(mismatch, "numeric", "mismatch")
  test_input(match, "numeric", "match")

  # Check if d or mismatch is larger than 0 and match is larger than 1
  if (d > 0) warning("d (gap penalty) should be less than or equal to 0.")
  if (mismatch > 0) warning("mismatch (penalty) should be less than or equal to 0.")
  if (match < 0) warning("match (score) should be greater than or equal to 0.")

  if (method == "needleman") {
    align_data <- needleman(seq1, seq2, d, mismatch, match)
  } else if (method == "smith-waterman") {
    # Extract Smith-Waterman specific parameters with defaults
    return_value_mat <- if (!is.null(args$return_value_mat)) args$return_value_mat else TRUE
    backtrace <- if (!is.null(args$backtrace)) args$backtrace else "all"
    max_paths <- if (!is.null(args$max_paths)) as.integer(args$max_paths) else 100L
    
    # Validate parameters
    if (!is.logical(return_value_mat)) {
      stop("return_value_mat must be a logical value (TRUE/FALSE)")
    }
    if (!backtrace %in% c("one", "all")) {
      stop("backtrace must be either 'one' or 'all'")
    }
    if (is.na(max_paths) || max_paths < 1L) {
      stop("max_paths must be a positive integer")
    }
    
    # Call the C++ optimized Smith-Waterman algorithm with user-specified parameters
    align_data <- smith_waterman(seq1, seq2, 
                                 match = match, 
                                 mismatch = mismatch, 
                                 gap = d,
                                 return_value_mat = return_value_mat, 
                                 backtrace = backtrace, 
                                 max_paths = max_paths)
  } else {
    stop("Invalid alignment algorithm, currently supported: 'needleman', 'smith-waterman'")
  }

  # Always return objects with class 'alignment' so the package's
  # `plot.alignment` implementation is consistently used for plotting.
  class(align_data) <- "alignment"
  return(align_data)
}
