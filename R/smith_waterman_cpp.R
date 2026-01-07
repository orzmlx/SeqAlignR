# Helper function: Perform single deterministic backtrace
backtrace_one <- function(trace_matrix, max_i, max_j, X, Y, m, n, value_mat = NULL) {
  i <- max_i
  j <- max_j
  X_align <- character(0)
  Y_align <- character(0)
  path_loc_matrix <- matrix(FALSE, nrow = m + 1, ncol = n + 1)
  colnames(path_loc_matrix) <- c("GAP", Y)
  rownames(path_loc_matrix) <- c("GAP", X)
  path_loc_matrix[1, 1] <- TRUE
  
  while (i >= 1 && j >= 1) {
    if (i >= 1 && j >= 1) path_loc_matrix[i, j] <- TRUE
    
    # Check if we should stop: reached a cell with value 0
    if (!is.null(value_mat) && value_mat[i, j] == 0) {
      break
    }
    
    trace <- trace_matrix[i, j]
    
    if (trace == 1) {  # diagonal: match/mismatch
      if (i >= 2 && j >= 2) {
        X_align <- c(X[i - 1], X_align)
        Y_align <- c(Y[j - 1], Y_align)
      }
      i <- i - 1
      j <- j - 1
    } else if (trace == 2) {  # up: gap in Y
      if (i >= 2) {
        X_align <- c(X[i - 1], X_align)
        Y_align <- c("-", Y_align)
      }
      i <- i - 1
    } else if (trace == 3) {  # left: gap in X
      if (j >= 2) {
        X_align <- c("-", X_align)
        Y_align <- c(Y[j - 1], Y_align)
      }
      j <- j - 1
    } else {
      # trace == 0: no predecessor, stop here
      break
    }
  }
  
  list(
    X_align = X_align,
    Y_align = Y_align,
    path_loc_matrix = path_loc_matrix,
    alignments_list = list(list(Seq1 = paste(X_align, collapse = ""), 
                                Seq2 = paste(Y_align, collapse = "")))
  )
}

# Helper function: Perform all-paths backtrace using C++
backtrace_all <- function(X, Y, match, mismatch, gap, max_paths, m, n) {
  full_fun <- get0("smith_waterman_full_cpp", mode = "function", 
                   envir = asNamespace("SeqAlignR"), ifnotfound = NULL)
  allow_sourcecpp <- isTRUE(getOption("SeqAlignR.allowSourceCpp", FALSE))
  if (is.null(full_fun) && allow_sourcecpp) {
    full_fun <- get0("smith_waterman_full_cpp", mode = "function", ifnotfound = NULL)
  }
  if (is.null(full_fun)) stop("C++ full function smith_waterman_full_cpp not found")
  
  cpp_full <- full_fun(X, Y, match, mismatch, gap, as.integer(max_paths))
  value_mat <- cpp_full$value_mat
  paths_list <- cpp_full$paths
  max_score <- cpp_full$max_score
  
  path_loc_matrix <- matrix(FALSE, nrow = m + 1, ncol = n + 1)
  colnames(path_loc_matrix) <- c("GAP", Y)
  rownames(path_loc_matrix) <- c("GAP", X)
  
  arrow_lst <- list(
    up = matrix(FALSE, nrow = m + 1, ncol = n + 1),
    left = matrix(FALSE, nrow = m + 1, ncol = n + 1),
    diagonal = matrix(FALSE, nrow = m + 1, ncol = n + 1)
  )
  colnames(arrow_lst$up) <- colnames(arrow_lst$left) <- colnames(arrow_lst$diagonal) <- c("GAP", Y)
  rownames(arrow_lst$up) <- rownames(arrow_lst$left) <- rownames(arrow_lst$diagonal) <- c("GAP", X)
  
  alignments_list <- list()
  
  for (p in seq_along(paths_list)) {
    P <- paths_list[[p]]
    # C++ returns coordinates as loop variables i,j (range 1..m, 1..n)
    # These can be used directly for R sequence indexing X[i], Y[j]
    # But for matrix indexing, need to add 1 (because matrix has GAP row/col at index 1)
    coords <- t(P)  # Don't add 1 here
    x_al <- character(0)
    y_al <- character(0)
    np <- nrow(coords)
    
    for (t in seq_len(np - 1)) {
      curr <- coords[t, ]
      nxt <- coords[t + 1, ]
      rcurr <- curr[1]
      ccurr <- curr[2]
      rnext <- nxt[1]
      cnext <- nxt[2]
      # For path_loc_matrix (which has GAP row/col), add 1
      path_loc_matrix[rcurr + 1, ccurr + 1] <- TRUE
      
      if (rnext == rcurr - 1 && cnext == ccurr - 1) {
        # Use rcurr, ccurr directly as sequence indices
        if (rcurr >= 1 && rcurr <= length(X) && ccurr >= 1 && ccurr <= length(Y)) {
          x_al <- c(X[rcurr], x_al)
          y_al <- c(Y[ccurr], y_al)
        }
        # For arrow_lst (which has GAP row/col), add 1
        arrow_lst$diagonal[rcurr + 1, ccurr + 1] <- TRUE
      } else if (rnext == rcurr - 1 && cnext == ccurr) {
        if (rcurr >= 1 && rcurr <= length(X)) {
          x_al <- c(X[rcurr], x_al)
        }
        y_al <- c("-", y_al)
        arrow_lst$up[rcurr + 1, ccurr + 1] <- TRUE
      } else if (rnext == rcurr && cnext == ccurr - 1) {
        x_al <- c("-", x_al)
        if (ccurr >= 1 && ccurr <= length(Y)) {
          y_al <- c(Y[ccurr], y_al)
        }
        arrow_lst$left[rcurr + 1, ccurr + 1] <- TRUE
      }
    }
    alignments_list[[length(alignments_list) + 1]] <- list(
      Seq1 = paste(x_al, collapse = ""), 
      Seq2 = paste(y_al, collapse = "")
    )
  }
  
  # Compute per-path scores
  path_scores <- numeric(length(paths_list))
  for (p in seq_along(paths_list)) {
    P <- paths_list[[p]]
    coords <- t(P)  # C++ loop variables, use directly as sequence indices
    np <- nrow(coords)
    sc <- 0L
    for (t in seq_len(np - 1)) {
      curr <- coords[t, ]
      nxt <- coords[t + 1, ]
      rcurr <- curr[1]
      ccurr <- curr[2]
      rnext <- nxt[1]
      cnext <- nxt[2]
      
      if (rnext == rcurr - 1 && cnext == ccurr - 1) {
        # rcurr and ccurr are already sequence indices (1..m, 1..n)
        if (rcurr >= 1 && ccurr >= 1 && rcurr <= length(X) && ccurr <= length(Y)) {
          if (X[rcurr] == Y[ccurr]) sc <- sc + match else sc <- sc + mismatch
        }
      } else if (rnext == rcurr - 1 && cnext == ccurr) {
        sc <- sc + gap
      } else if (rnext == rcurr && cnext == ccurr - 1) {
        sc <- sc + gap
      }
    }
    path_scores[p] <- sc
  }
  
  # Set arrow colors
  arrow_col <- list(
    up = matrix("gray", nrow = nrow(arrow_lst$up), ncol = ncol(arrow_lst$up)),
    left = matrix("gray", nrow = nrow(arrow_lst$left), ncol = ncol(arrow_lst$left)),
    diagonal = matrix("gray", nrow = nrow(arrow_lst$diagonal), ncol = ncol(arrow_lst$diagonal))
  )
  colnames(arrow_col$up) <- colnames(arrow_col$left) <- colnames(arrow_col$diagonal) <- c("GAP", Y)
  rownames(arrow_col$up) <- rownames(arrow_col$left) <- rownames(arrow_col$diagonal) <- c("GAP", X)
  
  for (irow in seq_len(nrow(arrow_lst$diagonal))) {
    for (jcol in seq_len(ncol(arrow_lst$diagonal))) {
      if (arrow_lst$diagonal[irow, jcol]) {
        if (rownames(value_mat)[irow] == colnames(value_mat)[jcol]) {
          arrow_col$diagonal[irow, jcol] <- "blue"
        } else {
          arrow_col$diagonal[irow, jcol] <- "red"
        }
      }
      if (arrow_lst$up[irow, jcol]) arrow_col$up[irow, jcol] <- "#52e305"
      if (arrow_lst$left[irow, jcol]) arrow_col$left[irow, jcol] <- "#52e305"
    }
  }
  
  list(
    value_mat = value_mat,
    paths_list = paths_list,
    max_score = max_score,
    arrow_lst = arrow_lst,
    arrow_col = arrow_col,
    path_loc_matrix = path_loc_matrix,
    alignments_list = alignments_list,
    path_scores = path_scores
  )
}

# Helper function: Build arrows for single-path backtrace
build_arrows_one <- function(trace_matrix, max_i, max_j, X, Y, m, n, value_mat = NULL) {
  arrow_lst <- list(
    up = matrix(FALSE, nrow = m + 1, ncol = n + 1),
    left = matrix(FALSE, nrow = m + 1, ncol = n + 1),
    diagonal = matrix(FALSE, nrow = m + 1, ncol = n + 1)
  )
  
  # Mark optimal path arrows
  i <- max_i
  j <- max_j
  while (i >= 1 && j >= 1) {
    # Check if we should stop
    if (!is.null(value_mat) && value_mat[i, j] == 0) break
    
    trace_val <- trace_matrix[i, j]
    if (trace_val == 0) break
    if (trace_val == 1) {
      arrow_lst$diagonal[i, j] <- TRUE
      i <- i - 1
      j <- j - 1
    } else if (trace_val == 2) {
      arrow_lst$up[i, j] <- TRUE
      i <- i - 1
    } else if (trace_val == 3) {
      arrow_lst$left[i, j] <- TRUE
      j <- j - 1
    }
  }
  
  colnames(arrow_lst$up) <- colnames(arrow_lst$left) <- colnames(arrow_lst$diagonal) <- c("GAP", Y)
  rownames(arrow_lst$up) <- rownames(arrow_lst$left) <- rownames(arrow_lst$diagonal) <- c("GAP", X)
  
  # Initialize arrow colors
  arrow_col <- list(
    up = matrix("gray", nrow = nrow(arrow_lst$up), ncol = ncol(arrow_lst$up)),
    left = matrix("gray", nrow = nrow(arrow_lst$left), ncol = ncol(arrow_lst$left)),
    diagonal = matrix("gray", nrow = nrow(arrow_lst$diagonal), ncol = ncol(arrow_lst$diagonal))
  )
  colnames(arrow_col$up) <- colnames(arrow_col$left) <- colnames(arrow_col$diagonal) <- c("GAP", Y)
  rownames(arrow_col$up) <- rownames(arrow_col$left) <- rownames(arrow_col$diagonal) <- c("GAP", X)
  
  # Color arrows on optimal path
  i <- max_i
  j <- max_j
  while (i >= 1 && j >= 1) {
    # Check if we should stop
    if (!is.null(value_mat) && value_mat[i, j] == 0) break
    
    trace_val <- trace_matrix[i, j]
    if (trace_val == 0) break
    if (trace_val == 1) {
      if (X[i - 1] == Y[j - 1]) {
        arrow_col$diagonal[i, j] <- "blue"
      } else {
        arrow_col$diagonal[i, j] <- "red"
      }
      i <- i - 1
      j <- j - 1
    } else if (trace_val == 2) {
      arrow_col$up[i, j] <- "#52e305"
      i <- i - 1
    } else if (trace_val == 3) {
      arrow_col$left[i, j] <- "#52e305"
      j <- j - 1
    }
  }
  
  list(arrow_lst = arrow_lst, arrow_col = arrow_col)
}

# Helper function: Compute match positions in Y
compute_match_positions <- function(backtrace, Y_align, max_j, path_loc_matrix) {
  if (backtrace == "one") {
    if (length(Y_align) > 0) {
      # For backtrace="one", max_j represents the 1-based sequence position
      # after proper index conversion from C++ to R
      end_pos <- max_j
      lenY <- sum(unlist(strsplit(paste(Y_align, collapse = ""), "")) != "-")
      start_pos <- end_pos - lenY + 1
      return(structure(c(start_pos, end_pos), names = c("start", "end")))
    } else {
      return(structure(c(NA, NA), names = c("start", "end")))
    }
  } else {
    coords_loc <- which(path_loc_matrix, arr.ind = TRUE)
    if (is.matrix(coords_loc) && nrow(coords_loc) > 0) {
      start_pos <- min(coords_loc[, 2]) - 1
      end_pos <- max(coords_loc[, 2]) - 1
      return(structure(c(start_pos, end_pos), names = c("start", "end")))
    } else {
      return(structure(c(NA, NA), names = c("start", "end")))
    }
  }
}

#' Smith-Waterman Local Alignment for n >> m Case
#'
#' Performs local sequence alignment using the Smith-Waterman algorithm,
#' optimized for cases where one sequence is much longer than the other (n >> m).
#' This implementation uses C++ (Rcpp) for the computationally intensive loops,
#' providing significant performance improvements.
#'
#' @param X Short sequence (character string or character vector)
#' @param Y Long sequence (character string or character vector)
#' @param match Match score (default: 2)
#' @param mismatch Mismatch penalty (default: -1)
#' @param gap Gap penalty (default: -1)
#' @param return_value_mat Logical, whether to compute and return the full value matrix 
#'   for visualization (default: FALSE to save memory). Set to TRUE for small sequences
#'   when you want to plot with scores displayed.
#' @param backtrace Character; either "one" for a single deterministic backtrace or
#'   "all" to enumerate all possible backtraces (may be expensive). Default is "one".
#' @param max_paths Integer; when `backtrace = "all"` this caps the number of enumerated
#'   backtrace paths returned. Use a small value for large inputs to avoid exponential blowup.
#'
#' @return A list containing:
#'   \item{X_align}{Aligned short sequence with gaps}
#'   \item{Y_align}{Aligned long sequence with gaps}
#'   \item{score}{Maximum alignment score}
#'   \item{match_pos}{Start and end positions in Y where match occurs}
#'
#' @details
#' The core matrix filling loop is implemented in C++ using Rcpp, providing
#' significant speedup compared to pure R implementation.
#'
#' @examples
#' \dontrun{
#' # Internal helper used by align_sequences(method = "smith-waterman").
#' # Not exported as a public API; please use align_sequences() instead.
#' }
#'
#' @noRd
smith_waterman <- function(X, Y, match = 2, mismatch = -1, gap = -1, return_value_mat = FALSE,
                           backtrace = c("one", "all"), max_paths = 100L) {
  backtrace <- match.arg(backtrace)
  # Validate parameters
  if (!is.logical(return_value_mat) || length(return_value_mat) != 1) stop("return_value_mat must be a single logical value")
  max_paths <- as.integer(max_paths)
  if (is.na(max_paths) || max_paths < 1L) stop("max_paths must be a positive integer")
  # Input validation and conversion
  if (!is.character(X)) {
    stop("X must be a character string or character vector")
  }
  if (!is.character(Y)) {
    stop("Y must be a character string or character vector")
  }
  
  # Convert strings to character vectors if needed
  if (length(X) == 1) {
    if (nchar(X) == 0) {
      X <- character(0)  # Empty string -> empty vector
    } else if (nchar(X) > 1) {
      X <- strsplit(X, "")[[1]]  # Multi-char string -> vector
    }
    # Single char string remains as is: length 1 vector
  }
  if (length(Y) == 1) {
    if (nchar(Y) == 0) {
      Y <- character(0)  # Empty string -> empty vector
    } else if (nchar(Y) > 1) {
      Y <- strsplit(Y, "")[[1]]  # Multi-char string -> vector
    }
    # Single char string remains as is: length 1 vector
  }
  
  m <- length(X)
  n <- length(Y)
  
  # Handle empty sequences
  if (m == 0 || n == 0) {
    return(list(
      X_align = character(0),
      Y_align = character(0),
      score = 0,
      match_pos = structure(c(NA, NA), names = c("start", "end"))
    ))
  }

  # If we don't need a full score matrix and don't need to enumerate paths,
  # use the memory-lean core implementation (stores only two DP columns).
  if (identical(backtrace, "one") && !isTRUE(return_value_mat)) {
    core_fun <- get0("smith_waterman_core_cpp", mode = "function", envir = asNamespace("SeqAlignR"), ifnotfound = NULL)
    allow_sourcecpp <- isTRUE(getOption("SeqAlignR.allowSourceCpp", FALSE))
    if (is.null(core_fun) && allow_sourcecpp) {
      core_fun <- get0("smith_waterman_core_cpp", mode = "function", ifnotfound = NULL)
    }
    if (is.null(core_fun)) stop("C++ core function smith_waterman_core_cpp not found")

    cpp_result <- core_fun(X, Y, match, mismatch, gap)
    trace_matrix <- cpp_result$trace_matrix
    max_score <- cpp_result$max_score

    # Convert max position from C++ (0-based matrix indices) to R (1-based)
    max_i <- cpp_result$max_i + 1L
    max_j <- cpp_result$max_j + 1L

    bt_one <- backtrace_one(trace_matrix, max_i, max_j, X, Y, m, n, value_mat = NULL)
    arrows_one <- build_arrows_one(trace_matrix, max_i, max_j, X, Y, m, n, value_mat = NULL)

    X_align <- bt_one$X_align
    Y_align <- bt_one$Y_align
    path_loc_matrix <- bt_one$path_loc_matrix
    alignments <- bt_one$alignments_list

    # For backtrace="one", use the max_j in sequence coordinates (1..n)
    # (cpp_result$max_j is 0-based matrix index in C++; convert to 1-based sequence index)
    match_pos_res <- compute_match_positions("one", Y_align, cpp_result$max_j, path_loc_matrix)

    metadata <- list(
      seq1 = X,
      seq2 = Y,
      match = match,
      mismatch = mismatch,
      d = gap,
      method = "smith-waterman"
    )

    return(list(
      arrows = arrows_one$arrow_lst,
      value_mat = NULL,
      path_loc = path_loc_matrix,
      alignments = alignments,
      paths = NULL,
      path_scores = as.numeric(max_score),
      arrow_col = arrows_one$arrow_col,
      metadata = metadata,
      X_align = X_align,
      Y_align = Y_align,
      score = max_score,
      match_pos = match_pos_res
    ))
  }
  
  # Use smith_waterman_full_cpp for both "one" and "all" modes to ensure
  # value_mat and traceback information are consistent
  full_fun <- get0("smith_waterman_full_cpp", mode = "function", 
                   envir = asNamespace("SeqAlignR"), ifnotfound = NULL)
  allow_sourcecpp <- isTRUE(getOption("SeqAlignR.allowSourceCpp", FALSE))
  if (is.null(full_fun) && allow_sourcecpp) {
    full_fun <- get0("smith_waterman_full_cpp", mode = "function", ifnotfound = NULL)
  }
  if (is.null(full_fun)) stop("C++ full function smith_waterman_full_cpp not found")
  
  cpp_max_paths <- if (backtrace == "one") 1L else as.integer(max_paths)
  bt_result <- backtrace_all(X, Y, match, mismatch, gap, cpp_max_paths, m, n)
  
  value_mat_internal <- bt_result$value_mat
  paths_list <- bt_result$paths_list
  max_score <- bt_result$max_score
  arrow_lst <- bt_result$arrow_lst
  arrow_col <- bt_result$arrow_col
  path_loc_matrix <- bt_result$path_loc_matrix
  alignments_list <- bt_result$alignments_list
  path_scores <- bt_result$path_scores

  value_mat <- if (isTRUE(return_value_mat)) value_mat_internal else NULL
  
  # Set X_align/Y_align from first path
  if (length(alignments_list) > 0) {
    X_align <- if (nzchar(alignments_list[[1]]$Seq1)) strsplit(alignments_list[[1]]$Seq1, "")[[1]] else character(0)
    Y_align <- if (nzchar(alignments_list[[1]]$Seq2)) strsplit(alignments_list[[1]]$Seq2, "")[[1]] else character(0)
  } else {
    X_align <- character(0)
    Y_align <- character(0)
  }
  
  # For backtrace="one", only keep first path
  if (backtrace == "one") {
    paths_list <- NULL
  }
  
  # Prepare alignments in return format
  # Both modes should return the same structure for compatibility with print.alignment()
  alignments <- if (backtrace == "one") {
    list(list(Seq1 = paste(X_align, collapse = ""), Seq2 = paste(Y_align, collapse = "")))
  } else {
    alignments_list
  }
  
  # Metadata
  metadata <- list(
    seq1 = X,
    seq2 = Y,
    match = match,
    mismatch = mismatch,
    d = gap,  # Use 'd' for consistency with Needleman-Wunsch
    method = "smith-waterman"
  )
  
  # Compute match positions from path
  if (length(bt_result$paths_list) > 0 && length(Y_align) > 0) {
    P <- bt_result$paths_list[[1]]
    # C++ returns coordinates as loop variables (1..m, 1..n)
    # Use directly for sequence indexing, but add 1 for matrix indexing
    coords <- t(P)  # Don't add 1 here
    max_j_from_path <- max(coords[, 2])
    match_pos_res <- compute_match_positions(backtrace, Y_align, max_j_from_path, path_loc_matrix)
  } else {
    match_pos_res <- structure(c(NA, NA), names = c("start", "end"))
  }

  list(
    arrows = arrow_lst,
    value_mat = value_mat,
    path_loc = path_loc_matrix,
    alignments = alignments,
    paths = paths_list,
    path_scores = path_scores,
    arrow_col = arrow_col,
    metadata = metadata,
    X_align = X_align,
    Y_align = Y_align,
    score = max_score,
    match_pos = match_pos_res
  )
}
