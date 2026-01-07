#!/usr/bin/env Rscript
# Pure R Smith-Waterman implementation used for testing only
smith_waterman_r <- function(X, Y, match = 2, mismatch = -1, gap = -1) {
  # Input validation and conversion
  if (!is.character(X)) stop("X must be a character string or character vector")
  if (!is.character(Y)) stop("Y must be a character string or character vector")
  if (length(X) == 1) {
    if (nchar(X) == 0) X <- character(0) else if (nchar(X) > 1) X <- strsplit(X, "")[[1]]
  }
  if (length(Y) == 1) {
    if (nchar(Y) == 0) Y <- character(0) else if (nchar(Y) > 1) Y <- strsplit(Y, "")[[1]]
  }
  m <- length(X); n <- length(Y)
  if (m == 0 || n == 0) return(list(X_align = character(0), Y_align = character(0), score = 0, match_pos = c(start = NA, end = NA)))

  prev_col <- rep(0, m + 1)
  max_score <- 0
  max_pos <- c(i = 0, j = 0)
  trace_cols <- matrix(0, nrow = m + 1, ncol = 1)

  for (j in 1:n) {
    curr_col <- rep(0, m + 1)
    curr_trace <- rep(0, m + 1)
    for (i in 1:m) {
      diag_score <- prev_col[i] + ifelse(X[i] == Y[j], match, mismatch)
      up_score <- curr_col[i] + gap
      left_score <- prev_col[i + 1] + gap
      curr_col[i + 1] <- max(diag_score, up_score, left_score, 0)
      if (curr_col[i + 1] == diag_score) curr_trace[i + 1] <- 1 else if (curr_col[i + 1] == up_score) curr_trace[i + 1] <- 2 else if (curr_col[i + 1] == left_score) curr_trace[i + 1] <- 3 else curr_trace[i + 1] <- 0
      if (curr_col[i + 1] > max_score || (curr_col[i + 1] == max_score && i > max_pos[1])) {
        max_score <- curr_col[i + 1]
        max_pos <- c(i = i + 1, j = j)
      }
    }
    trace_cols <- cbind(trace_cols, curr_trace)
    prev_col <- curr_col
  }

  if (max_score == 0) return(list(X_align = character(0), Y_align = character(0), score = 0, match_pos = c(start = NA, end = NA)))

  i <- max_pos[1]; j <- max_pos[2]
  X_align <- character(0); Y_align <- character(0)
  while (i > 1 && j > 1) {
    trace <- trace_cols[i, j]
    if (trace == 0) break
    if (trace == 1) { X_align <- c(X[i - 1], X_align); Y_align <- c(Y[j - 1], Y_align); i <- i - 1; j <- j - 1 }
    else if (trace == 2) { X_align <- c(X[i - 1], X_align); Y_align <- c("-", Y_align); i <- i - 1 }
    else if (trace == 3) { X_align <- c("-", X_align); Y_align <- c(Y[j - 1], Y_align); j <- j - 1 }
  }

  return(list(X_align = X_align, Y_align = Y_align, score = max_score, match_pos = structure(c(j, max_pos[2]), names = c("start", "end"))))
}
