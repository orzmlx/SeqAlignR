#!/usr/bin/env Rscript

# SeqAlignR print stress test (Smith-Waterman only)
#
# Goal: test the console print behavior on larger inputs without
# producing unbounded output.

use_installed <- requireNamespace("SeqAlignR", quietly = TRUE) &&
  ("align_sequences" %in% tryCatch(getNamespaceExports("SeqAlignR"), error = function(e) character(0)))

if (use_installed) {
  suppressPackageStartupMessages(library(SeqAlignR))
} else if (requireNamespace("devtools", quietly = TRUE)) {
  suppressPackageStartupMessages(library(devtools))
  load_all(".")
} else {
  stop("SeqAlignR is not installed and devtools is not available to load from source.", call. = FALSE)
}

assert <- function(cond, msg) {
  if (!isTRUE(cond)) stop(msg, call. = FALSE)
}

summarize_print <- function(out) {
  out <- as.character(out)
  list(
    lines = length(out),
    total_chars = sum(nchar(out, type = "chars", allowNA = FALSE)),
    max_width = if (length(out) == 0) 0 else max(nchar(out, type = "width", allowNA = FALSE))
  )
}

extract_alignment_block <- function(out) {
  # print.alignment format:
  # Alignments with a max score of ...
  # <Seq1>
  # <||||  >
  # <Seq2>
  # (blank)
  seq_line <- grepl("^[ACGT-]+$", trimws(out))
  idx <- which(seq_line)
  if (length(idx) < 2) return(NULL)

  i1 <- idx[1]
  i2 <- idx[2]
  list(
    seq1 = trimws(out[i1]),
    indicator = if (i1 + 1 <= length(out)) out[i1 + 1] else "",
    seq2 = trimws(out[i2]),
    i1 = i1,
    i2 = i2
  )
}

cat("Running SeqAlignR print stress test (Smith-Waterman only)\n\n")

# Large-ish case: ensure X appears in Y so local alignment is non-trivial.
set.seed(20260107)
X <- paste0(sample(c("A", "C", "G", "T"), 800, replace = TRUE), collapse = "")
Y_vec <- sample(c("A", "C", "G", "T"), 5000, replace = TRUE)
insert_at <- 2500
Y_vec[insert_at:(insert_at + nchar(X) - 1)] <- strsplit(X, "")[[1]]
Y <- paste0(Y_vec, collapse = "")

cat(sprintf("Case sizes: |X|=%d, |Y|=%d\n", nchar(X), nchar(Y)))

# 1) backtrace=one
res_one <- align_sequences(
  X, Y,
  d = -1, mismatch = -1, match = 2,
  method = "smith-waterman",
  backtrace = "one",
  return_value_mat = FALSE,
  max_paths = 1
)

out_one <- capture.output(print(res_one))
stat_one <- summarize_print(out_one)
cat(sprintf("Print(backtrace=one): %d lines, %d chars, max width %d\n",
            stat_one$lines, stat_one$total_chars, stat_one$max_width))

assert(any(grepl("Alignments with a max score of", out_one, fixed = TRUE)),
       "Missing print header 'Alignments with a max score of ...'")

blk_one <- extract_alignment_block(out_one)
assert(!is.null(blk_one), "Could not find alignment block lines in print output")
indicator_rtrim <- sub("[[:space:]]+$", "", blk_one$indicator)
assert(grepl("^[| ]*$", indicator_rtrim),
  "Indicator line contains unexpected characters")
assert(nchar(indicator_rtrim) <= nchar(blk_one$seq1),
  "Indicator line (after trimming trailing spaces) is longer than Seq1")
assert(nchar(blk_one$seq1) == nchar(blk_one$seq2),
       "Seq1/Seq2 printed widths do not match")

# 2) backtrace=all but capped
res_all <- align_sequences(
  X, Y,
  d = -1, mismatch = -1, match = 2,
  method = "smith-waterman",
  backtrace = "all",
  return_value_mat = FALSE,
  max_paths = 5
)

out_all <- capture.output(print(res_all))
stat_all <- summarize_print(out_all)
cat(sprintf("Print(backtrace=all, max_paths=5): %d lines, %d chars, max width %d\n",
            stat_all$lines, stat_all$total_chars, stat_all$max_width))

assert(any(grepl("Alignments with a max score of", out_all, fixed = TRUE)),
       "Missing print header for backtrace=all")
assert(stat_all$total_chars < 2e6,
       sprintf("Print output is unexpectedly huge (%d chars) for capped max_paths", stat_all$total_chars))

cat("\nOK: print stress test passed.\n")
