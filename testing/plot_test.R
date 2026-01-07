#!/usr/bin/env Rscript
# Smith-Waterman plotting test - new examples

# Ensure the script runs standalone: use installed package if available,
# otherwise source local R files from the `R/` directory so functions
# like `align_sequences()` and plotting methods are available.
## Prefer using installed package's exported API when available. If the package is
## present but `align_sequences` is not exported (development mode where NAMESPACE
## exports are limited), fall back to sourcing the local `R/` files so the script
## runs standalone.
use_installed <- requireNamespace("SeqAlignR", quietly = TRUE) &&
  ("align_sequences" %in% tryCatch(getNamespaceExports("SeqAlignR"), error = function(e) character(0)))
if (use_installed) {
  library(SeqAlignR)
} else {
  r_files <- list.files("R", pattern = "\\.R$", full.names = TRUE)
  for (f in r_files) {
    tryCatch(source(f), error = function(e) message("Sourcing failed: ", f, " -> ", e$message))
  }
}

# Use a slightly more interesting example
# short sequence (m)
seq1 <- "ACGTACGT"
# long sequence (n >> m): repeat a motif so n >> m
seq2 <- paste0(rep("AACGTCGT", 4), collapse = "")

cat("Test sequences:\n")
cat("X (short sequence):", seq1, "\n")
cat("Y (long sequence):", seq2, "\n\n")

# Run Smith-Waterman
result <- align_sequences(seq1, seq2, d = -1, mismatch = -1, match = 2, method = "smith-waterman")

# If multiple alignments are returned (backtrace='all'), report count and
# select the first alignment for concise per-position printing. `path_loc` still
# contains all paths and will be used by the plotting routine.
if (is.list(result$alignments) && length(result$alignments) > 0 &&
    !is.character(result$X_align)) {
  cat(sprintf("Found %d alignments (displaying first)\n", length(result$alignments)))
  first_al <- result$alignments[[1]]
  X_align <- if (nzchar(first_al$Seq1)) strsplit(first_al$Seq1, "")[[1]] else character(0)
  Y_align <- if (nzchar(first_al$Seq2)) strsplit(first_al$Seq2, "")[[1]] else character(0)
} else {
  X_align <- result$X_align
  Y_align <- result$Y_align
}

cat("Smith-Waterman local alignment result:\n")
cat("X: ", paste(X_align, collapse = " "), "\n")
cat("Y: ", paste(Y_align, collapse = " "), "\n")
cat("Score:", result$score, "\n")
cat("Match position: from Y[", result$match_pos["start"], "] to Y[", result$match_pos["end"], "]\n\n")

# Compute summary counts (protect against unequal lengths and NAs)
len <- min(length(X_align), length(Y_align))
if (len == 0) {
  matches <- 0; mismatches <- 0; gaps <- 0
} else {
  xa <- X_align[1:len]; ya <- Y_align[1:len]
  xa[is.na(xa)] <- ""
  ya[is.na(ya)] <- ""
  matches <- sum(xa == ya & xa != "-")
  mismatches <- sum(xa != ya & xa != "-" & ya != "-")
  gaps <- sum(xa == "-") + sum(ya == "-")
}

cat("Alignment details:\n")
for (i in seq_len(len)) {
  xa_i <- X_align[i]; ya_i <- Y_align[i]
  if (is.na(xa_i)) xa_i <- ""
  if (is.na(ya_i)) ya_i <- ""
  if (xa_i == "-" || ya_i == "-") {
    cat(sprintf("  Position %d: %s vs %s (gap, -1)\n", i, xa_i, ya_i))
  } else if (xa_i == ya_i) {
    cat(sprintf("  Position %d: %s vs %s (match, +2)\n", i, xa_i, ya_i))
  } else {
    cat(sprintf("  Position %d: %s vs %s (mismatch, -1)\n", i, xa_i, ya_i))
  }
}

cat("\nSummary:\n")
cat("  Matches:", matches, "× 2 =", matches * 2, "\n")
cat("  Mismatches:", mismatches, "× (-1) =", mismatches * (-1), "\n")
cat("  Gaps:", gaps, "× (-1) =", gaps * (-1), "\n")
cat("  Total score:", result$score, "\n\n")

cat("Score matrix:\n")
print(result$value_mat)

n_diagonal <- sum(result$arrows$diagonal)
n_up <- sum(result$arrows$up)
n_left <- sum(result$arrows$left)
n_blue <- sum(result$arrow_col$diagonal == "blue")
n_red <- sum(result$arrow_col$diagonal == "red")
n_green_up <- sum(result$arrow_col$up == "#52e305")
n_green_left <- sum(result$arrow_col$left == "#52e305")

cat("\nArrow counts:\n")
cat("  Diagonal arrows:", n_diagonal, "(blue matches:", n_blue, ", red mismatches:", n_red, ")\n")
cat("  Up arrows:", n_up, "(green gaps:", n_green_up, ")\n")
cat("  Left arrows:", n_left, "(green gaps:", n_green_left, ")\n")
cat("  Total arrows:", n_diagonal + n_up + n_left, "\n")

# Generate multiple cases and save PNGs into demo/ (overwrite)
demo_dir <- file.path("demo")
if (!dir.exists(demo_dir)) dir.create(demo_dir, recursive = TRUE)

seq1 <- "ACGTACGT"
cases <- list(3, 4, 6) # repeat counts for motif -> n sizes ~24,32,48

# Add a small, hand-checkable case: n = 3 (short Y), m = 8 (seq1)
cat("\nRunning small hand-checkable case: n=3, m=8\n")
seq1_small <- "ACGTACGT"
seq2_small <- "ACG"
res_small <- align_sequences(seq1_small, seq2_small, match = 2, mismatch = -1, d = -1, method = "smith-waterman")
png_filename <- file.path(demo_dir, "smith_waterman_case_handcheck.png")
png(png_filename, width = 1000, height = 800)
plot(res_small)
dev.off()
cat(sprintf("Saved small case plot to %s\n", png_filename))

# Add a gap alignment test case: deliberate insertion/deletion to produce gaps
cat("\nRunning gap alignment test case\n")
seq1_gap <- "ACGTACGT"
seq2_gap <- "ACGTTACGT"  # Extra 'T' in middle forces a gap
res_gap <- align_sequences(seq1_gap, seq2_gap, match = 2, mismatch = -1, d = -1, method = "smith-waterman")
png_filename_gap <- file.path(demo_dir, "smith_waterman_case_gap.png")
png(png_filename_gap, width = 1000, height = 800)
plot(res_gap)
dev.off()
cat(sprintf("Saved gap alignment test plot to %s\n", png_filename_gap))
cat(sprintf("  Gap test: Score = %d, Alignments found = %d\n", 
            res_gap$score, 
            if(is.list(res_gap$alignments)) length(res_gap$alignments) else 1))

# Add user's failing example
cat("\nRunning user's test case (AAT vs GGCACGTCTTTGACTAG)\n")
X_user <- "AAT"
Y_user <- "GGCACGTCTTTGACTAG"
res_user <- align_sequences(X_user, Y_user, match = 2, mismatch = -1, d = -1, method = "smith-waterman", return_value_mat = TRUE)
cat(sprintf("  Matrix max value: %d\n", max(res_user$value_mat)))
cat(sprintf("  Reported score: %d\n", res_user$score))
max_pos <- which(res_user$value_mat == max(res_user$value_mat), arr.ind = TRUE)
cat("  All max positions in matrix:\n")
print(max_pos)
png_filename_user <- file.path(demo_dir, "smith_waterman_case_user_aat.png")
png(png_filename_user, width = 1200, height = 600)
plot(res_user)
dev.off()
cat(sprintf("Saved user case plot to %s\n", png_filename_user))
cat("  WARNING: Check if backtrace starts from max value position!\n\n")

# Add user's example: verify plotting behavior with/without value_mat
cat("\nRunning user's test case (AGTGG vs GGCACTTGTATTGGTGACTAG)\n")
X_user2 <- "AGTGG"
Y_user2 <- "GGCACTTGTATTGGTGACTAG"

# 1) return_value_mat = FALSE -> plot should error (by design)
res_user2_nom <- align_sequences(
  X_user2, Y_user2,
  match = 2, mismatch = -1, d = -1,
  method = "smith-waterman",
  backtrace = "all",
  return_value_mat = FALSE,
  max_paths = 100
)
plot_err <- NULL
tryCatch(
  {
    plot(res_user2_nom)
  },
  error = function(e) {
    plot_err <<- e
  }
)
if (is.null(plot_err)) {
  stop("Expected plot() to error when return_value_mat=FALSE, but it did not.")
} else {
  cat(sprintf("  [OK] plot() errored as expected when return_value_mat=FALSE: %s\n", plot_err$message))
}

# 2) return_value_mat = TRUE -> plot should succeed and generate a PNG
res_user2 <- align_sequences(
  X_user2, Y_user2,
  match = 2, mismatch = -1, d = -1,
  method = "smith-waterman",
  backtrace = "all",
  return_value_mat = TRUE,
  max_paths = 100
)
cat(sprintf("  Matrix max value: %d\n", max(res_user2$value_mat)))
cat(sprintf("  Reported score: %d\n", res_user2$score))
max_pos2 <- which(res_user2$value_mat == max(res_user2$value_mat), arr.ind = TRUE)
cat("  All max positions in matrix:\n")
print(max_pos2)
png_filename_user2 <- file.path(demo_dir, "smith_waterman_case_user_agtgg.png")
png(png_filename_user2, width = 1200, height = 600)
plot(res_user2)
dev.off()
cat(sprintf("Saved user case plot to %s\n\n", png_filename_user2))

for (k in seq_along(cases)) {
  times <- cases[[k]]
  seq2 <- paste0(rep("AACGTCGT", times), collapse = "")

  cat(sprintf("Running plot test %d: case%d (n=%d, m=%d)\n", k, k, nchar(seq2), nchar(seq1)))

  result <- align_sequences(seq1, seq2,
                            match = 2, mismatch = -1, d = -1,
                            method = "smith-waterman")

  png_filename <- file.path(demo_dir, sprintf("smith_waterman_case_%02d.png", k))
  png(png_filename, width = 1600, height = 1200, res = 150)
  plot(result)
  dev.off()
  cat(sprintf("Saved plot to %s\n", png_filename))
}

# Also write a canonical single PNG (overwrite)
png_main <- file.path(demo_dir, "smith_waterman_case_last.png")
png(png_main, width = 1600, height = 1200, res = 150)
plot(result)
dev.off()
cat(sprintf("\nAll plot tests completed. PNG files are in the demo/ folder.\n"))
cat("\nNotes:\n")
cat("  - Smith-Waterman is a local alignment algorithm.\n")
cat("  - Arrows display the best local alignment path(s).\n")
cat("  - Backtracing stops at score 0.\n")
cat("  - Blue arrows = match, red arrows = mismatch, green arrows = gap.\n")
cat("  - Thick gray border highlights the optimal path.\n")
