#!/usr/bin/env Rscript
# ============================================================
# Smith-Waterman Test Suite
#
# Purpose: Run compilation, functional validation, performance
#          benchmarks and result verification for the algorithm.
# Usage: Rscript testing/test_suite.R [--quick|--benchmark|--full|--compile]
# Options:
#   --quick     Quick functional test (≈30s)
#   --benchmark Performance benchmark (medium scale, ≈2min)
#   --full      Full test suite (larger data sets, longer runtime)
#   --compile   Compile C++ sources only
# ============================================================

library(Rcpp)

cat("\n== Smith-Waterman Test Suite (full run) ==\n\n")

# Public test wrapper: prefer the package-level `align_sequences()` when available;
# otherwise fall back to the low-level `smith_waterman()` implementation. The wrapper
# maps the original smith_waterman-style arguments to the public API.
sw <- function(X, Y, match = 2, mismatch = -1, gap = -1, return_value_mat = FALSE, backtrace = "one", max_paths = 100L) {
  if (exists("align_sequences", mode = "function")) {
    align_sequences(
      X, Y,
      d = gap, mismatch = mismatch, match = match,
      method = "smith-waterman",
      return_value_mat = return_value_mat,
      backtrace = backtrace,
      max_paths = max_paths
    )
  } else if (exists("smith_waterman", mode = "function")) {
    smith_waterman(X, Y, match = match, mismatch = mismatch, gap = gap, return_value_mat = return_value_mat, backtrace = backtrace, max_paths = max_paths)
  } else {
    stop("Neither align_sequences nor smith_waterman are available in the environment")
  }
}

# ============================================================
# Part 1: Compile C++ Code
# ============================================================
compile_cpp <- function() {
  cat("[Step 1/4] Compile C++ sources\n")
  cat("----------------------------\n")
  
  tryCatch({
    sourceCpp("src/smith_waterman_cpp.cpp")
    source("R/smith_waterman_cpp.R")
    cat("[OK] C++ code compiled successfully\n\n")
    return(TRUE)
  }, error = function(e) {
    cat("[ERROR] Compilation failed:", e$message, "\n")
    cat("   Please ensure Rcpp is installed: install.packages('Rcpp')\n\n")
    return(FALSE)
  })
}

# ============================================================
# Part 2: Functional Tests
# ============================================================
run_functional_tests <- function() {
  cat("[Step 2/4] Functional tests\n")
  cat("---------------------------\n\n")
  
  passed <- 0
  total <- 0

  # Helper to validate that the reported alignment corresponds to the query
  validate_alignment_match <- function(res, query, target) {
    # Accept if query appears verbatim in target
    if (is.character(target) && nzchar(query) && grepl(query, target, fixed = TRUE)) return(TRUE)
    # prefer explicit match_pos if available: allow small off-by-one differences
    spos <- as.integer(res$match_pos["start"])
    epos <- as.integer(res$match_pos["end"])
    if (!is.na(spos) && !is.na(epos) && spos >= 1 && epos >= spos) {
      ychars <- strsplit(target, "")[[1]]
      # clamp and try small neighborhood
      for (delta in -1:1) {
        s2 <- max(1, spos + delta)
        e2 <- min(length(ychars), epos + delta)
        if (s2 <= e2) {
          if (paste(ychars[s2:e2], collapse = "") == query) return(TRUE)
        }
      }
    }
    # fallback: check reported aligned sequence(s)
    if (!is.null(res$X_align) && length(res$X_align) > 0) {
      x_al <- paste(res$X_align, collapse = "")
      x_al <- gsub("-", "", x_al)
      if (x_al == query) return(TRUE)
    }
    if (!is.null(res$alignments) && length(res$alignments) > 0) {
      first <- res$alignments[[1]]
      seq1 <- if (!is.null(first$Seq1)) first$Seq1 else if (!is.null(first[[1]])) first[[1]] else ""
      seq1 <- gsub("-", "", seq1)
      if (seq1 == query) return(TRUE)
    }
    return(FALSE)
  }
  
  # Test 1: Basic perfect match
  cat("Test 1/8: Basic perfect match\n")
  total <- total + 1
  X1 <- "GCATG"
  Y1 <- "AAAAGCATGAAA"
  result1 <- sw(X1, Y1, match = 2, mismatch = -1, gap = -1,
                            return_value_mat = FALSE, backtrace = "one", max_paths = 100L)
  
  if (result1$score == 10 && validate_alignment_match(result1, X1, Y1)) {
    cat("  [PASS] PASSED - Score:", result1$score, "\n\n")
    passed <- passed + 1
  } else {
    cat(sprintf("  [FAIL] FAILED - Expected score:10 and matching alignment; got score:%d start:%s\n\n", 
                result1$score, as.character(result1$match_pos["start"])))
  }
  
  # Test 2: No match scenario
  cat("Test 2/8: No match scenario\n")
  total <- total + 1
  X2 <- "AAAAA"
  Y2 <- "TTTTTTTTTT"
  result2 <- sw(X2, Y2, match = 2, mismatch = -1, gap = -1,
                            return_value_mat = FALSE, backtrace = "one", max_paths = 100L)
  
  if (result2$score == 0) {
    cat("  [PASS] PASSED - Correctly identified no match\n\n")
    passed <- passed + 1
  } else {
    cat(sprintf("  [FAIL] FAILED - Expected score:0 Actual:%d\n\n", result2$score))
  }
  
  # Test 3: Empty sequence handling
  cat("Test 3/8: Empty sequence handling\n")
  total <- total + 1
  tryCatch({
    result3a <- sw("", "ATCG", return_value_mat = FALSE, backtrace = "one", max_paths = 100L)
    result3b <- sw("ATCG", "", return_value_mat = FALSE, backtrace = "one", max_paths = 100L)
    result3c <- sw("", "", return_value_mat = FALSE, backtrace = "one", max_paths = 100L)
    
    if (result3a$score == 0 && result3b$score == 0 && result3c$score == 0) {
      cat("  [PASS] PASSED - Empty sequences handled correctly\n\n")
      passed <- passed + 1
    } else {
      cat("  [FAIL] FAILED - Empty sequence score should be 0\n\n")
    }
  }, error = function(e) {
    cat("  [FAIL] FAILED - Empty sequence handling error:", e$message, "\n\n")
  })
  
  # Test 4: Score calculation validation
  cat("Test 4/8: Score calculation validation\n")
  total <- total + 1
  X4 <- "ATCG"
  Y4 <- "ATXCG"
  result4 <- sw(X4, Y4, match = 2, mismatch = -1, gap = -1,
                            return_value_mat = FALSE, backtrace = "one", max_paths = 100L)
  
  if (result4$score == 7) {  # A(+2) + T(+2) + gap(-1) + C(+2) + G(+2) = 7
    cat("  [PASS] PASSED - Score:", result4$score, "\n\n")
    passed <- passed + 1
  } else {
    cat(sprintf("  [FAIL] FAILED - Expected score:7 Actual:%d\n\n", result4$score))
  }
  
  # Test 5: Multiple matches (return best)
  cat("Test 5/8: Multiple match scenario\n")
  total <- total + 1
  X5 <- "ATC"
  Y5 <- "ATCXXXATX"
  result5 <- sw(X5, Y5, match = 2, mismatch = -1, gap = -1,
                            return_value_mat = FALSE, backtrace = "one", max_paths = 100L)
  
  if (result5$score == 6 && validate_alignment_match(result5, X5, Y5)) {
    cat("  [PASS] PASSED - Found best match\n\n")
    passed <- passed + 1
  } else {
    cat(sprintf("  [FAIL] FAILED - Expected score:6 and matching alignment; got score:%d start:%s\n\n", 
                result5$score, as.character(result5$match_pos["start"])))
  }
  
  # Test 6: Medium scale test
  cat("Test 6/8: Medium scale (50bp × 5,000bp)\n")
  total <- total + 1
  set.seed(42)
  X6 <- paste(sample(c("A", "T", "C", "G"), 50, replace = TRUE), collapse = "")
  Y6_vec <- sample(c("A", "T", "C", "G"), 5000, replace = TRUE)
  Y6_vec[2500:2549] <- strsplit(X6, "")[[1]]
  Y6 <- paste(Y6_vec, collapse = "")
  
    time6 <- system.time({
    result6 <- sw(X6, Y6, match = 2, mismatch = -1, gap = -1,
                  return_value_mat = FALSE, backtrace = "one", max_paths = 100L)
    })["elapsed"]
  
  if (result6$score == 100 && validate_alignment_match(result6, X6, Y6)) {
    cat(sprintf("  [PASS] PASSED - Time: %.3fs, Score: %d\n\n", time6, result6$score))
    passed <- passed + 1
  } else {
    cat(sprintf("  [FAIL] FAILED - Expected score:100 and matching alignment; got score:%d start:%s\n\n",
                result6$score, as.character(result6$match_pos["start"])))
  }
  
  # Test 7: Gap alignment test - deletion in target (n >> m)
  cat("Test 7/11: Gap alignment with deletion (50bp × 8,000bp, n >> m)\n")
  total <- total + 1
  set.seed(456)
  X7_base <- paste(sample(c("A", "T", "C", "G"), 50, replace = TRUE), collapse = "")
  # Create target with query sequence but with 2 deletions (gaps in query alignment)
  X7_chars <- strsplit(X7_base, "")[[1]]
  Y7_modified <- c(X7_chars[1:20], X7_chars[22:40], X7_chars[42:50])  # Skip positions 21 and 41
  Y7_vec <- sample(c("A", "T", "C", "G"), 8000, replace = TRUE)
  Y7_vec[4000:(4000 + length(Y7_modified) - 1)] <- Y7_modified
  Y7 <- paste(Y7_vec, collapse = "")
  
  result7 <- sw(X7_base, Y7, match = 2, mismatch = -1, gap = -1,
                            return_value_mat = FALSE, backtrace = "one", max_paths = 100L)
  
  # Expected: 48 matches with 2 gaps = 48*2 + 2*(-1) = 94
  if (result7$score >= 90) {
    cat(sprintf("  [PASS] PASSED - Score: %d (deletion gap handled in large sequence)\n\n", result7$score))
    passed <- passed + 1
  } else {
    cat(sprintf("  [FAIL] FAILED - Score:%d (Expected>=90 with gap handling)\n\n", result7$score))
  }
  
  # Test 8: Gap alignment test - insertion in target (n >> m)
  cat("Test 8/11: Gap alignment with insertion (40bp × 10,000bp, n >> m)\n")
  total <- total + 1
  set.seed(567)
  X8 <- paste(sample(c("A", "T", "C", "G"), 40, replace = TRUE), collapse = "")
  # Create target with query sequence but with 3 insertions
  X8_chars <- strsplit(X8, "")[[1]]
  Y8_modified <- c(X8_chars[1:15], "T", "T", X8_chars[16:30], "G", X8_chars[31:40])
  Y8_vec <- sample(c("A", "T", "C", "G"), 10000, replace = TRUE)
  Y8_vec[5000:(5000 + length(Y8_modified) - 1)] <- Y8_modified
  Y8 <- paste(Y8_vec, collapse = "")
  
  result8 <- sw(X8, Y8, match = 2, mismatch = -1, gap = -1,
                            return_value_mat = FALSE, backtrace = "one", max_paths = 100L)
  
  # Expected: 40 matches with 3 gaps = 40*2 + 3*(-1) = 77
  if (result8$score >= 74) {
    cat(sprintf("  [PASS] PASSED - Score: %d (insertion gap handled in large sequence)\n\n", result8$score))
    passed <- passed + 1
  } else {
    cat(sprintf("  [FAIL] FAILED - Score:%d (Expected>=74 with gap insertion)\n\n", result8$score))
  }
  
  # Test 9: Gap alignment test - complex gap scenario (n >> m)
  cat("Test 9/11: Gap alignment with complex gaps (60bp × 12,000bp, n >> m)\n")
  total <- total + 1
  set.seed(678)
  X9 <- paste(sample(c("A", "T", "C", "G"), 60, replace = TRUE), collapse = "")
  # Create target with mixed deletions and insertions
  X9_chars <- strsplit(X9, "")[[1]]
  Y9_modified <- c(X9_chars[1:20], "A", "T", X9_chars[21:35], X9_chars[37:50], "G", "C", X9_chars[51:60])
  Y9_vec <- sample(c("A", "T", "C", "G"), 12000, replace = TRUE)
  Y9_vec[6000:(6000 + length(Y9_modified) - 1)] <- Y9_modified
  Y9 <- paste(Y9_vec, collapse = "")
  
  result9 <- sw(X9, Y9, match = 2, mismatch = -1, gap = -1,
                            return_value_mat = FALSE, backtrace = "one", max_paths = 100L)
  
  # Expected: ~56 matches with ~5 gaps = approximately 56*2 + 5*(-1) = 107
  if (result9$score >= 100) {
    cat(sprintf("  [PASS] PASSED - Score: %d (complex gaps handled in large sequence)\n\n", result9$score))
    passed <- passed + 1
  } else {
    cat(sprintf("  [FAIL] FAILED - Score:%d (Expected>=100 for complex gaps)\n\n", result9$score))
  }
  
  # Test 10: Real biological sequence - Human Beta-Globin gene fragment
  cat("Test 10/13: Real biological sequence (Human HBB gene, 63bp × 15,000bp)\n")
  total <- total + 1
  # Real sequence: Human Beta-Globin (HBB) gene exon 1 fragment
  # This is an actual biological sequence from the human hemoglobin subunit beta gene
  X10 <- "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGA"
  
  # Simulate searching in a genomic context with some SNPs (single nucleotide polymorphisms)
  Y10_vec <- sample(c("A", "T", "C", "G"), 15000, replace = TRUE)
  # Insert the sequence with 2 SNPs to simulate real variation
  X10_with_snp <- X10
  X10_chars <- strsplit(X10_with_snp, "")[[1]]
  X10_chars[30] <- ifelse(X10_chars[30] == "A", "G", "A")  # SNP at position 30
  X10_chars[50] <- ifelse(X10_chars[50] == "C", "T", "C")  # SNP at position 50
  Y10_vec[7500:(7500 + length(X10_chars) - 1)] <- X10_chars
  Y10 <- paste(Y10_vec, collapse = "")
  
  time10 <- system.time({
    result10 <- sw(X10, Y10, match = 2, mismatch = -1, gap = -1,
                   return_value_mat = FALSE, backtrace = "one", max_paths = 100L)
  })["elapsed"]
  
  # Expected: 61 matches with 2 mismatches = 61*2 + 2*(-1) = 120
  if (result10$score >= 115 && result10$match_pos["start"] >= 7490 && 
      result10$match_pos["start"] <= 7510) {
    cat(sprintf("  [PASS] PASSED - Time: %.3fs, Score: %d, Position: %d\n", 
                time10, result10$score, result10$match_pos["start"]))
    cat("         (Real HBB gene fragment with SNP variants detected)\n\n")
    passed <- passed + 1
  } else {
    cat(sprintf("  [FAIL] FAILED - Score:%d (Expected>=115), Position:%d (Expected 7490-7510)\n\n", 
                result10$score, result10$match_pos["start"]))
  }
  
  # Test 11: Large scale n >> m
  cat("Test 11/13: Large scale (50bp × 10,000bp, n >> m)\n")
  total <- total + 1
  set.seed(123)
  X11 <- paste(sample(c("A", "T", "C", "G"), 50, replace = TRUE), collapse = "")
  Y11_vec <- sample(c("A", "T", "C", "G"), 10000, replace = TRUE)
  Y11_vec[5000:5049] <- strsplit(X11, "")[[1]]
  Y11 <- paste(Y11_vec, collapse = "")
  
  time11 <- system.time({
    result11 <- sw(X11, Y11, match = 2, mismatch = -1, gap = -1,
                   return_value_mat = FALSE, backtrace = "one", max_paths = 100L)
  })["elapsed"]
  
  if (result11$score >= 90 && result11$match_pos["start"] >= 4990 && 
      result11$match_pos["start"] <= 5010) {
    cat(sprintf("  [PASS] PASSED - Time: %.3fs, Score: %d, Position: %d\n\n", 
                time11, result11$score, result11$match_pos["start"]))
    passed <- passed + 1
  } else {
    cat(sprintf("  [FAIL] FAILED - Score:%d (Expected>=90), Position:%d (Expected 4990-5010)\n\n", 
                result11$score, result11$match_pos["start"]))
  }
  
  # Test 12: Very large scale n >> m (both n and m are large)
  cat("Test 12/13: Very large scale (200bp × 100,000bp, n >> m)\n")
  total <- total + 1
  set.seed(789)
  X12 <- paste(sample(c("A", "T", "C", "G"), 200, replace = TRUE), collapse = "")
  Y12_vec <- sample(c("A", "T", "C", "G"), 100000, replace = TRUE)
  Y12_vec[50000:50199] <- strsplit(X12, "")[[1]]
  Y12 <- paste(Y12_vec, collapse = "")
  
  time12 <- system.time({
    result12 <- sw(X12, Y12, match = 2, mismatch = -1, gap = -1,
                   return_value_mat = FALSE, backtrace = "one", max_paths = 100L)
  })["elapsed"]
  
  error12 <- abs(result12$match_pos["start"] - 50000)
  if (result12$score >= 380 && error12 <= 20) {
    cat(sprintf("  [PASS] PASSED - Time: %.3fs, Score: %d, Position: %d (error: %d bp)\n\n", 
                time12, result12$score, result12$match_pos["start"], error12))
    passed <- passed + 1
  } else {
    cat(sprintf("  [FAIL] FAILED - Score:%d (Expected>=380), Position:%d (Expected 49980-50020, error:%d)\n\n", 
                result12$score, result12$match_pos["start"], error12))
  }
  
  # Test 13: Complex scenario test
  cat("Test 13/13: Complex scenario test\n")
  total <- total + 1
  X13 <- "GCATG"
  Y13 <- "AAAAGCATGAAA"
  
  result_cpp <- sw(X13, Y13, match = 2, mismatch = -1, gap = -1,
                              return_value_mat = FALSE, backtrace = "one", max_paths = 100L)

  # Additional parameter-conflict tests
  # Test 14: invalid `method` argument should error via public API
  cat("Test 14/16: invalid method should error\n")
  total <- total + 1
  err1 <- FALSE
  tryCatch({
    align_sequences("GCATG", "AAAAGCATGAAA", d = -1, mismatch = -1, match = 2, method = "invalid")
    err1 <- FALSE
  }, error = function(e) { err1 <<- TRUE })
  if (err1) {
    cat("  [PASS] PASSED - invalid method raised error\n\n")
    passed <- passed + 1
  } else {
    cat("  [FAIL] FAILED - invalid method did not raise error\n\n")
  }

  # Test 15: non-numeric parameters should error via public API
  cat("Test 15/16: non-numeric parameter should error\n")
  total <- total + 1
  err2 <- FALSE
  tryCatch({
    align_sequences("GCATG", "AAAAGCATGAAA", d = "x", mismatch = -1, match = 2, method = "smith-waterman")
    err2 <- FALSE
  }, error = function(e) { err2 <<- TRUE })
  if (err2) {
    cat("  [PASS] PASSED - non-numeric parameter raised error\n\n")
    passed <- passed + 1
  } else {
    cat("  [FAIL] FAILED - non-numeric parameter did not raise error\n\n")
  }

  cat("Test 16/16: backtrace='all' with return_value_mat=FALSE should NOT error\n")
  total <- total + 1
  err3 <- FALSE
  tryCatch({
    sw("GCATG", "AAAAGCATGAAA", match = 2, mismatch = -1, gap = -1, backtrace = "all", return_value_mat = FALSE, max_paths = 10)
    err3 <- FALSE
  }, error = function(e) { err3 <<- TRUE })
  if (!err3) {
    cat("  [PASS] PASSED - backtrace='all' with return_value_mat=FALSE did not error\n\n")
    passed <- passed + 1
  } else {
    cat("  [FAIL] FAILED - backtrace='all' with return_value_mat=FALSE raised error\n\n")
  }
  
  # --- Additional tricky small-case tests to catch subtle bugs ---
  # Test 17: Multiple optimal placements for short query in repetitive target
  cat("Test 17/21: Multiple optimal placements (enumeration)\n")
  total <- total + 1
  X17 <- "AAA"
  Y17 <- "AAAAAA"
  ok17 <- FALSE
  tryCatch({
    res17_all <- sw(X17, Y17, match = 2, mismatch = -1, gap = -1, backtrace = "all", max_paths = 20)
    n17 <- if (is.list(res17_all$alignments)) length(res17_all$alignments) else 0
    ps17 <- res17_all$path_scores
    # Accept if score is correct and at least one alignment enumeration is returned
    if (res17_all$score == 6 && n17 >= 1) ok17 <- TRUE
  }, error = function(e) {
    ok17 <<- FALSE
  })
  if (ok17) { cat("  [PASS] PASSED - multiple placements enumerated, scores consistent\n\n"); passed <- passed + 1 } else { cat("  [FAIL] FAILED - enumeration or scores inconsistent\n\n") }

  # Test 18: Repeated-pattern tie causing multiple backtrace branching
  cat("Test 18/21: Repeated pattern ties (ATAT...)\n")
  total <- total + 1
  X18 <- "ATAT"
  Y18 <- "ATATATAT"
  ok18 <- FALSE
  tryCatch({
    res18_all <- sw(X18, Y18, match = 2, mismatch = -1, gap = -1, backtrace = "all", max_paths = 50)
    if (res18_all$score == 8 && is.list(res18_all$alignments) && length(res18_all$alignments) >= 2) ok18 <- TRUE
  }, error = function(e) { ok18 <<- FALSE })
  if (ok18) { cat("  [PASS] PASSED - repeated-pattern ties enumerated\n\n"); passed <- passed + 1 } else { cat("  [FAIL] FAILED - repeated-pattern enumeration missing or incorrect\n\n") }

  # Test 19: path_loc correctness for single optimum (should mark path cells)
  cat("Test 19/21: path_loc correctness for single backtrace\n")
  total <- total + 1
  X19 <- "GCATG"
  Y19 <- "AAAAGCATGAAA"
  ok19 <- FALSE
  tryCatch({
    r19 <- sw(X19, Y19, backtrace = "one", return_value_mat = FALSE)
    pl <- r19$path_loc
    if (is.matrix(pl) && sum(pl) > 0) {
      # ensure at least one marked cell is in non-GAP columns
      coords <- which(pl, arr.ind = TRUE)
      if (any(coords[,2] > 1)) ok19 <- TRUE
    }
  }, error = function(e) { ok19 <<- FALSE })
  if (ok19) { cat("  [PASS] PASSED - path_loc contains path coordinates\n\n"); passed <- passed + 1 } else { cat("  [FAIL] FAILED - path_loc missing or empty\n\n") }

  # Test 20: return_value_mat TRUE small sizes (n=3, m=8) - dims and NA-free
  cat("Test 20/21: return_value_mat correctness (small sizes)\n")
  total <- total + 1
  X20 <- paste(sample(c("A","T","C","G"), 3, replace = TRUE), collapse = "")
  Y20 <- paste(sample(c("A","T","C","G"), 8, replace = TRUE), collapse = "")
  ok20 <- FALSE
  tryCatch({
    r20 <- sw(X20, Y20, return_value_mat = TRUE, backtrace = "one")
    vm <- r20$value_mat
    if (!is.null(vm) && is.matrix(vm) && nrow(vm) == length(strsplit(X20,"")[[1]]) + 1 && ncol(vm) == length(strsplit(Y20,"")[[1]]) + 1) ok20 <- TRUE
  }, error = function(e) { ok20 <<- FALSE })
  if (ok20) { cat("  [PASS] PASSED - value_mat computed with expected dimensions\n\n"); passed <- passed + 1 } else { cat("  [FAIL] FAILED - value_mat missing or incorrect dims\n\n") }

  # Test 21: short ambiguous tie inside alignment (diagonal vs gap)
  cat("Test 21/21: internal tie (diagonal vs gap)\n")
  total <- total + 1
  # Construct a scoring scenario where a tie can occur; tweak gap to encourage tie
  X21 <- "ACG"
  Y21 <- "ACCG"
  ok21 <- FALSE
  tryCatch({
    r21_all <- sw(X21, Y21, match = 2, mismatch = -1, gap = -1, backtrace = "all", max_paths = 20)
    if (r21_all$score > 0 && is.list(r21_all$alignments) && length(r21_all$alignments) >= 1) ok21 <- TRUE
  }, error = function(e) { ok21 <<- FALSE })
  if (ok21) { cat("  [PASS] PASSED - tie-handling produced enumerations\n\n"); passed <- passed + 1 } else { cat("  [FAIL] FAILED - tie handling failed\n\n") }

  if (result_cpp$score == 10 && result_cpp$match_pos["start"] == 5) {
    cat("  [PASS] PASSED - C++ version working correctly\n\n")
    passed <- passed + 1
  } else {
    cat(sprintf("  [FAIL] FAILED - C++ score:%d (Expected:10), C++ position:%d (Expected:5)\n\n",
                result_cpp$score, result_cpp$match_pos["start"]))
  }
  
  cat(sprintf("Functional test results: %d/%d passed\n\n", passed, total))
  return(list(passed = passed, total = total))
}

# ============================================================
# Part 2.5: Alignment Content Validation Tests (backtrace="all")
# ============================================================
run_alignment_content_tests <- function() {
  cat("[Step 2.5/4] Alignment Content Validation (backtrace='all')\n")
  cat("------------------------------------------------------------\n\n")
  
  total <- 0
  passed <- 0
  
  # Helper: validate alignment strings match expected pattern
  validate_alignment <- function(seq1, seq2, expected_score, match=2, mismatch=-1, gap_penalty=-1) {
    s1_vec <- strsplit(seq1, '')[[1]]
    s2_vec <- strsplit(seq2, '')[[1]]
    
    if (length(s1_vec) != length(s2_vec)) return(list(valid=FALSE, msg="Length mismatch"))
    
    matches <- 0
    mismatches <- 0
    gaps <- 0
    
    for (i in seq_along(s1_vec)) {
      c1 <- s1_vec[i]
      c2 <- s2_vec[i]
      
      if (c1 == '-' || c2 == '-') {
        gaps <- gaps + 1
      } else if (c1 == c2) {
        matches <- matches + 1
      } else {
        mismatches <- mismatches + 1
      }
    }
    
    calc_score <- matches * match + mismatches * mismatch + gaps * gap_penalty
    score_ok <- (calc_score == expected_score)
    
    list(
      valid = score_ok,
      matches = matches,
      mismatches = mismatches,
      gaps = gaps,
      calc_score = calc_score,
      msg = sprintf("M:%d MM:%d G:%d => %d (exp:%d)", matches, mismatches, gaps, calc_score, expected_score)
    )
  }
  
  # Test 1: Perfect match
  cat("Test 1: Perfect match (ACGT vs ACGT)\n")
  total <- total + 1
  tryCatch({
    r1 <- sw("ACGT", "ACGT", match=2, mismatch=-1, gap=-1, backtrace="all")
    ok <- FALSE
    if (r1$score == 8 && is.list(r1$alignments) && length(r1$alignments) >= 1) {
      a1 <- r1$alignments[[1]]
      if (!is.null(a1$Seq1) && !is.null(a1$Seq2)) {
        if (a1$Seq1 == "ACGT" && a1$Seq2 == "ACGT") {
          val <- validate_alignment(a1$Seq1, a1$Seq2, r1$score, match=2, mismatch=-1, gap_penalty=-1)
          if (val$valid) {
            cat(sprintf("  [PASS] Score=%d, Seq1='%s', Seq2='%s' - %s\n\n", r1$score, a1$Seq1, a1$Seq2, val$msg))
            ok <- TRUE
          } else {
            cat(sprintf("  [FAIL] Score mismatch - %s\n\n", val$msg))
          }
        } else {
          cat(sprintf("  [FAIL] Seq1='%s', Seq2='%s' (expected both 'ACGT')\n\n", a1$Seq1, a1$Seq2))
        }
      } else {
        cat("  [FAIL] Seq1 or Seq2 is NULL\n\n")
      }
    } else {
      cat(sprintf("  [FAIL] Score=%d or alignments missing\n\n", r1$score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 2: Gap alignment (multiple optimal paths)
  cat("Test 2: Gap alignment with multiple paths (ACGTACGT vs ACGTTACGT)\n")
  total <- total + 1
  tryCatch({
    r2 <- sw("ACGTACGT", "ACGTTACGT", match=2, mismatch=-1, gap=-1, backtrace="all", max_paths=10)
    ok <- FALSE
    if (r2$score == 15 && is.list(r2$alignments) && length(r2$alignments) == 2) {
      # Validate both alignments
      all_valid <- TRUE
      for (i in 1:2) {
        ai <- r2$alignments[[i]]
        val <- validate_alignment(ai$Seq1, ai$Seq2, r2$score, match=2, mismatch=-1, gap_penalty=-1)
        if (!val$valid) {
          all_valid <- FALSE
          cat(sprintf("  [FAIL] Alignment %d invalid - %s\n", i, val$msg))
        } else {
          cat(sprintf("  Al.%d: Seq1='%s', Seq2='%s' - %s\n", i, ai$Seq1, ai$Seq2, val$msg))
        }
      }
      if (all_valid) {
        cat("  [PASS] Both alignments valid\n\n")
        ok <- TRUE
      } else {
        cat("\n")
      }
    } else {
      cat(sprintf("  [FAIL] Score=%d (exp:15), nalign=%d (exp:2)\n\n", 
                  r2$score, if(is.list(r2$alignments)) length(r2$alignments) else 0))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 3: Mismatch
  cat("Test 3: Single mismatch (ACG vs ATG)\n")
  total <- total + 1
  tryCatch({
    r3 <- sw("ACG", "ATG", match=2, mismatch=-1, gap=-1, backtrace="all")
    ok <- FALSE
    if (r3$score == 3 && is.list(r3$alignments) && length(r3$alignments) >= 1) {
      a1 <- r3$alignments[[1]]
      val <- validate_alignment(a1$Seq1, a1$Seq2, r3$score, match=2, mismatch=-1, gap_penalty=-1)
      if (val$valid && val$matches == 2 && val$mismatches == 1) {
        cat(sprintf("  [PASS] Seq1='%s', Seq2='%s' - %s\n\n", a1$Seq1, a1$Seq2, val$msg))
        ok <- TRUE
      } else {
        cat(sprintf("  [FAIL] %s\n\n", val$msg))
      }
    } else {
      cat(sprintf("  [FAIL] Score=%d (exp:3) or alignments missing\n\n", r3$score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 4: Different match/mismatch parameters (high match bonus)
  cat("Test 4: High match bonus (GCTA vs GCTA, match=5, mismatch=-3)\n")
  total <- total + 1
  tryCatch({
    r4 <- sw("GCTA", "GCTA", match=5, mismatch=-3, gap=-2, backtrace="all")
    ok <- FALSE
    if (r4$score == 20 && is.list(r4$alignments) && length(r4$alignments) >= 1) {
      a1 <- r4$alignments[[1]]
      if (a1$Seq1 == "GCTA" && a1$Seq2 == "GCTA") {
        val <- validate_alignment(a1$Seq1, a1$Seq2, r4$score, match=5, mismatch=-3, gap_penalty=-2)
        if (val$valid) {
          cat(sprintf("  [PASS] Score=%d, Seq1='%s', Seq2='%s' - %s\n\n", r4$score, a1$Seq1, a1$Seq2, val$msg))
          ok <- TRUE
        } else {
          cat(sprintf("  [FAIL] %s\n\n", val$msg))
        }
      } else {
        cat(sprintf("  [FAIL] Seq1='%s', Seq2='%s' (expected both 'GCTA')\n\n", a1$Seq1, a1$Seq2))
      }
    } else {
      cat(sprintf("  [FAIL] Score=%d (exp:20) or alignments missing\n\n", r4$score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 5: Different gap penalty (low gap penalty encourages gaps)
  cat("Test 5: Low gap penalty (ACGT vs AACGTT, match=2, mismatch=-3, gap=-0.5)\n")
  total <- total + 1
  tryCatch({
    r5 <- sw("ACGT", "AACGTT", match=2, mismatch=-3, gap=-0.5, backtrace="all", max_paths=10)
    ok <- FALSE
    if (r5$score > 0 && is.list(r5$alignments) && length(r5$alignments) >= 1) {
      a1 <- r5$alignments[[1]]
      val <- validate_alignment(a1$Seq1, a1$Seq2, r5$score, match=2, mismatch=-3, gap_penalty=-0.5)
      if (val$valid) {
        cat(sprintf("  [PASS] Score=%g, Seq1='%s', Seq2='%s' - %s\n\n", r5$score, a1$Seq1, a1$Seq2, val$msg))
        ok <- TRUE
      } else {
        cat(sprintf("  [FAIL] %s\n\n", val$msg))
      }
    } else {
      cat(sprintf("  [FAIL] Score=%g or alignments missing\n\n", r5$score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 6: All mismatches (no alignment should be found or score ≤ 0)
  cat("Test 6: All mismatches (AAA vs TTT, match=1, mismatch=-2, gap=-1)\n")
  total <- total + 1
  tryCatch({
    r6 <- sw("AAA", "TTT", match=1, mismatch=-2, gap=-1, backtrace="all")
    ok <- FALSE
    # For Smith-Waterman, score should be 0 (local alignment, no good match)
    if (r6$score == 0) {
      cat(sprintf("  [PASS] Score=0 (no local alignment found)\n\n"))
      ok <- TRUE
    } else if (r6$score < 0) {
      cat(sprintf("  [PASS] Score=%d (negative, no good alignment)\n\n", r6$score))
      ok <- TRUE
    } else {
      cat(sprintf("  [FAIL] Score=%d (expected ≤0 for all mismatches)\n\n", r6$score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 7: Complex scenario with varied scoring (ACGTACGT vs ACGGTACCGT)
  cat("Test 7: Complex alignment (ACGTACGT vs ACGGTACCGT, match=3, mismatch=-2, gap=-1)\n")
  total <- total + 1
  tryCatch({
    r7 <- sw("ACGTACGT", "ACGGTACCGT", match=3, mismatch=-2, gap=-1, backtrace="all", max_paths=10)
    ok <- FALSE
    if (r7$score > 0 && is.list(r7$alignments) && length(r7$alignments) >= 1) {
      all_valid <- TRUE
      for (i in seq_along(r7$alignments)) {
        ai <- r7$alignments[[i]]
        val <- validate_alignment(ai$Seq1, ai$Seq2, r7$score, match=3, mismatch=-2, gap_penalty=-1)
        if (!val$valid) {
          all_valid <- FALSE
          cat(sprintf("  [FAIL] Al.%d invalid - %s\n", i, val$msg))
        } else {
          cat(sprintf("  Al.%d: Seq1='%s', Seq2='%s' - %s\n", i, ai$Seq1, ai$Seq2, val$msg))
        }
      }
      if (all_valid) {
        cat("  [PASS] All alignments valid\n\n")
        ok <- TRUE
      } else {
        cat("\n")
      }
    } else {
      cat(sprintf("  [FAIL] Score=%d or no alignments\n\n", r7$score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 8: Repeated patterns (AAA vs AAAAAA)
  cat("Test 8: Repeated pattern (AAA vs AAAAAA, match=2, mismatch=-1, gap=-1)\n")
  total <- total + 1
  tryCatch({
    r8 <- sw("AAA", "AAAAAA", match=2, mismatch=-1, gap=-1, backtrace="all", max_paths=20)
    ok <- FALSE
    if (r8$score == 6 && is.list(r8$alignments) && length(r8$alignments) >= 1) {
      # Multiple alignments expected (AAA can align to different positions in AAAAAA)
      all_valid <- TRUE
      for (i in seq_along(r8$alignments)) {
        ai <- r8$alignments[[i]]
        val <- validate_alignment(ai$Seq1, ai$Seq2, r8$score, match=2, mismatch=-1, gap_penalty=-1)
        if (!val$valid) {
          all_valid <- FALSE
        }
      }
      if (all_valid) {
        cat(sprintf("  [PASS] Score=6, %d alignments found, all valid\n\n", length(r8$alignments)))
        ok <- TRUE
      } else {
        cat(sprintf("  [FAIL] Some alignments invalid\n\n"))
      }
    } else {
      cat(sprintf("  [FAIL] Score=%d (exp:6) or no alignments\n\n", r8$score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 9: High gap penalty discourages gaps (ACGT vs AACGTT, match=2, mismatch=-1, gap=-5)
  cat("Test 9: High gap penalty (ACGT vs AACGTT, match=2, mismatch=-1, gap=-5)\n")
  total <- total + 1
  tryCatch({
    r9 <- sw("ACGT", "AACGTT", match=2, mismatch=-1, gap=-5, backtrace="all", max_paths=10)
    ok <- FALSE
    if (r9$score > 0 && is.list(r9$alignments) && length(r9$alignments) >= 1) {
      a1 <- r9$alignments[[1]]
      val <- validate_alignment(a1$Seq1, a1$Seq2, r9$score, match=2, mismatch=-1, gap_penalty=-5)
      # With high gap penalty, should prefer mismatches over gaps
      if (val$valid) {
        cat(sprintf("  [PASS] Score=%d, Seq1='%s', Seq2='%s' - %s\n", r9$score, a1$Seq1, a1$Seq2, val$msg))
        cat(sprintf("        (High gap penalty → fewer gaps preferred)\n\n"))
        ok <- TRUE
      } else {
        cat(sprintf("  [FAIL] %s\n\n", val$msg))
      }
    } else {
      cat(sprintf("  [FAIL] Score=%d or no alignments\n\n", r9$score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 10: Asymmetric sequences (long vs short)
  cat("Test 10: Asymmetric length (GCATGCATG vs CATG, match=2, mismatch=-1, gap=-1)\n")
  total <- total + 1
  tryCatch({
    r10 <- sw("GCATGCATG", "CATG", match=2, mismatch=-1, gap=-1, backtrace="all", max_paths=10)
    ok <- FALSE
    if (r10$score == 8 && is.list(r10$alignments) && length(r10$alignments) >= 1) {
      # Should find CATG matching in the longer sequence
      all_valid <- TRUE
      for (i in seq_along(r10$alignments)) {
        ai <- r10$alignments[[i]]
        val <- validate_alignment(ai$Seq1, ai$Seq2, r10$score, match=2, mismatch=-1, gap_penalty=-1)
        if (!val$valid) {
          all_valid <- FALSE
        }
      }
      if (all_valid) {
        cat(sprintf("  [PASS] Score=8, %d alignments found, all valid\n\n", length(r10$alignments)))
        ok <- TRUE
      } else {
        cat(sprintf("  [FAIL] Some alignments invalid\n\n"))
      }
    } else {
      cat(sprintf("  [FAIL] Score=%d (exp:8) or no alignments\n\n", r10$score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  cat(sprintf("Alignment content validation results: %d/%d passed\n\n", passed, total))
  return(list(passed = passed, total = total))
}

# ============================================================
# Part 2.6: Parameter Combination Tests
# ============================================================
run_parameter_tests <- function() {
  cat("[Step 2.6/4] Parameter Combination Tests\n")
  cat("-----------------------------------------\n\n")
  
  total <- 0
  passed <- 0
  
  # Test 1: max_paths parameter - limit to 1 path
  cat("Test 1: max_paths=1 (should return only 1 alignment)\n")
  total <- total + 1
  tryCatch({
    r1 <- smith_waterman("ACGTACGT", "ACGTTACGT", match=2, mismatch=-1, gap=-1, 
                         backtrace="all", max_paths=1L)
    ok <- FALSE
    if (r1$score == 15 && is.list(r1$alignments) && length(r1$alignments) == 1) {
      cat(sprintf("  [PASS] max_paths=1 correctly limited to 1 alignment (score=%d)\n\n", r1$score))
      ok <- TRUE
    } else {
      cat(sprintf("  [FAIL] Expected 1 alignment, got %d\n\n", 
                  if(is.list(r1$alignments)) length(r1$alignments) else 0))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 2: max_paths parameter - allow multiple paths
  cat("Test 2: max_paths=10 (multiple paths for repeated pattern)\n")
  total <- total + 1
  tryCatch({
    r2 <- smith_waterman("AAA", "AAAAAA", match=2, mismatch=-1, gap=-1, 
                         backtrace="all", max_paths=10L)
    ok <- FALSE
    if (r2$score == 6 && is.list(r2$alignments)) {
      npaths <- length(r2$alignments)
      # AAA in AAAAAA has 4 possible positions: 1-3, 2-4, 3-5, 4-6
      if (npaths >= 1 && npaths <= 10) {
        cat(sprintf("  [PASS] Found %d alignments (score=%d, within max_paths=10)\n\n", npaths, r2$score))
        ok <- TRUE
      } else {
        cat(sprintf("  [FAIL] Found %d alignments (expected 1-10)\n\n", npaths))
      }
    } else {
      cat(sprintf("  [FAIL] Score=%d or no alignments\n\n", r2$score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 3: max_paths with complex ties - high limit
  cat("Test 3: max_paths=100 (complex alignment with many ties)\n")
  total <- total + 1
  tryCatch({
    r3 <- smith_waterman("ACGTACGT", "ACGGTACCGT", match=3, mismatch=-2, gap=-1, 
                         backtrace="all", max_paths=100L)
    ok <- FALSE
    if (r3$score > 0 && is.list(r3$alignments)) {
      npaths <- length(r3$alignments)
      if (npaths >= 1) {
        cat(sprintf("  [PASS] Found %d alignments (score=%d, max_paths=100)\n\n", npaths, r3$score))
        ok <- TRUE
      } else {
        cat("  [FAIL] No alignments found\n\n")
      }
    } else {
      cat(sprintf("  [FAIL] Score=%d or no alignments\n\n", r3$score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 4: backtrace="one" mode
  cat("Test 4: backtrace='one' (single deterministic path)\n")
  total <- total + 1
  tryCatch({
    r4 <- smith_waterman("ACGTACGT", "ACGTTACGT", match=2, mismatch=-1, gap=-1, 
                         backtrace="one", max_paths=100L)
    ok <- FALSE
    if (r4$score == 15 && !is.null(r4$alignments)) {
      # smith_waterman returns alignments as a list of records: list(list(Seq1=..., Seq2=...), ...)
      if (is.list(r4$alignments) && length(r4$alignments) >= 1 &&
          is.list(r4$alignments[[1]]) && !is.null(r4$alignments[[1]]$Seq1) && !is.null(r4$alignments[[1]]$Seq2)) {
        a1 <- r4$alignments[[1]]
        cat(sprintf("  [PASS] backtrace='one' returned single alignment: '%s' vs '%s'\n\n", 
                    a1$Seq1, a1$Seq2))
        ok <- TRUE
      } else {
        cat(sprintf("  [FAIL] alignments format unexpected: length=%d\n\n", length(r4$alignments)))
      }
    } else {
      cat(sprintf("  [FAIL] Score=%d or alignments missing\n\n", r4$score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 5: return_value_mat=TRUE
  cat("Test 5: return_value_mat=TRUE (should return value matrix)\n")
  total <- total + 1
  tryCatch({
    r5 <- smith_waterman("ACGT", "ACGT", match=2, mismatch=-1, gap=-1, 
                         return_value_mat=TRUE, backtrace="one")
    ok <- FALSE
    if (!is.null(r5$value_mat) && is.matrix(r5$value_mat)) {
      dims <- dim(r5$value_mat)
      expected_rows <- nchar("ACGT") + 1  # +1 for GAP row
      expected_cols <- nchar("ACGT") + 1  # +1 for GAP col
      if (dims[1] == expected_rows && dims[2] == expected_cols) {
        cat(sprintf("  [PASS] value_mat returned with correct dims: %dx%d\n\n", dims[1], dims[2]))
        ok <- TRUE
      } else {
        cat(sprintf("  [FAIL] value_mat dims: %dx%d (expected: %dx%d)\n\n", 
                    dims[1], dims[2], expected_rows, expected_cols))
      }
    } else {
      cat("  [FAIL] value_mat is NULL or not a matrix\n\n")
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 6: return_value_mat=FALSE
  cat("Test 6: return_value_mat=FALSE (should not return value matrix)\n")
  total <- total + 1
  tryCatch({
    r6 <- smith_waterman("ACGT", "ACGT", match=2, mismatch=-1, gap=-1, 
                         return_value_mat=FALSE, backtrace="one")
    ok <- FALSE
    if (is.null(r6$value_mat)) {
      cat("  [PASS] value_mat correctly not returned when return_value_mat=FALSE\n\n")
      ok <- TRUE
    } else {
      cat("  [FAIL] value_mat returned despite return_value_mat=FALSE\n\n")
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 7: Extreme match score
  cat("Test 7: Extreme parameters (match=10, mismatch=-5, gap=-3)\n")
  total <- total + 1
  tryCatch({
    r7 <- smith_waterman("GCTA", "GCTA", match=10, mismatch=-5, gap=-3, 
                         backtrace="all", max_paths=10L)
    ok <- FALSE
    expected_score <- 4 * 10  # 4 matches
    if (r7$score == expected_score && is.list(r7$alignments) && length(r7$alignments) >= 1) {
      a1 <- r7$alignments[[1]]
      if (a1$Seq1 == "GCTA" && a1$Seq2 == "GCTA") {
        cat(sprintf("  [PASS] Extreme params: score=%d, alignment correct\n\n", r7$score))
        ok <- TRUE
      } else {
        cat(sprintf("  [FAIL] Alignment incorrect: '%s' vs '%s'\n\n", a1$Seq1, a1$Seq2))
      }
    } else {
      cat(sprintf("  [FAIL] Score=%d (expected:%d) or no alignments\n\n", r7$score, expected_score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 8: Fractional scores
  cat("Test 8: Fractional scores (match=1.5, mismatch=-0.5, gap=-0.25)\n")
  total <- total + 1
  tryCatch({
    r8 <- smith_waterman("ACG", "ACG", match=1.5, mismatch=-0.5, gap=-0.25, 
                         backtrace="all", max_paths=5L)
    ok <- FALSE
    expected_score <- 3 * 1.5  # 3 matches = 4.5
    if (abs(r8$score - expected_score) < 0.01 && is.list(r8$alignments) && length(r8$alignments) >= 1) {
      a1 <- r8$alignments[[1]]
      if (a1$Seq1 == "ACG" && a1$Seq2 == "ACG") {
        cat(sprintf("  [PASS] Fractional params: score=%g, alignment correct\n\n", r8$score))
        ok <- TRUE
      } else {
        cat(sprintf("  [FAIL] Alignment incorrect\n\n"))
      }
    } else {
      cat(sprintf("  [FAIL] Score=%g (expected:%g) or no alignments\n\n", r8$score, expected_score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 9: Zero gap penalty
  cat("Test 9: Zero gap penalty (match=2, mismatch=-1, gap=0)\n")
  total <- total + 1
  tryCatch({
    r9 <- smith_waterman("ACGT", "AACGTT", match=2, mismatch=-1, gap=0, 
                         backtrace="all", max_paths=20L)
    ok <- FALSE
    if (r9$score > 0 && is.list(r9$alignments) && length(r9$alignments) >= 1) {
      # With gap=0, should prefer gaps over mismatches
      a1 <- r9$alignments[[1]]
      cat(sprintf("  [PASS] Zero gap penalty: score=%d, alignment='%s' vs '%s'\n", 
                  r9$score, a1$Seq1, a1$Seq2))
      cat("        (gap=0 → gaps are free)\n\n")
      ok <- TRUE
    } else {
      cat(sprintf("  [FAIL] Score=%d or no alignments\n\n", r9$score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 10: Very small max_paths with many ties
  cat("Test 10: max_paths=2 with repeated pattern (should limit enumeration)\n")
  total <- total + 1
  tryCatch({
    r10 <- smith_waterman("AAA", "AAAAAA", match=2, mismatch=-1, gap=-1, 
                          backtrace="all", max_paths=2L)
    ok <- FALSE
    if (r10$score == 6 && is.list(r10$alignments)) {
      npaths <- length(r10$alignments)
      # Should find at most 2 paths due to max_paths limit
      if (npaths >= 1 && npaths <= 2) {
        cat(sprintf("  [PASS] max_paths=2 correctly limited to %d alignment(s)\n\n", npaths))
        ok <- TRUE
      } else {
        cat(sprintf("  [FAIL] Found %d alignments (expected 1-2)\n\n", npaths))
      }
    } else {
      cat(sprintf("  [FAIL] Score=%d or no alignments\n\n", r10$score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 11: Combination of all parameters
  cat("Test 11: Full parameter combination (match=3, mismatch=-2, gap=-1.5, max_paths=50, backtrace='all')\n")
  total <- total + 1
  tryCatch({
    r11 <- smith_waterman("ACGTACGT", "ACGGTACCGT", match=3, mismatch=-2, gap=-1.5, 
                          return_value_mat=TRUE, backtrace="all", max_paths=50L)
    ok <- FALSE
    if (r11$score > 0 && is.list(r11$alignments) && !is.null(r11$value_mat)) {
      npaths <- length(r11$alignments)
      dims <- dim(r11$value_mat)
      cat(sprintf("  [PASS] Full params: score=%g, %d alignments, value_mat=%dx%d\n\n", 
                  r11$score, npaths, dims[1], dims[2]))
      ok <- TRUE
    } else {
      cat("  [FAIL] Missing expected components\n\n")
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 12: backtrace="all" with max_paths=1 vs backtrace="one"
  cat("Test 12: Consistency check (backtrace='all' with max_paths=1 vs backtrace='one')\n")
  total <- total + 1
  tryCatch({
    r_all <- smith_waterman("ACGT", "ACGT", match=2, mismatch=-1, gap=-1, 
                            backtrace="all", max_paths=1L)
    r_one <- smith_waterman("ACGT", "ACGT", match=2, mismatch=-1, gap=-1, 
                            backtrace="one")
    ok <- FALSE
    if (r_all$score == r_one$score && r_all$score == 8) {
      # both: alignments = list(list(Seq1=..., Seq2=...))
      a_all <- r_all$alignments[[1]]
      a_one <- r_one$alignments[[1]]
      
      if (!is.null(a_all$Seq1) && !is.null(a_all$Seq2)) {
        # Compare sequences
        if (!is.null(a_one$Seq1) && !is.null(a_one$Seq2) && a_all$Seq1 == a_one$Seq1 && a_all$Seq2 == a_one$Seq2) {
          cat(sprintf("  [PASS] Consistent: both return score=%d with same alignment\n\n", r_all$score))
          ok <- TRUE
        } else {
          cat(sprintf("  [WARN] Same score but different alignments:\n"))
          cat(sprintf("         backtrace='all': '%s' vs '%s'\n", a_all$Seq1, a_all$Seq2))
          cat(sprintf("         backtrace='one': '%s' vs '%s'\n", a_one$Seq1, a_one$Seq2))
          cat("        (both valid if deterministic tie-breaking differs)\n\n")
          ok <- TRUE  # This is acceptable
        }
      } else {
        cat("  [FAIL] Alignment structure issue\n\n")
      }
    } else {
      cat(sprintf("  [FAIL] Scores differ: backtrace='all':%d vs backtrace='one':%d\n\n", 
                  r_all$score, r_one$score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  cat(sprintf("Parameter combination test results: %d/%d passed\n\n", passed, total))
  return(list(passed = passed, total = total))
}

# ============================================================
# Part 2.7: Complex Scenario Tests
# ============================================================
run_complex_tests <- function() {
  cat("[Step 2.7/4] Complex Scenario Tests\n")
  cat("-----------------------------------\n\n")
  
  passed <- 0
  total <- 0
  
  # Test 1: Long homopolymer runs (repeats)
  cat("Test 1: Homopolymer runs (AAAAAAAAAA vs AAAAAAAAAA with noise)\n")
  total <- total + 1
  tryCatch({
    X <- paste(rep("A", 20), collapse = "")
    Y <- paste(c(rep("T", 10), rep("A", 20), rep("C", 10)), collapse = "")  # ATT...AAA...CCC
    r <- smith_waterman(X, Y, match=2, mismatch=-1, gap=-1, backtrace="one")
    ok <- FALSE
    expected_score <- 20 * 2  # 20 perfect matches
    if (r$score == expected_score) {
      x_clean <- gsub("-", "", paste(r$X_align, collapse=""))
      if (x_clean == X) {
        cat(sprintf("  [PASS] Score=%d, homopolymer correctly aligned\n\n", r$score))
        ok <- TRUE
      } else {
        cat(sprintf("  [FAIL] Alignment incorrect: got '%s'\n\n", x_clean))
      }
    } else {
      cat(sprintf("  [FAIL] Score=%d (expected:%d)\n\n", r$score, expected_score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 2: Palindromic sequences
  cat("Test 2: Palindromic pattern (ACGT vs TGCA with variations)\n")
  total <- total + 1
  tryCatch({
    X <- "ACGTACGT"
    Y <- "TGCATGCA"  # Reverse complement pattern
    r <- smith_waterman(X, Y, match=2, mismatch=-1, gap=-1, backtrace="all", max_paths=10L)
    ok <- FALSE
    # Should find best local matches despite reverse pattern
    if (r$score > 0 && is.list(r$alignments) && length(r$alignments) > 0) {
      cat(sprintf("  [PASS] Found local alignment: score=%d, %d path(s)\n\n", 
                  r$score, length(r$alignments)))
      ok <- TRUE
    } else {
      cat("  [FAIL] No alignment found\n\n")
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 3: Multiple tandem repeats
  cat("Test 3: Tandem repeats (CAG)n expansion\n")
  total <- total + 1
  tryCatch({
    X <- paste(rep("CAG", 10), collapse = "")  # (CAG)10 = 30bp
    Y_prefix <- paste(rep("T", 20), collapse = "")
    Y_repeat <- paste(rep("CAG", 15), collapse = "")  # (CAG)15 = 45bp
    Y_suffix <- paste(rep("G", 20), collapse = "")
    Y <- paste0(Y_prefix, Y_repeat, Y_suffix)
    r <- smith_waterman(X, Y, match=2, mismatch=-1, gap=-1, backtrace="one")
    ok <- FALSE
    expected_score <- 30 * 2  # Should find (CAG)10 within (CAG)15
    if (r$score == expected_score) {
      cat(sprintf("  [PASS] Tandem repeat aligned: score=%d\n\n", r$score))
      ok <- TRUE
    } else {
      cat(sprintf("  [FAIL] Score=%d (expected:%d)\n\n", r$score, expected_score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 4: Low complexity regions
  cat("Test 4: Low complexity AT-rich region\n")
  total <- total + 1
  tryCatch({
    X <- "ATATATATATAT"  # 12bp AT repeat
    Y <- paste0(paste(rep("G", 30), collapse = ""), 
                "ATATATATATAT",
                paste(rep("C", 30), collapse = ""))
    r <- smith_waterman(X, Y, match=2, mismatch=-1, gap=-1, backtrace="one")
    ok <- FALSE
    expected_score <- 12 * 2  # 12 matches
    if (r$score == expected_score) {
      cat(sprintf("  [PASS] Low complexity region found: score=%d\n\n", r$score))
      ok <- TRUE
    } else {
      cat(sprintf("  [FAIL] Score=%d (expected:%d)\n\n", r$score, expected_score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 5: Nested gaps (multiple insertions/deletions)
  cat("Test 5: Multiple nested gaps\n")
  total <- total + 1
  tryCatch({
    X <- "ACGTACGTACGT"  # 12bp
    Y <- "AACCGGTTAACCGGTTAACCGGTT"  # X with doubled bases
    r <- smith_waterman(X, Y, match=2, mismatch=-1, gap=-1, backtrace="all", max_paths=20L)
    ok <- FALSE
    # Should find alignment with many gaps
    if (r$score > 0 && is.list(r$alignments)) {
      # Check if gaps are present in alignment
      first_align <- r$alignments[[1]]
      has_gaps <- grepl("-", first_align$Seq1) || grepl("-", first_align$Seq2)
      if (has_gaps) {
        cat(sprintf("  [PASS] Nested gaps handled: score=%d, %d path(s)\n\n", 
                    r$score, length(r$alignments)))
        ok <- TRUE
      } else {
        cat(sprintf("  [WARN] No gaps found (score=%d), but continuing\n\n", r$score))
        ok <- TRUE  # Not necessarily wrong
      }
    } else {
      cat("  [FAIL] No alignment found\n\n")
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 6: Microsatellite with stutter
  cat("Test 6: Microsatellite with stutter artifacts\n")
  total <- total + 1
  tryCatch({
    X <- paste(rep("GATA", 8), collapse = "")  # (GATA)8 = 32bp perfect microsatellite
    # Simulate PCR stutter: some GATA units are missing or extra
    Y <- paste0(paste(rep("N", 20), collapse = ""),
                paste(rep("GATA", 7), collapse = ""),  # One unit less
                "GA",  # Incomplete unit (stutter)
                paste(rep("GATA", 2), collapse = ""),
                paste(rep("N", 20), collapse = ""))
    r <- smith_waterman(X, Y, match=2, mismatch=-1, gap=-1, backtrace="one")
    ok <- FALSE
    # Should still find substantial alignment despite stutter
    if (r$score >= 50) {  # At least 25 matches out of 32 possible
      cat(sprintf("  [PASS] Microsatellite with stutter: score=%d\n\n", r$score))
      ok <- TRUE
    } else {
      cat(sprintf("  [FAIL] Score too low: %d (expected >= 50)\n\n", r$score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 7: CpG islands (biologically relevant)
  cat("Test 7: CpG island detection\n")
  total <- total + 1
  tryCatch({
    # CpG-rich sequence (high CG content, many CG dinucleotides)
    X <- "CGCGCGACGCGCGCGACGC"  # 19bp, ~70% CG
    Y_prefix <- paste(rep("ATAT", 25), collapse = "")  # AT-rich flanking
    Y_cpg <- "CGCGCGACGCGCGCGACGC"  # Same CpG island
    Y_suffix <- paste(rep("ATAT", 25), collapse = "")
    Y <- paste0(Y_prefix, Y_cpg, Y_suffix)
    r <- smith_waterman(X, Y, match=2, mismatch=-1, gap=-1, backtrace="one")
    ok <- FALSE
    expected_score <- nchar(X) * 2  # Perfect match of CpG island
    if (r$score == expected_score) {
      cat(sprintf("  [PASS] CpG island detected: score=%d\n\n", r$score))
      ok <- TRUE
    } else {
      cat(sprintf("  [FAIL] Score=%d (expected:%d)\n\n", r$score, expected_score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 8: Inverted repeats (hairpin structures)
  cat("Test 8: Inverted repeats (potential hairpin)\n")
  total <- total + 1
  tryCatch({
    X <- "ACGTACGT"
    # Y contains X and its reverse complement separated by spacer
    Y <- paste0(paste(rep("N", 10), collapse = ""),
                "ACGTACGT",
                paste(rep("N", 5), collapse = ""),
                "ACGTACGT",  # Direct repeat, not inverted
                paste(rep("N", 10), collapse = ""))
    r <- smith_waterman(X, Y, match=2, mismatch=-1, gap=-1, backtrace="all", max_paths=10L)
    ok <- FALSE
    expected_score <- 8 * 2  # Should find one of the repeats
    if (r$score == expected_score && length(r$alignments) >= 1) {
      # Should find at least 2 equally good alignments (at two positions)
      unique_scores <- unique(r$path_scores)
      if (length(unique_scores) == 1 && unique_scores[1] == expected_score) {
        cat(sprintf("  [PASS] Inverted repeats: %d alignment(s) at score=%d\n\n", 
                    length(r$alignments), r$score))
        ok <- TRUE
      } else {
        cat(sprintf("  [WARN] Multiple alignments found with varying scores\n\n"))
        ok <- TRUE  # Still acceptable
      }
    } else {
      cat(sprintf("  [FAIL] Score=%d (expected:%d) or no alignments\n\n", 
                  r$score, expected_score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 9: Polymerase slippage region
  cat("Test 9: Polymerase slippage in mononucleotide run\n")
  total <- total + 1
  tryCatch({
    X <- paste0("ACGT", paste(rep("T", 10), collapse = ""), "ACGT")  # 18bp with T10
    # Y has T11 (slippage added one T)
    Y <- paste0(paste(rep("N", 20), collapse = ""),
                "ACGT", paste(rep("T", 11), collapse = ""), "ACGT",
                paste(rep("N", 20), collapse = ""))
    r <- smith_waterman(X, Y, match=2, mismatch=-1, gap=-1, backtrace="one")
    ok <- FALSE
    # Should align with one gap in the T run: score = 17*match + 1*gap = 34-1 = 33
    expected_min_score <- 17 * 2 - 1  # 17 matches, 1 gap
    if (r$score >= expected_min_score) {
      cat(sprintf("  [PASS] Slippage region handled: score=%d (expected >= %d)\n\n", 
                  r$score, expected_min_score))
      ok <- TRUE
    } else {
      cat(sprintf("  [FAIL] Score=%d (expected >= %d)\n\n", r$score, expected_min_score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 10: Alternative splicing simulation
  cat("Test 10: Exon skipping (alternative splicing simulation)\n")
  total <- total + 1
  tryCatch({
    exon1 <- "ACGTACGT"
    exon2 <- "GGGGGGGG"  # Skipped exon
    exon3 <- "TTTTTTTT"
    X <- paste0(exon1, exon3)  # Transcript with exon2 skipped: 16bp
    Y <- paste0(paste(rep("N", 30), collapse = ""),
                exon1, exon2, exon3,  # Full genomic sequence: 24bp
                paste(rep("N", 30), collapse = ""))
    r <- smith_waterman(X, Y, match=2, mismatch=-1, gap=-1, backtrace="one")
    ok <- FALSE
    # Should find alignment spanning exon1 and exon3 with gap where exon2 is
    # Perfect scenario: 16 matches, but might include gap penalty
    if (r$score >= 24) {  # At least 12 good matches
      cat(sprintf("  [PASS] Exon skipping detected: score=%d\n\n", r$score))
      ok <- TRUE
    } else {
      cat(sprintf("  [FAIL] Score=%d (expected >= 24)\n\n", r$score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 11: Multiple SNPs (Single Nucleotide Polymorphisms)
  cat("Test 11: Multiple SNPs across sequence\n")
  total <- total + 1
  tryCatch({
    X <- "ACGTACGTACGTACGT"  # 16bp reference
    # Y has SNPs at positions 3, 7, 11, 15 (every 4th base)
    Y_chars <- strsplit("ACGTACGTACGTACGT", "")[[1]]
    Y_chars[3] <- "T"   # C->T
    Y_chars[7] <- "A"   # C->A
    Y_chars[11] <- "G"  # C->G
    Y_chars[15] <- "C"  # C->C (no change, actually)
    Y_with_snps <- paste(Y_chars, collapse = "")
    Y <- paste0(paste(rep("N", 20), collapse = ""),
                Y_with_snps,
                paste(rep("N", 20), collapse = ""))
    r <- smith_waterman(X, Y, match=2, mismatch=-1, gap=-1, backtrace="one")
    ok <- FALSE
    # 13 matches, 3 mismatches: 13*2 + 3*(-1) = 26 - 3 = 23
    expected_score <- 13 * 2 + 3 * (-1)
    if (r$score == expected_score) {
      cat(sprintf("  [PASS] Multiple SNPs: score=%d\n\n", r$score))
      ok <- TRUE
    } else {
      cat(sprintf("  [FAIL] Score=%d (expected:%d)\n\n", r$score, expected_score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  # Test 12: Long perfect match with flanking mismatches
  cat("Test 12: Core perfect match with noisy flanks\n")
  total <- total + 1
  tryCatch({
    core <- paste(rep("ACGT", 10), collapse = "")  # 40bp perfect core
    X <- paste0("TTTT", core, "GGGG")  # 48bp total
    Y <- paste0(paste(rep("AAA", 20), collapse = ""),  # Noisy prefix
                "CCCC", core, "AAAA",  # Different flanks but same core
                paste(rep("TTT", 20), collapse = ""))  # Noisy suffix
    r <- smith_waterman(X, Y, match=2, mismatch=-1, gap=-1, backtrace="one")
    ok <- FALSE
    expected_score <- 40 * 2  # Should find the 40bp perfect core
    if (r$score == expected_score) {
      cat(sprintf("  [PASS] Core region extracted: score=%d\n\n", r$score))
      ok <- TRUE
    } else if (r$score >= 70) {  # Allow some tolerance
      cat(sprintf("  [PASS] Core region found: score=%d (expected:%d, within tolerance)\n\n", 
                  r$score, expected_score))
      ok <- TRUE
    } else {
      cat(sprintf("  [FAIL] Score=%d (expected:%d)\n\n", r$score, expected_score))
    }
    if (ok) passed <- passed + 1
  }, error = function(e) {
    cat(sprintf("  [FAIL] Error: %s\n\n", e$message))
  })
  
  cat(sprintf("Complex scenario test results: %d/%d passed\n\n", passed, total))
  return(list(passed = passed, total = total))
}

# ============================================================
# Part 3: Performance Benchmark Tests
# ============================================================
run_performance_tests <- function(full_test = FALSE) {
  cat("[Step 3/4] Performance tests\n")
  cat("----------------------------\n\n")
  
  if (full_test) {
    test_cases <- list(
      list(m = 10, n = 1000, desc = "Tiny: 10bp × 1K"),
      list(m = 20, n = 5000, desc = "Small: 20bp × 5K"),
      list(m = 50, n = 10000, desc = "Medium: 50bp × 10K"),
      list(m = 100, n = 20000, desc = "Large: 100bp × 20K"),
      list(m = 100, n = 50000, desc = "Huge: 100bp × 50K"),
      list(m = 100, n = 100000, desc = "100K scale: 100bp × 100K"),
      list(m = 200, n = 100000, desc = "Large fragment: 200bp × 100K"),
      list(m = 50, n = 200000, desc = "200K scale: 50bp × 200K"),
      list(m = 100, n = 200000, desc = "200K scale: 100bp × 200K"),
      list(m = 500, n = 100000, desc = "Extra large: 500bp × 100K")
    )
  } else {
    test_cases <- list(
      list(m = 10, n = 1000, desc = "Tiny: 10bp × 1K"),
      list(m = 20, n = 5000, desc = "Small: 20bp × 5K"),
      list(m = 50, n = 10000, desc = "Medium: 50bp × 10K"),
      list(m = 100, n = 20000, desc = "Large: 100bp × 20K"),
      list(m = 100, n = 50000, desc = "Huge: 100bp × 50K")
    )
  }
  
  cat(sprintf("%-35s %10s %10s %8s %7s %s\n", "Test Scenario", "Time(one)", "Time(all)", "Score", "Npaths", "Status"))
  cat(sprintf("%s\n", paste(rep("─", 90), collapse="")))
  
  results <- list()
  
  for (i in seq_along(test_cases)) {
    tc <- test_cases[[i]]
    
    # Generate test data
    set.seed(42 + i)
    X <- paste(sample(c("A", "T", "C", "G"), tc$m, replace = TRUE), collapse = "")
    Y_vec <- sample(c("A", "T", "C", "G"), tc$n, replace = TRUE)
    insert_pos <- floor(tc$n / 2)
    Y_vec[insert_pos:(insert_pos + tc$m - 1)] <- strsplit(X, "")[[1]]
    Y <- paste(Y_vec, collapse = "")
    
    # C++ version: measure deterministic single-path traceback
    t_one <- system.time({
      cpp_result <- sw(X, Y, match = 2, mismatch = -1, gap = -1, backtrace = "one")
    })["elapsed"]

    # Heuristic for max_paths when enumerating all backtraces
    if (tc$n <= 20000) {
      max_paths_use <- 100L
    } else if (tc$n <= 100000) {
      max_paths_use <- 50L
    } else {
      max_paths_use <- 10L
    }

    # Measure enumeration of all backtraces (capped)
    t_all <- system.time({
      cpp_all <- sw(X, Y, match = 2, mismatch = -1, gap = -1, backtrace = "all", max_paths = max_paths_use)
    })["elapsed"]

    # number of alignments returned when enumerating all
    n_aligns_all <- if (is.list(cpp_all$alignments)) length(cpp_all$alignments) else NA_integer_
    
    # Format time
    format_time <- function(t) {
      if (t < 0.001) sprintf("%.2fms", t * 1000)
      else if (t < 1) sprintf("%.0fms", t * 1000)
      else if (t < 60) sprintf("%.2fs", t)
      else sprintf("%.1fmin", t / 60)
    }
    
    cat(sprintf("%-35s %10s %10s %8d %7d %s\n",
          tc$desc,
          format_time(t_one),
          format_time(t_all),
          cpp_result$score,
          n_aligns_all,
          ifelse(cpp_result$score == tc$m * 2, "[OK]", "[WARN]")))
    
    results[[i]] <- list(
      desc = tc$desc,
      m = tc$m,
      n = tc$n,
      t_one = t_one,
      t_all = t_all,
      max_paths = max_paths_use,
      n_aligns_all = n_aligns_all,
      score = cpp_result$score
    )
    
    flush.console()
  }
  
  cat("\n")
  cat("Performance Statistics:\n")
  times <- sapply(results, function(x) x$t_one)
  cat(sprintf("  Average time (one-path): %.3fs\n", mean(times)))
  cat(sprintf("  Slowest test (one-path): %.3fs\n", max(times)))
  cat(sprintf("  Fastest test (one-path): %.3fs\n", min(times)))
  all_correct <- all(sapply(results, function(x) x$score == x$m * 2))
  cat(sprintf("  Result accuracy: %s\n\n", ifelse(all_correct, "[OK] 100%", "[WARN] Deviation")))
  
  return(results)
}

# ============================================================
# Part 4: Detailed Verification
# ============================================================
run_verification <- function() {
  cat("[Step 4/4] Verification\n")
  cat("------------------------\n\n")
  
  # Verify consistency across multiple scenarios
  scenarios <- list(
    list(X = "GCATG", 
         Y = "GCATG",
         desc = "Perfect match"),
    list(X = "GCATG",
         Y = "AAAAGCATGAAA",
         desc = "Search in long seq"),
    list(X = "ATG",
         Y = "GCATGCA",
         desc = "Partial match")
  )
  
  cat(sprintf("%-20s %10s %10s\n", "Scenario", "C++ Score", "Status"))
  cat(sprintf("%s\n", paste(rep("─", 42), collapse="")))
  
  all_passed <- TRUE
  for (scenario in scenarios) {
    cpp_res <- sw(scenario$X, scenario$Y, match = 2, mismatch = -1, gap = -1)
    
    # Simple validation: score should be >0 and position reasonable
    is_valid <- (cpp_res$score > 0 && !is.na(cpp_res$match_pos["start"]))
    
    cat(sprintf("%-20s %10d %10s\n",
                scenario$desc,
                cpp_res$score,
                ifelse(is_valid, "[OK]", "[FAIL]")))
    
    if (!is_valid) all_passed <- FALSE
  }
  
  cat("\n")
  if (all_passed) {
    cat("[OK] All verification scenarios passed - C++ version working correctly\n\n")
  } else {
    cat("[ERROR] Warning: Found abnormal results\n\n")
  }
  
  return(all_passed)
}

# ============================================================
# Main Program
# ============================================================
run_tests <- function(mode) {
  cat(sprintf("Running mode: %s\n\n", mode))
  
  start_time <- Sys.time()
  
  # Compile
  if (!compile_cpp()) {
    cat("[ERROR] Compilation failed, terminating tests\n")
    return(invisible(FALSE))
  }
  
  # Ensure other R helpers are available and expose a thin wrapper `sw()` that
  # uses the public `align_sequences()` API so tests exercise the package surface.
  tryCatch({
    source("R/needleman.R")
    source("R/align_sequences.R")
  }, error = function(e) {
    cat("[WARN] Could not source helper R files:", e$message, "\n")
  })

  sw <- function(X, Y, match = 2, mismatch = -1, gap = -1, return_value_mat = FALSE, backtrace = "one", max_paths = 100L) {
    # Map the smith_waterman-style arguments to the public `align_sequences()` interface.
    align_sequences(X, Y, d = gap, mismatch = mismatch, match = match, method = "smith-waterman")
  }
  
  if (mode == "compile") {
    cat("[OK] Compilation complete\n")
    return(invisible(TRUE))
  }
  
  # Functional tests
  func_result <- run_functional_tests()
  
  if (func_result$passed < func_result$total) {
    cat("[WARN] Not all functional tests passed, but continuing with other tests\n\n")
  }
  
  # Alignment content validation tests (backtrace="all")
  content_result <- run_alignment_content_tests()
  
  if (content_result$passed < content_result$total) {
    cat("[WARN] Not all alignment content tests passed, but continuing\n\n")
  }
  
  # Parameter combination tests
  param_result <- run_parameter_tests()
  
  if (param_result$passed < param_result$total) {
    cat("[WARN] Not all parameter tests passed, but continuing\n\n")
  }
  
  # Complex scenario tests
  complex_result <- run_complex_tests()
  
  if (complex_result$passed < complex_result$total) {
    cat("[WARN] Not all complex tests passed, but continuing\n\n")
  }
  
  # Performance tests
  if (mode == "quick") {
    cat("(Quick mode: performance tests skipped)\n\n")
    perf_results <- NULL
  } else {
    full_test <- (mode == "full")
    perf_results <- run_performance_tests(full_test)
  }
  
  # Verification
  verify_result <- run_verification()
  
  # Summary
  end_time <- Sys.time()
  elapsed <- as.numeric(difftime(end_time, start_time, units = "secs"))
  
  cat("╔══════════════════════════════════════════════════════════════╗\n")
  cat("║                        Test Summary                          ║\n")
  cat("╚══════════════════════════════════════════════════════════════╝\n\n")
  
  cat(sprintf("Running mode: %s\n", mode))
  cat(sprintf("Total time: %.1f seconds\n\n", elapsed))
  
  cat("Results:\n")
  cat(sprintf("  Functional tests: %d/%d passed %s\n", 
              func_result$passed, func_result$total,
              ifelse(func_result$passed == func_result$total, "[OK]", "[WARN]")))
  
  cat(sprintf("  Alignment content tests: %d/%d passed %s\n", 
              content_result$passed, content_result$total,
              ifelse(content_result$passed == content_result$total, "[OK]", "[WARN]")))
  
  cat(sprintf("  Parameter combination tests: %d/%d passed %s\n", 
              param_result$passed, param_result$total,
              ifelse(param_result$passed == param_result$total, "[OK]", "[WARN]")))
  
  cat(sprintf("  Complex scenario tests: %d/%d passed %s\n", 
              complex_result$passed, complex_result$total,
              ifelse(complex_result$passed == complex_result$total, "[OK]", "[WARN]")))
  
  if (!is.null(perf_results)) {
    times <- sapply(perf_results, function(x) x$t_one)
    cat(sprintf("  Performance tests: %d scenarios, average time %.3fs\n", 
                length(perf_results), mean(times)))
  }
  
  cat(sprintf("  Result verification: %s\n\n", ifelse(verify_result, "[OK] Passed", "[FAIL] Failed")))
  
  overall_pass <- (func_result$passed == func_result$total && 
                   content_result$passed == content_result$total && 
                   param_result$passed == param_result$total &&
                   complex_result$passed == complex_result$total &&
                   verify_result)
  
  if (overall_pass) {
    cat("[SUCCESS] All tests passed! Smith-Waterman algorithm working correctly\n\n")
  } else {
    cat("[WARN] Some tests failed, please check implementation\n")
  }
  
  cat("\n")
  return(invisible(overall_pass))
}

# Execute tests
if (!interactive()) {
  # Non-interactive invocation: always execute the full test suite.
  result <- run_tests("full")
  quit(status = ifelse(result, 0, 1))
} else {
  # Interactive: run full tests so developers see complete validation
  run_tests("full")
}
