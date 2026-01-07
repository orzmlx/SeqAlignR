
[![R-CMD-check](https://github.com/Leonnorblad/SeqAlignR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Leonnorblad/SeqAlignR/actions/workflows/R-CMD-check.yaml)
[![](https://cranlogs.r-pkg.org/badges/grand-total/SeqAlignR?color=brightgreen)](https://cran.r-project.org/package=SeqAlignR)


# SeqAlignR - Sequence Alignment and Visualization Tool
Sequence alignment and visualization tool designed to enhance understanding of sequence alignment algorithms, such as the Needleman-Wunsch algorithm. Through detailed matrix plot visualizations with arrows illustrating the path of different alignments, users can gain insights into how these algorithms score and identify optimal alignments between two sequences.

SeqAlignR also includes a Smith-Waterman local alignment implementation aimed at the common search scenario where the target sequence is much longer than the query (n >> m). For this mode, the computational core is implemented in C++ (Rcpp), and when you only need a single best traceback you can set `backtrace = "one"` and `return_value_mat = FALSE` to avoid constructing and returning the full score matrix.

## Smith-Waterman (local alignment)

SeqAlignR provides a Smith-Waterman implementation optimized for the common pattern-matching/search use case where:

- `seq1` is a short query (length `m`)
- `seq2` is a much longer target (length `n`), i.e. `n >> m`

Key behavior and performance notes:

- **C++ core (Rcpp)**: the dynamic programming (DP) computation is performed in C++ to reduce R overhead.
- **Low-memory mode for single traceback**: when you set `backtrace = "one"` and `return_value_mat = FALSE`, the algorithm keeps only two DP columns in memory. This reduces numeric DP memory from $O(mn)$ to $O(m)$.
- **Plotting requires the score matrix**: `plot(alignment)` needs `value_mat`, so use `return_value_mat = TRUE` if you want to visualize.
- **Multiple paths can explode**: `backtrace = "all"` may enumerate many optimal paths; use `max_paths` to cap the output.

## Installation
To use the `SeqAlignR` package, simply run:
```R
install.packages("SeqAlignR")
library(SeqAlignR)
```

## Examples
Define the two sequences to align.
```R
seq1 <- "GCATGCG"
seq2 <- "GATTACA"
```

Then run the alignment algorithm. Here we also specify `d` (gap penalty), `mismatch`, and `match`, see the Needleman-Wunsch [Wikipedia article](https://en.wikipedia.org/wiki/Needleman%E2%80%93Wunsch_algorithm) for details on the algorithm.
```R
# Run the Needleman-Wunsch algorithm
alignment1 <- align_sequences(seq1, seq2, d = -1, mismatch = -1, match = 1, method="needleman")
```

A plot displaying the alignment matrix of `seq1` and `seq2` can then be generated.
```R
# Plot the matrix
plot(alignment1)
```

![png](/demo/alignment_demo.png)

The first sequence `seq1` is represented by the columns and the second sequence `seq2` is represented by the rows. The first column and first row are left bank, meaning a gap. Each cell in the matrix displays the score. The subtitle states the `match`, `mismatch`, and gap penalty `d` used in the algorithm. A mismatch is shown by the red arrows, a match by the blue arrows, and a gap by the green arrows. The alignment(s) with the highest score are highlighted with thick gray borders.

The alignments can also be printed.
```R
# Print alignment
print(alignment1)
```

```markdown
Alignments with a max score of 0
GCA-TGCG 
| | | |  
G-ATTACA

GCAT-GCG 
| ||  |  
G-ATTACA

GCATG-CG 
| ||  |  
G-ATTACA
```

### Smith-Waterman example (n >> m)

Fast local alignment for search-like usage (single best traceback, no score matrix returned):

```R
seq1 <- "ACGTACGT"  # query (m)
seq2 <- paste0(rep("TTTACGTACGTA", 10), collapse = "")  # target (n), n >> m

alignment2 <- align_sequences(
	seq1, seq2,
	d = -1, mismatch = -1, match = 2,
	method = "smith-waterman",
	backtrace = "one",
	return_value_mat = FALSE,
	max_paths = 1
)
print(alignment2)
```

To plot a Smith-Waterman alignment, re-run with `return_value_mat = TRUE`:

```R
alignment2_plot <- align_sequences(
	seq1, seq2,
	d = -1, mismatch = -1, match = 2,
	method = "smith-waterman",
	backtrace = "one",
	return_value_mat = TRUE,
	max_paths = 1
)
plot(alignment2_plot)
```

![png](/demo/smith_waterman_case_01.png)


