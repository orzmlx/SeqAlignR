#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
List smith_waterman_core_cpp(CharacterVector X, CharacterVector Y, 
                              double match, double mismatch, double gap) {
  int m = X.size();
  int n = Y.size();
  
  // Allocate memory for current and previous columns
  NumericVector prev_col(m + 1, 0.0);
  NumericVector curr_col(m + 1);
  
  // Track maximum score and position
  double max_score = 0.0;
  int max_i = 0;
  int max_j = 0;
  
  // Allocate trace matrix (will be returned to R)
  IntegerMatrix trace_matrix(m + 1, n + 1);
  
  // Fill matrix column by column
  // Note: X has m elements (indices 0 to m-1), Y has n elements (indices 0 to n-1)
  // Matrix is (m+1) x (n+1), with row 0 and column 0 for GAP
  // We need to fill rows 1 to m and columns 1 to n
  for (int j = 1; j <= n; j++) {
    // Reset current column (keep first element as 0)
    curr_col[0] = 0.0;
    
    for (int i = 1; i <= m; i++) {
      // Calculate scores from three directions
      // X[i-1] and Y[j-1] because arrays are 0-indexed
      double diag_score = prev_col[i-1];
      if (X[i-1] == Y[j-1]) {
        diag_score += match;
      } else {
        diag_score += mismatch;
      }
      
      double up_score = curr_col[i-1] + gap;
      double left_score = prev_col[i] + gap;
      
      // Smith-Waterman: max(..., 0)
      double max_val = 0.0;
      int trace = 0;
      
      if (diag_score >= up_score && diag_score >= left_score && diag_score > 0) {
        max_val = diag_score;
        trace = 1;  // diagonal
      } else if (up_score >= left_score && up_score > 0) {
        max_val = up_score;
        trace = 2;  // up
      } else if (left_score > 0) {
        max_val = left_score;
        trace = 3;  // left
      }
      
      curr_col[i] = max_val;
      trace_matrix(i, j) = trace;
      
      // Track maximum score position
      // Only update when strictly greater to prefer the first occurrence
      if (max_val > max_score) {
        max_score = max_val;
        max_i = i;
        max_j = j;
      }
    }
    
    // Swap columns
    prev_col = clone(curr_col);
  }
  
  return List::create(
    Named("trace_matrix") = trace_matrix,
    Named("max_score") = max_score,
    Named("max_i") = max_i,
    Named("max_j") = max_j
  );
}

// [[Rcpp::export]]
List smith_waterman_full_cpp(CharacterVector X, CharacterVector Y,
                             double match, double mismatch, double gap,
                             int max_paths = 100) {
  int m = X.size();
  int n = Y.size();

  // Prepare full value matrix (m+1 x n+1)
  NumericMatrix value_mat(m + 1, n + 1);
  // predecessor bitmask: 1=diag, 2=up, 4=left
  IntegerMatrix pred_mat(m + 1, n + 1);

  double max_score = 0.0;
  std::vector< std::pair<int,int> > max_positions;

  // Fill DP table
  for (int i = 0; i <= m; ++i) {
    for (int j = 0; j <= n; ++j) {
      value_mat(i, j) = 0.0;
      pred_mat(i, j) = 0;
    }
  }

  for (int j = 1; j <= n; ++j) {
    for (int i = 1; i <= m; ++i) {
      double diag = value_mat(i-1, j-1) + (X[i-1] == Y[j-1] ? match : mismatch);
      double up = value_mat(i-1, j) + gap;
      double left = value_mat(i, j-1) + gap;
      double best = 0.0;
      // Determine best value
      best = std::max(0.0, std::max(diag, std::max(up, left)));
      value_mat(i, j) = best;

      int mask = 0;
      if (diag > 0 && std::fabs(diag - best) < 1e-12) mask |= 1;
      if (up > 0 && std::fabs(up - best) < 1e-12) mask |= 2;
      if (left > 0 && std::fabs(left - best) < 1e-12) mask |= 4;
      pred_mat(i, j) = mask;

      if (best > 0) {
        if (best > max_score + 1e-12) {  // Strictly greater
          max_score = best;
          max_positions.clear();
          max_positions.emplace_back(i, j);
        } else if (std::fabs(best - max_score) < 1e-12) {  // Equal
          max_positions.emplace_back(i, j);
        }
      }
    }
  }

  // Set dimnames for value_mat and pred_mat so R side can access row/col names
  CharacterVector row_names(m + 1);
  CharacterVector col_names(n + 1);
  row_names[0] = "GAP";
  col_names[0] = "GAP";
  for (int i = 1; i <= m; ++i) row_names[i] = as<std::string>(X[i-1]);
  for (int j = 1; j <= n; ++j) col_names[j] = as<std::string>(Y[j-1]);
  List dimn = List::create(row_names, col_names);
  value_mat.attr("dimnames") = dimn;
  pred_mat.attr("dimnames") = dimn;

  // Collect paths with DFS (from each max position back to a cell with value 0)
  List paths;
  int paths_found = 0;

  // Recursive lambda: capture by reference
  std::function<void(int,int,std::vector<int>&,std::vector<int>&)> dfs;
  dfs = [&](int ri, int cj, std::vector<int>& path_i, std::vector<int>& path_j) {
    if (paths_found >= max_paths) return;
    path_i.push_back(ri);
    path_j.push_back(cj);
    double curv = value_mat(ri, cj);
    if (curv <= 0.0) {
      // store path as IntegerMatrix 2 x L (rows: i, j)
      int L = (int)path_i.size();
      IntegerMatrix mat(2, L);
      for (int t = 0; t < L; ++t) {
        mat(0, t) = path_i[t];
        mat(1, t) = path_j[t];
      }
      paths.push_back(mat);
      paths_found++;
      path_i.pop_back(); path_j.pop_back();
      return;
    }

    int mask = pred_mat(ri, cj);
    // explore diagonal
    if ((mask & 1) && ri > 0 && cj > 0) {
      dfs(ri - 1, cj - 1, path_i, path_j);
      if (paths_found >= max_paths) { path_i.pop_back(); path_j.pop_back(); return; }
    }
    // up
    if ((mask & 2) && ri > 0) {
      dfs(ri - 1, cj, path_i, path_j);
      if (paths_found >= max_paths) { path_i.pop_back(); path_j.pop_back(); return; }
    }
    // left
    if ((mask & 4) && cj > 0) {
      dfs(ri, cj - 1, path_i, path_j);
      if (paths_found >= max_paths) { path_i.pop_back(); path_j.pop_back(); return; }
    }

    path_i.pop_back(); path_j.pop_back();
  };

  std::vector<int> pi; std::vector<int> pj;
  for (size_t k = 0; k < max_positions.size() && paths_found < max_paths; ++k) {
    pi.clear(); pj.clear();
    int si = max_positions[k].first;
    int sj = max_positions[k].second;
    dfs(si, sj, pi, pj);
  }

  return List::create(
    Named("value_mat") = value_mat,
    Named("pred_mat") = pred_mat,
    Named("paths") = paths,
    Named("max_score") = max_score
  );
}
