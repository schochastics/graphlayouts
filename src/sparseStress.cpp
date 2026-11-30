#define ARMA_64BIT_WORD 1
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <vector>

// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;

// Sparse stress model (Ortmann, Klimenta & Brandes 2016).
//
// y:      initial layout (n x 2)
// D:      graph distances from every node to every pivot (n x k)
// Rp:     for each pivot, the 0-based ids of the nodes in its region
//         (nodes for which it is the closest pivot)
// pivots: 0-based pivot ids
// A:      adjacency matrix
//
// Edges contribute terms with target distance 1 and weight 1. A pivot p
// contributes to a non-adjacent node i with target D(i,p) and weight
// |{j in R_p : D(j,p) <= D(i,p)/2}| / D(i,p)^2. Nodes are updated in place;
// iteration stops when the relative decrease in stress is at most tol.
// [[Rcpp::export]]
NumericMatrix sparseStress(NumericMatrix y, NumericMatrix D, List Rp,
                           IntegerVector pivots, arma::sp_mat A, int maxIter,
                           double tol) {
  const int n = y.nrow();
  const int m = pivots.length();

  std::vector<double> x(2 * n);
  for (int i = 0; i < n; ++i) {
    x[2 * i] = y(i, 0);
    x[2 * i + 1] = y(i, 1);
  }

  // adjacency lists without self loops
  std::vector<std::vector<int> > adj(n);
  for (int i = 0; i < n; ++i) {
    for (arma::sp_mat::const_col_iterator it = A.begin_col(i);
         it != A.end_col(i); ++it) {
      if ((int)it.row() != i) adj[i].push_back(it.row());
    }
  }

  // skip[i * m + k]: pivot k is i itself or a neighbour of i (covered by edges)
  std::vector<char> skip((std::size_t)n * m, 0);
  for (int k = 0; k < m; ++k) {
    const int p = pivots[k];
    skip[(std::size_t)p * m + k] = 1;
    for (std::size_t l = 0; l < adj[p].size(); ++l) {
      skip[(std::size_t)adj[p][l] * m + k] = 1;
    }
  }

  // pivot weights via binary search in the sorted region distances
  std::vector<double> W((std::size_t)n * m, 0.0);
  std::vector<double> wsum(n, 0.0);
  for (int k = 0; k < m; ++k) {
    IntegerVector region = Rp[k];
    std::vector<double> dk(region.size());
    for (int l = 0; l < region.size(); ++l) dk[l] = D(region[l], k);
    std::sort(dk.begin(), dk.end());
    for (int i = 0; i < n; ++i) {
      if (skip[(std::size_t)i * m + k]) continue;
      const double dik = D(i, k);
      const double cnt =
          std::upper_bound(dk.begin(), dk.end(), dik / 2.0) - dk.begin();
      const double w = cnt / (dik * dik);
      W[(std::size_t)i * m + k] = w;
      wsum[i] += w;
    }
  }

  double stress_old = -1.0;
  for (int iter = 0; iter < maxIter; ++iter) {
    double s = 0.0;
    for (int i = 0; i < n; ++i) {
      const double xi0 = x[2 * i], xi1 = x[2 * i + 1];
      double tx = 0.0, ty = 0.0;

      for (std::size_t l = 0; l < adj[i].size(); ++l) {
        const int j = adj[i][l];
        const double dx = xi0 - x[2 * j], dy = xi1 - x[2 * j + 1];
        const double dd = std::sqrt(dx * dx + dy * dy);
        s += (dd - 1.0) * (dd - 1.0);
        const double f = dd > 1e-10 ? 1.0 / dd : 0.0;
        tx += x[2 * j] + f * dx;
        ty += x[2 * j + 1] + f * dy;
      }

      for (int k = 0; k < m; ++k) {
        if (skip[(std::size_t)i * m + k]) continue;
        const int j = pivots[k];
        const double w = W[(std::size_t)i * m + k];
        const double dik = D(i, k);
        const double dx = xi0 - x[2 * j], dy = xi1 - x[2 * j + 1];
        const double dd = std::sqrt(dx * dx + dy * dy);
        s += w * (dd - dik) * (dd - dik);
        const double f = dd > 1e-10 ? dik / dd : 0.0;
        tx += w * (x[2 * j] + f * dx);
        ty += w * (x[2 * j + 1] + f * dy);
      }

      const double denom = wsum[i] + adj[i].size();
      if (denom > 0) {
        x[2 * i] = tx / denom;
        x[2 * i + 1] = ty / denom;
      }
    }
    if (stress_old >= 0.0 &&
        (stress_old <= 0.0 || (stress_old - s) / stress_old <= tol)) {
      break;
    }
    stress_old = s;
  }

  NumericMatrix out(n, 2);
  for (int i = 0; i < n; ++i) {
    out(i, 0) = x[2 * i];
    out(i, 1) = x[2 * i + 1];
  }
  return out;
}
