#include <Rcpp.h>
#include <cmath>
#include <vector>
using namespace Rcpp;

// Stress majorization (Gansner, Koren & North 2004).
//
// W and D are symmetric n x n matrices with zero diagonal. R stores matrices
// column-major, so column i is read in place of row i to keep the inner loops
// on contiguous memory. Coordinates are copied into a row-major buffer for the
// same reason.

namespace {

std::vector<double> to_row_major(const NumericMatrix& y) {
  const int n = y.nrow(), dim = y.ncol();
  std::vector<double> x(n * dim);
  for (int i = 0; i < n; ++i)
    for (int d = 0; d < dim; ++d) x[i * dim + d] = y(i, d);
  return x;
}

NumericMatrix from_row_major(const std::vector<double>& x, int n, int dim) {
  NumericMatrix y(n, dim);
  for (int i = 0; i < n; ++i)
    for (int d = 0; d < dim; ++d) y(i, d) = x[i * dim + d];
  return y;
}

inline double dist(const double* a, const double* b, int dim) {
  double d2 = 0.0;
  for (int d = 0; d < dim; ++d) {
    const double diff = a[d] - b[d];
    d2 += diff * diff;
  }
  return std::sqrt(d2);
}

// Accumulate the Guttman transform numerator for node i into acc (scaled by
// `scale`) and return the stress contributed by the pairs (i, j), j != i.
inline double guttman_row(const std::vector<double>& x, int i, int n, int dim,
                          const double* Wi, const double* Di, double scale,
                          double* acc) {
  const double* xi = &x[i * dim];
  double s = 0.0;
  for (int j = 0; j < n; ++j) {
    if (j == i) continue;
    const double* xj = &x[j * dim];
    const double w = Wi[j], dij = Di[j];
    const double dd = dist(xi, xj, dim);
    s += w * (dd - dij) * (dd - dij);
    const double f = dd > 1e-10 ? dij / dd : 0.0;
    for (int d = 0; d < dim; ++d) {
      acc[d] += scale * w * (xj[d] + f * (xi[d] - xj[d]));
    }
  }
  return s;
}

std::vector<double> row_sums(const NumericMatrix& W) {
  const int n = W.nrow();
  std::vector<double> wsum(n, 0.0);
  for (int i = 0; i < n; ++i) {
    const double* Wi = &W(0, i);
    for (int j = 0; j < n; ++j)
      if (j != i) wsum[i] += Wi[j];
  }
  return wsum;
}

} // namespace

// [[Rcpp::export]]
double stress(NumericMatrix x, NumericMatrix W, NumericMatrix D) {
  const int n = x.nrow(), dim = x.ncol();
  std::vector<double> xr = to_row_major(x);
  double s = 0.0;
  for (int i = 1; i < n; ++i) {
    const double* Wi = &W(0, i);
    const double* Di = &D(0, i);
    for (int j = 0; j < i; ++j) {
      const double r = dist(&xr[i * dim], &xr[j * dim], dim) - Di[j];
      s += Wi[j] * r * r;
    }
  }
  return s;
}

// Majorize stress for a layout with any number of dimensions. `free` is an
// optional logical matrix of the same shape as y; coordinates where it is
// FALSE are kept at their value in y.
// [[Rcpp::export]]
NumericMatrix stress_major(NumericMatrix y, NumericMatrix W, NumericMatrix D,
                           int iter, double tol,
                           Nullable<LogicalMatrix> free = R_NilValue) {
  const int n = y.nrow(), dim = y.ncol();
  std::vector<double> x = to_row_major(y), xnew(n * dim);
  std::vector<char> upd(n * dim, 1);
  if (free.isNotNull()) {
    LogicalMatrix f(free);
    for (int i = 0; i < n; ++i)
      for (int d = 0; d < dim; ++d) upd[i * dim + d] = f(i, d) == TRUE;
  }
  const std::vector<double> wsum = row_sums(W);
  std::vector<double> acc(dim);

  double stress_old = -1.0;
  for (int k = 0; k < iter; ++k) {
    double s = 0.0;
    for (int i = 0; i < n; ++i) {
      std::fill(acc.begin(), acc.end(), 0.0);
      s += guttman_row(x, i, n, dim, &W(0, i), &D(0, i), 1.0, acc.data());
      for (int d = 0; d < dim; ++d) {
        const int id = i * dim + d;
        xnew[id] = (upd[id] && wsum[i] > 0) ? acc[d] / wsum[i] : x[id];
      }
    }
    // s is the stress of x before this update; each pair was counted twice
    s /= 2.0;
    x.swap(xnew);
    if (stress_old >= 0.0 &&
        (stress_old <= 0.0 || (stress_old - s) / stress_old <= tol)) {
      break;
    }
    stress_old = s;
  }
  return from_row_major(x, n, dim);
}

// Radial layout (Brandes & Pich 2011): for each t in tseq, one majorization
// step of (1 - t) * stress + t * sum_i r_i^-2 (|x_i| - r_i)^2.
// [[Rcpp::export]]
NumericMatrix stress_radii(NumericMatrix y, NumericMatrix W, NumericMatrix D,
                           NumericVector r, NumericVector tseq) {
  const int n = y.nrow(), dim = 2;
  std::vector<double> x = to_row_major(y), xnew(n * dim);
  const std::vector<double> wsum = row_sums(W);
  double acc[2];

  for (int s = 0; s < tseq.size(); ++s) {
    const double t = tseq[s];
    for (int i = 0; i < n; ++i) {
      acc[0] = acc[1] = 0.0;
      guttman_row(x, i, n, dim, &W(0, i), &D(0, i), 1.0 - t, acc);
      const double xi0 = x[i * dim], xi1 = x[i * dim + 1];
      const double norm = std::sqrt(xi0 * xi0 + xi1 * xi1);
      const double rpow = 1.0 / (r[i] * r[i]);
      if (norm > 1e-10) {
        acc[0] += t * rpow * r[i] * xi0 / norm;
        acc[1] += t * rpow * r[i] * xi1 / norm;
      }
      const double denom = (1.0 - t) * wsum[i] + t * rpow;
      xnew[i * dim] = acc[0] / denom;
      xnew[i * dim + 1] = acc[1] / denom;
    }
    x.swap(xnew);
  }
  return from_row_major(x, n, dim);
}
