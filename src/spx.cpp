#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
using namespace Rcpp;

// Stress-Plus-X (SPX) with X = edge crossings (Devkota, Ahmed, De Luca,
// Isaacs & Kobourov 2019).
//
// Minimizes stress(x) + K * sum over crossing edge pairs (e, f) of the
// separation penalty
//   sum_{p in e} (-u.p - gamma)_+ + sum_{q in f} (u.q + 1 + gamma)_+
// where (u, gamma) is the separating line minimizing the penalty for the
// current layout (the LP in SPX). For two segments the LP has a closed
// form: for a unit direction v let O(v) be the overlap and G(v) the spread
// of the projections of e and f; the optimum is u = v / G(v) for the v that
// minimizes O / G, and gamma = -max_{p in e} u.p. Only the endpoint of e
// that projects lowest and the endpoint of f that projects highest are
// penalized; they are pushed apart along u.
//
// The penalty is linear near the current layout, so it enters the stress
// majorization (Guttman transform) step as a constant force: no step size is
// needed. Because the penalty switches off once a crossing is resolved, the
// layout can oscillate around it; the best layout seen (fewest crossings,
// then lowest stress) is returned.

namespace {

inline double orient(const double* a, const double* b, const double* c) {
  return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
}

// proper crossing of the segments ab and cd
inline bool segments_cross(const double* a, const double* b, const double* c,
                           const double* d) {
  const double o1 = orient(a, b, c), o2 = orient(a, b, d);
  const double o3 = orient(c, d, a), o4 = orient(c, d, b);
  return ((o1 > 0 && o2 < 0) || (o1 < 0 && o2 > 0)) &&
         ((o3 > 0 && o4 < 0) || (o3 < 0 && o4 > 0));
}

struct Layout {
  const std::vector<double>& x;
  const IntegerMatrix& el;
  const double* p(int e, int end) const { return &x[2 * el(e, end)]; }
};

// all pairs of edges without a common endpoint that cross
void crossing_pairs(const Layout& L, std::vector<std::pair<int, int> >& out) {
  out.clear();
  const int m = L.el.nrow();
  std::vector<double> bb(4 * m); // xmin, xmax, ymin, ymax
  for (int e = 0; e < m; ++e) {
    const double *a = L.p(e, 0), *b = L.p(e, 1);
    bb[4 * e] = std::min(a[0], b[0]);
    bb[4 * e + 1] = std::max(a[0], b[0]);
    bb[4 * e + 2] = std::min(a[1], b[1]);
    bb[4 * e + 3] = std::max(a[1], b[1]);
  }
  for (int e = 0; e < m - 1; ++e) {
    for (int f = e + 1; f < m; ++f) {
      if (bb[4 * e] > bb[4 * f + 1] || bb[4 * f] > bb[4 * e + 1] ||
          bb[4 * e + 2] > bb[4 * f + 3] || bb[4 * f + 2] > bb[4 * e + 3]) {
        continue;
      }
      const int e0 = L.el(e, 0), e1 = L.el(e, 1);
      const int f0 = L.el(f, 0), f1 = L.el(f, 1);
      if (e0 == f0 || e0 == f1 || e1 == f0 || e1 == f1) continue;
      if (segments_cross(L.p(e, 0), L.p(e, 1), L.p(f, 0), L.p(f, 1))) {
        out.push_back(std::make_pair(e, f));
      }
    }
  }
}

// overlap / spread of the projections of e = (a, b) above f = (c, d) on the
// unit direction (vx, vy); infinite if e cannot be above f
inline double overlap_ratio(const double* a, const double* b, const double* c,
                            const double* d, double vx, double vy,
                            double* spread) {
  const double sa = vx * a[0] + vy * a[1], sb = vx * b[0] + vy * b[1];
  const double tc = vx * c[0] + vy * c[1], td = vx * d[0] + vy * d[1];
  const double G = std::max(sa, sb) - std::min(tc, td);
  const double O = std::max(tc, td) - std::min(sa, sb);
  *spread = G;
  return G > 1e-12 ? O / G : R_PosInf;
}

inline double overlap_ratio(const double* a, const double* b, const double* c,
                            const double* d, double theta, double* spread) {
  return overlap_ratio(a, b, c, d, std::cos(theta), std::sin(theta), spread);
}

const int NSAMPLE = 64;

struct Directions {
  double vx[NSAMPLE], vy[NSAMPLE];
  Directions() {
    for (int k = 0; k < NSAMPLE; ++k) {
      vx[k] = std::cos(2.0 * M_PI * k / NSAMPLE);
      vy[k] = std::sin(2.0 * M_PI * k / NSAMPLE);
    }
  }
};

// separating direction u (scaled by 1 / spread) for crossing segments: the
// best of NSAMPLE directions, refined by golden-section search
void separator(const double* a, const double* b, const double* c,
               const double* d, double* u) {
  static const Directions dirs;
  const double step = 2.0 * M_PI / NSAMPLE;
  int best_k = 0;
  double G, best = R_PosInf;
  for (int k = 0; k < NSAMPLE; ++k) {
    const double r = overlap_ratio(a, b, c, d, dirs.vx[k], dirs.vy[k], &G);
    if (r < best) {
      best = r;
      best_k = k;
    }
  }
  const double phi = 0.5 * (std::sqrt(5.0) - 1.0);
  double lo = (best_k - 1) * step, hi = (best_k + 1) * step;
  double t1 = hi - phi * (hi - lo), t2 = lo + phi * (hi - lo);
  double r1 = overlap_ratio(a, b, c, d, t1, &G);
  double r2 = overlap_ratio(a, b, c, d, t2, &G);
  for (int it = 0; it < 15; ++it) {
    if (r1 < r2) {
      hi = t2;
      t2 = t1;
      r2 = r1;
      t1 = hi - phi * (hi - lo);
      r1 = overlap_ratio(a, b, c, d, t1, &G);
    } else {
      lo = t1;
      t1 = t2;
      r1 = r2;
      t2 = lo + phi * (hi - lo);
      r2 = overlap_ratio(a, b, c, d, t2, &G);
    }
  }
  double theta = r1 < r2 ? t1 : t2;
  if (std::min(r1, r2) > best) theta = best_k * step;
  overlap_ratio(a, b, c, d, theta, &G);
  u[0] = std::cos(theta) / G;
  u[1] = std::sin(theta) / G;
}

double stress_value(const std::vector<double>& x, const NumericMatrix& W,
                    const NumericMatrix& D) {
  const int n = W.nrow();
  double s = 0.0;
  for (int i = 1; i < n; ++i) {
    const double* Wi = &W(0, i);
    const double* Di = &D(0, i);
    for (int j = 0; j < i; ++j) {
      const double dx = x[2 * i] - x[2 * j], dy = x[2 * i + 1] - x[2 * j + 1];
      const double r = std::sqrt(dx * dx + dy * dy) - Di[j];
      s += Wi[j] * r * r;
    }
  }
  return s;
}

std::vector<double> to_row_major(const NumericMatrix& y) {
  const int n = y.nrow();
  std::vector<double> x(2 * n);
  for (int i = 0; i < n; ++i) {
    x[2 * i] = y(i, 0);
    x[2 * i + 1] = y(i, 1);
  }
  return x;
}

} // namespace

// [[Rcpp::export]]
int count_crossings(NumericMatrix xy, IntegerMatrix el) {
  std::vector<double> x = to_row_major(xy);
  std::vector<std::pair<int, int> > pairs;
  crossing_pairs(Layout{x, el}, pairs);
  return pairs.size();
}

// y: initial (stress) layout, W/D: symmetric stress weights and distances,
// el: 0-based edge list, K: weight of the crossing penalty
// [[Rcpp::export]]
NumericMatrix spx_major(NumericMatrix y, NumericMatrix W, NumericMatrix D,
                        IntegerMatrix el, double K, int iter, double tol) {
  const int n = y.nrow();
  std::vector<double> x = to_row_major(y), xnew(2 * n), grad(2 * n);
  std::vector<int> ncross(n);
  std::vector<double> wsum(n, 0.0);
  for (int i = 0; i < n; ++i) {
    const double* Wi = &W(0, i);
    for (int j = 0; j < n; ++j)
      if (j != i) wsum[i] += Wi[j];
  }

  std::vector<std::pair<int, int> > pairs;
  std::vector<double> best = x;
  int best_cr = -1;
  double best_stress = R_PosInf, stress_old = -1.0;

  for (int k = 0; k <= iter; ++k) {
    // crossing penalty gradient for the current layout
    const Layout L{x, el};
    crossing_pairs(L, pairs);
    std::fill(grad.begin(), grad.end(), 0.0);
    std::fill(ncross.begin(), ncross.end(), 0);
    for (std::size_t c = 0; c < pairs.size(); ++c) {
      const int e = pairs[c].first, f = pairs[c].second;
      const double *a = L.p(e, 0), *b = L.p(e, 1);
      const double *cc = L.p(f, 0), *d = L.p(f, 1);
      double u[2];
      separator(a, b, cc, d, u);

      // lower endpoint of e moves along +u, upper endpoint of f along -u
      const int pe = (u[0] * a[0] + u[1] * a[1] <= u[0] * b[0] + u[1] * b[1])
                         ? el(e, 0) : el(e, 1);
      const int pf = (u[0] * cc[0] + u[1] * cc[1] >= u[0] * d[0] + u[1] * d[1])
                         ? el(f, 0) : el(f, 1);
      grad[2 * pe] -= u[0];
      grad[2 * pe + 1] -= u[1];
      grad[2 * pf] += u[0];
      grad[2 * pf + 1] += u[1];
      ++ncross[pe];
      ++ncross[pf];
    }
    for (int i = 0; i < n; ++i) {
      if (ncross[i] > 1) {
        grad[2 * i] /= ncross[i];
        grad[2 * i + 1] /= ncross[i];
      }
    }

    const double s = stress_value(x, W, D);
    const int cr = pairs.size();
    if (best_cr < 0 || cr < best_cr || (cr == best_cr && s < best_stress)) {
      best = x;
      best_cr = cr;
      best_stress = s;
    }
    if (k == iter) break;
    if (cr == 0 && stress_old > 0.0 && (stress_old - s) / stress_old <= tol) {
      break;
    }
    stress_old = s;

    // Guttman transform of stress + K * (linearized) crossing penalty
    for (int i = 0; i < n; ++i) {
      const double* Wi = &W(0, i);
      const double* Di = &D(0, i);
      const double xi0 = x[2 * i], xi1 = x[2 * i + 1];
      double acc0 = 0.0, acc1 = 0.0;
      for (int j = 0; j < n; ++j) {
        if (j == i) continue;
        const double dx = xi0 - x[2 * j], dy = xi1 - x[2 * j + 1];
        const double dd = std::sqrt(dx * dx + dy * dy);
        const double f = dd > 1e-10 ? Di[j] / dd : 0.0;
        acc0 += Wi[j] * (x[2 * j] + f * dx);
        acc1 += Wi[j] * (x[2 * j + 1] + f * dy);
      }
      xnew[2 * i] = (acc0 - 0.5 * K * grad[2 * i]) / wsum[i];
      xnew[2 * i + 1] = (acc1 - 0.5 * K * grad[2 * i + 1]) / wsum[i];
    }
    x.swap(xnew);
  }

  NumericMatrix out(n, 2);
  for (int i = 0; i < n; ++i) {
    out(i, 0) = best[2 * i];
    out(i, 1) = best[2 * i + 1];
  }
  return out;
}
