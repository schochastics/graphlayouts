#include <Rcpp.h>
#include <algorithm>
#include <numeric>
#include <vector>
using namespace Rcpp;

// Simmelian backbone helpers (Nocaj, Ortmann & Brandes 2015).
// `el` is a 0-based undirected edge list, `w` the edge weights, `n` the number
// of vertices.

// Max-prefix Jaccard reweighting. Neighbours of each vertex are ranked by the
// weight of the connecting edge (descending, ties share a rank). For every edge
// {u,v} the new weight is the maximum Jaccard coefficient of the rank-r
// prefixes of N(u) and N(v) over all r.
// [[Rcpp::export]]
NumericVector reweighting(IntegerMatrix el, NumericVector w, int n) {
  int m = el.nrow();

  // adjacency lists as (weight, neighbour), sorted by weight descending
  std::vector<std::vector<std::pair<double, int> > > adj(n);
  for (int e = 0; e < m; ++e) {
    adj[el(e, 0)].push_back(std::make_pair(w[e], el(e, 1)));
    adj[el(e, 1)].push_back(std::make_pair(w[e], el(e, 0)));
  }
  // start[u][r] = position in adj[u] where rank group r starts
  std::vector<std::vector<int> > start(n);
  for (int u = 0; u < n; ++u) {
    std::stable_sort(adj[u].begin(), adj[u].end(),
                     [](const std::pair<double, int>& a,
                        const std::pair<double, int>& b) {
                       return a.first > b.first;
                     });
    for (std::size_t i = 0; i < adj[u].size(); ++i) {
      if (i == 0 || adj[u][i].first != adj[u][i - 1].first) {
        start[u].push_back(i);
      }
    }
    start[u].push_back(adj[u].size());
  }

  // mark[x]: bit 1 = x in prefix of u, bit 2 = x in prefix of v
  std::vector<unsigned char> mark(n, 0);
  NumericVector new_w(m);
  for (int e = 0; e < m; ++e) {
    int u = el(e, 0);
    int v = el(e, 1);
    int ru = start[u].size() - 1; // number of rank groups
    int rv = start[v].size() - 1;
    int pu = 0, pv = 0;           // prefix lengths
    int inter = 0;
    double jac_max = 0;
    for (int r = 0; r < std::max(ru, rv); ++r) {
      if (r < ru) {
        for (; pu < start[u][r + 1]; ++pu) {
          int x = adj[u][pu].second;
          if (mark[x] & 2) ++inter;
          mark[x] |= 1;
        }
      }
      if (r < rv) {
        for (; pv < start[v][r + 1]; ++pv) {
          int x = adj[v][pv].second;
          if (mark[x] & 1) ++inter;
          mark[x] |= 2;
        }
      }
      double jac = double(inter) / double(pu + pv - inter);
      if (jac > jac_max) jac_max = jac;
    }
    for (int i = 0; i < pu; ++i) mark[adj[u][i].second] = 0;
    for (int i = 0; i < pv; ++i) mark[adj[v][i].second] = 0;
    new_w[e] = jac_max;
  }
  return new_w;
}

static int uf_find(std::vector<int>& parent, int x) {
  while (parent[x] != x) {
    parent[x] = parent[parent[x]];
    x = parent[x];
  }
  return x;
}

// Union of all maximum spanning trees (forests). Edges are processed in classes
// of equal weight (descending); an edge belongs to some maximum spanning tree
// iff its endpoints are disconnected by the strictly heavier edges.
// [[Rcpp::export]]
LogicalVector umst_edges(IntegerMatrix el, NumericVector w, int n) {
  int m = el.nrow();
  std::vector<int> ord(m);
  std::iota(ord.begin(), ord.end(), 0);
  std::stable_sort(ord.begin(), ord.end(),
                   [&w](int a, int b) { return w[a] > w[b]; });

  std::vector<int> parent(n);
  std::iota(parent.begin(), parent.end(), 0);
  LogicalVector keep(m, false);

  int i = 0;
  while (i < m) {
    int j = i;
    while (j < m && w[ord[j]] == w[ord[i]]) ++j;
    for (int k = i; k < j; ++k) {
      int e = ord[k];
      keep[e] = uf_find(parent, el(e, 0)) != uf_find(parent, el(e, 1));
    }
    for (int k = i; k < j; ++k) {
      int e = ord[k];
      if (keep[e]) {
        parent[uf_find(parent, el(e, 0))] = uf_find(parent, el(e, 1));
      }
    }
    i = j;
  }
  return keep;
}
