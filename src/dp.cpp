// Dynamic-programming kernels for clusta.
//
// dp1d_cpp(): exact partition of a sorted (and optionally weighted) score into
//   k contiguous segments under the WCSS, Neyman (W_h S_h) or Gaussian
//   log-variance segment cost. For WCSS the optimal split points are monotone
//   in the segment end, so each DP layer is filled by divide and conquer in
//   O(n log n). The other costs use the full O(n^2) scan per layer.
//
// segdp_cpp(): exact multivariate WCSS segmentation of rows in a fixed order.
//
// components_cpp(): number of connected components of an undirected edge list.
//
// Prefix sums are accumulated in long double, as stats::cumsum() does, so the
// unweighted costs match the earlier R implementation.

#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <limits>
using namespace Rcpp;

namespace {

struct Prefix1 {
  std::vector<double> S0, S1, S2;
  double W;
  Prefix1(const NumericVector& x, const NumericVector& w) {
    const int n = x.size();
    S0.assign(n + 1, 0.0); S1.assign(n + 1, 0.0); S2.assign(n + 1, 0.0);
    long double a0 = 0, a1 = 0, a2 = 0;
    for (int i = 0; i < n; ++i) {
      const long double wi = w[i], xi = x[i];
      a0 += wi; a1 += wi * xi; a2 += wi * xi * xi;
      S0[i + 1] = (double) a0; S1[i + 1] = (double) a1; S2[i + 1] = (double) a2;
    }
    W = S0[n];
  }
};

// cost of sorted items i..j (1-based, inclusive)
inline double seg_cost(const Prefix1& P, int i, int j, int cost, double vfloor) {
  const double m  = P.S0[j] - P.S0[i - 1];
  const double s1 = P.S1[j] - P.S1[i - 1];
  const double s2 = P.S2[j] - P.S2[i - 1];
  double ss = s2 - (s1 * s1) / m;
  if (ss < 0) ss = 0;
  switch (cost) {
  case 0: return ss;                                      // WCSS
  case 1: return (m / P.W) * std::sqrt(ss / m);           // Neyman W_h S_h
  default: {                                              // Gaussian
    double v = ss / m; if (v < vfloor) v = vfloor;
    return (m / 2.0) * std::log(v);
  }
  }
}

// Fill layer m for ends j in [jlo, jhi] knowing the optimal start lies in
// [olo, ohi]. Ties keep the smallest start, as the full scan does.
void dc_fill(const Prefix1& P, const std::vector<double>& prev,
             std::vector<double>& cur, std::vector<int>& arg,
             int m, int jlo, int jhi, int olo, int ohi) {
  if (jlo > jhi) return;
  const int j = (jlo + jhi) / 2;
  double best = std::numeric_limits<double>::max();
  int bi = std::max(olo, m);
  const int hi = std::min(ohi, j);
  for (int i = std::max(olo, m); i <= hi; ++i) {
    const double v = prev[i - 1] + seg_cost(P, i, j, 0, 0.0);
    if (v < best) { best = v; bi = i; }
  }
  cur[j] = best; arg[j] = bi;
  dc_fill(P, prev, cur, arg, m, jlo, j - 1, olo, bi);
  dc_fill(P, prev, cur, arg, m, j + 1, jhi, bi, ohi);
}

} // namespace

// [[Rcpp::export]]
List dp1d_cpp(NumericVector xs, NumericVector w, int k, int cost,
              double vfloor, bool fast) {
  const int n = xs.size();
  const double INF = std::numeric_limits<double>::max();
  Prefix1 P(xs, w);
  // D[m][j], j = 0..n ; B[m][j] = start of the last segment
  std::vector< std::vector<double> > D(k + 1, std::vector<double>(n + 1, INF));
  std::vector< std::vector<int> >    B(k + 1, std::vector<int>(n + 1, 0));
  for (int j = 1; j <= n; ++j) { D[1][j] = seg_cost(P, 1, j, cost, vfloor); B[1][j] = 1; }
  for (int m = 2; m <= k; ++m) {
    if (fast && cost == 0) {
      dc_fill(P, D[m - 1], D[m], B[m], m, m, n, m, n);
    } else {
      for (int j = m; j <= n; ++j) {
        double best = INF; int bi = m;
        for (int i = m; i <= j; ++i) {
          const double v = D[m - 1][i - 1] + seg_cost(P, i, j, cost, vfloor);
          if (v < best) { best = v; bi = i; }
        }
        D[m][j] = best; B[m][j] = bi;
      }
    }
    if ((m & 7) == 0) Rcpp::checkUserInterrupt();
  }
  IntegerVector starts(k);
  int j = n;
  for (int m = k; m >= 1; --m) { starts[m - 1] = B[m][j]; j = starts[m - 1] - 1; }
  return List::create(_["starts"] = starts, _["obj"] = D[k][n]);
}

// [[Rcpp::export]]
List segdp_cpp(NumericMatrix X, NumericVector w, int k) {
  const int n = X.nrow(), p = X.ncol();
  const double INF = std::numeric_limits<double>::max();
  // S0: prefix weights; T2: prefix of sum_d w x^2; S1: prefix of w x, stored
  // row by row so that one segment cost reads p contiguous values.
  std::vector<double> S0(n + 1, 0.0), T2(n + 1, 0.0), S1((size_t)(n + 1) * p, 0.0);
  {
    long double a0 = 0, a2 = 0;
    std::vector<long double> a1(p, 0.0L);
    for (int i = 0; i < n; ++i) {
      const long double wi = w[i];
      a0 += wi;
      for (int d = 0; d < p; ++d) {
        const long double xi = X(i, d);
        a1[d] += wi * xi; a2 += wi * xi * xi;
        S1[(size_t)(i + 1) * p + d] = (double) a1[d];
      }
      S0[i + 1] = (double) a0; T2[i + 1] = (double) a2;
    }
  }
  auto cost = [&](int i, int j) {
    const double m = S0[j] - S0[i - 1];
    const double* hi = &S1[(size_t) j * p];
    const double* lo = &S1[(size_t)(i - 1) * p];
    double q = 0;
    for (int d = 0; d < p; ++d) { const double s1 = hi[d] - lo[d]; q += s1 * s1; }
    const double tot = (T2[j] - T2[i - 1]) - q / m;
    return tot < 0 ? 0.0 : tot;
  };
  std::vector<double> prev(n + 1, INF), cur(n + 1, INF);
  std::vector< std::vector<int> > B(k + 1, std::vector<int>(n + 1, 0));
  for (int j = 1; j <= n; ++j) { prev[j] = cost(1, j); B[1][j] = 1; }
  for (int m = 2; m <= k; ++m) {
    std::fill(cur.begin(), cur.end(), INF);
    for (int j = m; j <= n; ++j) {
      double best = INF; int bi = m;
      for (int i = m; i <= j; ++i) {
        const double v = prev[i - 1] + cost(i, j);
        if (v < best) { best = v; bi = i; }
      }
      cur[j] = best; B[m][j] = bi;
    }
    std::swap(prev, cur);
    Rcpp::checkUserInterrupt();
  }
  IntegerVector starts(k);
  int j = n;
  for (int m = k; m >= 1; --m) { starts[m - 1] = B[m][j]; j = starts[m - 1] - 1; }
  return List::create(_["starts"] = starts, _["obj"] = prev[n]);
}

// [[Rcpp::export]]
int components_cpp(int n, IntegerVector from, IntegerVector to) {
  std::vector<int> parent(n);
  for (int i = 0; i < n; ++i) parent[i] = i;
  auto find = [&](int a) {
    while (parent[a] != a) { parent[a] = parent[parent[a]]; a = parent[a]; }
    return a;
  };
  int comp = n;
  for (R_xlen_t e = 0; e < from.size(); ++e) {
    int a = find(from[e] - 1), b = find(to[e] - 1);
    if (a != b) { parent[a] = b; --comp; }
  }
  return comp;
}
