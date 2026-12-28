// rl_core.cpp — fast core for the spatiotemporal R_l simulation/estimation
// Load in R with:  Rcpp::sourceCpp("rl_core.cpp")
//
// Everything works on a sparse list of pairs within D_MAX metres (built with a
// grid), so no n x n matrix is ever created. Random numbers come from R's RNG
// (R::unif_rand), so set.seed() / RNGkind("L'Ecuyer-CMRG") + mclapply stay
// reproducible.
//
// Indexing conventions: pair lists use 0-based indices internally;
// temperature columns passed in from R are 1-based (as R would use them).

#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <algorithm>
using namespace Rcpp;

// -----------------------------------------------------------------------------
// Neighbour pairs within dmax (grid search). Returns CSR:
//   neighbours of i are nbr[ptr[i] .. ptr[i+1]-1] (0-based), with distance dist[]
// -----------------------------------------------------------------------------
// [[Rcpp::export]]
List build_pairs_cpp(NumericVector x, NumericVector y, double dmax) {
  const int n = x.size();
  const double minx = Rcpp::min(x), miny = Rcpp::min(y);
  const int nx = (int)std::floor((Rcpp::max(x) - minx) / dmax) + 1;
  const int ny = (int)std::floor((Rcpp::max(y) - miny) / dmax) + 1;

  std::vector<std::vector<int>> cells((size_t)nx * ny);
  std::vector<int> cx(n), cy(n);
  for (int i = 0; i < n; ++i) {
    cx[i] = (int)std::floor((x[i] - minx) / dmax);
    cy[i] = (int)std::floor((y[i] - miny) / dmax);
    cells[(size_t)cy[i] * nx + cx[i]].push_back(i);
  }

  const double d2max = dmax * dmax;
  std::vector<int> ptr(n + 1, 0), nbr;
  std::vector<double> dist;
  for (int i = 0; i < n; ++i) {
    for (int dy = -1; dy <= 1; ++dy) {
      const int yy = cy[i] + dy;
      if (yy < 0 || yy >= ny) continue;
      for (int dx = -1; dx <= 1; ++dx) {
        const int xx = cx[i] + dx;
        if (xx < 0 || xx >= nx) continue;
        for (int j : cells[(size_t)yy * nx + xx]) {
          if (j == i) continue;
          const double ddx = x[i] - x[j], ddy = y[i] - y[j];
          const double d2 = ddx * ddx + ddy * ddy;
          if (d2 <= d2max) { nbr.push_back(j); dist.push_back(std::sqrt(d2)); }
        }
      }
    }
    ptr[i + 1] = (int)nbr.size();
  }
  return List::create(_["ptr"] = wrap(ptr), _["nbr"] = wrap(nbr), _["dist"] = wrap(dist));
}

// gt lookup: f(td | temperature column tc); 0 if out of range or NA
static inline double gt_val(const NumericMatrix& gt, int td, int tc) {
  if (td < 1 || td > gt.nrow() || tc == NA_INTEGER || tc < 1 || tc > gt.ncol()) return 0.0;
  const double v = gt(td - 1, tc - 1);
  return (ISNAN(v) || v < 0) ? 0.0 : v;
}

// -----------------------------------------------------------------------------
// Transmission simulation (same data-generating process as the R version)
//   g:          spatial kernel value for each pair (same order as nbr)
//   temp_col:   1-based gt column for each day 1..sim_days (NA allowed)
//   index_case: 0-based
// -----------------------------------------------------------------------------
// normalize_by_infector = false (default): the spatiotemporal weight of Eq (5),
//   w = f(t_k - t_l | theta_f(T)) * g(d_k - d_l | theta_g), is used directly as
//   the daily per-pair probability of transmission. f is a density over the
//   generation time and g <= A <= 1, so w is a probability, and the expected
//   number of secondary infections emerges from the kernel and the local
//   density of susceptibles rather than being fixed by construction.
// normalize_by_infector = true: the earlier behaviour, in which each infector's
//   weights were rescaled to sum to one over its susceptible neighbours, fixing
//   one expected transmission per infectious individual per day.
// [[Rcpp::export]]
List simulate_epidemic_cpp(int n, int sim_days,
                           IntegerVector ptr, IntegerVector nbr, NumericVector g,
                           NumericMatrix gt, IntegerVector temp_col,
                           int index_case, int gt_min, int gt_max,
                           bool normalize_by_infector = false) {
  std::vector<int> inf_time(n, -1);          // -1 = susceptible
  std::vector<int> R_obs(n, 0);
  std::vector<int> infected;                 // infected individuals, in order
  inf_time[index_case] = 1;
  infected.push_back(index_case);

  // per-day scratch: total hit weight per infectee and the chosen infector
  std::vector<double> W(n, 0.0), chosen_p(n, 0.0);
  std::vector<int> chosen(n, -1), touched;
  std::vector<int> tree_from, tree_to;
  std::vector<double> tree_p;

  for (int t = 1; t <= sim_days; ++t) {
    if ((int)infected.size() == n) break;
    if (t > temp_col.size()) break;
    const int tc = temp_col[t - 1];          // T_k = temperature on infectee onset day t
    if (tc == NA_INTEGER) continue;

    touched.clear();
    const size_t n_inf = infected.size();    // state at the start of day t
    for (size_t a = 0; a < n_inf; ++a) {
      const int l = infected[a];
      const int td = t - inf_time[l];
      if (td < gt_min || td > gt_max) continue;
      const double f = gt_val(gt, td, tc);
      if (f <= 0) continue;

      double tot = 1.0;
      if (normalize_by_infector) {
        tot = 0.0;
        for (int e = ptr[l]; e < ptr[l + 1]; ++e)
          if (inf_time[nbr[e]] < 0) tot += f * g[e];
        if (tot <= 0) continue;
      }

      for (int e = ptr[l]; e < ptr[l + 1]; ++e) {
        const int k = nbr[e];
        if (inf_time[k] >= 0) continue;
        double p = f * g[e] / tot;          // Eq (5) weight, used as a probability
        if (p <= 0) continue;
        if (p > 1.0) p = 1.0;               // guard; w <= A * max(f) in practice
        if (R::unif_rand() >= p) continue;  // Bernoulli(w_{l,k})
        // One primary infector per case, chosen with probability proportional to
        // the Eq (5) weights of the infectors that succeeded (single pass, exact)
        if (W[k] == 0.0) touched.push_back(k);
        W[k] += p;
        if (R::unif_rand() < p / W[k]) { chosen[k] = l; chosen_p[k] = p; }
      }
    }

    for (int k : touched) {
      inf_time[k] = t;
      R_obs[chosen[k]] += 1;
      tree_from.push_back(chosen[k] + 1);
      tree_to.push_back(k + 1);
      tree_p.push_back(chosen_p[k] / W[k]);
      infected.push_back(k);
      W[k] = 0.0; chosen[k] = -1; chosen_p[k] = 0.0;
    }
  }

  IntegerVector it(n);
  for (int i = 0; i < n; ++i) it[i] = inf_time[i] < 0 ? NA_INTEGER : inf_time[i];
  return List::create(
    _["infection_time"] = it,
    _["R_obs"] = wrap(R_obs),
    _["tree"] = DataFrame::create(_["infector"] = wrap(tree_from),
                                  _["infectee"] = wrap(tree_to),
                                  _["prob"] = wrap(tree_p)));
}

// -----------------------------------------------------------------------------
// Estimator (Eqs 5, 6, 8) + bootstrap, on cases only
//   onset:     onset day of each case
//   ptr/nbr/g: pairs among cases within D_MAX (from build_pairs_cpp on cases)
//   temp_col:  1-based gt column for each case's onset day (T_k)
//
// Bootstrap trick: resampling cases with replacement is equivalent to giving
// each case a multiplicity c_i ~ Multinomial(m, 1/m). Copies of the same case
// never pair with each other (time difference 0), so
//   D_k  = sum_l c_l w_kl
//   R_l  = sum_k c_k w_kl / D_k
//   R_t  = sum_{l in I_t} c_l R_l / sum_{l in I_t} c_l
// which is exactly what rebuilding the resampled network would give.
// -----------------------------------------------------------------------------
// [[Rcpp::export]]
List estimate_R_cpp(IntegerVector onset,
                    IntegerVector ptr, IntegerVector nbr, NumericVector g,
                    NumericMatrix gt, IntegerVector temp_col,
                    int gt_min, int gt_max, int n_boot, int max_day) {
  const int m = onset.size();

  // valid infectee->infector pairs with weights w_kl = f(t_k - t_l | T_k) g(d)
  std::vector<int> kp(m + 1, 0), kl;
  std::vector<double> kw;
  for (int k = 0; k < m; ++k) {
    for (int e = ptr[k]; e < ptr[k + 1]; ++e) {
      const int l = nbr[e];
      const int td = onset[k] - onset[l];
      if (td < gt_min || td > gt_max) continue;
      const double w = gt_val(gt, td, temp_col[k]) * g[e];
      if (w > 0) { kl.push_back(l); kw.push_back(w); }
    }
    kp[k + 1] = (int)kl.size();
  }

  std::vector<double> D(m), R(m), c(m);

  auto compute_R = [&]() {
    std::fill(R.begin(), R.end(), 0.0);
    for (int k = 0; k < m; ++k) {
      double s = 0.0;
      for (int e = kp[k]; e < kp[k + 1]; ++e) s += c[kl[e]] * kw[e];
      D[k] = s;
    }
    for (int k = 0; k < m; ++k) {
      if (c[k] == 0 || D[k] <= 0) continue;
      const double ck_over_D = c[k] / D[k];
      for (int e = kp[k]; e < kp[k + 1]; ++e) R[kl[e]] += ck_over_D * kw[e];
    }
  };

  // ---- point estimate (c = 1) ----
  std::fill(c.begin(), c.end(), 1.0);
  compute_R();
  NumericVector R_estim(R.begin(), R.end());
  NumericVector var_Rl(m), max_p(m);
  IntegerVector num_p(m);
  std::vector<double> p_nonzero;
  for (int k = 0; k < m; ++k) {
    if (D[k] <= 0) continue;
    for (int e = kp[k]; e < kp[k + 1]; ++e) {
      const double p = kw[e] / D[k];
      const int l = kl[e];
      var_Rl[l] += p * (1 - p);
      num_p[l] += 1;
      if (p > max_p[l]) max_p[l] = p;
      p_nonzero.push_back(p);
    }
  }

  // ---- bootstrap ----
  NumericMatrix Rt(max_day, n_boot);
  IntegerMatrix Nt(max_day, n_boot);
  std::fill(Rt.begin(), Rt.end(), NA_REAL);
  std::vector<double> sc(max_day), scR(max_day);
  for (int b = 0; b < n_boot; ++b) {
    std::fill(c.begin(), c.end(), 0.0);
    for (int i = 0; i < m; ++i) {
      int j = (int)(R::unif_rand() * m);
      if (j >= m) j = m - 1;
      c[j] += 1.0;
    }
    compute_R();
    std::fill(sc.begin(), sc.end(), 0.0);
    std::fill(scR.begin(), scR.end(), 0.0);
    for (int l = 0; l < m; ++l) {
      if (c[l] == 0) continue;
      const int d = onset[l] - 1;
      if (d < 0 || d >= max_day) continue;
      sc[d] += c[l];
      scR[d] += c[l] * R[l];
    }
    for (int d = 0; d < max_day; ++d) {
      if (sc[d] > 0) { Rt(d, b) = scR[d] / sc[d]; Nt(d, b) = (int)sc[d]; }
    }
  }

  return List::create(
    _["R_estim"] = R_estim, _["var_Rl"] = var_Rl,
    _["num_p_per_l"] = num_p, _["max_p_per_l"] = max_p,
    _["p_nonzero"] = wrap(p_nonzero),
    _["boot_Rt"] = Rt, _["boot_Nt"] = Nt);
}


// =============================================================================
// Human-mobility spatial kernel
//
// Each individual has two locations: a residence (home) and a daytime location.
// A proportion phi of daytime is spent at home and (1 - phi) at the daytime
// location, so the spatial weight between infector l and infectee k sums the
// mosquito kernel h over the four location pairs:
//
//   g(l,k) = sum_{u in {home_l, day_l}} sum_{v in {home_k, day_k}}
//              pi_u * pi_v * h(d_uv),     pi_home = phi, pi_day = 1 - phi
//
// Because the pi weights are the same for every individual and h is symmetric,
// g(l,k) = g(k,l), so one CSR structure serves both the simulation (row =
// infector) and the estimator (row = infectee), exactly as for the home-only
// kernels.
//
// kernel_kind: 1 = Gaussian amp*exp(-(d/scale)^2), 2 = exponential
//              amp*exp(-d/scale), 3 = flat (weight 1 within dmax)
// =============================================================================

static inline double h_kernel(double d, int kind, double amp, double scale, double dmax) {
  if (d > dmax) return 0.0;
  if (kind == 1) { const double z = d / scale; return amp * std::exp(-z * z); }
  if (kind == 2) return amp * std::exp(-d / scale);
  return 1.0;
}

// Uniform grid over an arbitrary point set, queryable at any of its points
struct Grid {
  double minx, miny, cell;
  int nx, ny;
  std::vector<std::vector<int>> cells;

  Grid(const std::vector<double>& x, const std::vector<double>& y, double c) : cell(c) {
    minx = *std::min_element(x.begin(), x.end());
    miny = *std::min_element(y.begin(), y.end());
    const double maxx = *std::max_element(x.begin(), x.end());
    const double maxy = *std::max_element(y.begin(), y.end());
    nx = (int)std::floor((maxx - minx) / cell) + 1;
    ny = (int)std::floor((maxy - miny) / cell) + 1;
    cells.assign((size_t)nx * ny, std::vector<int>());
    for (size_t i = 0; i < x.size(); ++i)
      cells[(size_t)cell_y(y[i]) * nx + cell_x(x[i])].push_back((int)i);
  }
  inline int cell_x(double v) const {
    int c = (int)std::floor((v - minx) / cell);
    return c < 0 ? 0 : (c >= nx ? nx - 1 : c);
  }
  inline int cell_y(double v) const {
    int c = (int)std::floor((v - miny) / cell);
    return c < 0 ? 0 : (c >= ny ? ny - 1 : c);
  }
  // Calls fn(j) for every point j in the 3x3 block of cells around (px, py),
  // which contains every point within `cell` of it
  template <class F> void query(double px, double py, F&& fn) const {
    const int cx = cell_x(px), cy = cell_y(py);
    for (int dy = -1; dy <= 1; ++dy) {
      const int yy = cy + dy;
      if (yy < 0 || yy >= ny) continue;
      for (int dx = -1; dx <= 1; ++dx) {
        const int xx = cx + dx;
        if (xx < 0 || xx >= nx) continue;
        for (int j : cells[(size_t)yy * nx + xx]) fn(j);
      }
    }
  }
};

// Returns CSR over individuals: neighbours of i are nbr[ptr[i] .. ptr[i+1]-1]
// with combined spatial weight g[] (already summed over the four location pairs)
// [[Rcpp::export]]
List build_mobility_pairs_cpp(NumericVector xh, NumericVector yh,
                              NumericVector xd, NumericVector yd,
                              double phi, int kernel_kind,
                              double amp, double scale, double dmax) {
  const int n = xh.size();
  std::vector<double> X(2 * n), Y(2 * n);
  for (int i = 0; i < n; ++i) {
    X[i] = xh[i];     Y[i] = yh[i];      // index i      = home of i
    X[n + i] = xd[i]; Y[n + i] = yd[i];  // index n + i   = daytime location of i
  }
  Grid grid(X, Y, dmax);

  const double w[2] = {phi, 1.0 - phi};
  std::vector<int> ptr(n + 1, 0), nbr, touched;
  std::vector<double> gval, acc(n, 0.0);

  for (int k = 0; k < n; ++k) {
    touched.clear();
    for (int side = 0; side < 2; ++side) {
      const double pk = w[side];
      if (pk <= 0) continue;
      const int kidx = (side == 0 ? k : n + k);
      const double kx = X[kidx], ky = Y[kidx];
      grid.query(kx, ky, [&](int j) {
        const int l = (j < n ? j : j - n);
        if (l == k) return;                       // nobody infects themselves
        const double pl = w[j < n ? 0 : 1];
        if (pl <= 0) return;
        const double dx = kx - X[j], dy = ky - Y[j];
        const double v = pk * pl * h_kernel(std::sqrt(dx * dx + dy * dy),
                                            kernel_kind, amp, scale, dmax);
        if (v <= 0) return;
        if (acc[l] == 0.0) touched.push_back(l);
        acc[l] += v;
      });
    }
    for (int l : touched) { nbr.push_back(l); gval.push_back(acc[l]); acc[l] = 0.0; }
    ptr[k + 1] = (int)nbr.size();
  }
  return List::create(_["ptr"] = wrap(ptr), _["nbr"] = wrap(nbr), _["g"] = wrap(gval));
}
