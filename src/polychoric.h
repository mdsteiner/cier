// Two-step polychoric correlation (Olsson, 1979) in plain C++: thresholds from the margins of
// the two-way table of a pair, then the correlation that maximises its likelihood.
//
// The probability of a cell is the integral over x of phi(x) * P(y in its column | x), by
// Gauss-Legendre quadrature. Differences of the bivariate normal distribution function would
// cancel out in the tails.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace cier {

class Polychoric {
 public:
  Polychoric(int max_categories, double (*normal_quantile)(double))
      : quantile(normal_quantile), coarse(12), fine(96) {
    const std::size_t K = max_categories;
    table.resize(K * K);
    p.resize(K * K);
    dp.resize(K * K);
    row_cut.resize(K + 1);
    col_cut.resize(K + 1);
    cdf.resize(K + 1);
    pdf.resize(K + 1);
    node.resize(K * fine.x.size());
    weight.resize(K * fine.x.size());
  }

  // a, b: categories from 1 to rows and 1 to cols. NaN if nobody answered both items, 0 if one
  // of them does not vary among those who did.
  double estimate(const int* a, const int* b, int n, int missing, int n_rows, int n_cols) {
    rows = n_rows;
    cols = n_cols;
    total = 0;
    std::fill(table.begin(), table.end(), 0.0);
    for (int i = 0; i < n; i++) {
      if (a[i] == missing || b[i] == missing) continue;
      table[cell(a[i] - 1, b[i] - 1)]++;
      total++;
    }
    if (total == 0) return std::numeric_limits<double>::quiet_NaN();
    if (!set_cuts()) return 0;
    bool empty = false;
    for (int k = 0; k < rows * cols; k++) empty = empty || table[k] == 0;
    // Without a single pair of persons in the opposite (or the same) order, the estimate is the
    // end of the range; searching for it would stop at an arbitrary point.
    const int bound = is_monotone(1) ? 1 : is_monotone(-1) ? -1 : 0;
    if (bound != 0 && !fill_empty_cell()) return bound * largest;
    const double r = maximise(coarse);
    // Few nodes miss the sharp transitions of a strong correlation, and with empty cells they
    // can put it too low.
    return std::fabs(r) > .95 || (empty && std::fabs(r) > .65) ? maximise(fine) : r;
  }

 private:
  struct Rule {
    std::vector<double> x, w;
    explicit Rule(int n) : x(n), w(n) {
      for (int i = 0; i < (n + 1) / 2; i++) {
        double z = std::cos(3.14159265358979323846 * (i + .75) / (n + .5)), slope = 0, step = 1;
        for (int iter = 0; iter < 100 && std::fabs(step) > 1e-15; iter++) {
          double p1 = 1, p2 = 0;
          for (int j = 1; j <= n; j++) {
            const double p3 = p2;
            p2 = p1;
            p1 = ((2.0 * j - 1) * z * p2 - (j - 1.0) * p3) / j;
          }
          slope = n * (z * p1 - p2) / (z * z - 1);
          step = p1 / slope;
          z -= step;
        }
        x[i] = -z;
        x[n - 1 - i] = z;
        w[i] = w[n - 1 - i] = 2 / ((1 - z * z) * slope * slope);
      }
    }
  };
  struct Fit {
    double loss, score, info;  // negative log-likelihood, its slope, expected information
  };

  static constexpr double largest = .9999;  // no correlation beyond, where the model degenerates
  static constexpr double edge = 8.5;       // no probability to speak of beyond

  double (*quantile)(double);
  Rule coarse, fine;
  int rows = 0, cols = 0;
  double total = 0;
  std::vector<double> table, p, dp, row_cut, col_cut, cdf, pdf, node, weight;

  std::size_t cell(int a, int b) const { return static_cast<std::size_t>(a) * cols + b; }

  static double density(double z) { return .39894228040143267794 * std::exp(-.5 * z * z); }

  // The tail of the normal distribution that is nearer to z, negative for the upper one. Unlike
  // probabilities close to 1, the differences of these keep their accuracy.
  static double tail(double z) {
    const double inv_sqrt2 = .70710678118654752440;
    return z < 0 ? .5 * std::erfc(-z * inv_sqrt2) : -.5 * std::erfc(z * inv_sqrt2);
  }
  static double between(double low, double high) {
    return high - low + (std::signbit(high) && !std::signbit(low) ? 1 : 0);
  }

  // False if all answers to one of the items are the same.
  bool set_cuts() {
    const double inf = std::numeric_limits<double>::infinity();
    const auto from_margin = [&](std::vector<double>& cut, int n, bool by_row) {
      double sum = 0;
      int used = 0;
      cut[0] = -inf;
      for (int k = 0; k < n; k++) {
        double margin = 0;
        for (int l = 0; l < (by_row ? cols : rows); l++) margin += table[by_row ? cell(k, l) : cell(l, k)];
        if (margin > 0) used++;
        sum += margin;
        cut[k + 1] = sum <= 0 ? -inf : sum >= total ? inf : quantile(sum / total);
      }
      return used > 1;
    };
    const bool rows_vary = from_margin(row_cut, rows, true);
    return from_margin(col_cut, cols, false) && rows_vary;
  }

  // Whether no row has answers to the left (direction 1) or right (-1) of those of earlier rows.
  bool is_monotone(int direction) const {
    int reached = direction == 1 ? 0 : cols - 1;
    for (int a = 0; a < rows; a++) {
      int next = reached;
      for (int b = 0; b < cols; b++) {
        if (table[cell(a, b)] == 0) continue;
        if (direction * (b - reached) < 0) return false;
        if (direction * (b - next) > 0) next = b;
      }
      reached = next;
    }
    return true;
  }

  // Every 2 x 2 table with an empty cell would give 1 or -1. As in lavaan, 0.5 is added to a
  // single empty cell, with the margins kept.
  bool fill_empty_cell() {
    if (rows != 2 || cols != 2) return false;
    int empty = -1;
    for (int k = 0; k < 4; k++) {
      if (table[k] != 0) continue;
      if (empty >= 0) return false;
      empty = k;
    }
    for (int k = 0; k < 4; k++) table[k] += k == empty || k == 3 - empty ? .5 : -.5;
    return true;
  }

  // The part of the integral that does not depend on the correlation.
  void set_nodes(const Rule& rule) {
    const std::size_t n = rule.x.size();
    for (int a = 0; a < rows; a++) {
      const double low = std::max(row_cut[a], -edge), high = std::min(row_cut[a + 1], edge);
      const double half = std::max(0.0, .5 * (high - low));
      for (std::size_t k = 0; k < n; k++) {
        node[a * n + k] = .5 * (low + high) + half * rule.x[k];
        weight[a * n + k] = half * rule.w[k] * density(node[a * n + k]);
      }
    }
  }

  Fit evaluate(double rho, std::size_t n_nodes) {
    const double s = std::sqrt(1 - rho * rho), s3 = s * s * s;
    std::fill(p.begin(), p.end(), 0.0);
    std::fill(dp.begin(), dp.end(), 0.0);
    for (int a = 0; a < rows; a++) {
      for (std::size_t k = a * n_nodes; k < (a + 1) * n_nodes; k++) {
        if (weight[k] == 0) continue;
        const double x = node[k];
        for (int b = 0; b <= cols; b++) {
          const double cut = col_cut[b], z = (cut - rho * x) / s;
          cdf[b] = tail(z);
          pdf[b] = std::isfinite(cut) ? density(z) * (rho * cut - x) / s3 : 0;
        }
        for (int b = 0; b < cols; b++) {
          p[cell(a, b)] += weight[k] * between(cdf[b], cdf[b + 1]);
          dp[cell(a, b)] += weight[k] * (pdf[b + 1] - pdf[b]);
        }
      }
    }
    const double tiny = std::numeric_limits<double>::min();
    Fit fit = {0, 0, 0};
    for (int k = 0; k < rows * cols; k++) {
      if (table[k] != 0) fit.loss -= table[k] * std::log(std::max(p[k], tiny));
      if (p[k] <= tiny) continue;
      fit.score += table[k] * dp[k] / p[k];
      fit.info += total * dp[k] * dp[k] / p[k];
    }
    return fit;
  }

  double pearson() const {
    double sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0;
    for (int a = 0; a < rows; a++) {
      for (int b = 0; b < cols; b++) {
        const double n = table[cell(a, b)];
        sa += n * a;
        sb += n * b;
        saa += n * a * a;
        sbb += n * b * b;
        sab += n * a * b;
      }
    }
    return (sab - sa * sb / total) /
           std::sqrt((saa - sa * sa / total) * (sbb - sb * sb / total));
  }

  // Fisher scoring. A step goes at most halfway to -1 or 1 and is halved until the fit improves.
  double maximise(const Rule& rule) {
    set_nodes(rule);
    const std::size_t n = rule.x.size();
    double rho = std::max(-largest, std::min(largest, pearson()));
    Fit fit = evaluate(rho, n);
    for (int iter = 0; iter < 50; iter++) {
      if (!(fit.info > 0) || !std::isfinite(fit.info) || !std::isfinite(fit.score)) break;
      double step = fit.score / fit.info;
      if (std::fabs(step) < 1e-5 && std::fabs(rho) < largest) return rho;
      const double longest = .5 * (1 - std::fabs(rho));
      step = std::max(-longest, std::min(longest, step));
      bool improved = false;
      for (int h = 0; h < 40 && !improved; h++, step /= 2) {
        const double next = std::max(-largest, std::min(largest, rho + step));
        const Fit candidate = evaluate(next, n);
        if (candidate.loss <= fit.loss && next != rho) {
          rho = next;
          fit = candidate;
          improved = true;
        }
      }
      if (!improved) break;
    }
    return golden_section(n);
  }

  // Slow but safe, for the rare pair on which scoring gets stuck.
  double golden_section(std::size_t n) {
    const double ratio = .61803398874989484820;
    double low = -largest, high = largest;
    double x1 = high - ratio * (high - low), x2 = low + ratio * (high - low);
    double f1 = evaluate(x1, n).loss, f2 = evaluate(x2, n).loss;
    while (high - low > 1e-6) {
      if (f1 <= f2) {
        high = x2;
        x2 = x1;
        f2 = f1;
        x1 = high - ratio * (high - low);
        f1 = evaluate(x1, n).loss;
      } else {
        low = x1;
        x1 = x2;
        f1 = f2;
        x2 = low + ratio * (high - low);
        f2 = evaluate(x2, n).loss;
      }
    }
    return .5 * (low + high);
  }
};

}  // namespace cier
