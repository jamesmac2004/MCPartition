#include <Rcpp.h>
using namespace Rcpp;
using namespace std;

// -------------------- 1D auto partition --------------------

// [[Rcpp::export]]
List auto_partition(Function f, double lower, double upper, int n_grid = 1000) {
  NumericVector x(n_grid);
  NumericVector y(n_grid);

  double dx = (upper - lower) / (n_grid - 1);
  for (int i = 0; i < n_grid; i++) {
    x[i] = lower + i * dx;
    y[i] = as<double>(f(x[i]));
  }

  std::vector<double> troughs;
  troughs.push_back(lower);
  for (int i = 1; i < n_grid - 1; i++) {
    if (y[i] < y[i-1] && y[i] < y[i+1]) {
      troughs.push_back(x[i]);
    }
  }
  troughs.push_back(upper);

  List partitions;
  for (size_t i = 0; i < troughs.size() - 1; i++) {
    double p_lower = troughs[i];
    double p_upper = troughs[i+1];
    double max_val = R_NegInf;
    double max_x = p_lower;

    for (int j = 0; j < n_grid; j++) {
      if (x[j] >= p_lower && x[j] <= p_upper) {
        if (y[j] > max_val) {
          max_val = y[j];
          max_x = x[j];
        }
      }
    }

    partitions.push_back(
      List::create(
        _["lower"] = p_lower,
        _["upper"] = p_upper,
        _["center"] = max_x,
        _["max_value"] = max_val
      )
    );
  }

  return partitions;
}

// -------------------- ND helper for generating grid --------------------
// [[Rcpp::export]]
void generate_grid(const NumericVector& lower, const NumericVector& upper,
                   const IntegerVector& n_grid, int dim,
                   NumericVector& current, List& all_points) {
  if (dim == lower.size()) {
    all_points.push_back(clone(current));
    return;
  }
  double step = (upper[dim] - lower[dim]) / (n_grid[dim] - 1);
  for (int i = 0; i < n_grid[dim]; i++) {
    current[dim] = lower[dim] + i * step;
    generate_grid(lower, upper, n_grid, dim + 1, current, all_points);
  }
}

// -------------------- ND auto partition --------------------

// [[Rcpp::export]]
List auto_partition_nd(Function f, NumericVector lower, NumericVector upper, int n_grid_per_dim = 5) {
  int dim = lower.size();
  IntegerVector n_grid(dim, n_grid_per_dim);

  List all_points;
  NumericVector current(dim);
  generate_grid(lower, upper, n_grid, 0, current, all_points);

  List partitions;

  for (int i = 0; i < all_points.size(); i++) {
    NumericVector pt = all_points[i];
    double val = as<double>(f(pt));
    bool is_max = true;

    for (int d = 0; d < dim; d++) {
      for (int offset = -1; offset <= 1; offset += 2) {
        NumericVector neighbor = clone(pt);
        neighbor[d] += offset * (upper[d]-lower[d])/(n_grid[d]-1);
        if (neighbor[d] < lower[d] || neighbor[d] > upper[d]) continue;
        double neighbor_val = as<double>(f(neighbor));
        if (neighbor_val > val) {
          is_max = false;
          break;
        }
      }
      if (!is_max) break;
    }

    if (is_max) {
      NumericVector delta = (upper - lower) / (2.0 * n_grid_per_dim);
      partitions.push_back(
        List::create(
          _["lower"] = pt - delta,
          _["upper"] = pt + delta,
          _["center"] = pt,
          _["max_value"] = val
        )
      );
    }
  }

  return partitions;
}
