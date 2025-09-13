#' Partition a Function for Stratified Monte Carlo Integration
#'
#' Automatically partitions the domain of a function to identify local maxima
#' and troughs. This is useful for variance reduction in Monte Carlo integration,
#' especially for functions with multiple peaks.
#'
#' @param f A function to analyze. Can be defined with one or more arguments
#'   (e.g., `function(x)` or `function(x, y, ...)`). Internally converted to
#'   a vectorized form for multi-dimensional handling.
#' @param lower Numeric vector of lower bounds (one per dimension).
#' @param upper Numeric vector of upper bounds (one per dimension).
#' @param n_grid Number of grid points per dimension for scanning. Default is 1000.
#'
#' @details
#' If the function has more than one argument, the inputs are combined into a vector
#' internally and a higher-dimensional partitioning algorithm is applied.
#' For a single argument, a simpler and faster 1D partitioning algorithm is used.
#' Each partition identifies a region bounded by local troughs and the location
#' of the local maximum within that region.
#'
#' @return A list of partitions. Each element of the list contains:
#' \describe{
#'   \item{lower}{Numeric vector of lower bounds of the partition.}
#'   \item{upper}{Numeric vector of upper bounds of the partition.}
#'   \item{center}{Coordinates of the maximum within the partition.}
#'   \item{max_value}{Function value at the maximum.}
#' }
#'
#' @examples
#' # 1D example
#' f1 <- function(x) cos(x)
#' partition_function(f1, 0, 2*pi, n_grid = 20)
#'
#' # 2D example
#' f2 <- function(x, y) sin(x) * cos(y)
#' partition_function(f2, c(0, 0), c(2*pi, 2*pi), n_grid = 10)
#'
#' @export
partition_function <- function(f, lower, upper, n_grid = 1000) {
  n_args <- length(formals(f))

  if (length(lower) != n_args)
    stop("Length of 'lower' must match number of function arguments")
  if (length(upper) != n_args)
    stop("Length of 'upper' must match number of function arguments")

  if (n_args > 1) {
    f_wrapped <- function(v) do.call(f, as.list(v))
    auto_partition_nd(f_wrapped, lower, upper, n_grid = n_grid)
  } else {
    auto_partition(f, lower, upper, n_grid = n_grid)
  }
}

#' 1D Auto Partition (Internal)
#'
#' Finds partitions for a 1D function. Internal helper for `partition_function`.
#' Only exported for Rcpp; not intended for direct use in R.
#'
#' @param f Function of a single variable.
#' @param lower Lower bound.
#' @param upper Upper bound.
#' @param n_grid Number of points (default 1000).
#' @name auto_partition
#' @keywords internal
NULL

#' ND Auto Partition (Internal)
#'
#' Finds partitions for multi-dimensional functions. Internal helper for `partition_function`.
#' Only exported for Rcpp; not intended for direct use in R.
#'
#' @param f Vectorized function.
#' @param lower Numeric vector of lower bounds.
#' @param upper Numeric vector of upper bounds.
#' @param n_grid_per_dim Number of grid points per dimension.
#' @name auto_partition_nd
#' @keywords internal
NULL

#' Generate Grid (Internal)
#'
#' Recursively generates a grid for ND partitioning. Internal helper.
#' Only exported for Rcpp; not intended for direct use in R.
#'
#' @param lower Vector of lower bounds.
#' @param upper Vector of upper bounds.
#' @param n_grid Integer vector of number of points per dimension.
#' @param dim Current dimension index.
#' @param current Current coordinate vector (recursive use).
#' @param all_points List to store all points (recursive use).
#' @name generate_grid
#' @keywords internal
NULL

