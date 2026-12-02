#' Basins of visibility
#'
#' The *basin of visibility* \eqn{B_k} of a point \eqn{P_k = (k, x_k)} is
#' the set of points of the series seen from \eqn{P_k}; by default the point
#' sees itself. The basin of a set of points is the union of their basins
#' (Nuño and Muñoz, 2020). The *visibility* of a point (or of a set) is the
#' cardinality of its basin.
#'
#' @param x A numeric series or a [vgraph()] object (then `type` is ignored).
#' @param k Index of a single point of the series.
#' @param v The selected set of points: a logical vector with the same length
#'   as the series, a 0/1 vector, or a vector of indices.
#' @param type Either `"horizontal"` (default) or `"natural"`.
#' @param itself If `TRUE` (default) every point belongs to its own basin.
#'
#' @return `basin_point()` and `basin_set()` return a logical vector marking
#'   the points of the basin; `visibility_point()` and `visibility_set()`
#'   return its cardinality.
#'
#' @references
#' Nuño, J. C. and Muñoz, F. J. (2020). The partial visibility curve of the
#' Feigenbaum cascade to chaos. *Chaos, Solitons & Fractals*, **131**,
#' 109537. \doi{10.1016/j.chaos.2019.109537}
#'
#' @examples
#' x <- c(5, 3, 6, 7, 2, 1, 6, 7)
#' basin_point(x, k = 2, itself = FALSE)
#' visibility_point(x, k = 4)
#' basin_set(x, v = c(1, 4))
#' visibility_set(x, v = c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE))
#' @name basins
NULL

#' @rdname basins
#' @export
basin_point <- function(x, k, type = c("horizontal", "natural"),
                        itself = TRUE) {
  g <- .as_vgraph(x, type)
  k <- .check_count(k, "k", 1)
  if (k > g$n) {
    stop("'k' must be <= length(x).", call. = FALSE)
  }
  e <- g$edges
  b <- logical(g$n)
  b[c(e[e[, 1L] == k, 2L], e[e[, 2L] == k, 1L])] <- TRUE
  b[k] <- isTRUE(itself)
  b
}

#' @rdname basins
#' @export
basin_set <- function(x, v, type = c("horizontal", "natural"), itself = TRUE) {
  g <- .as_vgraph(x, type)
  idx <- .as_index(v, g$n)
  b <- logical(g$n)
  if (length(idx) > 0L) {
    nb <- .neighbourhoods(g, itself)
    b[unlist(nb[idx], use.names = FALSE)] <- TRUE
  }
  b
}

#' @rdname basins
#' @export
visibility_point <- function(x, k, type = c("horizontal", "natural"),
                             itself = TRUE) {
  sum(basin_point(x, k, type = type, itself = itself))
}

#' @rdname basins
#' @export
visibility_set <- function(x, v, type = c("horizontal", "natural"),
                           itself = TRUE) {
  sum(basin_set(x, v, type = type, itself = itself))
}

#' Visibility distribution of a time series
#'
#' Distribution of the visibilities \eqn{v_k = |B_k|} of the points of the
#' series (degree plus one when the point sees itself). For instance, in the
#' horizontal visibility graph of a series of period 2 half of the points see
#' 3 points and the other half see 5.
#'
#' @inheritParams basin_point
#' @return A data frame with columns `visibility`, `count` and `fraction`.
#' @examples
#' x <- logistic_series(logistic_superstable(1), 200, x0 = 0.3)
#' visibility_distribution(x)
#' @export
visibility_distribution <- function(x, type = c("horizontal", "natural"),
                                    itself = TRUE) {
  g <- .as_vgraph(x, type)
  d <- .degree_table(g$degree + as.integer(isTRUE(itself)))
  names(d) <- c("visibility", "count", "fraction")
  d
}

#' Largest visibility of a single point
#'
#' `max_visibility_point()` returns the largest cardinality of the basin of
#' visibility of a point of the series and `greatest_basin_point()` the index
#' of a point that attains it (the first one in case of ties).
#'
#' @inheritParams basin_point
#' @return A single integer.
#' @examples
#' x <- c(4, 5, 6, 3, 6, 5, 3, 6, 7, 4, 7)
#' max_visibility_point(x)
#' greatest_basin_point(x)
#' @export
max_visibility_point <- function(x, type = c("horizontal", "natural"),
                                 itself = TRUE) {
  g <- .as_vgraph(x, type)
  max(g$degree) + as.integer(isTRUE(itself))
}

#' @rdname max_visibility_point
#' @export
greatest_basin_point <- function(x, type = c("horizontal", "natural")) {
  g <- .as_vgraph(x, type)
  which.max(g$degree)
}
