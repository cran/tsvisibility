#' Edges of the natural or horizontal visibility graph
#'
#' Computes the list of links of the visibility graph of a time series.
#' The horizontal visibility graph is obtained in linear time with a stack
#' algorithm; the natural visibility graph uses, for every node, a
#' vectorised sweep over the slopes to the following nodes, which needs
#' \eqn{O(n^2)} operations instead of the \eqn{O(n^3)} of the direct
#' definition.
#'
#' Two nodes \eqn{i < j} see each other naturally when
#' \eqn{x_k < x_i + (x_j - x_i)(k - i)/(j - i)} for all \eqn{i < k < j},
#' which is equivalent to the slope from \eqn{i} to \eqn{j} being strictly
#' larger than all the slopes from \eqn{i} to the intermediate nodes. They see
#' each other horizontally when \eqn{x_k < \min(x_i, x_j)} for all
#' \eqn{i < k < j}. Both inequalities are strict, so equal intermediate values
#' block the visibility. Consecutive nodes are always linked.
#'
#' @param x A numeric vector (or a `ts` object) with the time series.
#' @param type Either `"horizontal"` (default) or `"natural"`.
#' @param tol Non-negative tolerance used only for the natural visibility:
#'   node \eqn{j} is visible from \eqn{i} when its slope exceeds the
#'   maximum previous slope by more than `tol`. The default `0` reproduces
#'   the exact definition; a small positive value protects against
#'   rounding errors in (almost) collinear points.
#'
#' @return An integer matrix with two columns, `from` and `to`, with one row
#'   per link and `from < to`, sorted by `from` and then by `to`.
#'
#' @seealso [vgraph()], [visibility_matrix()], [vgraph_to_igraph()].
#' @references
#' Lacasa, L., Luque, B., Ballesteros, F., Luque, J. and Nuño, J. C. (2008).
#' From time series to complex networks: the visibility graph.
#' *Proceedings of the National Academy of Sciences*, **105**, 4972--4975.
#' \doi{10.1073/pnas.0709247105}
#'
#' Luque, B., Lacasa, L., Ballesteros, F. and Luque, J. (2009). Horizontal
#' visibility graphs: exact results for random time series.
#' *Physical Review E*, **80**, 046103. \doi{10.1103/PhysRevE.80.046103}
#'
#' @examples
#' x <- c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5)
#' visibility_edges(x, type = "horizontal")
#' visibility_edges(x, type = "natural")
#' @export
visibility_edges <- function(x, type = c("horizontal", "natural"), tol = 0) {
  x <- .check_series(x)
  type <- match.arg(type)
  if (!is.numeric(tol) || length(tol) != 1L || is.na(tol) || tol < 0) {
    stop("'tol' must be a single non-negative number.", call. = FALSE)
  }
  n <- length(x)
  if (n < 2L) {
    e <- matrix(integer(0), ncol = 2L)
  } else if (type == "horizontal") {
    e <- .hvg_edges(x)
    e <- e[order(e[, 1L], e[, 2L]), , drop = FALSE]
  } else {
    e <- .nvg_edges(x, tol)
  }
  storage.mode(e) <- "integer"
  colnames(e) <- c("from", "to")
  e
}

# Horizontal visibility: stack algorithm, O(n).
.hvg_edges <- function(x) {
  n <- length(x)
  from <- integer(2L * n)
  to <- integer(2L * n)
  ne <- 0L
  stack <- integer(n)
  top <- 0L
  for (j in seq_len(n)) {
    xj <- x[j]
    # every node in the stack lower than x_j sees j and is hidden afterwards
    while (top > 0L && x[stack[top]] < xj) {
      ne <- ne + 1L
      from[ne] <- stack[top]
      to[ne] <- j
      top <- top - 1L
    }
    # the first node not lower than x_j also sees j
    if (top > 0L) {
      ne <- ne + 1L
      from[ne] <- stack[top]
      to[ne] <- j
      if (x[stack[top]] == xj) {
        top <- top - 1L
      }
    }
    top <- top + 1L
    stack[top] <- j
  }
  cbind(from[seq_len(ne)], to[seq_len(ne)])
}

# Natural visibility: slope sweep, O(n^2) vectorised.
.nvg_edges <- function(x, tol = 0) {
  n <- length(x)
  res <- vector("list", n - 1L)
  for (i in seq_len(n - 1L)) {
    s <- (x[(i + 1L):n] - x[i]) / seq_len(n - i)
    prev <- c(-Inf, cummax(s)[-length(s)])
    vis <- which(s > prev + tol)
    res[[i]] <- cbind(rep.int(i, length(vis)), i + vis)
  }
  do.call(rbind, res)
}

#' Visibility graph object
#'
#' Builds a lightweight `vgraph` object that stores the series, the type of
#' visibility, the list of links and the degree of every node. Most functions
#' of the package accept either a numeric series or a `vgraph`; passing a
#' `vgraph` avoids recomputing the graph.
#'
#' @inheritParams visibility_edges
#' @param x A numeric vector (or `ts`) with the time series.
#'
#' @return An object of class `vgraph`: a list with components `x` (the
#'   series), `type`, `n` (number of nodes), `edges` (see
#'   [visibility_edges()]) and `degree` (integer vector).
#'
#' @seealso [plot_visibility()], [vgraph_to_igraph()].
#' @examples
#' g <- vgraph(c(3, 1, 4, 1, 5, 9, 2, 6), type = "natural")
#' g
#' g$degree
#' @export
vgraph <- function(x, type = c("horizontal", "natural"), tol = 0) {
  x <- .check_series(x)
  type <- match.arg(type)
  e <- visibility_edges(x, type = type, tol = tol)
  n <- length(x)
  structure(
    list(x = x, type = type, n = n, edges = e,
         degree = tabulate(c(e[, 1L], e[, 2L]), nbins = n)),
    class = "vgraph"
  )
}

#' @export
print.vgraph <- function(x, ...) {
  cat(sprintf("%s visibility graph: %d nodes, %d links, mean degree %.4f\n",
              if (x$type == "natural") "Natural" else "Horizontal",
              x$n, nrow(x$edges), mean(x$degree)))
  invisible(x)
}

# Accept a series or a vgraph.
.as_vgraph <- function(x, type = c("horizontal", "natural"), tol = 0) {
  if (inherits(x, "vgraph")) {
    return(x)
  }
  vgraph(x, type = type, tol = tol)
}

#' Visibility (adjacency) matrix
#'
#' Returns the adjacency matrix of the natural or horizontal visibility graph,
#' as a dense integer matrix or as a sparse matrix of package \pkg{Matrix}.
#'
#' @param x A numeric series or a [vgraph()] object (then `type` is ignored).
#' @param type Either `"horizontal"` (default) or `"natural"`.
#' @param directed If `TRUE`, only the forward links \eqn{i \to j},
#'   \eqn{i < j}, are stored (upper triangular matrix).
#' @param diag If `TRUE`, the diagonal is set to 1 (every node sees itself,
#'   as in the basins of visibility).
#' @param sparse If `TRUE`, a sparse `dgCMatrix` is returned (requires the
#'   \pkg{Matrix} package). Recommended for long series.
#'
#' @return An \eqn{n \times n} matrix of zeros and ones.
#' @examples
#' visibility_matrix(c(1, 2, 1, 2, 1), type = "horizontal")
#' visibility_matrix(c(1, 2, 3, 4), type = "natural", diag = TRUE)
#' @export
visibility_matrix <- function(x, type = c("horizontal", "natural"),
                              directed = FALSE, diag = FALSE,
                              sparse = FALSE) {
  g <- .as_vgraph(x, type)
  n <- g$n
  e <- unname(g$edges)
  if (!directed) {
    e <- rbind(e, e[, 2:1, drop = FALSE])
  }
  if (diag) {
    e <- rbind(e, cbind(seq_len(n), seq_len(n)))
  }
  if (sparse) {
    if (!requireNamespace("Matrix", quietly = TRUE)) {
      stop("Package 'Matrix' is needed for sparse = TRUE.", call. = FALSE)
    }
    return(Matrix::sparseMatrix(i = e[, 1L], j = e[, 2L],
                                x = rep(1, nrow(e)), dims = c(n, n)))
  }
  M <- matrix(0L, n, n)
  if (nrow(e) > 0L) {
    M[e] <- 1L
  }
  M
}

#' Convert a visibility graph to an igraph object
#'
#' @inheritParams visibility_matrix
#' @param directed If `TRUE`, a directed graph with links oriented forward in
#'   time (\eqn{i \to j}, \eqn{i < j}) is returned.
#'
#' @return An `igraph` object. The series is stored in the vertex attribute
#'   `value` and the visibility type in the graph attribute `type`.
#' @examples
#' if (requireNamespace("igraph", quietly = TRUE)) {
#'   ig <- vgraph_to_igraph(rnorm(50))
#'   igraph::transitivity(ig, type = "global")
#'   igraph::mean_distance(ig)
#' }
#' @export
vgraph_to_igraph <- function(x, type = c("horizontal", "natural"),
                             directed = FALSE) {
  if (!requireNamespace("igraph", quietly = TRUE)) {
    stop("Package 'igraph' is needed for this function.", call. = FALSE)
  }
  g <- .as_vgraph(x, type)
  ig <- igraph::make_empty_graph(n = g$n, directed = directed)
  if (nrow(g$edges) > 0L) {
    ig <- igraph::add_edges(ig, as.vector(t(g$edges)))
  }
  ig <- igraph::set_vertex_attr(ig, "value", value = g$x)
  ig <- igraph::set_graph_attr(ig, "type", g$type)
  ig
}
