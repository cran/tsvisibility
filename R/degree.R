#' Degrees of a visibility graph
#'
#' @inheritParams visibility_matrix
#' @param mode `"total"` (default) for the undirected degree, `"out"` for the
#'   number of future nodes seen from each node (forward visibility) and
#'   `"in"` for the number of past nodes seen (backward visibility).
#'
#' @return An integer vector with one degree per observation.
#' @examples
#' x <- c(3, 1, 4, 1, 5, 9, 2, 6)
#' visibility_degree(x)
#' visibility_degree(x, mode = "out")
#' @export
visibility_degree <- function(x, type = c("horizontal", "natural"),
                              mode = c("total", "out", "in")) {
  g <- .as_vgraph(x, type)
  mode <- match.arg(mode)
  if (mode == "total") {
    g$degree
  } else if (mode == "out") {
    tabulate(g$edges[, 1L], nbins = g$n)
  } else {
    tabulate(g$edges[, 2L], nbins = g$n)
  }
}

.degree_table <- function(k) {
  tab <- table(k)
  data.frame(k = as.integer(names(tab)),
             count = as.integer(tab),
             p = as.numeric(tab) / length(k))
}

#' Empirical degree distribution
#'
#' @inheritParams visibility_degree
#' @return A data frame with columns `k` (degree), `count` and `p` (relative
#'   frequency), sorted by `k`.
#' @examples
#' set.seed(1)
#' degree_distribution(runif(1000))
#' @export
degree_distribution <- function(x, type = c("horizontal", "natural"),
                                mode = c("total", "out", "in")) {
  .degree_table(visibility_degree(x, type = type, mode = mode))
}

#' Shannon entropy of the degree distribution
#'
#' @param x A numeric series, a [vgraph()] object, or a data frame with a
#'   column `p` of probabilities (such as the output of
#'   [degree_distribution()] or [feigenbaum_degree_distribution()]).
#' @inheritParams visibility_degree
#' @param base Base of the logarithm (default: natural logarithm).
#'
#' @return The entropy \eqn{h = -\sum_k P(k) \log P(k)}.
#' @references
#' Luque, B., Lacasa, L., Ballesteros, F. J. and Robledo, A. (2012).
#' Analytical properties of horizontal visibility graphs in the Feigenbaum
#' scenario. *Chaos*, **22**, 013109.
#' @examples
#' degree_entropy(feigenbaum_degree_distribution(3))
#' set.seed(2)
#' degree_entropy(runif(2000))
#' @export
degree_entropy <- function(x, type = c("horizontal", "natural"),
                           mode = c("total", "out", "in"), base = exp(1)) {
  if (is.data.frame(x) && "p" %in% names(x)) {
    p <- x$p
  } else {
    p <- degree_distribution(x, type = type, mode = mode)$p
  }
  p <- p[p > 0]
  -sum(p * log(p, base = base))
}

#' Exact degree distribution of the HVG of an uncorrelated series
#'
#' For any series of independent and identically distributed continuous
#' random variables the degree distribution of the horizontal visibility
#' graph is \eqn{P(k) = \frac{1}{3}\left(\frac{2}{3}\right)^{k-2}},
#' \eqn{k \ge 2}, i.e. an exponential with \eqn{\lambda = \log(3/2)}. In the
#' directed version the in- and out-degree distributions are
#' \eqn{P(k) = (1/2)^k}, \eqn{k \ge 1}.
#'
#' @param k Integer vector of degrees.
#' @param mode `"total"`, `"out"` or `"in"`.
#' @return The probabilities \eqn{P(k)}.
#' @references
#' Luque, B., Lacasa, L., Ballesteros, F. and Luque, J. (2009). Horizontal
#' visibility graphs: exact results for random time series.
#' *Physical Review E*, **80**, 046103. \doi{10.1103/PhysRevE.80.046103}
#'
#' Lacasa, L., Núñez, A., Roldán, E., Parrondo, J. M. R. and Luque, B.
#' (2012). Time series irreversibility: a visibility graph approach.
#' *The European Physical Journal B*, **85**, 217.
#' @examples
#' hvg_degree_iid(2:10)
#' sum(hvg_degree_iid(2:200))
#' @export
hvg_degree_iid <- function(k, mode = c("total", "out", "in")) {
  mode <- match.arg(mode)
  if (mode == "total") {
    ifelse(k >= 2, (1 / 3) * (2 / 3)^(k - 2), 0)
  } else {
    ifelse(k >= 1, 0.5^k, 0)
  }
}

#' Exponent of the exponential degree distribution of an HVG
#'
#' Fits \eqn{P(k) \sim e^{-\lambda k}} by least squares on
#' \eqn{\log P(k)}. For uncorrelated series \eqn{\lambda = \log(3/2)
#' \approx 0.405}; Luque et al. (2009) found \eqn{\lambda < \log(3/2)} for
#' chaotic series and \eqn{\lambda > \log(3/2)} for correlated stochastic
#' series.
#'
#' @param x A numeric series or a [vgraph()] object.
#' @param kmin,kmax Range of degrees used in the fit. By default every
#'   observed degree \eqn{\ge 2}.
#' @inheritParams visibility_degree
#'
#' @return A list with components `lambda`, `intercept`, `r.squared`,
#'   `reference` (\eqn{\log(3/2)}) and `data` (the degree distribution used).
#' @examples
#' set.seed(3)
#' hvg_lambda(runif(5000))$lambda
#' hvg_lambda(logistic_series(4, 5000, x0 = 0.2))$lambda
#' @export
hvg_lambda <- function(x, kmin = 2, kmax = Inf, type = "horizontal") {
  d <- degree_distribution(x, type = type)
  d <- d[d$k >= kmin & d$k <= kmax & d$count > 0, , drop = FALSE]
  if (nrow(d) < 2L) {
    stop("At least two different degrees are needed for the fit.",
         call. = FALSE)
  }
  fit <- lm(log(d$p) ~ d$k)
  cf <- coef(fit)
  list(lambda = -unname(cf[2L]), intercept = unname(cf[1L]),
       r.squared = summary(fit)$r.squared, reference = log(3 / 2),
       data = d)
}

#' Mean degree of the HVG of a periodic series
#'
#' The mean degree of the horizontal visibility graph of a periodic series of
#' period \eqn{T} (with no repeated values within a period) is
#' \eqn{\bar{k} = 4\left(1 - \frac{1}{2T}\right)}; it tends to 4 for
#' aperiodic series.
#'
#' @param period Integer period \eqn{T \ge 1}.
#' @return The mean degree.
#' @references
#' Núñez, A. M., Lacasa, L., Gómez, J. P. and Luque, B. (2012). Visibility
#' algorithms: a short review. In *New Frontiers in Graph Theory*, InTech.
#' @examples
#' hvg_mean_degree_periodic(c(1, 2, 4, 8, 16))
#' @export
hvg_mean_degree_periodic <- function(period) {
  if (any(period < 1)) {
    stop("'period' must be >= 1.", call. = FALSE)
  }
  4 * (1 - 1 / (2 * period))
}

#' Degree distribution of Feigenbaum graphs
#'
#' Exact degree distribution of the horizontal visibility graph of the
#' periodic orbits of period \eqn{T = 2^n} in the period-doubling cascade of
#' unimodal maps (Feigenbaum graphs):
#' \eqn{P(n, k) = (1/2)^{k/2}} for \eqn{k = 2, 4, \dots, 2n},
#' \eqn{P(n, 2(n + 1)) = (1/2)^n} and zero for odd \eqn{k}. At the
#' accumulation point (\eqn{n = \infty}) \eqn{P(k) = (1/2)^{k/2}} for every
#' even \eqn{k}.
#'
#' @param n Non-negative integer, or `Inf` for the onset of chaos.
#' @param kmax Largest degree returned when `n = Inf`.
#' @return A data frame with columns `k` and `p`.
#' @references
#' Luque, B., Lacasa, L., Ballesteros, F. J. and Robledo, A. (2011).
#' Feigenbaum graphs: a complex network perspective of chaos.
#' *PLoS ONE*, **6**, e22411. \doi{10.1371/journal.pone.0022411}
#' @examples
#' feigenbaum_degree_distribution(3)
#' # mean degree equals 4 (1 - 1 / (2 T))
#' with(feigenbaum_degree_distribution(3), sum(k * p))
#' @export
feigenbaum_degree_distribution <- function(n, kmax = 60) {
  if (length(n) != 1L || is.na(n) || n < 0) {
    stop("'n' must be a single non-negative integer or Inf.", call. = FALSE)
  }
  if (is.infinite(n)) {
    k <- seq(2, kmax, by = 2)
    return(data.frame(k = as.integer(k), p = 0.5^(k / 2)))
  }
  n <- .check_count(n, "n", 0)
  k <- 2L * seq_len(n + 1L)
  p <- 0.5^(k / 2)
  p[n + 1L] <- 0.5^n
  data.frame(k = k, p = p)
}

#' Time irreversibility from directed visibility graphs
#'
#' Kullback-Leibler divergence between the out-degree (forward) and in-degree
#' (backward) distributions of the directed visibility graph,
#' \eqn{D = \sum_k P_{out}(k) \log \frac{P_{out}(k)}{P_{in}(k)}}.
#' It vanishes asymptotically for time-reversible processes and is positive
#' for irreversible ones. Only degrees observed in both distributions
#' contribute to the sum.
#'
#' @inheritParams visibility_matrix
#' @return The estimated divergence (in nats).
#' @references
#' Lacasa, L., Núñez, A., Roldán, E., Parrondo, J. M. R. and Luque, B.
#' (2012). Time series irreversibility: a visibility graph approach.
#' *The European Physical Journal B*, **85**, 217.
#' @examples
#' set.seed(4)
#' visibility_irreversibility(runif(5000))           # reversible: ~ 0
#' visibility_irreversibility(logistic_series(4, 5000, x0 = 0.3))  # > 0
#' @export
visibility_irreversibility <- function(x, type = c("horizontal", "natural")) {
  g <- .as_vgraph(x, type)
  n <- g$n
  kout <- tabulate(g$edges[, 1L], nbins = n)
  kin <- tabulate(g$edges[, 2L], nbins = n)
  kmax <- max(kout, kin)
  pout <- tabulate(kout + 1L, nbins = kmax + 1L) / n
  pin <- tabulate(kin + 1L, nbins = kmax + 1L) / n
  ok <- pout > 0 & pin > 0
  sum(pout[ok] * log(pout[ok] / pin[ok]))
}

#' Sequential visibility-graph motifs
#'
#' Slides a window of `size` consecutive observations along the series,
#' builds the visibility graph of each window and counts the different
#' patterns of links. Since consecutive nodes are always linked, a motif is
#' identified by its non-consecutive links (labelled `"i-j"` with positions
#' inside the window); `"none"` is the path graph.
#'
#' @inheritParams visibility_edges
#' @param size Window size (default 4).
#' @return A data frame with columns `motif`, `count` and `p`.
#' @references
#' Iacovacci, J. and Lacasa, L. (2016). Sequential visibility-graph motifs.
#' *Physical Review E*, **93**, 042309.
#' @examples
#' set.seed(5)
#' visibility_motifs(runif(2000), size = 4)
#' @export
visibility_motifs <- function(x, size = 4L, type = c("horizontal", "natural")) {
  x <- .check_series(x)
  type <- match.arg(type)
  size <- .check_count(size, "size", 3)
  n <- length(x)
  if (n < size) {
    stop("The series is shorter than 'size'.", call. = FALSE)
  }
  lab <- vapply(seq_len(n - size + 1L), function(t) {
    w <- x[t:(t + size - 1L)]
    e <- if (type == "horizontal") .hvg_edges(w) else .nvg_edges(w)
    e <- e[e[, 2L] - e[, 1L] > 1L, , drop = FALSE]
    if (nrow(e) == 0L) {
      return("none")
    }
    e <- e[order(e[, 1L], e[, 2L]), , drop = FALSE]
    paste0(e[, 1L], "-", e[, 2L], collapse = ",")
  }, character(1))
  tab <- table(lab)
  out <- data.frame(motif = names(tab), count = as.integer(tab),
                    p = as.numeric(tab) / length(lab),
                    stringsAsFactors = FALSE)
  out <- out[order(-out$count, out$motif), , drop = FALSE]
  rownames(out) <- NULL
  out
}
