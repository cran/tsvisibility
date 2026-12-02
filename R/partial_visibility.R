#' Control parameters of the genetic algorithm
#'
#' Default values of the genetic algorithm used by [partial_visibility_set()],
#' [total_visibility()] and [partial_visibility_curve()]. They follow the
#' values used by Nuño and Muñoz (2020).
#'
#' @param pop_size Number of genomes (binary vectors) in the population.
#' @param num_iter Maximum number of generations.
#' @param prob_mut Mutation probability: each generation every genome flips
#'   a random number of bits between 0 and `ceiling(n * prob_mut)`.
#' @param num_inversion Number of genomes per generation in which a random
#'   fragment is reversed.
#' @param num_cross Number of crossovers per generation (exchange of the same
#'   random fragment between two genomes).
#' @param max_stall The algorithm stops when the best fitness has not
#'   improved during `max_stall` consecutive generations.
#' @param seed_greedy If `TRUE` the greedy solution is included in the
#'   initial population, so that the result is never worse than the greedy
#'   one.
#'
#' @return A named list.
#' @keywords internal
#' @noRd
.ga_control <- function(pop_size = 100L, num_iter = 1000L, prob_mut = 0.01,
                        num_inversion = 10L, num_cross = 10L,
                        max_stall = 200L, seed_greedy = TRUE) {
  list(pop_size = pop_size, num_iter = num_iter, prob_mut = prob_mut,
       num_inversion = num_inversion, num_cross = num_cross,
       max_stall = max_stall, seed_greedy = seed_greedy)
}

.merge_control <- function(control) {
  if (!is.list(control)) {
    stop("'control' must be a list.", call. = FALSE)
  }
  def <- .ga_control()
  unknown <- setdiff(names(control), names(def))
  if (length(unknown) > 0L) {
    stop("Unknown control parameter(s): ", paste(unknown, collapse = ", "),
         call. = FALSE)
  }
  def[names(control)] <- control
  def
}

# Genetic operators (adapted from the original scripts) -------------------

.ga_mutate <- function(v, p) {
  n <- length(v)
  if (p > 0) {
    max_mut <- ceiling(n * p)
    size <- sample.int(max_mut + 1L, 1L) - 1L
    if (size > 0L) {
      idx <- sample.int(n, size)
      v[idx] <- !v[idx]
    }
  }
  v
}

.ga_invert <- function(v) {
  ext <- sort(sample.int(length(v), 2L, replace = TRUE))
  v[ext[1L]:ext[2L]] <- v[ext[2L]:ext[1L]]
  v
}

.ga_crossover <- function(v1, v2) {
  ext <- sort(sample.int(length(v1), 2L, replace = TRUE))
  idx <- ext[1L]:ext[2L]
  tmp <- v1[idx]
  v1[idx] <- v2[idx]
  v2[idx] <- tmp
  list(v1, v2)
}

# Generic elitist genetic algorithm. 'fitness' is maximised.
.ga_run <- function(init, fitness, repair, control, seeds = list()) {
  P <- control$pop_size
  pop <- c(seeds, lapply(seq_len(max(0L, P - length(seeds))),
                         function(i) init()))
  pop <- lapply(pop[seq_len(P)], repair)
  fit <- vapply(pop, fitness, numeric(1))
  best <- max(fit)
  stall <- 0L
  iter <- 0L
  while (iter < control$num_iter && stall < control$max_stall) {
    iter <- iter + 1L
    off <- lapply(pop, .ga_mutate, p = control$prob_mut)
    ninv <- min(control$num_inversion, P)
    if (ninv > 0L) {
      ii <- sample.int(P, ninv)
      off[ii] <- lapply(off[ii], .ga_invert)
    }
    if (P >= 2L) {
      for (cc in seq_len(control$num_cross)) {
        pr <- sample.int(P, 2L)
        cr <- .ga_crossover(off[[pr[1L]]], off[[pr[2L]]])
        off[[pr[1L]]] <- cr[[1L]]
        off[[pr[2L]]] <- cr[[2L]]
      }
    }
    off <- lapply(off, repair)
    allp <- c(pop, off)
    allf <- c(fit, vapply(off, fitness, numeric(1)))
    keep <- !duplicated(allp)
    allp <- allp[keep]
    allf <- allf[keep]
    o <- order(allf, decreasing = TRUE)
    o <- o[seq_len(min(P, length(o)))]
    pop <- allp[o]
    fit <- allf[o]
    if (length(pop) < P) {
      extra <- lapply(seq_len(P - length(pop)), function(i) repair(init()))
      pop <- c(pop, extra)
      fit <- c(fit, vapply(extra, fitness, numeric(1)))
    }
    if (max(fit) > best) {
      best <- max(fit)
      stall <- 0L
    } else {
      stall <- stall + 1L
    }
  }
  b <- which.max(fit)
  list(best = pop[[b]], fitness = fit[b], iterations = iter)
}

# Solvers for the partial visibility set of cardinality m -----------------

# Greedy: nested sets, returns the order in which points are chosen and the
# visibility after each choice (stops at m_max or at full coverage).
.greedy_path <- function(nb, n, m_max = n, start = integer(0)) {
  covered <- logical(n)
  sel <- start
  if (length(start) > 0L) {
    covered[unlist(nb[start], use.names = FALSE)] <- TRUE
  }
  vis <- integer(0)
  while (length(sel) < m_max && !all(covered)) {
    gain <- vapply(nb, function(z) sum(!covered[z]), integer(1))
    gain[sel] <- -1L
    b <- which.max(gain)
    sel <- c(sel, b)
    covered[nb[[b]]] <- TRUE
    vis <- c(vis, sum(covered))
  }
  list(set = sel, visibility = vis)
}

.pvs_greedy <- function(nb, n, m) {
  p <- .greedy_path(nb, n, m_max = m)
  sel <- p$set
  if (length(sel) < m) {
    # full coverage reached before m points: complete with arbitrary points
    sel <- c(sel, .sample_from(setdiff(seq_len(n), sel), m - length(sel)))
  }
  sort(sel)
}

.pvs_ga <- function(nb, n, m, control, extra_seeds = list()) {
  init <- function() {
    v <- logical(n)
    v[sample.int(n, m)] <- TRUE
    v
  }
  repair <- function(v) {
    on <- which(v)
    k <- length(on)
    if (k > m) {
      v[.sample_from(on, k - m)] <- FALSE
    } else if (k < m) {
      v[.sample_from(which(!v), m - k)] <- TRUE
    }
    v
  }
  fitness <- function(v) .coverage(nb, which(v), n)
  seeds <- extra_seeds
  if (isTRUE(control$seed_greedy)) {
    g <- logical(n)
    g[.pvs_greedy(nb, n, m)] <- TRUE
    seeds <- c(list(g), seeds)
  }
  res <- .ga_run(init, fitness, repair, control, seeds)
  which(res$best)
}

.pvs_exact <- function(nb, n, m) {
  if (!requireNamespace("lpSolve", quietly = TRUE)) {
    stop("Package 'lpSolve' is needed for method = \"exact\".", call. = FALSE)
  }
  # variables: s_1..s_n (selected), c_1..c_n (covered); maximise sum(c)
  A <- matrix(0, n + 1L, 2L * n)
  for (j in seq_len(n)) {
    A[j, nb[[j]]] <- -1
    A[j, n + j] <- 1
  }
  A[n + 1L, seq_len(n)] <- 1
  sol <- lpSolve::lp("max", c(rep(0, n), rep(1, n)), A,
                     c(rep("<=", n), "=="), c(rep(0, n), m),
                     all.bin = TRUE)
  if (sol$status != 0L) {
    stop("The integer linear program could not be solved.", call. = FALSE)
  }
  which(sol$solution[seq_len(n)] > 0.5)
}

# Solvers for the total visibility (minimum covering set) -----------------

.prune <- function(nb, n, sel) {
  cnt <- tabulate(unlist(nb[sel], use.names = FALSE), nbins = n)
  keep <- rep(TRUE, length(sel))
  for (i in sample.int(length(sel))) {
    u <- sel[i]
    if (all(cnt[nb[[u]]] >= 2L)) {
      keep[i] <- FALSE
      cnt[nb[[u]]] <- cnt[nb[[u]]] - 1L
    }
  }
  sort(sel[keep])
}

.tv_greedy <- function(nb, n) {
  .prune(nb, n, .greedy_path(nb, n)$set)
}

.tv_ga <- function(nb, n, control) {
  init <- function() runif(n) < 0.5
  repair <- function(v) {
    cnt <- tabulate(unlist(nb[which(v)], use.names = FALSE), nbins = n)
    unc <- which(cnt == 0L)
    while (length(unc) > 0L) {
      j <- unc[sample.int(length(unc), 1L)]
      cand <- nb[[j]]
      u <- cand[sample.int(length(cand), 1L)]
      v[u] <- TRUE
      cnt[nb[[u]]] <- cnt[nb[[u]]] + 1L
      unc <- which(cnt == 0L)
    }
    w <- logical(n)
    w[.prune(nb, n, which(v))] <- TRUE
    w
  }
  fitness <- function(v) -sum(v)
  seeds <- list()
  if (isTRUE(control$seed_greedy)) {
    g <- logical(n)
    g[.tv_greedy(nb, n)] <- TRUE
    seeds <- list(g)
  }
  which(.ga_run(init, fitness, repair, control, seeds)$best)
}

.tv_exact <- function(nb, n) {
  if (!requireNamespace("lpSolve", quietly = TRUE)) {
    stop("Package 'lpSolve' is needed for method = \"exact\".", call. = FALSE)
  }
  A <- matrix(0, n, n)
  for (j in seq_len(n)) {
    A[j, nb[[j]]] <- 1
  }
  sol <- lpSolve::lp("min", rep(1, n), A, rep(">=", n), rep(1, n),
                     all.bin = TRUE)
  if (sol$status != 0L) {
    stop("The integer linear program could not be solved.", call. = FALSE)
  }
  which(sol$solution > 0.5)
}

# Exported functions -------------------------------------------------------

#' Partial visibility set
#'
#' Finds a set of exactly `m` points of the series whose basin of visibility
#' (the union of the basins of its points, each point seeing itself) has the
#' largest cardinality. This is the *partial visibility set* of Nuño and
#' Muñoz (2020), i.e. a maximum partial dominating set of the visibility
#' graph.
#'
#' Three methods are available:
#' * `"ga"`: the genetic algorithm of Nuño and Muñoz (2020), with mutation,
#'   inversion, crossover, elitist selection and replacement of duplicated
#'   genomes. Genomes are repaired so that they always contain exactly `m`
#'   points, and the greedy solution is included in the initial population.
#' * `"greedy"`: chooses, one at a time, the point that adds the largest
#'   number of new points to the basin. Fast, but not optimal in general.
#' * `"exact"`: solves the problem as an integer linear program with
#'   \pkg{lpSolve}. It guarantees the optimum but its cost grows quickly with
#'   the length of the series (practical up to a few hundred points).
#'
#' @inheritParams basin_point
#' @param m Number of points of the set (\eqn{1 \le m \le n}).
#' @param method One of `"ga"` (default), `"greedy"` or `"exact"`.
#' @param control A list of parameters of the genetic algorithm:
#'   `pop_size` (100), `num_iter` (1000), `prob_mut` (0.01),
#'   `num_inversion` (10), `num_cross` (10), `max_stall` (200) and
#'   `seed_greedy` (`TRUE`).
#'
#' @return A list with components `set` (indices of the chosen points),
#'   `visibility` (cardinality of its basin), `fraction` (`visibility / n`),
#'   `m`, `n` and `method`.
#' @references
#' Nuño, J. C. and Muñoz, F. J. (2020). The partial visibility curve of the
#' Feigenbaum cascade to chaos. *Chaos, Solitons & Fractals*, **131**,
#' 109537. \doi{10.1016/j.chaos.2019.109537}
#' @seealso [total_visibility()], [partial_visibility_curve()].
#' @examples
#' x <- logistic_series(logistic_superstable(2), 40, x0 = 0.3)
#' partial_visibility_set(x, m = 3, method = "greedy")
#' set.seed(1)
#' partial_visibility_set(x, m = 3, method = "ga",
#'                        control = list(num_iter = 100))
#' if (requireNamespace("lpSolve", quietly = TRUE)) {
#'   partial_visibility_set(x, m = 3, method = "exact")
#' }
#' @export
partial_visibility_set <- function(x, m, type = c("horizontal", "natural"),
                                   method = c("ga", "greedy", "exact"),
                                   control = list()) {
  g <- .as_vgraph(x, type)
  method <- match.arg(method)
  n <- g$n
  m <- .check_count(m, "m", 1)
  if (m > n) {
    stop("'m' must be <= length(x).", call. = FALSE)
  }
  nb <- .neighbourhoods(g, itself = TRUE)
  set <- switch(method,
                greedy = .pvs_greedy(nb, n, m),
                ga = .pvs_ga(nb, n, m, .merge_control(control)),
                exact = .pvs_exact(nb, n, m))
  vis <- .coverage(nb, set, n)
  list(set = sort(set), visibility = vis, fraction = vis / n, m = m, n = n,
       method = method)
}

#' Total visibility number
#'
#' Finds a smallest set of points whose basins of visibility cover the whole
#' series (a minimum dominating set of the visibility graph). Its cardinality
#' is the *total visibility* of the series; divided by the length of the
#' series it is the *total visibility number*. For the horizontal visibility
#' of the whole Feigenbaum cascade it equals 1/4 (Nuño and Muñoz, 2020).
#'
#' With `method = "greedy"` and `method = "ga"` the result is an upper bound
#' (redundant points are always removed); `method = "exact"` gives the
#' optimum.
#'
#' @inheritParams partial_visibility_set
#' @return A list with components `set`, `size`, `fraction` (`size / n`),
#'   `n` and `method`.
#' @references
#' Nuño, J. C. and Muñoz, F. J. (2020). The partial visibility curve of the
#' Feigenbaum cascade to chaos. *Chaos, Solitons & Fractals*, **131**,
#' 109537. \doi{10.1016/j.chaos.2019.109537}
#' @examples
#' x <- logistic_series(logistic_superstable(1), 40, x0 = 0.3)
#' total_visibility(x, method = "greedy")$fraction
#' if (requireNamespace("lpSolve", quietly = TRUE)) {
#'   total_visibility(x, method = "exact")$fraction
#' }
#' @export
total_visibility <- function(x, type = c("horizontal", "natural"),
                             method = c("ga", "greedy", "exact"),
                             control = list()) {
  g <- .as_vgraph(x, type)
  method <- match.arg(method)
  n <- g$n
  nb <- .neighbourhoods(g, itself = TRUE)
  set <- switch(method,
                greedy = .tv_greedy(nb, n),
                ga = .tv_ga(nb, n, .merge_control(control)),
                exact = .tv_exact(nb, n))
  list(set = sort(set), size = length(set), fraction = length(set) / n,
       n = n, method = method)
}

#' Partial visibility curve
#'
#' Computes the partial visibility curve of a time series (Nuño and Muñoz,
#' 2020): for every cardinality \eqn{m = 0, 1, 2, \dots} the largest
#' visibility \eqn{mV} of a set of \eqn{m} points (see
#' [partial_visibility_set()]), normalised as \eqn{\mu = m / n} and
#' \eqn{\nu = mV / n}. The curve is computed until the whole series is seen
#' (\eqn{\nu = 1}, which happens at the total visibility number) or until
#' `m_max`.
#'
#' With `method = "ga"` the search for \eqn{m} points is seeded with the best
#' set found for \eqn{m - 1} points plus the best additional point, so the
#' computed curve is non-decreasing.
#'
#' @inheritParams partial_visibility_set
#' @param m_max Largest cardinality computed (default: the length of the
#'   series, i.e. until \eqn{\nu = 1}).
#' @param keep_sets If `TRUE`, the sets found are stored in the attribute
#'   `"sets"`.
#' @param verbose If `TRUE`, prints the progress.
#'
#' @return A data frame of class `pvcurve` with columns `m`, `mu`,
#'   `visibility` and `nu`, starting at \eqn{(0, 0)}. Attributes `type`,
#'   `method` and `n` store the settings.
#' @references
#' Nuño, J. C. and Muñoz, F. J. (2020). The partial visibility curve of the
#' Feigenbaum cascade to chaos. *Chaos, Solitons & Fractals*, **131**,
#' 109537. \doi{10.1016/j.chaos.2019.109537}
#' @seealso [pvc_length()], [pvc_theoretical()], [plot.pvcurve()].
#' @examples
#' x <- logistic_series(logistic_superstable(2), 48, x0 = 0.3)
#' cg <- partial_visibility_curve(x, method = "greedy")
#' pvc_length(cg)
#' plot(cg)
#' lines(pvc_theoretical(2), col = "red")
#' \donttest{
#' set.seed(1)
#' cga <- partial_visibility_curve(x, method = "ga",
#'                                 control = list(num_iter = 300))
#' pvc_length(cga)
#' pvc_theoretical_length(2)
#' }
#' @export
partial_visibility_curve <- function(x, type = c("horizontal", "natural"),
                                     method = c("ga", "greedy", "exact"),
                                     m_max = NULL, control = list(),
                                     keep_sets = FALSE, verbose = FALSE) {
  g <- .as_vgraph(x, type)
  method <- match.arg(method)
  n <- g$n
  if (is.null(m_max)) {
    m_max <- n
  }
  m_max <- min(.check_count(m_max, "m_max", 1), n)
  nb <- .neighbourhoods(g, itself = TRUE)
  ctrl <- .merge_control(control)

  vis <- integer(0)
  sets <- list()
  if (method == "greedy") {
    p <- .greedy_path(nb, n, m_max = m_max)
    vis <- p$visibility
    sets <- lapply(seq_along(vis), function(i) sort(p$set[seq_len(i)]))
  } else {
    prev <- integer(0)
    m <- 0L
    while (m < m_max && (length(vis) == 0L || vis[m] < n)) {
      m <- m + 1L
      if (method == "exact") {
        set <- .pvs_exact(nb, n, m)
      } else {
        seed <- logical(n)
        seed[.greedy_path(nb, n, m_max = m, start = prev)$set] <- TRUE
        if (sum(seed) < m) {
          seed[.sample_from(which(!seed), m - sum(seed))] <- TRUE
        }
        set <- .pvs_ga(nb, n, m, ctrl, extra_seeds = list(seed))
      }
      vis <- c(vis, .coverage(nb, set, n))
      sets[[m]] <- sort(set)
      prev <- set
      if (verbose) {
        message(sprintf("m = %d: visibility %d / %d", m, vis[m], n))
      }
    }
  }
  M <- length(vis)
  out <- data.frame(m = 0:M, mu = (0:M) / n, visibility = c(0L, vis),
                    nu = c(0L, vis) / n)
  attr(out, "type") <- g$type
  attr(out, "method") <- method
  attr(out, "n") <- n
  if (keep_sets) {
    attr(out, "sets") <- sets
  }
  class(out) <- c("pvcurve", "data.frame")
  out
}

#' Length of a partial visibility curve
#'
#' Euclidean length of the polygonal line through the points
#' \eqn{(\mu, \nu)} of a partial visibility curve,
#' \eqn{L = \sum_j \sqrt{\Delta\mu_j^2 + \Delta\nu_j^2}}.
#'
#' @param curve A `pvcurve` object or any data frame (or list) with
#'   numeric components `mu` and `nu` sorted by `mu`.
#' @return The length of the curve.
#' @examples
#' pvc_length(pvc_theoretical(3))
#' @export
pvc_length <- function(curve) {
  if (is.null(curve$mu) || is.null(curve$nu)) {
    stop("'curve' must have components 'mu' and 'nu'.", call. = FALSE)
  }
  sum(sqrt(diff(curve$mu)^2 + diff(curve$nu)^2))
}

#' Analytical partial visibility curves of the period-doubling cascades
#'
#' Vertices of the exact partial visibility curves (horizontal visibility)
#' of the periodic series of the logistic map obtained by Nuño and Muñoz
#' (2020).
#'
#' * `cascade = "feigenbaum"`, period \eqn{T = 2^k}, \eqn{k \ge 0}: the
#'   \eqn{k}-polygonal is \eqn{\nu_k(\mu) = (2k + 3)\mu} for
#'   \eqn{0 \le \mu \le 1/(3 \cdot 2^k)}, \eqn{\nu_k(\mu) = 2k\mu + 2^{-k}}
#'   for \eqn{1/(3 \cdot 2^k) \le \mu \le 2^{-(k+1)}} and
#'   \eqn{\nu_k(\mu) = 2j\mu + 2^{-j}} for
#'   \eqn{2^{-(j+2)} \le \mu \le 2^{-(j+1)}}, \eqn{j = k - 1, \dots, 1}.
#'   It reaches \eqn{\nu = 1} at the total visibility number
#'   \eqn{\mu = 1/4} (\eqn{1/3} for \eqn{k = 0}).
#' * `cascade = "period3"`, period \eqn{T = 3 \cdot 2^{k-1}}, \eqn{k \ge 1}:
#'   \eqn{\nu_k(\mu) = 2(k + 2)\mu} for
#'   \eqn{0 \le \mu \le 1/(9 \cdot 2^{k-1})} and then
#'   \eqn{\nu_k(\mu) = (2j + 1)\mu + 1/(3 \cdot 2^{j-1})} for
#'   \eqn{j = k, \dots, 0}, ending at \eqn{\mu = 1/3}, \eqn{\nu = 1}.
#'
#' @param k Order of the cascade (see Details).
#' @param cascade `"feigenbaum"` (default) or `"period3"`.
#' @return A data frame of class `pvcurve` with columns `mu` and `nu`
#'   (vertices of the polygonal).
#' @references
#' Nuño, J. C. and Muñoz, F. J. (2020). The partial visibility curve of the
#' Feigenbaum cascade to chaos. *Chaos, Solitons & Fractals*, **131**,
#' 109537. \doi{10.1016/j.chaos.2019.109537}
#' @examples
#' pvc_theoretical(1)
#' pvc_theoretical(2, cascade = "period3")
#' plot(pvc_theoretical(1), type = "l")
#' for (k in 2:6) lines(pvc_theoretical(k), col = k)
#' @export
pvc_theoretical <- function(k, cascade = c("feigenbaum", "period3")) {
  cascade <- match.arg(cascade)
  if (cascade == "feigenbaum") {
    k <- .check_count(k, "k", 0)
    if (k == 0L) {
      mu <- c(0, 1 / 3)
      nu <- c(0, 1)
    } else {
      mu1 <- 1 / (3 * 2^k)
      j <- k:1
      mu <- c(0, mu1, 1 / 2^(j + 1))
      nu <- c(0, (2 * k + 3) * mu1, 2 * j / 2^(j + 1) + 1 / 2^j)
    }
  } else {
    k <- .check_count(k, "k", 1)
    mu1 <- 1 / (9 * 2^(k - 1))
    j <- k:0
    mu <- c(0, mu1, 1 / (3 * 2^j))
    nu <- c(0, 2 * (k + 2) * mu1, (2 * j + 1) / (3 * 2^j) + 1 / (3 * 2^(j - 1)))
  }
  out <- data.frame(mu = mu, nu = nu)
  attr(out, "cascade") <- cascade
  attr(out, "k") <- k
  class(out) <- c("pvcurve", "data.frame")
  out
}

#' Length of the analytical partial visibility curves
#'
#' Length of the \eqn{k}-polygonals of [pvc_theoretical()]. With `k = Inf`
#' the limit at the accumulation point of the cascade is returned
#' (computed with \eqn{k = 60}, beyond which the value does not change in
#' double precision): \eqn{L_\infty \approx 1.0414387863956818} for the
#' Feigenbaum cascade and \eqn{L_\infty \approx 1.089156529597995} for the
#' period-3 cascade (Nuño and Muñoz, 2020).
#'
#' @inheritParams pvc_theoretical
#' @param k A vector of orders, possibly including `Inf`.
#' @return A numeric vector of lengths.
#' @examples
#' pvc_theoretical_length(0:6)
#' pvc_theoretical_length(Inf)
#' pvc_theoretical_length(Inf, cascade = "period3")
#' # the ratio (L_n - L_{n-1}) / (L_{n+1} - L_n) tends to 2
#' L <- pvc_theoretical_length(1:12)
#' head(diff(L)[-length(diff(L))] / diff(L)[-1])
#' @export
pvc_theoretical_length <- function(k, cascade = c("feigenbaum", "period3")) {
  cascade <- match.arg(cascade)
  vapply(k, function(kk) {
    if (is.infinite(kk)) {
      kk <- 60
    }
    pvc_length(pvc_theoretical(kk, cascade = cascade))
  }, numeric(1))
}
