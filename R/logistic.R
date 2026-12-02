#' Time series of the logistic map
#'
#' Iterates \eqn{x_{t+1} = r x_t (1 - x_t)} after a transient of `transient`
#' steps and returns `n` consecutive values.
#'
#' Rounding (argument `digits`) is important when building horizontal
#' visibility graphs of periodic orbits: in exact arithmetic the values that
#' repeat along the orbit are equal and block the horizontal visibility, but
#' floating point iteration produces tiny differences that would create
#' spurious links.
#'
#' @param r Parameter of the map, \eqn{0 < r \le 4}.
#' @param n Length of the series.
#' @param x0 Initial condition in \eqn{(0, 1)}. By default a uniform random
#'   number (use [set.seed()] for reproducibility).
#' @param transient Number of initial iterations discarded.
#' @param digits Number of decimal digits kept (`NULL` for no rounding).
#'
#' @return A numeric vector of length `n`.
#' @seealso [logistic_superstable()], [feigenbaum_constants()].
#' @examples
#' logistic_series(r = 3.2, n = 10, x0 = 0.1)
#' x <- logistic_series(r = 4, n = 500, x0 = 0.2)
#' plot(x, type = "l")
#' @export
logistic_series <- function(r, n, x0 = NULL, transient = 1e5, digits = 8) {
  if (!is.numeric(r) || length(r) != 1L || r <= 0 || r > 4) {
    stop("'r' must be a single number in (0, 4].", call. = FALSE)
  }
  n <- .check_count(n, "n", 1)
  transient <- .check_count(transient, "transient", 0)
  if (is.null(x0)) {
    x0 <- runif(1)
  }
  if (!is.numeric(x0) || length(x0) != 1L || x0 <= 0 || x0 >= 1) {
    stop("'x0' must be a single number in (0, 1).", call. = FALSE)
  }
  y <- x0
  for (i in seq_len(transient)) {
    y <- r * y * (1 - y)
  }
  s <- numeric(n)
  s[1L] <- y
  if (n > 1L) {
    for (i in 2:n) {
      s[i] <- r * s[i - 1L] * (1 - s[i - 1L])
    }
  }
  if (!is.null(digits)) {
    s <- round(s, digits = digits)
  }
  s
}

#' Superstable parameters of the logistic map
#'
#' Values of \eqn{r} at which the critical point \eqn{x = 1/2} belongs to the
#' periodic orbit (superstable orbits). They converge very fast to the orbit
#' and are convenient to generate the periodic series of the cascades.
#'
#' * `cascade = "feigenbaum"`: period \eqn{2^k}, \eqn{k = 0, \dots, 11}.
#' * `cascade = "period3"`: period \eqn{3 \cdot 2^{k-1}}, \eqn{k = 1, 2, 3}.
#'
#' The values were computed by bisection on
#' \eqn{f_r^{(T)}(1/2) = 1/2}.
#'
#' @param k Order (see Details); vectorised.
#' @param cascade `"feigenbaum"` (default) or `"period3"`.
#' @return A numeric vector of parameters.
#' @examples
#' logistic_superstable(0:5)
#' x <- logistic_series(logistic_superstable(3), 32, x0 = 0.3)
#' length(unique(x))  # period 8
#' @export
logistic_superstable <- function(k, cascade = c("feigenbaum", "period3")) {
  cascade <- match.arg(cascade)
  tab <- switch(cascade,
    feigenbaum = c(2.0, 3.23606797749979, 3.498561699327702,
                   3.5546408627688253, 3.566667379856268,
                   3.5692435316371096, 3.569795293749946,
                   3.5699134654223466, 3.5699387742333073,
                   3.5699441946080572, 3.569945355486471,
                   3.5699456041110773),
    period3 = c(3.8318740552833157, 3.8445687921944334, 3.848344656891846))
  first <- if (cascade == "feigenbaum") 0L else 1L
  idx <- k - first + 1L
  if (any(is.na(idx)) || any(idx < 1L) || any(idx > length(tab)) ||
      any(idx != round(idx))) {
    stop(sprintf("'k' must be an integer between %d and %d.", first,
                 first + length(tab) - 1L), call. = FALSE)
  }
  tab[idx]
}

#' Constants of the Feigenbaum scenario of the logistic map
#'
#' @return A named list: `r_inf` (accumulation point of the period-doubling
#'   cascade), `delta` and `alpha` (Feigenbaum constants), `r3` (onset of the
#'   period-3 window, \eqn{1 + \sqrt{8}}), `r3_inf` (accumulation point of
#'   the period-3 cascade, approximate) and `r_c` (crossing point where the
#'   total visibility number changes from 1/4 to 1/3, approximate; Nuño and
#'   Muñoz, 2020).
#' @references
#' Nuño, J. C. and Muñoz, F. J. (2020). The partial visibility curve of the
#' Feigenbaum cascade to chaos. *Chaos, Solitons & Fractals*, **131**,
#' 109537. \doi{10.1016/j.chaos.2019.109537}
#' @examples
#' feigenbaum_constants()$r_inf
#' @export
feigenbaum_constants <- function() {
  list(r_inf = 3.5699456718709449,
       delta = 4.6692016091029907,
       alpha = 2.5029078750958928,
       r3 = 1 + sqrt(8),
       r3_inf = 3.8495,
       r_c = 3.679)
}
