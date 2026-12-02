#' Frequency of the patterns (contiguous blocks) of a sequence
#'
#' Counts every contiguous block of length 1 to `max_size` of a sequence.
#' Applied to the sequence of degrees or visibilities of a time series it
#' reveals its visibility patterns (Muñoz and Nuño, 2020).
#'
#' @param v A vector (numeric, integer or character).
#' @param max_size Largest length of the patterns (default: `length(v)`).
#' @param sep Separator used to paste the elements of a pattern.
#'
#' @return A data frame with columns `pattern`, `freq` and `length`, sorted
#'   by length and decreasing frequency.
#' @references
#' Muñoz, F. J. and Nuño, J. C. (2020). Universal visibility patterns of
#' unimodal maps. *Chaos*, **30**. \doi{10.1063/5.0006652}
#' @examples
#' pattern_frequency(c(1, 2, 3, 1, 2, 3), max_size = 3)
#' x <- logistic_series(logistic_superstable(2), 40, x0 = 0.3)
#' pattern_frequency(visibility_degree(x), max_size = 4)
#' @export
pattern_frequency <- function(v, max_size = NULL, sep = "_") {
  n <- length(v)
  if (n == 0L) {
    stop("'v' must not be empty.", call. = FALSE)
  }
  if (is.null(max_size)) {
    max_size <- n
  }
  max_size <- min(.check_count(max_size, "max_size", 1), n)
  v <- as.character(v)
  pats <- unlist(lapply(seq_len(max_size), function(L) {
    vapply(seq_len(n - L + 1L), function(i) {
      paste(v[i:(i + L - 1L)], collapse = sep)
    }, character(1))
  }), use.names = FALSE)
  lens <- unlist(lapply(seq_len(max_size), function(L) {
    rep.int(L, n - L + 1L)
  }), use.names = FALSE)
  key <- paste(lens, pats, sep = "\r")
  tab <- table(key)
  first <- match(names(tab), key)
  out <- data.frame(pattern = pats[first], freq = as.integer(tab),
                    length = lens[first], stringsAsFactors = FALSE)
  out <- out[order(out$length, -out$freq, out$pattern), , drop = FALSE]
  rownames(out) <- NULL
  out
}
