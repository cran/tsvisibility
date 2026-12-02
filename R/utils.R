# Internal helpers -------------------------------------------------------

.check_series <- function(x) {
  if (inherits(x, "ts")) {
    x <- as.numeric(x)
  }
  if (!is.numeric(x) || !is.null(dim(x))) {
    stop("'x' must be a numeric vector.", call. = FALSE)
  }
  if (length(x) == 0L) {
    stop("'x' must have at least one observation.", call. = FALSE)
  }
  if (any(!is.finite(x))) {
    stop("'x' must not contain NA, NaN or infinite values.", call. = FALSE)
  }
  as.numeric(x)
}

.check_count <- function(m, name, min = 0) {
  if (!is.numeric(m) || length(m) != 1L || is.na(m) || m < min ||
      m != round(m)) {
    stop(sprintf("'%s' must be a single integer >= %s.", name, min),
         call. = FALSE)
  }
  as.integer(m)
}

# Convert a selection (logical mask, 0/1 vector or vector of indices) into a
# sorted vector of unique indices in 1..n.
.as_index <- function(v, n) {
  if (is.logical(v)) {
    if (length(v) != n) {
      stop("A logical selection must have the same length as the series.",
           call. = FALSE)
    }
    return(which(v))
  }
  if (!is.numeric(v)) {
    stop("The selection must be logical or numeric.", call. = FALSE)
  }
  if (length(v) == 0L) {
    return(integer(0))
  }
  if (any(v == 0)) {
    # 0/1 mask, as in the original scripts
    if (length(v) != n || !all(v %in% c(0, 1))) {
      stop("A 0/1 selection must have the same length as the series.",
           call. = FALSE)
    }
    return(which(v == 1))
  }
  if (any(v != round(v)) || any(v < 1) || any(v > n)) {
    stop("Indices must be integers between 1 and length(x).", call. = FALSE)
  }
  sort(unique(as.integer(v)))
}

# Safe sampling of 'size' elements of a vector (avoids the sample(5) gotcha).
.sample_from <- function(x, size) {
  x[sample.int(length(x), size)]
}

# Closed (itself = TRUE) or open neighbourhoods of every node.
.neighbourhoods <- function(g, itself = TRUE) {
  n <- g$n
  e <- g$edges
  from <- c(e[, 1L], e[, 2L])
  to <- c(e[, 2L], e[, 1L])
  if (isTRUE(itself)) {
    from <- c(from, seq_len(n))
    to <- c(to, seq_len(n))
  }
  unname(split(to, factor(from, levels = seq_len(n))))
}

# Number of nodes covered by the basins of the nodes in 'idx'.
.coverage <- function(nb, idx, n) {
  if (length(idx) == 0L) {
    return(0L)
  }
  sum(tabulate(unlist(nb[idx], use.names = FALSE), nbins = n) > 0L)
}
