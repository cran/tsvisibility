# Direct O(n^3) implementation of the definitions, used as reference.
brute_edges <- function(x, type) {
  n <- length(x)
  from <- integer(0)
  to <- integer(0)
  if (n >= 2) {
    for (i in 1:(n - 1)) {
      for (j in (i + 1):n) {
        if (j == i + 1) {
          ok <- TRUE
        } else {
          k <- (i + 1):(j - 1)
          if (type == "horizontal") {
            ok <- max(x[k]) < min(x[i], x[j])
          } else {
            ok <- all(x[k] < x[i] + (x[j] - x[i]) * (k - i) / (j - i))
          }
        }
        if (ok) {
          from <- c(from, i)
          to <- c(to, j)
        }
      }
    }
  }
  unname(cbind(as.integer(from), as.integer(to)))
}
