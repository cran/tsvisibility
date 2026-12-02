#' Plot a time series and its visibility links
#'
#' Draws the series as vertical bars and the visibility links between its
#' points: straight segments for natural visibility and horizontal segments
#' (at the height of the lower point) for horizontal visibility. If `select`
#' is given, the selected points are highlighted and only their links are
#' drawn, which shows their basin of visibility (for instance, a partial or
#' total visibility set).
#'
#' @inheritParams basin_point
#' @param select Optional selection of points (logical mask, 0/1 vector or
#'   indices).
#' @param bars If `TRUE`, vertical bars from 0 to each value are drawn.
#' @param col_links Colour of the visibility links.
#' @param col_select Colour of the selected points.
#' @param xlab,ylab,main Axis labels and title.
#' @param ... Further graphical parameters passed to [plot()].
#'
#' @return The `vgraph` object, invisibly.
#' @examples
#' x <- c(1, 1, 2, 3, 4, 3, 2, 3, 1)
#' plot_visibility(x, type = "natural")
#' plot_visibility(x, type = "horizontal")
#' plot_visibility(x, type = "horizontal", select = c(5, 8))
#'
#' y <- logistic_series(logistic_superstable(2), 24, x0 = 0.3)
#' tv <- total_visibility(y, method = "greedy")
#' plot_visibility(y, select = tv$set)
#' @export
plot_visibility <- function(x, type = c("horizontal", "natural"),
                            select = NULL, bars = TRUE,
                            col_links = "grey40", col_select = "red",
                            xlab = "t", ylab = "x", main = NULL, ...) {
  g <- .as_vgraph(x, type)
  s <- g$x
  n <- g$n
  e <- g$edges
  tt <- seq_len(n)
  sel <- NULL
  if (!is.null(select)) {
    sel <- .as_index(select, n)
    e <- e[e[, 1L] %in% sel | e[, 2L] %in% sel, , drop = FALSE]
  }
  if (is.null(main)) {
    main <- if (g$type == "natural") "Natural visibility" else
      "Horizontal visibility"
  }
  plot(tt, s, type = "n", ylim = range(c(0, s)), xlab = xlab, ylab = ylab,
       main = main, ...)
  if (bars) {
    segments(tt, 0, tt, s, col = "grey75")
  }
  if (nrow(e) > 0L) {
    if (g$type == "natural") {
      segments(e[, 1L], s[e[, 1L]], e[, 2L], s[e[, 2L]], col = col_links)
    } else {
      h <- pmin(s[e[, 1L]], s[e[, 2L]])
      segments(e[, 1L], h, e[, 2L], h, col = col_links)
    }
  }
  points(tt, s, pch = 19, cex = 0.8)
  if (length(sel) > 0L) {
    points(tt[sel], s[sel], pch = 15, cex = 1.4, col = col_select)
  }
  invisible(g)
}

#' @rdname plot_visibility
#' @export
plot.vgraph <- function(x, ...) {
  plot_visibility(x, ...)
}

#' Plot a partial visibility curve
#'
#' @param x A `pvcurve` object, from [partial_visibility_curve()] or
#'   [pvc_theoretical()].
#' @param type,xlab,ylab,xlim,ylim Graphical parameters.
#' @param ... Further graphical parameters passed to [plot()] or [lines()].
#' @return `NULL`, invisibly.
#' @examples
#' plot(pvc_theoretical(1), type = "l")
#' lines(pvc_theoretical(4), col = "red")
#' @export
plot.pvcurve <- function(x, type = "b", xlab = expression(mu),
                         ylab = expression(nu), xlim = NULL,
                         ylim = c(0, 1), ...) {
  if (is.null(xlim)) {
    xlim <- c(0, max(x$mu))
  }
  plot(x$mu, x$nu, type = type, xlab = xlab, ylab = ylab, xlim = xlim,
       ylim = ylim, ...)
  invisible(NULL)
}

#' @rdname plot.pvcurve
#' @export
lines.pvcurve <- function(x, ...) {
  lines(x$mu, x$nu, ...)
  invisible(NULL)
}
