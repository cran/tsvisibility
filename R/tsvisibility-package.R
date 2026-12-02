#' tsvisibility: Visibility Graphs and Partial Visibility Curves of Time
#' Series
#'
#' @description
#' The visibility algorithm maps a time series \eqn{x_1, \dots, x_n} into a
#' graph with one node per observation.
#'
#' * **Natural visibility** (Lacasa et al., 2008): nodes \eqn{i < j} are
#'   linked when every intermediate observation lies strictly below the
#'   straight line joining \eqn{(i, x_i)} and \eqn{(j, x_j)}:
#'   \deqn{x_k < x_i + (x_j - x_i)\frac{k - i}{j - i}, \quad i < k < j.}
#' * **Horizontal visibility** (Luque et al., 2009): nodes \eqn{i < j} are
#'   linked when \eqn{x_k < \min(x_i, x_j)} for every \eqn{i < k < j}.
#'
#' Consecutive observations are always linked.
#'
#' The package is organised in five groups of functions:
#'
#' * Graph construction: [vgraph()], [visibility_edges()],
#'   [visibility_matrix()], [vgraph_to_igraph()].
#' * Degree statistics and classical exact results: [visibility_degree()],
#'   [degree_distribution()], [degree_entropy()], [hvg_lambda()],
#'   [hvg_degree_iid()], [hvg_mean_degree_periodic()],
#'   [feigenbaum_degree_distribution()], [visibility_irreversibility()],
#'   [visibility_motifs()].
#' * Basins of visibility (Nuño and Muñoz, 2020): [basin_point()],
#'   [basin_set()], [visibility_point()], [visibility_set()],
#'   [visibility_distribution()], [max_visibility_point()],
#'   [greatest_basin_point()].
#' * Total and partial visibility: [total_visibility()],
#'   [partial_visibility_set()], [partial_visibility_curve()], [pvc_length()],
#'   [pvc_theoretical()], [pvc_theoretical_length()].
#' * Logistic map and utilities: [logistic_series()],
#'   [logistic_superstable()], [feigenbaum_constants()], [plot_visibility()],
#'   [pattern_frequency()].
#'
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
#' Nuño, J. C. and Muñoz, F. J. (2020). The partial visibility curve of the
#' Feigenbaum cascade to chaos. *Chaos, Solitons & Fractals*, **131**,
#' 109537. \doi{10.1016/j.chaos.2019.109537}
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom graphics plot points segments lines
#' @importFrom stats lm coef runif
NULL
