test_that("fast algorithms agree with the definitions", {
  set.seed(123)
  for (it in 1:150) {
    n <- sample(1:25, 1)
    x <- if (it %% 2 == 0) sample(0:4, n, replace = TRUE) else runif(n)
    for (tp in c("horizontal", "natural")) {
      expect_identical(unname(visibility_edges(x, tp)), brute_edges(x, tp))
    }
  }
})

test_that("known small example", {
  x <- c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5)
  hvg <- rbind(c(1, 2), c(1, 3), c(2, 3), c(3, 4), c(3, 5), c(4, 5),
               c(5, 6), c(6, 7), c(6, 8), c(7, 8), c(8, 9), c(9, 10),
               c(9, 11), c(10, 11))
  nvg <- rbind(c(1, 2), c(1, 3), c(1, 6), c(2, 3), c(3, 4), c(3, 5),
               c(3, 6), c(4, 5), c(5, 6), c(6, 7), c(6, 8), c(6, 9),
               c(6, 11), c(7, 8), c(8, 9), c(8, 11), c(9, 10), c(9, 11),
               c(10, 11))
  storage.mode(hvg) <- "integer"
  storage.mode(nvg) <- "integer"
  expect_identical(unname(visibility_edges(x, "horizontal")), hvg)
  expect_identical(unname(visibility_edges(x, "natural")), nvg)
})

test_that("edge cases and input checks", {
  expect_equal(nrow(visibility_edges(5)), 0L)
  expect_equal(nrow(visibility_edges(c(1, 2))), 1L)
  expect_error(visibility_edges(c(1, NA, 3)))
  expect_error(visibility_edges("a"))
  expect_equal(vgraph(ts(c(1, 3, 2)))$n, 3L)
})

test_that("matrices, degrees and vgraph objects are consistent", {
  set.seed(1)
  x <- runif(30)
  g <- vgraph(x, "natural")
  M <- visibility_matrix(g)
  expect_true(isSymmetric(M))
  expect_equal(rowSums(M), g$degree)
  expect_equal(sum(visibility_matrix(g, directed = TRUE)), nrow(g$edges))
  expect_equal(diag(visibility_matrix(g, diag = TRUE)), rep(1L, 30))
  expect_equal(visibility_degree(g, mode = "in") +
                 visibility_degree(g, mode = "out"), g$degree)
  expect_output(print(g), "Natural visibility graph")
})

test_that("sparse matrix and igraph conversions", {
  x <- c(3, 1, 4, 1, 5, 9, 2, 6)
  skip_if_not_installed("Matrix")
  S <- visibility_matrix(x, sparse = TRUE)
  expect_equal(as.matrix(S), visibility_matrix(x) * 1)
  skip_if_not_installed("igraph")
  ig <- vgraph_to_igraph(x)
  expect_equal(igraph::ecount(ig), nrow(visibility_edges(x)))
  expect_equal(as.numeric(igraph::degree(ig)), visibility_degree(x))
})
