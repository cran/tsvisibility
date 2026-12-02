test_that("HVG of uncorrelated series follows the exact results", {
  set.seed(42)
  x <- runif(20000)
  k <- visibility_degree(x)
  expect_lt(abs(mean(k) - 4), 0.01)
  d <- degree_distribution(x)
  expect_lt(abs(d$p[d$k == 2] - 1 / 3), 0.015)
  expect_lt(abs(d$p[d$k == 3] - 2 / 9), 0.015)
  expect_lt(abs(hvg_lambda(x, kmax = 10)$lambda - log(1.5)), 0.05)
  expect_lt(visibility_irreversibility(x), 0.01)
})

test_that("closed forms", {
  expect_equal(sum(hvg_degree_iid(2:300)), 1)
  expect_equal(sum(hvg_degree_iid(1:300, mode = "out")), 1)
  expect_equal(hvg_mean_degree_periodic(1), 2)
  for (n in 0:8) {
    f <- feigenbaum_degree_distribution(n)
    expect_equal(sum(f$p), 1)
    expect_equal(sum(f$k * f$p), hvg_mean_degree_periodic(2^n))
  }
  expect_equal(degree_entropy(data.frame(p = c(0.5, 0.5)), base = 2), 1)
})

test_that("Feigenbaum graphs of periodic logistic series", {
  for (k in 1:3) {
    x <- logistic_series(logistic_superstable(k), 2^k * 60, x0 = 0.3)
    d <- degree_distribution(x)
    th <- feigenbaum_degree_distribution(k)
    # boundary nodes aside, the empirical distribution is the exact one
    expect_true(all(abs(th$p - d$p[match(th$k, d$k)]) < 0.03))
  }
})

test_that("motifs", {
  set.seed(7)
  m <- visibility_motifs(runif(500), size = 4)
  expect_equal(sum(m$p), 1)
  expect_true("none" %in% m$motif || nrow(m) > 0)
})
