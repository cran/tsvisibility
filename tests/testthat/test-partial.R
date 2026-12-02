x2 <- logistic_series(logistic_superstable(1), 48, x0 = 0.3)

test_that("basins of visibility", {
  x <- c(5, 3, 6, 7, 2, 1, 6, 7)
  expect_equal(which(basin_point(x, 2)), 1:3)
  expect_equal(which(basin_point(x, 2, itself = FALSE)), c(1L, 3L))
  expect_equal(visibility_point(x, 4), sum(basin_point(x, 4)))
  b <- basin_set(x, c(2, 4))
  expect_equal(b, basin_point(x, 2) | basin_point(x, 4))
  expect_equal(visibility_set(x, c(0, 1, 0, 1, 0, 0, 0, 0)), sum(b))
  expect_equal(visibility_set(x, integer(0)), 0)
  expect_equal(max_visibility_point(x), max(visibility_degree(x)) + 1)
})

test_that("visibility distribution of period 2 (half 3, half 5)", {
  d <- visibility_distribution(logistic_series(logistic_superstable(1), 400,
                                               x0 = 0.3))
  expect_equal(d$visibility[which.max(d$count)] %in% c(3, 5), TRUE)
  expect_lt(abs(d$fraction[d$visibility == 3] - 0.5), 0.01)
  expect_lt(abs(d$fraction[d$visibility == 5] - 0.5), 0.01)
})

test_that("analytical curves reproduce the published lengths", {
  expect_equal(pvc_theoretical_length(Inf), 1.0414387863956818,
               tolerance = 1e-12)
  expect_equal(pvc_theoretical_length(Inf, "period3"), 1.089156529597995,
               tolerance = 1e-12)
  expect_equal(pvc_theoretical(1)$nu, c(0, 5 / 6, 1))
  expect_equal(pvc_theoretical(1, "period3")$mu, c(0, 1 / 9, 1 / 6, 1 / 3))
  expect_equal(tail(pvc_theoretical(7)$mu, 1), 1 / 4)
})

test_that("greedy and GA give valid sets", {
  set.seed(10)
  pg <- partial_visibility_set(x2, 4, method = "greedy")
  pa <- partial_visibility_set(x2, 4, method = "ga",
                               control = list(num_iter = 200))
  expect_length(pg$set, 4)
  expect_length(pa$set, 4)
  expect_gte(pa$visibility, pg$visibility)
  expect_equal(pa$visibility, visibility_set(x2, pa$set))
  tv <- total_visibility(x2, method = "greedy")
  expect_true(all(basin_set(x2, tv$set)))
  expect_error(partial_visibility_set(x2, 0))
  expect_error(partial_visibility_set(x2, 2, control = list(foo = 1)))
})

test_that("exact solutions match the analytical curve", {
  skip_if_not_installed("lpSolve")
  cv <- partial_visibility_curve(x2, method = "exact")
  expect_equal(cv$visibility[-1],
               c(5, 10, 15, 20, 25, 30, 35, 40, 42, 44, 46, 48))
  expect_equal(total_visibility(x2, method = "exact")$fraction, 1 / 4)
  x8 <- logistic_series(logistic_superstable(3), 48, x0 = 0.3)
  expect_equal(partial_visibility_set(x8, 3, method = "exact")$visibility, 24)
})

test_that("GA curve is non-decreasing and ends at nu = 1", {
  skip_on_cran()
  set.seed(3)
  cv <- partial_visibility_curve(x2, method = "ga",
                                 control = list(num_iter = 300))
  expect_true(all(diff(cv$visibility) >= 0))
  expect_equal(tail(cv$nu, 1), 1)
  expect_s3_class(cv, "pvcurve")
  expect_gt(pvc_length(cv), 1)
})

test_that("patterns", {
  p <- pattern_frequency(c(1, 2, 3, 1, 2, 3), max_size = 3)
  expect_equal(p$freq[p$pattern == "1_2_3"], 2L)
  expect_equal(sum(p$freq[p$length == 1]), 6L)
})

test_that("logistic helpers", {
  expect_length(unique(logistic_series(logistic_superstable(3), 64,
                                       x0 = 0.3)), 8)
  expect_error(logistic_series(5, 10))
  expect_error(logistic_superstable(20))
  expect_equal(feigenbaum_constants()$r3, 1 + sqrt(8))
})
