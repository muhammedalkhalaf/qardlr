test_that("qardl_rolling stops on missing values", {
  data(qardl_sim, package = "qardlr")
  d <- qardl_sim
  d$x1[70] <- NA
  expect_error(suppressMessages(qardl_rolling(y ~ x1, d, tau = 0.5, window = 60)), "row 70")
})

test_that("parallel and ncores give a warning", {
  f <- function(...) suppressMessages(qardl_simulate(60, 3, tau = 0.5, seed = 1, ...))
  expect_warning(a <- f(parallel = TRUE), "no effect")
  expect_warning(f(ncores = 2), "no effect")
  b <- f()
  a$call <- b$call <- NULL
  expect_equal(a, b)
})

test_that("the seed does not change the generator of the session", {
  f <- function(s) suppressMessages(qardl_simulate(60, 3, tau = 0.5, seed = s))
  set.seed(99)
  u <- runif(1)
  set.seed(99)
  a <- f(1)
  expect_identical(runif(1), u)
  expect_equal(a, f(1))
})
