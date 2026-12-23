test_that("support inference uses quantile endpoints and validates bounds", {
  U <- suppressMessages(ss_dist("unif", par = c(min = 5, max = 6),
                                constraints = list(min = "real", max = "real")))
  expect_equal(c(U$lower, U$upper), c(5, 6))
  expect_equal(ss_R(U, U, method = "density"), 0.5, tolerance = 1e-6)
  expect_error(ss_dist("exp", lower = 2, upper = 1), "support bounds")
  E <- ss_dist("exp", lower = 0, upper = Inf)
  expect_error(ss_R(E, E, c(rate = -1), c(rate = 1)), "outside")
})

test_that("simulation validates inputs and counts failed draws", {
  E <- ss_dist("exp", par = c(rate = 1), lower = 0, upper = Inf)
  expect_error(ss_simulate(E, E, c(rate = 1), c(rate = 1), n = 5, MC = 0), "MC")
  expect_error(ss_simulate(E, E, c(rate = 1), c(rate = 1), n = 1), "sample sizes")
  expect_error(ss_simulate(E, E, c(rate = 1), c(rate = 1), n = 5, cores = 0), "cores")
  bad <- ss_dist(d = dexp, p = pexp, q = qexp,
                 r = function(n, rate) stop("simulated failure"),
                 lower = 0, upper = Inf)
  out <- ss_simulate(bad, E, c(rate = 1), c(rate = 1), n = 5, MC = 3,
                     methods = "mle", seed = 1)
  expect_equal(nrow(out$raw), 3L)
  expect_equal(out$summary$failed, 3L)
  expect_true(is.na(out$summary$mean))
})

test_that("explicit seeds give repeatable simulations", {
  E <- ss_dist("exp", par = c(rate = 1), lower = 0, upper = Inf)
  go <- function(cores) ss_simulate(E, E, c(rate = 1), c(rate = 2),
    n = 8, MC = 2, methods = "mle", ci = "auto", seed = 12, cores = cores)
  expect_equal(go(1)$raw, go(1)$raw)
  if (.Platform$OS.type == "unix") expect_equal(go(1)$raw, go(2)$raw)
})
