test_that("normal raw moments agree with quadrature across integration limits", {
  cases <- list(
    list(mu = 0, sigma = 1, trunc = c(-Inf, Inf), a = 0.5, b = 2),
    list(mu = 0, sigma = 1, trunc = c(-Inf, Inf), a = -2, b = -0.5),
    list(mu = 0.5, sigma = 0.5, trunc = c(0, 1), a = 0, b = 1),
    list(mu = 0.5, sigma = 0.2, trunc = c(-Inf, Inf), a = 0.75, b = Inf),
    list(mu = 0.5, sigma = 0.2, trunc = c(-Inf, Inf), a = -Inf, b = 0.25),
    list(mu = 0, sigma = 1, trunc = c(-Inf, Inf), a = -Inf, b = Inf)
  )

  for (i in seq_along(cases)) {
    case <- cases[[i]]
    prior <- list(mean = case$mu, sd = case$sigma, trunc = case$trunc)
    mass <- diff(pnorm(case$trunc, mean = case$mu, sd = case$sigma))

    for (pow in 0:2) {
      expected <- integrate(
        function(x) x^pow * dnorm(x, mean = case$mu, sd = case$sigma) / mass,
        lower = case$a, upper = case$b, rel.tol = 1e-12
      )$value
      actual <- XI_FUNC_TNORM_SVW(pow, case$a, case$b, prior, ell = 1)
      expect_equal(actual, expected, tolerance = 1e-10,
                   info = paste("case", i, "moment order", pow))
    }
  }
})

test_that("Gaussian hinge interactions produce the expected positive semidefinite C", {
  # Exact normalized BASS basis: f(x) = prod((x_j - knot)_+ / (1 - knot)).
  # No emulator fitting or Monte Carlo uncertainty enters this regression test.
  knot <- 0.75
  mod <- structure(list(
    func = FALSE, pfunc = 0, pdes = 2,
    nbasis = 1, model.lookup = 1, beta = matrix(c(0, 1), nrow = 1),
    signs.des = array(c(1, 1), dim = c(1, 1, 2)),
    vars.des = array(c(1, 2), dim = c(1, 1, 2)),
    knotInd.des = array(c(2, 2), dim = c(1, 1, 2)),
    xx.des = cbind(c(0, knot, 1), c(0, knot, 1)),
    range.des = cbind(c(0, 1), c(0, 1))
  ), class = "bass")
  prior <- list(dist = "normal", mean = 0.5, sd = 0.2,
                trunc = c(-Inf, Inf), weights = 1)

  # This exact hinge expansion is defined outside the training range as well.
  actual <- suppressWarnings(C_bass(mod, prior = list(prior, prior)))
  density <- function(x) dnorm(x, mean = prior$mean, sd = prior$sd)
  m0 <- pnorm(knot, mean = prior$mean, sd = prior$sd, lower.tail = FALSE)
  m1 <- integrate(function(x) (x - knot) * density(x), knot, Inf,
                  rel.tol = 1e-12)$value
  m2 <- integrate(function(x) (x - knot)^2 * density(x), knot, Inf,
                  rel.tol = 1e-12)$value
  expected <- matrix(c(m0 * m2, m1^2, m1^2, m0 * m2), nrow = 2) / (1 - knot)^4

  expect_equal(actual, expected, tolerance = 1e-10)
  expect_equal(actual, t(actual), tolerance = 1e-12)
  expect_true(min(eigen(actual, symmetric = TRUE)$values) >= -1e-12)
})
