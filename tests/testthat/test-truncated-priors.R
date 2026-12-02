truncation_cases <- function() {
  list(
    normal = build_prior("normal", 0, 1, mu = 0.5, sigma = 0.5)[[1]],
    beta = build_prior("beta", 0.25, 0.75, shape1 = 2, shape2 = 2)[[1]],
    gamma = build_prior("gamma", 0.1, 0.7, shape = 2, scale = 0.5)[[1]],
    normal_mixture = build_prior(matrix("normal", 1, 2), 0.1, 0.6,
                                mu = c(0.2, 0.8), sigma = c(0.2, 0.3), weights = c(1, 3))[[1]],
    beta_mixture = build_prior(matrix("beta", 1, 2), 0.1, 0.6,
                              shape1 = c(2, 6), shape2 = c(6, 2), weights = c(1, 3))[[1]],
    gamma_mixture = build_prior(matrix("gamma", 1, 2), 0.1, 0.8,
                               shape = c(2, 5), scale = c(0.2, 0.3), weights = c(1, 3))[[1]]
  )
}

# Independent oracle: integrate the original mixture density, then condition it.
truncation_density <- function(pr) {
  function(x) {
    components <- vapply(seq_along(pr$weights), function(k) {
      switch(pr$dist,
             normal = dnorm(x, pr$mean[k], pr$sd[k]),
             beta = dbeta(x, pr$shape1[k], pr$shape2[k]),
             gamma = dgamma(x, shape = pr$shape[k], rate = pr$rate[k]))
    }, numeric(length(x)))
    as.vector(components %*% as.vector(pr$weights)) / sum(pr$weights)
  }
}

truncation_quadrature <- function(pr, pow = 0, a = pr$trunc[1], b = pr$trunc[2]) {
  density <- truncation_density(pr)
  support <- switch(pr$dist, normal = c(-Inf, Inf), beta = c(0, 1), gamma = c(0, Inf))
  lower <- max(pr$trunc[1], support[1])
  upper <- min(pr$trunc[2], support[2])
  mass <- integrate(density, lower, upper, rel.tol = 1e-11)$value
  a <- max(a, lower)
  b <- min(b, upper)
  if (b <= a) return(0)
  integrate(function(x) x^pow * density(x) / mass, a, b, rel.tol = 1e-10)$value
}

# Exact degree-one BASS model f(x) = x1 + 2*x2 on [0,1]^2.
truncation_linear_model <- function() {
  vars <- signs <- knots <- array(NA_real_, c(1, 2, 2))
  vars[1, , 1] <- c(1, 2)
  signs[1, , 1] <- knots[1, , 1] <- 1
  structure(list(
    beta = matrix(c(0, 1, 2), 1), nbasis = 2, model.lookup = 1, s2 = 1,
    knotInd.des = knots, signs.des = signs, vars.des = vars,
    n.int.des = matrix(c(1, 1), 1),
    xx.des = rbind(c(0, 0), c(1, 1)), range.des = rbind(c(0, 0), c(1, 1)),
    pdes = 2, pfunc = 0, func = FALSE
  ), class = "bass")
}

test_that("truncated single priors and whole mixtures have correct mass and moments", {
  cases <- truncation_cases()
  cases$normal_left <- build_prior("normal", -Inf, 0.8, mu = 0.2, sigma = 0.5)[[1]]
  cases$gamma_right <- build_prior("gamma", 0.5, Inf, shape = 3, scale = 0.2)[[1]]
  cases$beta_full <- build_prior("beta", -Inf, Inf, shape1 = 2, shape2 = 3)[[1]]
  cases$gamma_full <- build_prior("gamma", -Inf, Inf, shape = 3, scale = 0.2)[[1]]
  for (name in names(cases)) {
    pr <- cases[[name]]
    expect_equal(XI_FUNC(0, -Inf, Inf, pr), 1, tolerance = 1e-12, info = name)
    for (pow in 0:2) {
      for (interval in list(c(-Inf, Inf), c(0.2, 0.5))) {
        expected <- truncation_quadrature(pr, pow, interval[1], interval[2])
        expect_equal(XI_FUNC(pow, interval[1], interval[2], pr), expected,
                     tolerance = 1e-9, info = paste(name, pow, paste(interval, collapse = ":")))
      }
    }
    expect_equal(XI_FUNC(1, pr$trunc[2], Inf, pr), 0, info = name)
  }
})

test_that("component helpers also return normalized truncated moments", {
  cases <- truncation_cases()[1:3]
  helpers <- list(normal = XI_FUNC_TNORM_SVW, beta = XI_FUNC_BETA, gamma = XI_FUNC_GAMMA)
  for (name in names(cases)) {
    pr <- cases[[name]]
    for (pow in 0:2) {
      expect_equal(helpers[[name]](pow, pr$trunc[1], pr$trunc[2], pr, 1),
                   truncation_quadrature(pr, pow), tolerance = 1e-10, info = paste(name, pow))
    }
  }
})

test_that("normalization preserves constant gradients in every analytic consumer", {
  mod <- truncation_linear_model()
  expected_C <- tcrossprod(c(1, 2))
  for (name in names(truncation_cases())) {
    pr <- truncation_cases()[[name]]
    priors <- list(pr, pr)
    m1 <- truncation_quadrature(pr, 1)
    m2 <- truncation_quadrature(pr, 2)
    expect_equal(suppressWarnings(C_bass(mod, priors)), expected_C, tolerance = 1e-10, info = name)
    expect_equal(suppressWarnings(Cfg_bass(mod, mod, priors, mcmc.use = 1)),
                 expected_C, tolerance = 1e-10, info = name)
    expect_equal(as.numeric(suppressWarnings(Z_bass(mod, priors))), c(1, 2),
                 tolerance = 1e-10, info = name)
    expect_equal(as.numeric(suppressWarnings(E_bass(mod, priors))), 3 * m1,
                 tolerance = 1e-10, info = name)
    aug <- suppressWarnings(Cfg_aug_bass_univariate(mod, mod, priors, mcmc.use = 1))
    expect_equal(aug$Cfg, expected_C, tolerance = 1e-10, info = name)
    expect_equal(as.numeric(aug$Lfg), c(3, 6) * m1, tolerance = 1e-10, info = name)
    expect_equal(as.numeric(aug$Lgf), c(3, 6) * m1, tolerance = 1e-10, info = name)
    expect_equal(as.numeric(aug$lfg), 5 * m2 + 4 * m1^2, tolerance = 1e-10, info = name)
  }
})

test_that("sampling conditions the whole mixture on the bounds", {
  cases <- truncation_cases()[4:6]
  for (name in names(cases)) {
    pr <- cases[[name]]
    sampler <- get_prior_generator(list(pr))
    set.seed(20261202)
    draws <- replicate(3000, sampler())
    mean_expected <- truncation_quadrature(pr, 1)
    variance <- truncation_quadrature(pr, 2) - mean_expected^2
    cutoff <- mean(pr$trunc)
    prob <- truncation_quadrature(pr, 0, -Inf, cutoff)
    expect_true(all(draws >= pr$trunc[1] & draws <= pr$trunc[2]), info = name)
    expect_true(abs(mean(draws) - mean_expected) < 6 * sqrt(variance / length(draws)), info = name)
    expect_true(abs(mean(draws <= cutoff) - prob) < 6 * sqrt(prob * (1 - prob) / length(draws)), info = name)
  }
})


test_that("tail intervals and tiny normal scales retain resolvable mass", {
  cases <- list(
    build_prior("normal", 8, 9, mu = 0, sigma = 1)[[1]],
    build_prior("normal", -9, -8, mu = 0, sigma = 1)[[1]],
    build_prior("beta", 0.99, 0.999, shape1 = 2, shape2 = 8)[[1]],
    build_prior("gamma", 50, 55, shape = 2, scale = 1)[[1]]
  )
  for (pr in cases) {
    for (pow in 0:2) {
      expect_equal(XI_FUNC(pow, -Inf, Inf, pr), truncation_quadrature(pr, pow), tolerance = 1e-8)
    }
    set.seed(51)
    draws <- replicate(100, get_prior_generator(list(pr))())
    expect_true(all(is.finite(draws) & draws >= pr$trunc[1] & draws <= pr$trunc[2]))
  }
  tiny <- build_prior("normal", mu = 0, sigma = 1e-12)[[1]]
  expect_equal(XI_FUNC(0, -Inf, Inf, tiny), 1, tolerance = 1e-12)
  expect_equal(XI_FUNC(2, -Inf, Inf, tiny) / 1e-24, 1, tolerance = 1e-12)
})

test_that("unresolvable mass is rejected and empty mixture components are ignored", {
  empty <- build_prior("normal", 0, 1, mu = 1000, sigma = 1)[[1]]
  expect_error(XI_FUNC(0, -Inf, Inf, empty), "probability mass")
  expect_error(get_prior_generator(list(empty)), "probability mass")
  mixture <- build_prior(matrix("normal", 1, 2), 0, 1,
                         mu = c(1000, 0.5), sigma = c(1, 0.1), weights = c(9, 1))[[1]]
  single <- build_prior("normal", 0, 1, mu = 0.5, sigma = 0.1)[[1]]
  for (pow in 0:2) {
    expect_equal(XI_FUNC(pow, -Inf, Inf, mixture), XI_FUNC(pow, -Inf, Inf, single))
  }
  set.seed(52)
  draws <- replicate(50, get_prior_generator(list(mixture))())
  expect_true(all(is.finite(draws) & draws >= 0 & draws <= 1))
})

test_that("gamma rate conversion uses the training width rather than the truncation endpoint", {
  mod <- truncation_linear_model()
  mod$range.des[2, ] <- c(2, 4)
  pr <- build_prior("gamma", 0.1, 0.7, shape = 2, scale = 0.5)[[1]]
  # f(x) = x1/2 + 2*x2/4, with identical native-coordinate marginal priors.
  expect_equal(as.numeric(E_bass(mod, list(pr, pr))), truncation_quadrature(pr, 1), tolerance = 1e-10)
  expect_equal(C_bass(mod, list(pr, pr), use_native_scale = FALSE), tcrossprod(c(1, 2)), tolerance = 1e-10)
})


test_that("legacy uniform sampling bounds remain supported", {
  prior <- list(dist = "uniform", trunc = c(0, 1), lower = 0.2, upper = 0.7)
  set.seed(53)
  actual <- get_prior_generator(list(prior))()
  set.seed(53)
  expect_equal(actual, runif(1, 0.2, 0.7))
})
