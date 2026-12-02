# Small exact BASS expansion; no fitting or Monte Carlo accuracy is needed.
prior_test_model <- function() {
  structure(list(
    func = FALSE, pfunc = 0, pdes = 2, s2 = 1,
    nbasis = 1, n.int.des = matrix(2, 1, 1), model.lookup = 1, beta = matrix(c(0, 1), nrow = 1),
    signs.des = array(c(1, 1), dim = c(1, 1, 2)),
    vars.des = array(c(1, 2), dim = c(1, 1, 2)),
    knotInd.des = array(c(2, 2), dim = c(1, 1, 2)),
    xx.des = cbind(c(0, 0.4, 1), c(0, 0.4, 1)),
    range.des = cbind(c(0, 1), c(0, 1))
  ), class = "bass")
}

test_that("current and historical normal arguments agree without warnings", {
  modern <- build_prior(rep("normal", 3), lower = 0, upper = 1,
                        mu = c(0.3, 0.5, 0.7), sigma = 0.1)
  expect_warning(legacy <- build_prior(rep("normal", 3), lower = 0, upper = 1,
                                       mean = c(0.3, 0.5, 0.7), sd = 0.1), NA)
  expect_equal(legacy, modern)
  expect_equal(build_prior(rep("normal", 3), trunc = matrix(c(0, 1), nrow = 1),
                           mean = c(0.3, 0.5, 0.7), sd = 0.1), modern)
  expect_equal(build_prior(rep("normal", 3), matrix(c(0, 1), nrow = 1),
                           c(0.3, 0.5, 0.7), 0.1), modern)
  expect_equal(build_prior("normal", 0, 1, 0.5, 0.1), modern[2])
  expect_equal(build_prior("norm", 0, 1, 0.5, 0.1), modern[2])
  expect_null(build_prior("normal", NULL, 0.5, 0.1)[[1]]$trunc)
  expect_equal(build_prior("normal", mu = 0.5, sigma = 0.1,
                           mean = 0.5, sd = 0.1)[[1]]$mu[1, 1], 0.5)
  recycled <- build_prior(rep("normal", 3), trunc = rbind(c(0, 1), c(0, 2)),
                          mean = c(0.3, 0.7), sd = 0.1)
  expect_equal(vapply(recycled, function(x) x$mean[1], numeric(1)), c(0.3, 0.7, 0.3))
  expect_equal(recycled[[3]]$trunc, c(0, 1))
  expect_null(build_prior("normal", mean = 0.5, sd = 0.1)[[1]]$trunc)
  expect_null(build_prior("uniform")[[1]]$trunc)
  expect_equal(C_bass(prior_test_model(), build_prior(rep("uniform", 2))),
               C_bass(prior_test_model()))
  expect_equal(build_prior("gamma", matrix(c(0, 1), 1), NULL, NULL, NULL, NULL, 2, 0.3),
               build_prior("gamma", lower = 0, upper = 1, shape = 2, scale = 0.3))
})

test_that("mixture columns and zero weights retain their intended meaning", {
  prior <- build_prior(matrix("normal", 3, 2), mu = c(0.2, 0.8),
                       sigma = 0.1, weights = c(1, 3))
  for (pr in prior) {
    expect_equal(pr$dist, "normal")
    expect_equal(as.numeric(pr$mean), c(0.2, 0.8))
    expect_equal(as.numeric(pr$weights), c(0.25, 0.75))
  }
  # When p == K, parameter vectors are per input and weight vectors per component.
  square <- build_prior(matrix("normal", 2, 2), mu = c(0.2, 0.8),
                        sigma = 0.1, weights = c(1, 3))
  expect_equal(as.numeric(square[[1]]$mean), c(0.2, 0.2))
  expect_equal(as.numeric(square[[2]]$mean), c(0.8, 0.8))
  expect_equal(as.numeric(square[[1]]$weights), c(0.25, 0.75))
  sparse <- build_prior(matrix("normal", 2, 3),
                        mu = rbind(c(0.2, 0.8, NA), c(0.5, NA, NA)),
                        sigma = 0.1, weights = rbind(c(1, 3, 0), c(1, 0, 0)))
  expect_equal(as.numeric(sparse[[1]]$mean), c(0.2, 0.8))
  expect_equal(as.numeric(sparse[[2]]$mean), 0.5)
  expect_equal(XI_FUNC(0, -Inf, Inf, sparse[[1]]), 1, tolerance = 1e-12)
  expect_equal(XI_FUNC(1, -Inf, Inf, sparse[[1]]), 0.65, tolerance = 1e-12)
  expect_equal(XI_FUNC(2, -Inf, Inf, sparse[[1]]), 0.5, tolerance = 1e-12)
})

test_that("gamma shape and scale reach both integration and sampling correctly", {
  pr <- build_prior("gamma", lower = 0, upper = Inf, shape = 2, scale = 0.3)[[1]]
  legacy <- list(dist = "gamma", scale = 2, rate = 1 / 0.3,
                 trunc = c(0, Inf), weights = 1)
  for (pow in 0:2) {
    expected <- integrate(function(x) x^pow * dgamma(x, shape = 2, scale = 0.3),
                          0, Inf, rel.tol = 1e-10)$value
    expect_equal(XI_FUNC_GAMMA(pow, 0, Inf, pr, 1), expected, tolerance = 1e-9)
    expect_equal(XI_FUNC_GAMMA(pow, 0, Inf, legacy, 1), expected, tolerance = 1e-9)
  }
  rprior <- get_prior_generator(list(pr))
  set.seed(42)
  actual <- replicate(20, rprior())
  set.seed(42)
  expect_equal(as.numeric(actual), rgamma(20, shape = 2, scale = 0.3))
  set.seed(42)
  expect_equal(replicate(20, get_prior_generator(list(legacy))()), actual)
})

test_that("stored priors and transformed parameters are understood by the sampler", {
  current <- list(dist = matrix("normal", 1, 2), mu = matrix(c(-1, 2), 1),
                  sigma = matrix(c(0.3, 0.4), 1), weights = matrix(c(0.2, 0.8), 1),
                  trunc = c(-Inf, Inf))
  legacy <- list(dist = "normal", mean = c(-1, 2), sd = c(0.3, 0.4),
                 weights = c(0.2, 0.8), trunc = c(-Inf, Inf))
  set.seed(43)
  actual <- replicate(20, get_prior_generator(list(current))())
  set.seed(43)
  expect_equal(actual, replicate(20, get_prior_generator(list(legacy))()))
  set.seed(43)
  expected <- replicate(20, {
    component <- sample.int(2, 1, prob = c(0.2, 0.8))
    rnorm(1, c(-1, 2)[component], c(0.3, 0.4)[component])
  })
  expect_equal(as.numeric(actual), expected)
  # Analytic preprocessing changes mean/sd and rate; the aliases can be stale.
  transformed <- list(dist = "normal", mean = 0.5, sd = 0.1, mu = 5, sigma = 1)
  set.seed(44)
  actual <- get_prior_generator(list(transformed))()
  set.seed(44)
  expect_equal(actual, rnorm(1, 0.5, 0.1))
  transformed <- list(dist = "gamma", shape = 2, rate = 5, scale = 2)
  set.seed(45)
  actual <- get_prior_generator(list(transformed))()
  set.seed(45)
  expect_equal(actual, rgamma(1, shape = 2, rate = 5))
  bounded <- get_prior_generator(build_prior("normal", lower = 0, upper = 1,
                                            mu = 0.5, sigma = 0.3))
  set.seed(46)
  draws <- replicate(50, bounded())
  expect_true(all(draws >= 0 & draws <= 1))
})

test_that("built priors agree with historical priors in analytic consumers", {
  mod <- prior_test_model()
  modern <- build_prior(rep("normal", 2), mu = c(0.3, 0.6), sigma = c(0.1, 0.2))
  legacy <- lapply(seq_len(2), function(i) list(dist = "normal", mean = c(0.3, 0.6)[i],
                  sd = c(0.1, 0.2)[i], trunc = c(-Inf, Inf), weights = 1))
  consumers <- list(
    function(pr) C_bass(mod, prior = pr, verbose = FALSE),
    function(pr) Cfg_bass(mod, mod, prior = pr, mcmc.use = 1, verbose = FALSE),
    function(pr) E_bass(mod, prior = pr),
    function(pr) Z_bass(mod, prior = pr),
    function(pr) Cfg_aug_bass_univariate(mod, mod, prior = pr, mcmc.use = 1)
  )
  for (consumer in consumers) {
    expect_equal(suppressWarnings(consumer(modern)), suppressWarnings(consumer(legacy)))
  }
  # Hand-built priors from the more recent matrix-based builder also work.
  stored <- lapply(modern, function(pr) {
    pr$mean <- pr$sd <- NULL
    pr$dist <- matrix(pr$dist, 1, 1)
    pr
  })
  expect_equal(suppressWarnings(C_bass(mod, stored)), suppressWarnings(C_bass(mod, legacy)))
  gamma <- build_prior(rep("gamma", 2), lower = 0, upper = 1, shape = 2, scale = 0.3)
  legacy_gamma <- rep(list(list(dist = "gamma", scale = 2, rate = 1 / 0.3,
                                trunc = c(0, 1), weights = 1)), 2)
  expect_equal(C_bass(mod, gamma), C_bass(mod, legacy_gamma))
})

test_that("analytic consumers condition the supplied mixture weights", {
  mod <- prior_test_model()
  consumers <- list(
    function(pr) C_bass(mod, prior = pr, verbose = FALSE),
    function(pr) Cfg_bass(mod, mod, prior = pr, mcmc.use = 1, verbose = FALSE),
    function(pr) E_bass(mod, prior = pr),
    function(pr) Z_bass(mod, prior = pr),
    function(pr) unlist(Cfg_aug_bass_univariate(mod, mod, prior = pr, mcmc.use = 1))
  )
  families <- list(
    build_prior(matrix("normal", 1, 2), mu = c(0.4, 0.6),
                sigma = 0.1, weights = c(1, 3))[[1]],
    build_prior(matrix("beta", 1, 2), lower = 0, upper = 1,
                shape1 = c(2, 4), shape2 = c(5, 2), weights = c(1, 3))[[1]],
    build_prior(matrix("gamma", 1, 2), lower = 0, upper = 1,
                shape = c(2, 4), scale = c(0.1, 0.2), weights = c(1, 3))[[1]]
  )
  uniform <- build_prior("uniform", lower = 0, upper = 1)[[1]]
  for (mixture in families) {
    components <- lapply(1:2, function(k) {
      pr <- mixture
      for (name in setdiff(names(pr), c("dist", "trunc"))) pr[[name]] <- pr[[name]][k]
      pr$weights <- 1
      list(pr, uniform)
    })
    # Original weights are updated by each component's retained probability.
    masses <- switch(mixture$dist,
      normal = pnorm(mixture$trunc[2], mixture$mean, mixture$sd) -
               pnorm(mixture$trunc[1], mixture$mean, mixture$sd),
      beta = pbeta(mixture$trunc[2], mixture$shape1, mixture$shape2) -
             pbeta(mixture$trunc[1], mixture$shape1, mixture$shape2),
      gamma = pgamma(mixture$trunc[2], mixture$shape, rate = mixture$rate) -
              pgamma(mixture$trunc[1], mixture$shape, rate = mixture$rate)
    )
    conditional_weights <- as.numeric(mixture$weights) * as.numeric(masses)
    conditional_weights <- conditional_weights / sum(conditional_weights)
    for (consumer in consumers) {
      expected <- conditional_weights[1] * consumer(components[[1]]) +
                  conditional_weights[2] * consumer(components[[2]])
      expect_equal(consumer(list(mixture, uniform)), expected, tolerance = 1e-10)
    }
  }
})

test_that("invalid prior specifications fail at the builder", {
  expect_error(build_prior("normal", mu = 0, mean = 1, sigma = 1), "Conflicting")
  expect_error(build_prior("normal", mu = 0, sigma = 1, typo = 1), "Unrecognized")
  expect_error(build_prior("normal", mu = 0), "sd")
  expect_error(build_prior("normal", mu = 0, sigma = 0), "positive")
  expect_error(build_prior("beta", shape1 = -1, shape2 = 1), "positive")
  expect_error(build_prior("gamma", shape = 2, scale = -1), "positive")
  expect_error(build_prior("uniform", lower = 1, upper = 0), "ordered")
  expect_error(build_prior("uniform", lower = -Inf, upper = 1), "finite")
  expect_error(build_prior("beta", lower = 2, upper = 3, shape1 = 2, shape2 = 2), "support")
  expect_error(build_prior("normal", mu = 0, sigma = 1, weights = -1), "weights")
  expect_error(build_prior("normal", mu = 0, sigma = 1, weights = NA_real_))
  expect_error(build_prior("normal", mu = 0, sigma = 1, weights = 0))
  expect_error(build_prior(matrix(c("normal", "beta"), 1), mu = 0, sigma = 1,
                           shape1 = 2, shape2 = 2), "one supported")
  expect_error(build_prior(rep("normal", 3), mu = matrix(1, 1, 3), sigma = 1), "dimensions")
  expect_error(build_prior("normal", lower = 0, trunc = c(0, 1), mu = 0, sigma = 1), "not both")
})


test_that("Monte Carlo consumers use the same built prior as a direct sampler", {
  skip_if_not_installed("BASS")
  mod <- prior_test_model()
  uniform <- build_prior("uniform", lower = 0, upper = 1)[[1]]
  priors <- list(
    build_prior(rep("normal", 2), mu = 0.5, sigma = 0.1),
    list(build_prior(matrix("beta", 1, 2), lower = 0, upper = 1,
                     shape1 = c(2, 4), shape2 = c(5, 2), weights = c(1, 3))[[1]], uniform),
    list(build_prior(matrix("gamma", 1, 2), lower = 0, upper = 1,
                     shape = c(2, 4), scale = c(0.1, 0.2), weights = c(1, 3))[[1]], uniform)
  )
  consumers <- list(
    function(pr) C_bass_univariate_mc(mod, prior = pr, mcmc.use = 1, n_mc = 30, verbose = FALSE),
    function(pr) Cfg_bass_univariate_mc(mod, mod, prior = pr, mcmc.use = 1, n_mc = 30, verbose = FALSE)
  )
  for (pr in priors) {
    for (consumer in consumers) {
      set.seed(47)
      actual <- consumer(pr)
      set.seed(47)
      expect_equal(actual, consumer(get_prior_generator(pr)))
    }
  }
})


test_that("different input families ignore irrelevant parameter placeholders", {
  mixed <- build_prior(c("normal", "beta", "gamma", "uniform"), lower = 0, upper = 1,
                       mu = c(0.5, NA, NA, NA), sigma = c(0.1, NA, NA, NA),
                       shape1 = c(NA, 2, NA, NA), shape2 = c(NA, 3, NA, NA),
                       shape = c(NA, NA, 4, NA), scale = c(NA, NA, 0.2, NA))
  expect_equal(mixed, c(build_prior("normal", 0, 1, mu = 0.5, sigma = 0.1),
                        build_prior("beta", 0, 1, shape1 = 2, shape2 = 3),
                        build_prior("gamma", 0, 1, shape = 4, scale = 0.2),
                        build_prior("uniform", 0, 1)))
})
