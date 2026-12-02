# Exact linear expansions on native input ranges, with arbitrary posterior slopes.
scale_test_model <- function(widths = c(2, 4), lower = c(10, -8), slopes = c(1, 2)) {
  p <- length(widths)
  slopes <- matrix(slopes, ncol = p, byrow = TRUE)
  draws <- nrow(slopes)
  vars <- signs <- knots <- array(NA_real_, c(1, p, max(2, p)))
  vars[1, , 1] <- seq_len(p)
  signs[1, , 1] <- knots[1, , 1] <- 1
  structure(list(
    beta = cbind(0, sweep(slopes, 2, widths, '*')),
    nbasis = rep(p, draws), model.lookup = rep(1, draws), s2 = rep(1, draws),
    n.int.des = matrix(rep(1, p), 1), signs.des = signs, vars.des = vars,
    knotInd.des = knots, xx.des = rbind(rep(0, p), rep(0.5, p), rep(1, p)),
    range.des = rbind(lower, lower + widths), pdes = p, pfunc = 0, func = FALSE
  ), class = 'bass')
}

test_that('analytic gradients, matrices and concordance use the same scale convention', {
  for (p in 1:2) {
    widths <- c(2, 4)[seq_len(p)]
    lower <- c(10, -8)[seq_len(p)]
    a <- c(1, 2)[seq_len(p)]
    b <- c(-2, 0.5)[seq_len(p)]
    f <- scale_test_model(widths, lower, a)
    g <- scale_test_model(widths, lower, b)
    for (native in c(FALSE, TRUE)) {
      af <- if (native) a else a * widths
      bg <- if (native) b else b * widths
      expect_equal(C_bass(f, use_native_scale = native), tcrossprod(af))
      expect_equal(Cfg_bass(f, g, use_native_scale = native), tcrossprod(af, bg))
      expect_equal(Cfg_bass(f, f, use_native_scale = native), C_bass(f, use_native_scale = native))
      expect_equal(Cfg_bass(f, g, use_native_scale = native), t(Cfg_bass(g, f, use_native_scale = native)))
      expect_equal(as.numeric(Z_bass(f, use_native_scale = native)), af)
      expect_equal(as.numeric(concordance(f, f, use_native_scale = native)), 1)
    }
  }
})

test_that('MC samples native inputs once and honors the requested sample count', {
  f <- scale_test_model()
  g <- scale_test_model(slopes = c(-2, 0.5))
  pr <- build_prior(rep('normal', 2), lower = c(10, -8), upper = c(12, -4),
                    mu = c(11, -6), sigma = c(0.3, 0.6))
  for (prior in list(NULL, pr, function() c(11, -6))) {
    for (native in c(FALSE, TRUE)) {
      expected <- C_bass(f, prior = if (is.function(prior)) NULL else prior, use_native_scale = native)
      expect_equal(C_bass_mc(f, n_mc = 7, prior = prior, use_native_scale = native), expected)
      expect_equal(Cfg_bass_mc(f, g, prior = prior, use_native_scale = native, n_mc = 7),
                   Cfg_bass(f, g, use_native_scale = native))
    }
  }
  calls <- 0L
  sampler <- function() { calls <<- calls + 1L; c(11, -6) }
  C_bass_mc(f, prior = sampler, n_mc = 3)
  expect_equal(calls, 3L)
  calls <- 0L
  Cfg_bass_mc(f, g, prior = sampler, n_mc = 3)
  expect_equal(calls, 3L)
  one <- scale_test_model(widths = 2, lower = 10, slopes = 3)
  expect_equal(C_bass_mc(one, n_mc = 1, prior = function() 11, use_native_scale = TRUE), matrix(9))
  expect_equal(Cfg_bass_mc(one, one, n_mc = 1, prior = function() 11, use_native_scale = FALSE), matrix(36))
  expect_error(C_bass_mc(f, n_mc = 0), 'positive integer')
  expect_error(Cfg_bass_mc(f, g, n_mc = 1.5), 'positive integer')
})

test_that('MC hinge gradients agree with analytic integration at exact quadrature points', {
  f <- scale_test_model()
  f$nbasis <- 1
  f$beta <- matrix(c(0, 1), 1)
  f$n.int.des <- matrix(2, 1)
  f$vars.des <- array(c(1, 2), c(1, 1, 2))
  f$signs.des <- array(c(1, 1), c(1, 1, 2))
  f$knotInd.des <- array(c(2, 2), c(1, 1, 2))
  # Equal-weight two-point Gaussian quadrature on each half of [0,1].
  nodes <- c(0.25 + c(-1, 1) / (4 * sqrt(3)), 0.75 + c(-1, 1) / (4 * sqrt(3)))
  z <- as.matrix(expand.grid(nodes, nodes))
  x <- sweep(sweep(z, 2, c(2, 4), '*'), 2, c(10, -8), '+')
  expected_gradient <- cbind(4 * (z[,1] > 0.5) * pmax(z[,2] - 0.5, 0) / 2,
                             4 * (z[,2] > 0.5) * pmax(z[,1] - 0.5, 0) / 4)
  expect_equal(matrix(gradient_bass(f, x), nrow = nrow(x)), expected_gradient)
  for (native in c(FALSE, TRUE)) {
    i <- 0L
    sampler <- function() { i <<- i + 1L; x[i, ] }
    expect_equal(C_bass_mc(f, n_mc = nrow(x), prior = sampler, use_native_scale = native),
                 C_bass(f, use_native_scale = native), tolerance = 1e-12)
    i <- 0L
    expect_equal(Cfg_bass_mc(f, f, n_mc = nrow(x), prior = sampler, use_native_scale = native),
                 C_bass(f, use_native_scale = native), tolerance = 1e-12)
  }
})

test_that('MC handles posterior subsets, explicit knots and intercept-only draws', {
  f <- scale_test_model(slopes = c(1, 2, 3, -1, -2, 4))
  g <- scale_test_model(slopes = c(-1, 1, 2, 3, 4, 2))
  sampler <- function() c(11, -6)
  actual <- C_bass_mc(f, prior = sampler, mcmc.use = c(3, 1), n_mc = 2, use_native_scale = TRUE)
  expect_equal(actual, list(tcrossprod(c(-2, 4)), tcrossprod(c(1, 2))))
  paired <- Cfg_bass_mc(f, g, prior = sampler, mcmc.use = rbind(c(3, 1), c(1, 2)),
                        n_mc = 2, use_native_scale = TRUE)
  expect_equal(paired, list(tcrossprod(c(-2, 4), c(-1, 1)), tcrossprod(c(1, 2), c(2, 3))))
  converted <- scale_test_model()
  converted$wasfunc <- TRUE
  converted$knots.des <- converted$knotInd.des
  converted$knots.des[!is.na(converted$knots.des)] <- 0
  converted$knotInd.des[] <- 999 # These indices are not used by converted models.
  expect_equal(C_bass_mc(converted, prior = sampler, n_mc = 2, use_native_scale = TRUE), tcrossprod(c(1, 2)))
  converted$wasfunc <- NULL
  converted$knotInd.des <- NULL
  class(converted) <- c('gbass', 'bass')
  expect_equal(Cfg_bass_mc(converted, converted, prior = sampler, n_mc = 2, use_native_scale = TRUE), tcrossprod(c(1, 2)))
  intercept <- scale_test_model()
  intercept$nbasis <- 0
  intercept$beta <- matrix(5, 1)
  expect_equal(C_bass_mc(intercept, prior = sampler, n_mc = 2), matrix(0, 2, 2))
  expect_equal(Cfg_bass_mc(intercept, f, prior = sampler, n_mc = 2), matrix(0, 2, 2))
})

test_that('MC evaluates both models at common native inputs even with different ranges', {
  f <- scale_test_model()
  g <- scale_test_model(widths = c(4, 8), lower = c(9, -10), slopes = c(-2, 0.5))
  sampler <- function() c(11, -6)
  for (native in c(FALSE, TRUE)) {
    af <- if (native) c(1, 2) else c(2, 8)
    bg <- if (native) c(-2, 0.5) else c(-8, 4)
    fg <- Cfg_bass_mc(f, g, prior = sampler, use_native_scale = native, n_mc = 2)
    gf <- Cfg_bass_mc(g, f, prior = sampler, use_native_scale = native, n_mc = 2)
    expect_equal(fg, tcrossprod(af, bg))
    expect_equal(fg, t(gf))
  }
})

test_that('MC list and functional wrappers forward sample counts and coordinates', {
  # This isolates dispatch from the separately tested model converters.
  skip_if_not(isNamespace(environment(C_bass_mc)), 'Requires the package namespace for dispatch mocks')
  scalar <- scale_test_model()
  functional <- scalar
  functional$func <- TRUE
  functional$pfunc <- 1
  functional$xx.func <- c(0.25, 0.75)
  pca <- structure(list(dat = list(basis = matrix(1, 2, 1))), class = 'bassBasis')
  converter <- function(mod, func.use, ...) {
    if (length(func.use) == 1L) scalar else rep(list(scalar), length(func.use))
  }
  testthat::local_mocked_bindings(bassfunc2bass_fixed_t = converter,
                                 bassPCA2bass_fixed_t = converter, .package = 'coactivity')
  calls <- 0L
  sampler <- function() { calls <<- calls + 1L; c(11, -6) }
  for (mod in list(list(scalar, scalar), functional, pca)) {
    calls <- 0L
    result <- C_bass_mc(mod, prior = sampler, func.use = c(0.25, 0.75), n_mc = 3, use_native_scale = TRUE)
    expect_equal(calls, 6L)
    expect_equal(result, rep(list(tcrossprod(c(1, 2))), 2))
  }
  for (mods in list(list(list(scalar, scalar), scalar), list(scalar, list(scalar, scalar)),
                    list(functional, scalar), list(scalar, functional), list(functional, functional),
                    list(pca, scalar), list(scalar, pca))) {
    calls <- 0L
    result <- Cfg_bass_mc(mods[[1]], mods[[2]], prior = sampler, func.use = c(0.25, 0.75),
                          n_mc = 3, use_native_scale = TRUE)
    expect_equal(calls, 6L)
    expect_equal(result, rep(list(tcrossprod(c(1, 2))), 2))
  }
  calls <- 0L
  expect_equal(C_bass_mc(pca, prior = sampler, func.use = 0.5, n_mc = 3, use_native_scale = TRUE), tcrossprod(c(1, 2)))
  expect_equal(calls, 3L)
  calls <- 0L
  Cfg_bass_mc(pca, scalar, prior = sampler, n_mc = 3)
  expect_equal(calls, 6L)
})
