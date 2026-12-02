# Small, exact BASS objects; predictions from BASS provide the independent oracle.
conversion_fixture <- function(bases, beta, lookup=rep(1L, nrow(beta)), functional=FALSE,
                               degree=1, cache=TRUE) {
  X <- cbind(c(0, 0.2, 0.4, 0.6, 0.8, 1), c(1, 0.2, 0.8, 0.4, 0.6, 0))
  tt <- matrix(c(0, 0.4, 1), ncol=1)
  nb <- lengths(bases)
  M <- max(1L, nb)
  vd <- sd <- kd <- array(NA_real_, c(length(bases), M, 2))
  vf <- sf <- kf <- array(NA_real_, c(length(bases), M, 1))
  nd <- nf <- matrix(NA_real_, length(bases), M)
  for (r in seq_along(bases)) for (m in seq_along(bases[[r]])) {
    b <- bases[[r]][[m]]
    n <- length(b$d)
    nd[r, m] <- n
    nf[r, m] <- as.integer(isTRUE(b$t))
    if (n) {
      vd[r, m, seq_len(n)] <- b$d
      kd[r, m, seq_len(n)] <- b$k
      sd[r, m, seq_len(n)] <- b$s
    }
    if (isTRUE(b$t)) {
      vf[r, m, 1] <- 1
      sf[r, m, 1] <- b$ts
      kf[r, m, 1] <- b$tk
    }
  }
  L <- nrow(beta)
  mod <- structure(list(beta=beta, nbasis=nb[lookup], model.lookup=lookup,
    n.models=length(bases), n.int.des=nd, knotInd.des=kd, vars.des=vd, signs.des=sd,
    xx.des=X, range.des=rbind(c(10, -3), c(14, 3)), maxInt.des=2L,
    p=2L, pdes=2L, pcat=0L, pfunc=as.integer(functional),
    func=functional, cat=FALSE, des=TRUE, cx=rep('numeric', 2), degree=degree,
    type=if (functional) '_des_func' else '_des', nmcmc=L, nburn=0, thin=1,
    s2=seq_len(L)/10, lam=seq_len(L), beta.prec=seq_len(L)+2,
    y=if (functional) outer(seq_len(nrow(X)), c(1, 2, 3)) else seq_len(nrow(X))), class='bass')
  if (functional) {
    mod$xx.func <- tt
    mod$range.func <- matrix(c(2, 6), 2, 1)
    mod$n.int.func <- nf
    mod$knotInd.func <- kf
    mod$vars.func <- vf
    mod$signs.func <- sf
    mod$maxInt.func <- 1L
  }
  if (cache) {
    pred <- BASS:::predict.bass(mod, conversion_native_x(mod))
    if (functional) {
      mod$yhat <- array(pred, c(L, nrow(X), nrow(tt)))
      mod$yhat.mean <- apply(mod$yhat, c(2, 3), mean)
    } else {
      mod$yhat <- matrix(pred, nrow=L)
      mod$yhat.mean <- colMeans(mod$yhat)
    }
  }
  mod
}

conversion_native_x <- function(mod) {
  sweep(sweep(mod$xx.des, 2, apply(mod$range.des, 2, diff), '*'), 2, mod$range.des[1, ], '+')
}

test_that('linear combinations preserve selected draw order, predictions and metadata', {
  x <- list(d=1, k=2, s=1)
  y <- list(d=2, k=5, s=-1)
  xy <- list(d=c(1, 2), k=c(2, 5), s=c(1, -1))
  a <- conversion_fixture(list(list(x, y), list(xy), list()),
                           rbind(c(1, 2, 3), c(4, -2, 1), c(2, 5, NA), c(7, NA, NA)), c(1, 1, 2, 3))
  b <- a
  b$beta <- b$beta * 2
  b$s2 <- b$s2 * 3
  b$lam <- b$lam + 10
  b$yhat <- b$yhat * 2
  b$yhat.mean <- b$yhat.mean * 2
  draws <- c(4, 1, 3, 1)
  inputs <- conversion_native_x(a)
  combined <- basslc2bass(list(a, b), c(2, -0.5), offset=3, mcmc.use=draws)
  expected <- 3 + 2 * BASS:::predict.bass(a, inputs)[draws, ] - 0.5 * BASS:::predict.bass(b, inputs)[draws, ]
  expect_equal(BASS:::predict.bass(combined, inputs), expected)
  expect_equal(combined$yhat, expected)
  expect_equal(combined$yhat.mean, colMeans(expected))
  expect_equal(combined$s2, 4*a$s2[draws] + 0.25*b$s2[draws])
  expect_equal(combined$lam, cbind(a$lam[draws], b$lam[draws]))
  expect_equal(combined$nbasis, a$nbasis[draws])
  single <- basslc2bass(list(a, b), c(1, 0), yy=rep(4, nrow(inputs)), mcmc.use=3)
  expect_equal(BASS:::predict.bass(single, inputs), BASS:::predict.bass(a, inputs, mcmc.use=3))
  expect_equal(dim(single$beta), c(1L, 2L))
  expect_length(dim(single$knotInd.des), 3)
  expect_equal(single$y, rep(4, nrow(inputs)))
  zero <- basslc2bass(list(a, b), c(0, 0), offset=9, mcmc.use=2)
  expect_equal(as.numeric(BASS:::predict.bass(zero, inputs)), rep(9, nrow(inputs)))
  expect_equal(C_bass(zero), matrix(0, 2, 2))
  one <- conversion_fixture(list(list(x)), matrix(c(1, 2), 1))
  one$knotInd.des <- one$knotInd.des[, , 1, drop=FALSE]
  one$vars.des <- one$vars.des[, , 1, drop=FALSE]
  one$signs.des <- one$signs.des[, , 1, drop=FALSE]
  one$maxInt.des <- 1L
  padded <- basslc2bass(list(one, a), mcmc.use=1)
  expect_equal(BASS:::predict.bass(padded, inputs), BASS:::predict.bass(one, inputs) + BASS:::predict.bass(a, inputs, mcmc.use=1))
  one$xx.des <- one$xx.des[, 1, drop=FALSE]
  one$range.des <- one$range.des[, 1, drop=FALSE]
  one$p <- one$pdes <- 1L
  one$cx <- 'numeric'
  expect_equal(BASS:::predict.bass(basslc2bass(list(one)), inputs[, 1, drop=FALSE]),
               BASS:::predict.bass(one, inputs[, 1, drop=FALSE]))
})

test_that('combination rejects incompatible models instead of silently changing their functions', {
  a <- conversion_fixture(list(list(list(d=1, k=1, s=1))), matrix(c(1, 2), 1))
  b <- a
  b$range.des[2, 1] <- 20
  expect_error(basslc2bass(list(a, b)), 'range.des')
  b <- a
  b$degree <- 2
  expect_error(basslc2bass(list(a, b)), 'degree')
  expect_error(basslc2bass(list()), 'nonempty')
  expect_error(basslc2bass(list(a), weights=c(1, 2)), 'weights')
  expect_error(basslc2bass(list(a), mcmc.use=2), 'draws available')
})

test_that('fixed-time conversion preserves lone constants, duplicate bases and cached predictions', {
  time <- list(t=TRUE, tk=1, ts=1)
  x <- list(d=1, k=2, s=1)
  xt <- c(x, list(t=TRUE, tk=2, ts=-1))
  a <- conversion_fixture(list(list(time, x, xt), list(time), list()),
                           rbind(c(1, 2, 3, 4), c(2, -1, 4, 2), c(5, 3, NA, NA), c(8, NA, NA, NA)),
                           c(1, 1, 2, 3), functional=TRUE)
  times <- c(0, 0.3, 0.8)
  converted <- bassfunc2bass_fixed_t(a, times)
  expect_length(converted, length(times))
  inputs <- conversion_native_x(a)
  for (i in seq_along(times)) {
    expected <- BASS:::predict.bass(a, inputs, newdata.func=2 + 4*times[i])
    mod <- converted[[i]]
    expect_equal(BASS:::predict.bass(mod, inputs), expected, tolerance=1e-12)
    expect_equal(mod$yhat, expected, tolerance=1e-12)
    expect_equal(mod$yhat.mean, colMeans(expected), tolerance=1e-12)
    expect_equal(mod$s2, a$s2)
    expect_equal(mod$nbasis, c(1, 1, 0, 0))
    expect_equal(dim(mod$beta), c(4L, 2L))
  }
  expect_s3_class(bassfunc2bass_fixed_t(a, 0.3), 'bass')
})

test_that('augmentation preserves predictions, knot indices and native gradients', {
  time <- list(t=TRUE, tk=2, ts=1)
  x <- list(d=1, k=2, s=1)
  xt <- list(d=c(1, 2), k=c(2, 5), s=c(1, -1), t=TRUE, tk=2, ts=-1)
  a <- conversion_fixture(list(list(time, x, xt)), rbind(c(1, 2, 3, 4), c(2, -1, 4, 2)), functional=TRUE)
  inputs <- conversion_native_x(a)
  times <- c(2.4, 3.2, 5.2, 6)
  expanded <- cbind(inputs[rep(seq_len(nrow(inputs)), length(times)), ], rep(times, each=nrow(inputs)))
  mod <- bassfunc2bass(a)
  expected <- matrix(BASS:::predict.bass(a, inputs, newdata.func=times), nrow=2)
  expect_equal(BASS:::predict.bass(mod, expanded), expected, tolerance=1e-12)
  expect_equal(mod$yhat, matrix(a$yhat, nrow=2))
  expect_equal(mod$yhat.mean, as.vector(a$yhat.mean))
  used <- which(!is.na(mod$vars.des))
  expect_equal(mod$knots.des[used], mod$xx.des[cbind(mod$knotInd.des[used], mod$vars.des[used])])
  point <- matrix(c(12.3, -0.2, 3.1), 1)
  finite <- vapply(seq_len(3), function(j) {
    plus <- minus <- point
    plus[j] <- plus[j] + 1e-6
    minus[j] <- minus[j] - 1e-6
    (BASS:::predict.bass(a, plus[, 1:2, drop=FALSE], newdata.func=plus[3], mcmc.use=1) -
       BASS:::predict.bass(a, minus[, 1:2, drop=FALSE], newdata.func=minus[3], mcmc.use=1)) / 2e-6
  }, numeric(1))
  expect_equal(as.numeric(gradient_bass(mod, point, mcmc.use=1)), finite, tolerance=1e-7)
})

test_that('single draws, time-only models and higher-degree conversions keep valid shapes', {
  a <- conversion_fixture(list(list(list(t=TRUE, tk=1, ts=1))), matrix(c(2, 3), 1),
                          functional=TRUE, degree=2)
  inputs <- conversion_native_x(a)
  fixed <- bassfunc2bass_fixed_t(a, 0.3)
  expect_equal(as.numeric(BASS:::predict.bass(fixed, inputs)), rep(2+3*0.3^2, nrow(inputs)))
  expect_equal(dim(fixed$beta), c(1L, 1L))
  expect_equal(dim(fixed$yhat), c(1L, nrow(inputs)))
  augmented <- bassfunc2bass(a)
  expect_equal(as.numeric(BASS:::predict.bass(augmented, cbind(inputs, 3.2))), rep(2+3*0.3^2, nrow(inputs)))
  a$yhat <- a$yhat.mean <- NULL
  expect_null(bassfunc2bass_fixed_t(a, 0.3)$yhat)
})

test_that('functional conversions preserve existing categorical input handling', {
  a <- conversion_fixture(list(list(list(d=1, k=1, s=1, t=TRUE, tk=1, ts=1))),
                          rbind(c(1, 2), c(3, -1)), functional=TRUE, cache=FALSE)
  a$cat <- TRUE
  a$pcat <- 1L
  a$p <- 3L
  a$type <- '_des_cat_func'
  a$cx <- c('numeric', 'factor', 'numeric')
  a$xx.cat <- data.frame(group=factor(rep(c('a', 'b'), 3)))
  a$n.int.cat <- matrix(1, 1, 1)
  a$vars.cat <- array(1, c(1, 1, 1))
  a$sub.list <- list(list(list('a')))
  native <- conversion_native_x(a)
  inputs <- data.frame(x=native[,1], group=a$xx.cat$group, y=native[,2])
  a$yhat <- BASS:::predict.bass(a, inputs)
  a$yhat.mean <- apply(a$yhat, c(2, 3), mean)
  fixed <- bassfunc2bass_fixed_t(a, 0.3)
  expected <- BASS:::predict.bass(a, inputs, newdata.func=3.2)
  expect_equal(BASS:::predict.bass(fixed, inputs), expected)
  expect_equal(fixed$yhat, expected)
  expect_equal(fixed$p, ncol(inputs))
  augmented <- bassfunc2bass(a)
  expect_equal(BASS:::predict.bass(augmented, cbind(inputs, time=3.2)), expected)
  expect_equal(nrow(augmented$xx.cat), length(a$y))
  expect_equal(augmented$p, ncol(inputs) + 1L)
})

test_that('PCA reconstruction honors its grid, output mean and scale, and zero weights', {
  a <- conversion_fixture(list(list(list(d=1, k=1, s=1))), rbind(c(1, 2), c(3, 4)))
  b <- conversion_fixture(list(list(list(d=2, k=1, s=-1))), rbind(c(2, -1), c(-1, 3)))
  grid <- c(2, 3, 6)
  pca <- structure(list(mod.list=list(a, b), dat=list(n.pc=2,
    basis=rbind(c(1, -1), c(0, 0), c(2, 1)), y.m=c(2, 5, -1), y.s=c(1, 2, 3),
    y=matrix(seq_len(18), 6, 3), xx=conversion_native_x(a))), class=c('custom_pca', 'bassBasis'))
  converted <- bassPCA2bass_fixed_t(pca, grid, func.true=grid)
  expected <- BASS:::predict.bassBasis(pca, conversion_native_x(a), nugget=FALSE)
  for (i in seq_along(grid)) expect_equal(BASS:::predict.bass(converted[[i]], conversion_native_x(a)), expected[, , i])
  expect_equal(converted[[2]]$nbasis, c(0, 0))
  mod <- bassPCA2bass_fixed_t(pca, 4, grid)
  # At t=4: interpolated mean=3, scale=7/3, basis weights=(2/3,1/3).
  expected_mid <- 3 + (7/3)*((2/3)*BASS:::predict.bass(a, conversion_native_x(a)) +
                             (1/3)*BASS:::predict.bass(b, conversion_native_x(b)))
  expect_equal(BASS:::predict.bass(mod, conversion_native_x(a)), expected_mid)
  expect_equal(bassPCA2bass_fixed_t(pca, 0.5)$beta, bassPCA2bass_fixed_t(pca, 3, grid)$beta)
  expect_error(bassPCA2bass_fixed_t(pca, 4, c(2, 2, 6)), 'strictly increasing')
  expect_error(bassPCA2bass_fixed_t(pca, 7, grid), 'within the functional grid')
})

test_that('matrix wrappers accept converted models, single times and explicit PCA grids', {
  a <- conversion_fixture(list(list(list(d=1, k=1, s=1), list(d=2, k=6, s=1))), matrix(c(1, 2, 3), 1))
  pca <- structure(list(mod.list=list(a), dat=list(n.pc=1, basis=matrix(c(1, 2, 3), 3, 1),
    y.m=c(2, 3, 4), y.s=rep(1, 3), y=matrix(1, 6, 3), xx=conversion_native_x(a))), class='bassBasis')
  grid <- c(2, 3, 6)
  scalar <- bassPCA2bass_fixed_t(pca, 3, grid)
  expect_equal(C_bass(pca, func.use=3, func.true=grid), C_bass(scalar))
  expect_equal(Cfg_bass(pca, pca, func.use=3, func.true=grid), Cfg_bass(scalar, scalar))
  expect_equal(length(Cfg_bass(pca, pca)), 3L)
  expect_equal(C_bass(list(pca), func.use=3, func.true=grid), list(C_bass(scalar)))
  expect_equal(Cfg_bass(a, list(pca), func.use=3, func.true=grid), list(Cfg_bass(a, scalar)))
  normalized <- bassPCA2bass_fixed_t(pca, 0.5)
  expect_equal(E_bass(pca, func.use=0.5), E_bass(normalized))
  expect_equal(Z_bass(pca, func.use=0.5), Z_bass(normalized))
})
