# Density of the original mixture conditioned on its truncation interval.
prior_density <- function(x, prior) {
  result <- numeric(length(x))
  inside <- x >= prior$trunc[1] & x <= prior$trunc[2]
  for (k in seq_along(prior$weights)) {
    density <- switch(prior$dist,
      uniform=dunif(x[inside], prior$trunc[1], prior$trunc[2]),
      normal=dnorm(x[inside], prior$mean[k], prior$sd[k]),
      beta=dbeta(x[inside], prior$shape1[k], prior$shape2[k]),
      gamma=dgamma(x[inside], shape=prior$shape[k], rate=prior$rate[k]))
    result[inside] <- result[inside] + prior$weights[k]*density
  }
  result/prior$.truncation_mass
}

pca_time_data <- function(mod, grid) {
  U <- as.matrix(mod$dat$basis)
  n <- nrow(U)
  K <- length(mod$mod.list)
  if (n != length(grid) || ncol(U) != K || K < 1L || any(!is.finite(U)))
    stop("PCA basis dimensions must match the functional grid and component models")
  expand <- function(x, default) {
    if (is.null(x)) x <- default
    if (length(x) == 1L) x <- rep(x, n)
    if (length(x) != n || any(!is.finite(x))) stop("PCA response mean and scale must match the functional grid")
    x
  }
  list(U=U, mu=expand(mod$dat$y.m, 0), sigma=expand(mod$dat$y.s, 1))
}

# On each grid interval the converter interpolates mu, sigma and U separately.
# Therefore w_k=sigma*U_k is quadratic, and its derivative is linear. Integrate
# their products using polynomial moments, splitting at every grid knot and
# truncation boundary. This avoids finite-difference and trapezoid bias.
pca_time_grams <- function(data1, data2, grid, prior) {
  K1 <- ncol(data1$U)+1L; K2 <- ncol(data2$U)+1L
  grams <- setNames(rep(list(matrix(0, K1, K2)), 4L), c("ff", "df", "fd", "dd"))
  coefficients <- function(dat, i) {
    u <- dat$U[i, ]; du <- dat$U[i+1L, ]-u
    s <- dat$sigma[i]; ds <- dat$sigma[i+1L]-s
    cbind(c(dat$mu[i], dat$mu[i+1L]-dat$mu[i], 0),
          rbind(s*u, s*du+ds*u, ds*du))
  }
  for (i in seq_len(length(grid)-1L)) {
    dt <- grid[i+1L]-grid[i]
    a <- max(grid[i], prior$trunc[1]); b <- min(grid[i+1L], prior$trunc[2])
    if (a >= b) next
    lo <- (a-grid[i])/dt; hi <- (b-grid[i])/dt
    cuts <- c(lo, hi)
    if (prior$dist == "normal") {
      # Explicitly bracket narrow mixture components so adaptive quadrature
      # cannot miss their mass between a few widely separated time points.
      peaks <- as.vector(outer(prior$sd, c(-8,-3,0,3,8)) + prior$mean)
      peaks <- (peaks-grid[i])/dt
      cuts <- sort(unique(c(cuts, peaks[peaks > lo & peaks < hi])))
    }
    moments <- vapply(0:4, function(k) {
      if (prior$dist == "uniform") return(dt*(hi^(k+1)-lo^(k+1))/((k+1)*diff(prior$trunc)))
      sum(vapply(seq_len(length(cuts)-1L), function(q)
        stats::integrate(function(z) z^k*prior_density(grid[i]+dt*z, prior)*dt,
                         cuts[q], cuts[q+1L], rel.tol=1e-9, subdivisions=200L)$value, numeric(1)))
    }, numeric(1))
    H <- matrix(moments[outer(0:2, 0:2, `+`)+1L], 3, 3)
    W1 <- coefficients(data1, i); W2 <- coefficients(data2, i)
    D1 <- rbind(W1[2, ], 2*W1[3, ], 0)/dt
    D2 <- rbind(W2[2, ], 2*W2[3, ], 0)/dt
    grams$ff <- grams$ff + crossprod(W1, H %*% W2)
    grams$df <- grams$df + crossprod(D1, H %*% W2)
    grams$fd <- grams$fd + crossprod(W1, H %*% D2)
    grams$dd <- grams$dd + crossprod(D1, H %*% D2)
  }
  grams
}

# A deterministic constant component accounts for the time-dependent mean.
bass_constant_component <- function(mod) {
  mod$nbasis[] <- 0L
  mod$beta <- matrix(1, length(mod$nbasis), 1L)
  mod$model.lookup[] <- 1L
  mod
}

pca_augmented_moments <- function(mod1, mod2, prior, mcmc.use, use_native_scale, func.true, verbose) {
  if (is.null(func.true)) func.true <- seq(0, 1, length.out=nrow(mod1$dat$basis))
  if (!is.numeric(func.true) || length(func.true) < 2L || any(!is.finite(func.true)) ||
      is.unsorted(func.true, strictly=TRUE))
    stop("func.true must contain at least two finite, strictly increasing time points")
  dat1 <- pca_time_data(mod1, func.true); dat2 <- pca_time_data(mod2, func.true)
  p <- mod1$mod.list[[1]]$pdes
  pairs <- bass_draw_pairs(mcmc.use, mod1, mod2)
  if (is.null(prior)) {
    px <- NULL; pt <- list(dist="uniform", trunc=range(func.true))
  } else {
    if (!is.list(prior) || length(prior) != p+1L)
      stop("Augmented prior must contain one marginal per input followed by the time marginal")
    px <- prior[seq_len(p)]; pt <- prior[[p+1L]]
    if (is.null(pt$trunc)) pt$trunc <- range(func.true)
  }
  pt <- prepare_truncated_prior(pt)
  support <- switch(pt$dist, beta=c(0,1), gamma=c(0,Inf), c(-Inf,Inf))
  pt$trunc <- c(max(pt$trunc[1], support[1]), min(pt$trunc[2], support[2]))
  if (pt$trunc[1] < min(func.true) || pt$trunc[2] > max(func.true))
    stop("Time prior truncation must lie within func.true; PCA extrapolation is not supported")
  grams <- pca_time_grams(dat1, dat2, func.true, pt)
  # Every component pair must be integrated under the same input measure.
  px <- bass_native_prior(mod1$mod.list[[1]], px)
  list1 <- c(list(bass_constant_component(mod1$mod.list[[1]])), mod1$mod.list)
  list2 <- c(list(bass_constant_component(mod2$mod.list[[1]])), mod2$mod.list)
  res <- rep(list(matrix(0, p+1L, p+1L)), nrow(pairs))
  at <- function(x, r) if (nrow(pairs) == 1L) x else x[[r]]
  for (k in seq_along(list1)) for (l in seq_along(list2)) {
    obj <- bass_cross_moments(list1[[k]], list2[[l]], px, pairs,
                              use_native_scale=use_native_scale, verbose=verbose)
    for (r in seq_len(nrow(pairs))) {
      res[[r]][seq_len(p), seq_len(p)] <- res[[r]][seq_len(p), seq_len(p)] + grams$ff[k,l]*at(obj$Cfg,r)
      res[[r]][p+1L, seq_len(p)] <- res[[r]][p+1L, seq_len(p)] + grams$df[k,l]*at(obj$Lfg,r)
      res[[r]][seq_len(p), p+1L] <- res[[r]][seq_len(p), p+1L] + grams$fd[k,l]*at(obj$Lgf,r)
      res[[r]][p+1L, p+1L] <- res[[r]][p+1L, p+1L] + grams$dd[k,l]*at(obj$lfg,r)
    }
  }
  if (!use_native_scale) {
    scale <- c(rep(1, p), diff(range(func.true)))
    res <- lapply(res, function(C) C*outer(scale, scale))
  }
  if (length(res) == 1L) res[[1L]] else res
}
