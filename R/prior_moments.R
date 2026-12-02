# Probability of (a, b), using the survival function in the right tail to
# avoid subtracting two CDF values rounded to one. Parameters may be vectors.
prior_interval_probability <- function(cdf, a, b, ...) {
  lower <- cdf(a, ...)
  mass <- cdf(b, ...) - lower
  right_tail <- lower > 0.5
  if (any(right_tail)) {
    survival_mass <- cdf(a, ..., lower.tail = FALSE) - cdf(b, ..., lower.tail = FALSE)
    mass[right_tail] <- survival_mass[right_tail]
  }
  mass
}

# Unnormalized integrals of x^pow against each original mixture component.
# Conditioning is done once, with the mass of the entire mixture.
prior_raw_moment <- function(pow, a, b, prior, ell = seq_along(prior$weights)) {
  if (!pow %in% 0:2) stop("Only moment orders 0, 1 and 2 are supported")
  if (b <= a) return(rep(0, length(ell)))
  switch(prior$dist,
    uniform = {
      a <- max(a, prior$trunc[1])
      b <- min(b, prior$trunc[2])
      value <- if (b <= a) 0 else
        (b^(pow + 1) - a^(pow + 1)) / ((prior$trunc[2] - prior$trunc[1]) * (pow + 1))
      rep(value, length(ell))
    },
    normal = {
      mu <- prior$mean[ell]
      sigma <- prior$sd[ell]
      aa <- (a - mu) / sigma
      bb <- (b - mu) / sigma
      z0 <- prior_interval_probability(pnorm, aa, bb)
      if (pow == 0) return(z0)
      z1 <- dnorm(aa) - dnorm(bb)
      if (pow == 1) return(mu * z0 + sigma * z1)
      # lim z*phi(z) = 0 at either infinity.
      a_phi <- b_phi <- rep(0, length(ell))
      finite_a <- is.finite(aa)
      finite_b <- is.finite(bb)
      a_phi[finite_a] <- aa[finite_a] * dnorm(aa[finite_a])
      b_phi[finite_b] <- bb[finite_b] * dnorm(bb[finite_b])
      z2 <- z0 + a_phi - b_phi
      mu^2 * z0 + 2 * mu * sigma * z1 + sigma^2 * z2
    },
    beta = {
      alpha <- prior$shape1[ell]
      beta <- prior$shape2[ell]
      multiplier <- exp(lbeta(alpha + pow, beta) - lbeta(alpha, beta))
      multiplier * prior_interval_probability(pbeta, a, b, shape1 = alpha + pow, shape2 = beta)
    },
    gamma = {
      alpha <- if (is.null(prior$shape)) prior$scale[ell] else prior$shape[ell]
      rate <- prior$rate[ell]
      multiplier <- exp(lgamma(alpha + pow) - lgamma(alpha) - pow * log(rate))
      multiplier * prior_interval_probability(pgamma, a, b, shape = alpha + pow, rate = rate)
    },
    stop("Unsupported prior distribution")
  )
}

# Cache normalizers after any coordinate transformation. Original mixture
# weights remain unchanged; conditional component weights are w_k*z_k/sum(w*z).
prepare_truncated_prior <- function(prior) {
  prior <- normalize_prior_component(prior)
  if (is.null(prior$trunc)) {
    if (prior$dist == "uniform") stop("Uniform sampling requires finite bounds")
    prior$trunc <- c(-Inf, Inf)
  }
  prior$weights <- prior$weights / sum(prior$weights)
  mass <- prior_raw_moment(0, prior$trunc[1], prior$trunc[2], prior)
  normalizer <- sum(prior$weights * mass)
  if (any(!is.finite(mass) | mass < 0) || !is.finite(normalizer) || normalizer <= 0) {
    stop("Truncation has zero or numerically unresolved probability mass")
  }
  prior$.component_mass <- mass
  prior$.truncation_mass <- normalizer
  prior
}

# Retain the component-helper interface for callers using individual moments.
prior_conditional_moment <- function(pow, a, b, prior, ell) {
  bounds <- if (is.null(prior$trunc)) c(-Inf, Inf) else prior$trunc
  mass <- prior_raw_moment(0, bounds[1], bounds[2], prior, ell)
  if (any(!is.finite(mass) | mass <= 0)) {
    stop("Truncation has zero or numerically unresolved probability mass")
  }
  prior_raw_moment(pow, max(a, bounds[1]), min(b, bounds[2]), prior, ell) / mass
}

# Inverse-CDF sampling avoids unbounded rejection loops for narrow/tail bounds.
# Keep the ordinary RNGs when the component is untruncated.
draw_prior_component <- function(prior, ell) {
  lower <- prior$trunc[1]
  upper <- prior$trunc[2]
  if (prior$dist == "uniform") {
    # Preserve the sampler's optional legacy support fields.
    if (!is.null(prior$lower)) lower <- max(lower, prior$lower)
    if (!is.null(prior$upper)) upper <- min(upper, prior$upper)
    if (lower >= upper) stop("Truncation excludes the uniform sampling support")
    return(runif(1, lower, upper))
  }
  full_support <- switch(prior$dist,
    normal = lower == -Inf && upper == Inf,
    beta = lower <= 0 && upper >= 1,
    gamma = lower <= 0 && upper == Inf
  )
  if (full_support) {
    return(switch(prior$dist,
      normal = rnorm(1, prior$mean[ell], prior$sd[ell]),
      beta = rbeta(1, prior$shape1[ell], prior$shape2[ell]),
      gamma = rgamma(1, shape = prior$shape[ell], rate = prior$rate[ell])
    ))
  }
  parameters <- switch(prior$dist,
    normal = list(mean = prior$mean[ell], sd = prior$sd[ell]),
    beta = list(shape1 = prior$shape1[ell], shape2 = prior$shape2[ell]),
    gamma = list(shape = prior$shape[ell], rate = prior$rate[ell])
  )
  cdf <- switch(prior$dist, normal = pnorm, beta = pbeta, gamma = pgamma)
  quantile <- switch(prior$dist, normal = qnorm, beta = qbeta, gamma = qgamma)
  lower_tail <- do.call(cdf, c(list(q = lower), parameters)) <= 0.5
  probabilities <- do.call(cdf, c(list(q = c(lower, upper), lower.tail = lower_tail), parameters))
  probability <- runif(1, min(probabilities), max(probabilities))
  do.call(quantile, c(list(p = probability, lower.tail = lower_tail), parameters))
}
