#' Build Input Priors
#'
#' Build independent marginal priors for `C_bass`, `Cfg_bass` and related functions.
#'
#' @param dist A vector of length p, or a p-by-K matrix for mixtures, with inputs
#'   in rows and mixture components in columns. Valid entries are "uniform",
#'   "normal", "beta" and "gamma". Components of a marginal must use one family.
#' @param lower,upper Lower and upper truncation bounds, supplied as scalars or
#'   p-vectors. Uniform priors require finite bounds; when both are omitted,
#'   their bounds are taken from the fitted model.
#' @param mu,sigma Means and standard deviations for normal priors.
#' @param shape1,shape2 Shape parameters for beta priors.
#' @param shape,scale Shape and scale parameters for gamma priors.
#' @param weights Nonnegative mixture weights, normalized for each input.
#'   A K-vector is shared across inputs; a p-by-K matrix specifies separate weights.
#' @param ... Additional arguments.
#' @return A list with one marginal per input, for use as a prior in coactivity.
#' @details Distribution parameters can be scalars, vectors of values per input,
#'   or p-by-K matrices. A K-vector is also accepted for shared component parameters
#'   when K differs from p; use a matrix to avoid ambiguity. Truncation bounds are
#'   shared by all components of a marginal. Zero-weight components are omitted,
#'   so their parameters may be NA.
#' @examples
#' # Uniform priors for five inputs
#' build_prior(rep("uniform", 5), lower = 0, upper = 1)
#'
#' # Truncated normals with different means for each input
#' build_prior(rep("normal", 5), lower = 0, upper = 1,
#'             mu = c(0.4, 0.5, 0.3, 0.7, 0.5), sigma = 0.1)
#'
#' # Normal mixtures for four inputs (unused components can have NA parameters)
#' mu_mat <- matrix(c(0.4, 0.5, NA,
#'                    0.5, NA, NA,
#'                    0.25, 0.5, 0.75,
#'                    0.4, 0.5, 0.8), ncol = 3, byrow = TRUE)
#' weights_mat <- matrix(c(2, 3, 0,
#'                         1, 0, 0,
#'                         1, 1, 1,
#'                         1, 1, 10), ncol = 3, byrow = TRUE)
#' build_prior(matrix("normal", nrow = 4, ncol = 3),
#'             mu = mu_mat, sigma = 0.1, weights = weights_mat)
#'
#' build_prior("gamma", lower = 0, upper = 1, shape = 2, scale = 0.2)
#' @export
build_prior <- function(dist, lower = -Inf, upper = Inf,
                        mu = NULL, sigma = NULL,
                        shape1 = NULL, shape2 = NULL,
                        shape = NULL, scale = NULL,
                        weights = NULL, ...) {
  dots <- list(...)

  # Older positional calls used (dist, trunc, mean, sd, ...). A two-column
  # matrix (or NULL) in the second position distinguishes that signature.
  call_args <- as.list(sys.call())[-1L]
  if (!missing(lower) && !any(names(call_args) == "lower") &&
      (is.null(lower) || (is.matrix(lower) && ncol(lower) == 2L))) {
    indexed_call <- sys.call()
    for (i in seq_along(call_args)) indexed_call[[i + 1L]] <- i
    matched <- as.list(match.call(definition = build_prior, call = indexed_call))[-1L]
    values <- vector("list", length(call_args))
    for (name in names(matched)) {
      value <- if (name %in% names(dots)) dots[[name]] else get(name, inherits = FALSE)
      values[matched[[name]]] <- list(value)
    }
    names(values) <- names(call_args)
    legacy <- function(dist, trunc = NULL, mean = NULL, sd = NULL,
                       shape1 = NULL, shape2 = NULL, shape = NULL, scale = NULL) {
      build_prior(dist, mu = mean, sigma = sd, shape1 = shape1, shape2 = shape2,
                  shape = shape, scale = scale, trunc = trunc)
    }
    return(do.call(legacy, values))
  }

  if (length(dots) && (is.null(names(dots)) || any(names(dots) == "") ||
      anyDuplicated(names(dots)) || any(!names(dots) %in% c("mean", "sd", "trunc")))) {
    stop("Unrecognized or duplicated arguments in ...")
  }
  resolve_alias <- function(value, alias, name) {
    if (!is.null(value) && !is.null(alias) &&
        !isTRUE(all.equal(value, alias, check.attributes = FALSE))) {
      stop("Conflicting values for ", name)
    }
    if (is.null(value)) alias else value
  }
  mu <- resolve_alias(mu, dots$mean, "mu and mean")
  sigma <- resolve_alias(sigma, dots$sd, "sigma and sd")

  if (!is.character(dist) || !length(dist) ||
      (!is.null(dim(dist)) && length(dim(dist)) != 2L)) {
    stop("dist must be a nonempty character vector or matrix")
  }
  if (is.null(dim(dist))) dist <- matrix(dist, ncol = 1L)
  p <- nrow(dist)
  K <- ncol(dist)

  expand <- function(x, name, components = FALSE, bounds = FALSE) {
    if (is.null(x)) return(NULL)
    nc <- if (bounds) 1L else K
    if (!is.numeric(x) || !length(x)) stop(name, " must be numeric")
    if (!is.null(dim(x))) {
      if (!identical(dim(x), c(p, nc))) stop(name, " has incorrect matrix dimensions")
      return(x)
    }
    if (length(x) == 1L) return(matrix(x, p, nc))
    if (!bounds && length(x) == K && (components || K != p)) {
      return(matrix(rep(x, each = p), p, K))
    }
    # Retain the older per-input vector recycling convention.
    if (length(x) <= p) return(matrix(rep_len(x, p), p, nc))
    stop(name, " has incompatible length; use a matrix with one row per input")
  }

  default_bounds <- missing(lower) && missing(upper)
  # Preserve the implicit model-range truncation of historical named calls.
  omit_bounds <- default_bounds && any(c("mean", "sd") %in% names(dots))
  if ("trunc" %in% names(dots)) {
    if (!missing(lower) || !missing(upper)) stop("Supply trunc or lower/upper, not both")
    if (is.null(dots$trunc)) {
      omit_bounds <- TRUE
    } else {
      omit_bounds <- FALSE
      trunc <- dots$trunc
      if (is.numeric(trunc) && is.null(dim(trunc)) && length(trunc) == 2L) {
        trunc <- matrix(trunc, nrow = 1L)
      }
      if (!is.matrix(trunc) || !is.numeric(trunc) || ncol(trunc) != 2L || !nrow(trunc)) {
        stop("trunc must have two columns")
      }
      rows <- rep_len(seq_len(nrow(trunc)), p)
      lower <- trunc[rows, 1L]
      upper <- trunc[rows, 2L]
    }
  }
  lower <- expand(lower, "lower", bounds = TRUE)
  upper <- expand(upper, "upper", bounds = TRUE)
  parameters <- list(mean = mu, sd = sigma, shape1 = shape1, shape2 = shape2,
                     shape = shape, scale = scale)
  parameters <- Map(expand, parameters, names(parameters))
  weights <- if (is.null(weights)) matrix(1, p, K) else expand(weights, "weights", components = TRUE)

  lapply(seq_len(p), function(i) {
    pr <- list(dist = dist[i, ], weights = weights[i, ])
    default_uniform <- default_bounds && !"trunc" %in% names(dots) &&
      all(dist[i, ] %in% c("uniform", "unif"))
    if (!omit_bounds && !default_uniform) pr$trunc <- c(lower[i], upper[i])
    for (name in names(parameters)) {
      if (!is.null(parameters[[name]])) pr[[name]] <- parameters[[name]][i, ]
    }
    pr <- normalize_prior_component(pr)
    pr$weights <- pr$weights / sum(pr$weights)
    # Keep row-matrix parameter access working for callers of the current API.
    for (name in intersect(names(pr), c("mean", "sd", "mu", "sigma", "shape1",
                                       "shape2", "shape", "scale", "rate", "weights"))) {
      pr[[name]] <- matrix(pr[[name]], nrow = 1L)
    }
    pr
  })
}

# Canonicalize both generations of stored priors at consumer boundaries.
# mean/sd and shape/rate are authoritative after analytic coordinate transforms.
normalize_prior_component <- function(prior) {
  if (!is.list(prior) || !is.character(prior$dist) || !length(prior$dist)) {
    stop("Each marginal must specify a distribution")
  }
  dists <- as.vector(prior$dist)
  dists[dists == "norm" & !is.na(dists)] <- "normal"
  dists[dists == "unif" & !is.na(dists)] <- "uniform"
  active <- if (length(prior$weights) == length(dists)) prior$weights != 0 else rep(TRUE, length(dists))
  families <- unique(dists[which(active)])
  if (length(families) != 1L || is.na(families) ||
      !families %in% c("uniform", "normal", "beta", "gamma")) {
    stop("Each marginal must use one supported distribution family")
  }
  family <- families[[1L]]
  required <- switch(family, uniform = character(), normal = c("mean", "sd"),
                     beta = c("shape1", "shape2"), gamma = c("shape", "rate"))
  if (is.null(prior$mean)) prior$mean <- prior$mu
  if (is.null(prior$sd)) prior$sd <- prior$sigma
  if (family == "gamma") {
    # Historical analytic priors called the shape 'scale' and supplied a rate.
    if (is.null(prior$shape) && !is.null(prior$rate)) prior$shape <- prior$scale
    if (is.null(prior$rate) && !is.null(prior$scale)) prior$rate <- 1 / prior$scale
  }
  K <- max(length(dists), length(prior$weights), lengths(prior[required]))
  expand <- function(x, name) {
    if (!is.numeric(x) || !length(x) || !length(x) %in% c(1L, K)) {
      stop(name, " must supply one value or one value per component")
    }
    rep_len(as.vector(x), K)
  }
  weights <- if (is.null(prior$weights)) rep(1 / K, K) else expand(prior$weights, "weights")
  if (any(!is.finite(weights) | weights < 0) || !is.finite(sum(weights)) || sum(weights) <= 0) {
    stop("weights must be finite, nonnegative and have positive sum")
  }
  if (!length(dists) %in% c(1L, K)) stop("dist has incompatible component count")
  keep <- weights > 0
  prior$dist <- family
  prior$weights <- weights[keep]
  for (name in required) {
    value <- expand(prior[[name]], name)[keep]
    if (any(!is.finite(value)) || (name != "mean" && any(value <= 0))) {
      stop(name, " must be finite", if (name != "mean") " and positive")
    }
    prior[[name]] <- value
  }
  # Discard parameters belonging to other families (often supplied as NA).
  for (name in setdiff(c("mean", "sd", "mu", "sigma", "shape1", "shape2",
                          "shape", "scale", "rate"), required)) prior[[name]] <- NULL
  if (family == "normal") {
    prior$mu <- prior$mean
    prior$sigma <- prior$sd
  }
  if (family == "gamma") prior$scale <- 1 / prior$rate
  if (!is.null(prior$trunc)) {
    bounds <- prior$trunc
    if (!is.numeric(bounds) || length(bounds) != 2L || anyNA(bounds) || bounds[1] >= bounds[2]) {
      stop("Truncation bounds must be an ordered numeric pair")
    }
    if (family == "uniform" && any(!is.finite(bounds))) stop("Uniform bounds must be finite")
    if ((family == "beta" && (bounds[2] <= 0 || bounds[1] >= 1)) ||
        (family == "gamma" && bounds[2] <= 0)) stop("Truncation excludes the distribution support")
  }
  prior
}

get_prior_generator <- function(obj) {
  obj <- lapply(obj, normalize_prior_component)
  for (pr in obj) {
    if (pr$dist == "uniform" && is.null(pr$trunc)) stop("Uniform sampling requires finite bounds")
  }
  function() {
    vapply(obj, function(pr) {
      K <- length(pr$weights)
      comp <- if (K == 1L) 1L else sample.int(K, size = 1L, prob = pr$weights)
      bounds <- if (is.null(pr$trunc)) c(-Inf, Inf) else pr$trunc
      repeat {
        val <- switch(pr$dist,
                      uniform = runif(1,
                        min = if (is.null(pr$lower)) bounds[1] else pr$lower,
                        max = if (is.null(pr$upper)) bounds[2] else pr$upper),
                      normal = rnorm(1, mean = pr$mean[comp], sd = pr$sd[comp]),
                      beta = rbeta(1, shape1 = pr$shape1[comp], shape2 = pr$shape2[comp]),
                      gamma = rgamma(1, shape = pr$shape[comp], rate = pr$rate[comp]))
        if (val >= bounds[1] && val <= bounds[2]) return(val)
      }
    }, numeric(1), USE.NAMES = FALSE)
  }
}
