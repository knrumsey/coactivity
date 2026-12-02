#' Estimate the Augmented Constantine Matrix
#'
#' Closed form estimator of the C_aug matrix using a functional BASS model
#'
#' @param mod a fitted (functional) BASS model. The output of the bass() or bassPCA() functions.
#' @param prior Independent marginal priors in native coordinates. For PCA models, supply the input marginals followed by one time marginal. Defaults to uniform distributions over the training input ranges and functional grid.
#' @param mcmc.use a vector of indices telling which mcmc draws to use
#' @param use_native_scale logical (default `FALSE`). Determines the scale of the inputs for computing the \( C \)-matrix. When `TRUE`, the \( C \)-matrix is computed on the original (native) scale of the input variables. When `FALSE`, the \( C \)-matrix corresponds to the inputs normalized to the \([0, 1]\) range, as used internally by BASS. This also affects derived quantities, such as activity scores..
#' @param func.true A strictly increasing native time grid for a bassBasis model, with one value per basis row and at least two points. Defaults to equally spaced values on [0, 1].
#' @param verbose logical; should progress be displayed?
#' @return A list representing the posterior distribution of the Constantine matrix.
#' @details The posterior distribution of the augmented C matrix. Note that mod must be a functional bass model; either a \code{bass()} call with \code{xx.func} specified, or an object of class \code{bassBasis} such as the output of a \code{bassPCA()} call.
#'
#' For PCA models, the reconstructed response is the time-varying mean plus the
#' time-varying response scale times the basis expansion. All intercept, mean,
#' and scale terms are included. Basis weights, response means and response
#' scales are interpolated linearly, consistently with \code{bassPCA2bass_fixed_t}.
#' Products and time derivatives of this reconstruction are integrated interval
#' by interval. Uniform time priors use exact polynomial integration; other
#' supported continuous priors use numerical integration, conditioned on their
#' truncation bounds. The time prior must be supported within the supplied grid.
#' Both PCA models must use that grid in a cross calculation.
#'
#' With \code{use_native_scale=FALSE}, time derivatives are with respect to time
#' normalized over the full functional grid, just as input derivatives use the
#' normalized training ranges. With \code{TRUE}, all derivatives use native units.
#' Scalar component moments require continuous inputs and degree-one splines.
#' @examples
#' # FRIEDMAN FUNCTION
#' # First input is treated as functional
#' # Use p=5, so there is one inert variable
#' f <- function(x, t) {
#'   10 * sin(pi * t * x[1]) + 20 * (x[2] - 0.5)^2 + 10 * x[3] + 5 * x[4]
#' }
#'
#' # ===========================================
#' #        GENERATE DATA
#' # ===========================================
#' XX <- lhs::randomLHS(500, 5)
#' y1 <- apply(XX, 1, f, t = 0.5)
#' xfunc <- seq(0, 1, length.out = 20)
#' yfunc <- t(apply(XX, 1, f, t = xfunc))
#'
#' @export
C_aug_bass <- function(mod, prior=NULL, mcmc.use=NULL, use_native_scale=FALSE, func.true=NULL, verbose=FALSE){
  if (inherits(mod, "bass")) {
    if (!isTRUE(mod$func)) stop("mod must be a functional BASS model")
    return(C_bass(bassfunc2bass(mod), prior=prior, mcmc.use=mcmc.use,
                  use_native_scale=use_native_scale, verbose=verbose))
  }
  if (!inherits(mod, "bassBasis")) stop("mod must be a functional BASS model")
  mcmc.use <- bass_draws(mcmc.use, mod)
  pca_augmented_moments(mod, mod, prior, mcmc.use, use_native_scale, func.true, verbose)
}

Cfg_aug_bass_univariate <- function(mod1, mod2, prior=NULL, mcmc.use=NULL, verbose=FALSE){
  bass_cross_moments(mod1, mod2, prior, mcmc.use, moments=TRUE, verbose=verbose)
}

compute_derivative <- function(u, t) {
  if (length(u) != length(t) || length(t) < 2L || any(!is.finite(t)) ||
      is.unsorted(t, strictly=TRUE)) stop("Derivatives require at least two strictly increasing time points")
  n <- length(t)
  slopes <- diff(u)/diff(t)
  if (n == 2L) return(rep(slopes, 2L))
  # Unequal-spacing, three-point derivative, with one-sided endpoints.
  h0 <- diff(t)[-length(slopes)]
  h1 <- diff(t)[-1L]
  c(slopes[1], (h1*slopes[-length(slopes)] + h0*slopes[-1L])/(h0+h1), slopes[n-1L])
}

trapezoidal <- function(t, f) {
  sum(diff(t) * (f[-1L] + f[-length(f)]) / 2)
}

list_multiply <- function(a, lst) {
  if (is.list(lst)) lapply(lst, function(x) a*x) else a*lst
}
