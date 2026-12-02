#' Estimate the Co-Zahm Matrix with BASS
#'
#' Closed form estimator of the Co-Zahm matrix using a BASS model
#'
#' @param mod1 a fitted functional BASS model, or a list of univariate bass models for function 1.
#' @param mod2 a fitted functional BASS model, or a list of univariate bass models for function 2.
#' @param prior a list, like one returned by the \code{build_prior()} function. See the documentation for details.
#' @param prior_func A continuous time density function, combined with trapezoidal interval weights, or a vector of discrete masses matching \code{func.use}. Weights are normalized to sum to one. The default is uniform over the supplied time grid.
#' @param mcmc.use a vector of indices telling which mcmc draws to use
#' @param use_native_scale logical (default `FALSE`). Determines the scale of the inputs for computing the \( C \)-matrix. When `TRUE`, the \( C \)-matrix is computed on the original (native) scale of the input variables. When `FALSE`, the \( C \)-matrix corresponds to the inputs normalized to the \([0, 1]\) range, as used internally by BASS. This also affects derived quantities, such as activity scores..
#' @param func.use a vector indicating which values of the functional variable to compute C for, if applicable
#' @param func.true An optional vector of values for the functional variable in bassPCA. Should have length equal to nrow(bassPCA$dat$basis).
#' @param pca_method The supported method is 2 (the default): convert the PCA expansion to a scalar BASS model at each time.
#' @param verbose logical; should progress be displayed?
#' @return A list representing the posterior distribution of the Constantine matrix.
#' @details The K matrix is C(t) integrated over t with respect to a prior rho_t. In practice, this is equivalent to the Zahm matrix for multivariate response with a diagonal R.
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
#' Xtest <- lhs::randomLHS(100, 5)
#' ytest <- apply(Xtest, 1, f, t = 0.5)
#'
#' # ===========================================
#' #        CASE 1: Univariate BASS
#' # ===========================================
#' mod1 <- bass(XX, y1)
#' C1 <- C_bass(mod1)
#'
#' # ===========================================
#' #      CASE 2: Augmented BASS (fixed t)
#' # ===========================================
#' mod2_full <- bass(XX, yfunc, xx.func = xfunc)
#' mod2 <- bassfunc2bass_fixed_t(mod2_full, 0.5)
#' C2 <- C_bass(mod2)
#' C2b <- C_bass(mod2_full, func.use=0.5)
#'
#' # ===========================================
#' #      CASE 3: PCA BASS (fixed t)
#' # ===========================================
#' mod3_full <- bassPCA(XX, yfunc)
#' mod3 <- bassPCA2bass_fixed_t(mod3_full, 0.5)
#' C3 <- C_bass(mod3)
#' C3b <- C_bass(mod3_full, func.use=0.5)
#'
#' @export
Cfg_agg_bass <- function(mod1, mod2,
                    prior=NULL, prior_func=function(tt) dunif(tt),
                    mcmc.use=NULL, use_native_scale=FALSE, func.use=NULL,
                    func.true=NULL, pca_method=2,
                    verbose=FALSE){
  grid_model <- if (inherits(mod1, "bass") && !isTRUE(mod1$func)) mod2 else mod1
  func.use <- aggregation_grid(grid_model, func.use, func.true)
  weights <- aggregation_weights(func.use, prior_func, missing(prior_func))
  res <- Cfg_bass(mod1, mod2, prior=prior, mcmc.use=mcmc.use,
              use_native_scale=use_native_scale, func.use=func.use, func.true=func.true,
              pca_method=pca_method, verbose=verbose)
  aggregate_matrices(res, weights, list_input=inherits(mod1, "list") || inherits(mod2, "list"))
}


#' Deprecated alias for [Cfg_agg_bass()]
#'
#' @param ... Arguments passed to [Cfg_agg_bass()].
#' @export
Kfg_bass <- function(...) {
  .Deprecated("Cfg_agg_bass")
  Cfg_agg_bass(...)
}
