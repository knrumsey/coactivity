#' Estimate the Constantine Matrix with BASS
#'
#' Closed form estimator of the C matrix using a BASS model
#'
#' @param mod a fitted BASS model. The output of the bass() or bassPCA() functions.
#' @param prior a list, like one returned by the \code{build_prior()} function. See the documentation for details.
#' @param mcmc.use a vector of indices telling which mcmc draws to use
#' @param use_native_scale logical (default `FALSE`). Determines the scale of the inputs for computing the \( C \)-matrix. When `TRUE`, the \( C \)-matrix is computed on the original (native) scale of the input variables. When `FALSE`, the \( C \)-matrix corresponds to the inputs normalized to the \([0, 1]\) range, as used internally by BASS. This also affects derived quantities, such as activity scores..
#' @param func.use a vector indicating which values of the functional variable to compute C for, if applicable
#' @param func.true An optional vector of values for the functional variable in bassPCA. Should have length equal to nrow(bassPCA$dat$basis).
#' @param pca_method The supported method is 2 (the default): convert the PCA expansion to a scalar BASS model at each time.
#' @param verbose logical; should progress be displayed?
#' @return A list representing the posterior distribution of the Constantine matrix.
#' @details The C matrices are computed using inputs which are scaled to (0, 1). The \code{use_native_scale} flag indicates whether the C matrix should be transformed to the native space before returning.
#'
#' The \code{func.use} argument is used only if \code{mod} is fit to functional response data (using \code{bass()} with \code{xx.func} specified or by using \code{bassPCA}). In the latter case, the functional input is assumed to be between 0 and 1.
#'
#' For bassBasis models, \code{pca_method=2} is supported. The default time grid includes the basis grid endpoints, or uses \code{func.true} when supplied. Analytic moments require degree-one splines and continuous inputs; Monte Carlo methods support higher spline degrees.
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
C_bass <- function(mod, prior=NULL, mcmc.use=NULL, use_native_scale=FALSE, func.use=NULL, func.true=NULL, pca_method=2, verbose=FALSE){
  if(inherits(mod, "list")){
    nmods <- length(mod)
    res <- list()
    for(i in seq_len(nmods)){
      res[[i]] <- C_bass(mod[[i]], prior=prior, mcmc.use=mcmc.use, use_native_scale=use_native_scale,
                         func.use=func.use[i], func.true=func.true, pca_method=pca_method, verbose=verbose)
    }
    return(res)
  }
  if("bass" %in% class(mod)){
    if(mod$func){
      if(is.null(func.use)){
        func.use <- mod$xx.func
      }
      # Convert to univariate bass models
      mod_t <- bassfunc2bass_fixed_t(mod, func.use, verbose)
      if(length(func.use) > 1){
        res <- list()
        for(i in seq_along(func.use)){
          res[[i]] <- C_bass_univariate(mod_t[[i]], prior, mcmc.use, use_native_scale, verbose)
        }
      }else{
        res <- C_bass_univariate(mod_t, prior, mcmc.use, use_native_scale, verbose)
      }
      return(res)
    }else{
      res <- C_bass_univariate(mod, prior, mcmc.use, use_native_scale, verbose)
      return(res)
    }
  }else if("bassBasis" %in% class(mod)){
    if (!identical(pca_method, 2) && !identical(pca_method, 2L)) stop("Only pca_method=2 is supported")
    C_bass_pca_v2(mod, prior, mcmc.use, func.use, func.true, use_native_scale, verbose)

  }else{
    stop("mod should be a fitted bass model")
  }
}


get_u <- function(t, U, k){
  return(approx(seq(0,1,length.out=nrow(U)),
         U[,k],
         t)$y)
}

C_bass_pca_v1 <- function(mod, prior, mcmc.use, func.use, func.true, use_native_scale, verbose){
  stop("Only pca_method=2 is supported")
}

C_bass_pca_v2 <- function(mod, prior, mcmc.use, func.use, func.true, use_native_scale, verbose){
  mod_list <- mod$mod.list
  K <- mod$dat$n.pc
  U <- mod$dat$basis
  nt <- nrow(U)

  if(is.null(func.use)){
    func.use <- if (is.null(func.true)) seq(0, 1, length.out=nt) else func.true
  }
  # Convert models
  mod_u_list <- bassPCA2bass_fixed_t(mod, func.use, func.true)

  res <- list()
  cnt <- 1
  for(t_val in func.use){
    # Convert linear combination to bass
    mod_curr <- if (length(func.use) == 1L) mod_u_list else mod_u_list[[cnt]]
    res[[cnt]] <- C_bass_univariate(mod_curr, prior, mcmc.use, use_native_scale, verbose)
    cnt <- cnt + 1
  }

  if(length(func.use) == 1){
    return(res[[1]])
  }else{
    return(res)
  }
}


C_bass_univariate <- function(mod, prior = NULL, mcmc.use=NULL, use_native_scale=FALSE, verbose=TRUE){
  if (isTRUE(mod$func)) mod <- bassfunc2bass(mod)
  draws <- bass_draws(mcmc.use, mod)
  res <- bass_cross_moments(mod, mod, prior, draws, use_native_scale, moments=FALSE, verbose=verbose)
  if (is.list(res)) { names(res) <- NULL; class(res) <- "ConstantineMatrix" }
  res
}

XI_FUNC <- function(pow, a, b, prior){
  if (is.null(prior$.truncation_mass)) prior <- prepare_truncated_prior(prior)
  astar <- max(a, prior$trunc[1])
  bstar <- min(b, prior$trunc[2])
  if (bstar <= astar) return(0)
  active <- which(prior$.component_mass > 0 & prior$weights > 0)
  moments <- prior_raw_moment(pow, astar, bstar, prior, active)
  sum(prior$weights[active] * moments) / prior$.truncation_mass
}

XI_FUNC_TNORM <- function(pow, a, b, prior, ell){
  XI_FUNC_TNORM_SVW(pow, a, b, prior, ell)
}

XI_FUNC_TNORM_SVW <- function(pow, a, b, prior, ell){
  prior$dist <- "normal"
  prior_conditional_moment(pow, a, b, prior, ell)
}

XI_FUNC_UNIF <- function(pow, a, b, prior, ell){
  prior$dist <- "uniform"
  prior_conditional_moment(pow, a, b, prior, ell)
}

XI_FUNC_BETA <- function(pow, a, b, prior, ell){
  prior$dist <- "beta"
  prior_conditional_moment(pow, a, b, prior, ell)
}

XI_FUNC_GAMMA <- function(pow, a, b, prior, ell){
  prior$dist <- "gamma"
  prior_conditional_moment(pow, a, b, prior, ell)
}
