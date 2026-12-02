#' Expected gradient with BASS
#'
#' Closed form estimator of the expected value of the gradient of a function
#'
#' @param mod a fitted BASS model. The output of the bass() or bassPCA() functions.
#' @param prior a list, like one returned by the \code{build_prior()} function. See the documentation for details.
#' @param mcmc.use a vector of indices telling which mcmc draws to use
#' @param use_native_scale logical (default `FALSE`). Determines the scale of the inputs for computing the \( C \)-matrix. When `TRUE`, the \( C \)-matrix is computed on the original (native) scale of the input variables. When `FALSE`, the \( C \)-matrix corresponds to the inputs normalized to the \([0, 1]\) range, as used internally by BASS. This also affects derived quantities, such as activity scores..
#' @param func.use a vector indicating which values of the functional variable to compute C for, if applicable
#' @param verbose Doesn't do anything currently.
#' @return A list representing the posterior distribution of the Constantine matrix.
#' @details Returns the expected value of the gradient of a BASS model.The \code{use_native_scale} flag indicates whether the C matrix should be transformed to the native space before returning.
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
#' mod <- bass(XX, y1)
#' Z <- Z_bass(mod)
#' @export
Z_bass <- function(mod, prior=NULL, mcmc.use=NULL, use_native_scale=FALSE, func.use=NULL, verbose=FALSE){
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
          res[[i]] <- Z_bass_univariate(mod_t[[i]], prior, mcmc.use, use_native_scale)
        }
      }else{
        res <- Z_bass_univariate(mod_t, prior, mcmc.use, use_native_scale)
      }
      return(res)
    }else{
      res <- Z_bass_univariate(mod, prior, mcmc.use, use_native_scale)
      return(res)
    }
  }else if("bassBasis" %in% class(mod)){
    if(is.null(func.use)){
      func.use <- seq(0, 1, length.out=nrow(mod$dat$basis))
    }
    # Convert to univariate bass models
    mod_t <- bassPCA2bass_fixed_t(mod, func.use)
    if(length(func.use) > 1){
      res <- list()
      for(i in seq_along(func.use)){
        res[[i]] <- Z_bass_univariate(mod_t[[i]], prior, mcmc.use, use_native_scale)
      }
    }else{
      res <- Z_bass_univariate(mod_t, prior, mcmc.use, use_native_scale)
    }
      return(res)
  }else{
    stop("mod should be a fitted bass model")
  }
}




Z_bass_univariate <- function(mod, prior = NULL, mcmc.use=NULL, use_native_scale=FALSE){
  bass_first_moments(mod, prior, mcmc.use, gradient=TRUE, use_native_scale=use_native_scale)
}
