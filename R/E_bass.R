#' Expected value of a BASS model
#'
#' Closed form estimator of the expected value of a BASS function
#'
#' @param mod a fitted BASS model. The output of the bass() or bassPCA() functions.
#' @param prior a list, like one returned by the \code{build_prior()} function. See the documentation for details.
#' @param mcmc.use a vector of indices telling which mcmc draws to use
#' @param func.use a vector indicating which values of the functional variable to compute C for, if applicable
#' @param verbose Doesn't do anything currently.
#' @return A list representing the posterior distribution of the Constantine matrix.
#' @details Returns the expected value of a BASS model.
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
#' E <- E_bass(mod)
#' @export
E_bass <- function(mod, prior=NULL, mcmc.use=NULL, func.use=NULL, verbose=FALSE){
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
          res[[i]] <- E_bass_univariate(mod_t[[i]], prior, mcmc.use)
        }
      }else{
        res <- E_bass_univariate(mod_t, prior, mcmc.use)
      }
      return(res)
    }else{
      res <- E_bass_univariate(mod, prior, mcmc.use)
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
        res[[i]] <- E_bass_univariate(mod_t[[i]], prior, mcmc.use)
      }
    }else{
      res <- E_bass_univariate(mod_t, prior, mcmc.use)
    }
    return(res)
  }else{
    stop("mod should be a fitted bass model")
  }
}




E_bass_univariate <- function(mod, prior = NULL, mcmc.use=NULL){
  bass_first_moments(mod, prior, mcmc.use)
}
