#' Gradient evaluations of a BASS model
#'
#' This function behaves similarly to the predict.bass method, except that it returns
#' predictions for the gradient of f.
#'
#' @param object A fitted model, output from the bass function
#' @param newdata A matrix of input locations in the original (native) input coordinates at which to evaluate the gradient. The columns should correspond to the same variables used in the \code{bass} function.
#' @param mcmc.use A vector indexing which MCMC iterations to be used.
#' @param smoothing_width When positive, splines are replaced with smooth differentiable alternatives.
#' @param verbose logical; should progress be displayed
#' @export
#' @details Higher spline degrees are differentiated explicitly. With positive smoothing_width, the same smoothed hinge is used for every factor in each tensor-product basis. Categorical inputs are not supported.
#' @return An array of gradient evaluations. First dimension indexes MCMC iteration, second dimension indexes input location, third dimension indexes the input variable. Derivatives are with respect to the native input coordinates.
#' @examples
#' #' # simulate data (Friedman function with first variable as functional)
#' n <- 500
#' p <- 2
#' X <- matrix(runif(n*p), ncol=p)
#' y <- apply(X, 1, duqling::dms_additive)
#' mod <- bass(X, y)
#'
#' Xnew <-  matrix(runif(100*p), ncol=p)
#' gradients <- gradient_bass(mod, Xnew)
#'
#' @export
gradient_bass <- function(object, newdata, mcmc.use=NULL, smoothing_width=0, verbose=FALSE){
  if(is.null(mcmc.use)){
    mcmc.use <- seq_along(object$nbasis)
  }
  validate_bass_calculus(object, analytic=FALSE)
  mcmc.use <- bass_draws(mcmc.use, object)
  if (length(smoothing_width) != 1L || !is.finite(smoothing_width) || smoothing_width < 0)
    stop("smoothing_width must be a finite nonnegative number")
  degree <- if (is.null(object$degree)) 1 else object$degree
  if (length(degree) != 1L || !is.finite(degree) || degree < 1) stop("Invalid spline degree")
  X <- BASS:::scale_range_mat(newdata, object$range.des)
  ranges <- apply(object$range.des, 2, diff)
  n <- nrow(X)
  p <- ncol(X)
  L <- length(mcmc.use)

  grads <- array(0, dim = c(L, n, p))
  for(ell in 1:L){
    if(verbose & (ell %% 100) == 0){
      cat("Starting MCMC iteration", ell, "\n")
    }
    mcmc_iter = mcmc.use[ell]
    model_number = object$model.lookup[mcmc_iter]

    # Number of basis functions
    M <- object$nbasis[mcmc_iter]
    beta <- object$beta[mcmc_iter, 1 + seq_len(M)] # Skip intercept

    # Loop over each basis function
    for(m in seq_len(M)){
      nint <- object$n.int.des[model_number, m]
      signs <- object$signs.des[model_number, m, seq_len(nint)]
      vars <- object$vars.des[model_number, m, seq_len(nint)]
      if (isTRUE(object$wasfunc) || inherits(object, "gbass")) {
        knots <- object$knots.des[model_number, m, seq_len(nint)]
      } else {
        knotInds <- object$knotInd.des[model_number, m, seq_len(nint)]
        knots <- sapply(seq_along(vars), function(i) object$xx.des[knotInds[i], vars[i]])
      }

      # Account for Devin's scaling factors
      normalizers <- (signs + 1)/2 - signs*knots
      if (inherits(object, "gbass") || any(normalizers == 0)) normalizers[] <- 1
      d <- 1/normalizers
      signs <- signs*d

      # Loop only over variables in vars (u_{im} = 1)
      for(j in vars){
        ind <- which(j == vars)
        # Compute derivative only for variable j
        curr <- rep(NA, n)
        for(i in 1:n){
          # Compute h_jm'(x_j)
          #h_prime <- beta[m] * signs[ind] * as.numeric(signs[ind] * (X[i, j] - knots[ind]) > 0)
          z <- signs[ind] * (X[i, j] - knots[ind])
          h_prime <- beta[m] * degree * signs[ind] * d_softplus(z, smoothing_width) *
            softplus(z, smoothing_width)^(degree-1)

          # Compute product of h_km(x_k) for k != j
          vars_left <- vars[-ind]
          signs_left <- signs[-ind]
          knots_left <- knots[-ind]
          res_prod <- 1
          for(k in seq_along(vars_left)){
            jprime <- vars_left[k]
            #res_prod <- res_prod * as.numeric(signs_left[k] * (X[i, jprime] - knots_left[k]) > 0)
            #hinge_val <- signs_left[k] * (X[i, jprime] - knots_left[k])
            #hing_val <- pmax(hinge_val, 0)
            hinge_val <- softplus(signs_left[k] * (X[i, jprime] - knots_left[k]), smoothing_width)^degree
            res_prod  <- res_prod * hinge_val
          }
          curr[i] <- h_prime * res_prod
        }
        grads[ell, , j] <- grads[ell, , j] + curr / ranges[j]
      }
    }
  }
  return(grads)
}


softplus <- function(z, tau = 0) {
  if (tau == 0) {
    pmax(z, 0)
  } else {
    pmax(z, 0) + tau * log1p(exp(-abs(z) / tau))
  }
}

d_softplus <- function(z, tau = 0) {
  if (tau == 0) {
    as.numeric(z > 0)
  } else {
    1 / (1 + exp(-z / tau))
  }
}




