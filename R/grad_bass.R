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
  if (n == 0L) return(grads)

  # Draws with the same basis structure differ only in their coefficients.
  # Keep their requested positions, including duplicates and arbitrary ordering.
  keys <- paste(object$model.lookup[mcmc.use], object$nbasis[mcmc.use], sep=":")
  groups <- split(seq_len(L), match(keys, unique(keys)))
  explicit_knots <- isTRUE(object$wasfunc) || inherits(object, "gbass")
  gbass <- inherits(object, "gbass")
  completed <- 0L

  for (rows in groups) {
    draws <- mcmc.use[rows]
    model_number <- object$model.lookup[draws[1L]]
    M <- object$nbasis[draws[1L]]
    beta <- object$beta[draws, 1 + seq_len(M), drop=FALSE]

    for (m in seq_len(M)) {
      nint <- object$n.int.des[model_number, m]
      if (nint == 0L) next # Constant terms have zero gradient.
      factors <- seq_len(nint)
      signs <- object$signs.des[model_number, m, factors]
      vars <- object$vars.des[model_number, m, factors]
      if (explicit_knots) {
        knots <- object$knots.des[model_number, m, factors]
      } else {
        knotInds <- object$knotInd.des[model_number, m, factors]
        knots <- object$xx.des[cbind(knotInds, vars)]
      }

      normalizers <- (signs + 1)/2 - signs*knots
      if (gbass || any(normalizers == 0)) normalizers[] <- 1
      signs <- signs/normalizers

      # Evaluate each hinge once for all locations, then use the product rule.
      z <- sweep(sweep(X[, vars, drop=FALSE], 2, knots, "-"), 2, signs, "*")
      hinge <- softplus(z, smoothing_width)
      values <- hinge^degree
      derivatives <- sweep(degree * d_softplus(z, smoothing_width) *
                             hinge^(degree-1), 2, signs, "*")

      # Prefix/suffix products avoid division by hinges, which may be zero.
      # Only one basis term is held in memory, not derivatives of all bases.
      left <- matrix(1, n, nint)
      if (nint > 1L) for (k in 2:nint)
        left[, k] <- left[, k-1L] * values[, k-1L]
      right <- rep(1, n)
      for (k in rev(factors)) {
        j <- vars[k]
        curr <- derivatives[, k] * left[, k] * right / ranges[j]
        contribution <- tcrossprod(beta[, m], curr)
        grads[rows, , j] <- matrix(grads[rows, , j], nrow=length(rows), ncol=n) +
          contribution
        right <- right * values[, k]
      }
    }
    completed <- completed + length(rows)
    if (verbose && (completed == L || completed %/% 100L > (completed-length(rows)) %/% 100L))
      cat("Processed", completed, "of", L, "MCMC gradient draws\n")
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




