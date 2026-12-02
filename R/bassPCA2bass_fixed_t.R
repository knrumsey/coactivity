#' Extract scalar BASS model from bassPCA model for fixed functional variable values
#'
#' Extracts the BASS model(s) corresponding to fixed values of the functional variable.
#' For each specified \( t \)-value, calculates the contribution of the functional variable
#' to the tensor product basis functions and returns a modified BASS model.
#'
#' @param bassPCA A bassBasis model object (from bassPCA() function).
#' @param func.use A numeric vector of fixed values within the functional grid, in the same units as func.true.
#' @param func.true An optional strictly increasing functional grid with length nrow(bassPCA$dat$basis). Defaults to equally spaced values from 0 to 1.
#' @return A list of BASS models for each \( t \)-value (or a single model if length(func.use) == 1).
#' @details
#' Basis weights, response means and response scales are interpolated linearly on the functional grid. At a grid point, the converted model reproduces the fitted PCA response, including centering and scaling.
#'
#' @examples
#' f<-function(x, t){
#' 10*sin(pi*t*x[1])+20*(x[2]-.5)^2+10*x[3]+5*x[4]
#' }
#' XX <- lhs::randomLHS(500, 5)
#' y1 <- apply(XX, 1, f, t=0.5)
#' xfunc <- seq(0, 1, length.out=20)
#' yfunc <- t(apply(XX, 1, f, t=xfunc))
#'
#' # Fit a bassPCA model
#' mod3_full <- bassPCA(XX, yfunc)
#'
#' # Extract univariate model at t = 0.5
#' mod3 <- bassPCA2bass_fixed_t(mod3_full, 0.5)
#' @export
bassPCA2bass_fixed_t <- function(bassPCA, func.use, func.true=NULL) {
  if (!inherits(bassPCA, "bassBasis")) stop("bassPCA must have class 'bassBasis'")
  U <- bassPCA$dat$basis
  nt <- nrow(U)
  if (is.null(func.true)) func.true <- seq(0, 1, length.out=nt)
  if (!is.numeric(func.true) || length(func.true) != nt || any(!is.finite(func.true)) ||
      is.unsorted(func.true, strictly=TRUE)) {
    stop("func.true must be a strictly increasing finite grid with one value per basis row")
  }
  if (!is.numeric(func.use) || any(!is.finite(func.use)) ||
      any(func.use < min(func.true) | func.use > max(func.true))) {
    stop("func.use must contain finite values within the functional grid")
  }
  mod_list <- bassPCA$mod.list
  K <- bassPCA$dat$n.pc
  if (length(mod_list) != K || ncol(U) != K) stop("PCA basis and component model counts do not match")
  interpolate <- function(y, at) {
    if (length(y) == 1L) return(rep(y, length(at)))
    approx(func.true, y, at)$y
  }
  mu <- interpolate(bassPCA$dat$y.m, func.use)
  sigma <- interpolate(bassPCA$dat$y.s, func.use)
  wts <- vapply(seq_len(K), function(k) interpolate(U[, k], func.use), numeric(length(func.use)))
  dim(wts) <- c(length(func.use), K)
  res <- lapply(seq_along(func.use), function(i) {
    yy <- apply(bassPCA$dat$y, 1, interpolate, at=func.use[i])
    basslc2bass(mod_list, weights=sigma[i] * wts[i, ], offset=mu[i], yy=yy)
  })
  if (length(res) == 1L) res[[1L]] else res
}
