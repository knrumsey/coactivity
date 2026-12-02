#' Extract scalar BASS model from a functional BASS model for fixed functional variable values
#'
#' Extracts the BASS model(s) corresponding to fixed values of the functional variable.
#' For each specified \( t \)-value, calculates the contribution of the functional variable
#' to the tensor product basis functions and returns a modified BASS model.
#'
#' @param bassfunc A BASS model object (with functional variables).
#' @param func.use A numeric vector of fixed values on BASS's normalized functional scale, typically [0, 1]. This retains the existing convention, including when the original functional input has a non-unit range.
#' @param verbose logical; should progress be displayed?
#' @return A list of BASS models for each \( t \)-value (or a single model if length(func.use) == 1).
#' @details Fixes one functional variable. Returned models retain the original design-input ranges and observation-noise draws. Their predictions equal the original model evaluated at the corresponding native functional value; constant time-only terms contribute to the intercept for continuous-input models.
#' @examples
#' # Simulate bass models for each of the three cases
#' f<-function(x){
#'   10*sin(pi*x[,1]*x[,2])+20*(x[,3]-.5)^2+10*x[,4]+5*x[,5]
#' }
#' n<-500 # number of observations
#' nfunc<-50 # size of functional variable grid
#' xfunc<-seq(0,1,length.out=nfunc) # functional grid
#' x<-matrix(runif(n*9),n,9) # 9 non-functional variables, only first 4 matter
#' X<-cbind(rep(xfunc,each=n),kronecker(rep(1,nfunc),x)) # to get y
#' y<-matrix(f(X),nrow=n)
#'
#' mod_func <- BASS::bass(x, y, xx.func=xfunc)
#'
#' # Extract the BASS model for t = 0.5
#' mod_fixed <- bassfunc2bass_fixed_t(mod_func, func.use = 0.5)
#'
#' # Extract models for multiple t values
#' mods_fixed <- bassfunc2bass_fixed_t(mod_func, func.use = c(0.5, 0.75))
#' @export
bassfunc2bass_fixed_t <- function(bassfunc, func.use, verbose=FALSE) {
  if (!isTRUE(bassfunc$pfunc == 1)) stop("Fixed-time conversion requires one functional variable")
  if (!is.numeric(func.use) || any(!is.finite(func.use))) stop("func.use must contain finite numeric values")
  results <- vector("list", length(func.use))
  for (i in seq_along(func.use)) {
    t_val <- func.use[i]
    if (verbose) cat("Converting model", i, "of", length(func.use), myTimestamp(), "\n")
    mod <- bassfunc
    mod$beta <- bassfunc$beta[, seq_len(max(bassfunc$nbasis) + 1L), drop=FALSE]
    for (model in unique(bassfunc$model.lookup)) {
      draws <- which(bassfunc$model.lookup == model)
      for (m in seq_len(bassfunc$nbasis[draws[1L]])) {
        fun <- seq_len(bassfunc$n.int.func[model, m])
        if (!length(fun)) next
        signs <- bassfunc$signs.func[model, m, fun]
        knots <- bassfunc$xx.func[cbind(bassfunc$knotInd.func[model, m, fun],
                                       bassfunc$vars.func[model, m, fun])]
        normalizer <- prod((signs + 1) / 2 - signs * knots)^bassfunc$degree
        if (normalizer == 0) normalizer <- 1 # Matches BASS's hinge convention.
        factor <- prod(pmax(signs * (t_val - knots), 0)^bassfunc$degree) / normalizer
        mod$beta[draws, m + 1L] <- mod$beta[draws, m + 1L] * factor
      }
    }
    mod$y <- apply(bassfunc$y, 1, function(y) approx(bassfunc$xx.func[, 1L], y, t_val)$y)
    mod$yhat <- mod$yhat.mean <- NULL
    mod$p <- length(bassfunc$cx)
    mod <- conversion_remove_functional(mod)
    # The common combiner folds every constant into the intercept and merges
    # duplicate design bases, including singletons and intercept-only models.
    if (isTRUE(mod$cat)) {
      # Retain categorical basis descriptors and subsets together. Leaving the
      # constant/duplicate bases in place preserves BASS's categorical products.
      mod$knots.des <- conversion_knot_values(mod)
    } else {
      mod <- basslc2bass(list(mod))
    }
    mod$lam <- bassfunc$lam
    mod$beta.prec <- bassfunc$beta.prec
    mod$s2 <- bassfunc$s2 # Fixing an input does not refit the observation noise.
    mod$y_full <- bassfunc$y
    if (!is.null(bassfunc$yhat) || !is.null(bassfunc$yhat.mean)) {
      native_x <- sweep(sweep(bassfunc$xx.des, 2, apply(bassfunc$range.des, 2, diff), `*`),
                        2, bassfunc$range.des[1L, ], `+`)
      if (isTRUE(mod$cat)) {
        inputs <- as.data.frame(matrix(NA_real_, nrow(native_x), length(mod$cx)))
        inputs[, mod$cx != "factor"] <- native_x
        inputs[, mod$cx == "factor"] <- mod$xx.cat
      } else {
        inputs <- native_x
      }
      predict_bass <- getS3method("predict", "bass", envir=asNamespace("BASS"))
      fitted <- matrix(predict_bass(mod, inputs), nrow=length(mod$nbasis))
      if (!is.null(bassfunc$yhat)) {
        mod$yhat_full <- bassfunc$yhat
        mod$yhat <- fitted
      }
      mod$yhat.mean_full <- bassfunc$yhat.mean
      mod$yhat.mean <- colMeans(fitted)
    }
    results[[i]] <- mod
  }
  if (length(results) == 1L) results[[1L]] else results
}
