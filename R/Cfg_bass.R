#' Estimate the Constantine Matrix with BASS
#'
#' Closed form estimator of the C matrix using a BASS model
#'
#' @param mod1 a fitted BASS model for the first function.
#' @param mod2 a fitted BASS model for the second function.
#' @param prior a list, like one returned by the \code{build_prior()} function. See the documentation for details.
#' @param mcmc.use a two-column matrix of MCMC indices corresponding to mod1 and mod2 respectively.
#' @param use_native_scale logical (default `FALSE`). Determines the scale of the inputs for computing the \( C \)-matrix. When `TRUE`, the \( C \)-matrix is computed on the original (native) scale of the input variables. When `FALSE`, the \( C \)-matrix corresponds to the inputs normalized to the \([0, 1]\) range, as used internally by BASS. This also affects derived quantities, such as activity scores..
#' @param func.use a vector indicating which values of the functional variable to compute C for, if applicable
#' @param pca_method The supported method is 2 (the default): convert the PCA expansion to a scalar BASS model at each time.
#' @param verbose logical; should progress be displayed?
#' @return A list representing the posterior distribution of the Constantine matrix.
#' @details The C matrices are computed using inputs which are scaled to (0, 1). The \code{use_native_scale} flag indicates whether the C matrix should be transformed to the native space before returning.
#'
#' The \code{func.use} argument is used only if \code{mod} is fit to functional response data (using \code{bass()} with \code{xx.func} specified or by using \code{bassPCA}). In the latter case, the functional input is assumed to be between 0 and 1.
#'
#' For bassBasis models, \code{pca_method=2} is supported. The default time grid includes the basis grid endpoints, or uses \code{func.true} when supplied. Analytic moments require degree-one splines and continuous inputs; Monte Carlo methods support higher spline degrees.
#' Cross moments use each model's own training ranges and knots. The default input prior is uniform over the first model's training ranges; supply an explicit common prior when comparing models with different domains.
#' @examples
#' # FRIEDMAN FUNCTION AND SECONDARY FUNCTION
#' # First input is treated as functional
#' # Use p=5, so there is one inert variable
#' f <- function(x, t) {
#'   10 * sin(pi * t * x[1]) + 20 * (x[2] - 0.5)^2 + 10 * x[3] + 5 * x[4]
#' }
#' g <- function(x, t) {
#'   5 * sin(2 * pi * t * x[1]) + 15 * (x[3] - 0.3)^2 + 8 * x[4] + 3 * x[5]
#' }
#'
#' # ===========================================
#' #        GENERATE DATA
#' # ===========================================
#' XX <- lhs::randomLHS(500, 5)
#' y1_f <- apply(XX, 1, f, t = 0.5)
#' y1_g <- apply(XX, 1, g, t = 0.5)
#' xfunc <- seq(0, 1, length.out = 20)
#' yfunc_f <- t(apply(XX, 1, f, t = xfunc))
#' yfunc_g <- t(apply(XX, 1, g, t = xfunc))
#'
#' Xtest <- lhs::randomLHS(100, 5)
#' ytest_f <- apply(Xtest, 1, f, t = 0.5)
#' ytest_g <- apply(Xtest, 1, g, t = 0.5)
#'
#' # ===========================================
#' #        CASE 1: Univariate BASS
#' # ===========================================
#' mod1_f <- bass(XX, y1_f)
#' mod1_g <- bass(XX, y1_g)
#' C1_fg <- Cfg_bass(mod1_f, mod1_g)
#'
#' # ===========================================
#' #      CASE 2: Augmented BASS (fixed t)
#' # ===========================================
#' mod2_full_f <- bass(XX, yfunc_f, xx.func = xfunc)
#' mod2_full_g <- bass(XX, yfunc_g, xx.func = xfunc)
#' mod2_f <- bassfunc2bass_fixed_t(mod2_full_f, 0.5)
#' mod2_g <- bassfunc2bass_fixed_t(mod2_full_g, 0.5)
#' C2_fg <- Cfg_bass(mod2_f, mod2_g)
#' C2b_fg <- Cfg_bass(mod2_full_f, mod2_full_g, func.use = 0.5)
#'
#' # ===========================================
#' #      CASE 3: PCA BASS (fixed t)
#' # ===========================================
#' mod3_full_f <- bassPCA(XX, yfunc_f)
#' mod3_full_g <- bassPCA(XX, yfunc_g)
#' mod3_f <- bassPCA2bass_fixed_t(mod3_full_f, 0.5)
#' mod3_g <- bassPCA2bass_fixed_t(mod3_full_g, 0.5)
#' C3_fg <- Cfg_bass(mod3
#' @export
Cfg_bass <- function(mod1, mod2, prior=NULL, mcmc.use=NULL, use_native_scale=FALSE, func.use=NULL, func.true=NULL, pca_method=2, verbose=FALSE){
  # HANDLE CASE WHERE mod1 or mod2 IS A LIST
  if(inherits(mod1, "list") && inherits(mod2, "list")){
    if (length(mod1) != length(mod2)) stop("Model lists must have the same length")
    nmods <- length(mod1)
    res <- list()
    for(i in seq_len(nmods)){
      res[[i]] <- Cfg_bass(mod1[[i]], mod2[[i]], prior=prior, mcmc.use=mcmc.use, use_native_scale=use_native_scale,
                             func.use=func.use[i], func.true=func.true, pca_method=pca_method, verbose=verbose)
    }
    return(res)
  }else{
    if(inherits(mod1, "list")){
      nmods <- length(mod1)
      res <- list()
      for(i in seq_len(nmods)){
        res[[i]] <- Cfg_bass(mod1[[i]], mod2, prior=prior, mcmc.use=mcmc.use, use_native_scale=use_native_scale,
                             func.use=func.use[i], func.true=func.true, pca_method=pca_method, verbose=verbose)
      }
      return(res)
    }
    if(inherits(mod2, "list")){
      nmods <- length(mod2)
      res <- list()
      for(i in seq_len(nmods)){
        res[[i]] <- Cfg_bass(mod1, mod2[[i]], prior=prior, mcmc.use=mcmc.use, use_native_scale=use_native_scale,
                             func.use=func.use[i], func.true=func.true, pca_method=pca_method, verbose=verbose)
      }
      return(res)
    }
  }

  if (!("bass" %in% class(mod1) || "bassBasis" %in% class(mod1))) {
    stop("mod1 must be either a fitted BASS model or a BASS PCA model.")
  }
  if (!("bass" %in% class(mod2) || "bassBasis" %in% class(mod2))) {
    stop("mod2 must be either a fitted BASS model or a BASS PCA model.")
  }

  # Case 1: Both models are scalar BASS (pfunc = 0)
  if ("bass" %in% class(mod1) && "bass" %in% class(mod2) && !mod1$func && !mod2$func) {
    return(Cfg_bass_univariate(mod1, mod2, prior, mcmc.use, use_native_scale, verbose))
  }

  # Case 2: Both models are functional BASS (pfunc > 0)
  if ("bass" %in% class(mod1) && "bass" %in% class(mod2) && mod1$func && mod2$func) {
    if (is.null(func.use)) func.use <- mod1$xx.func
    nfunc <- length(func.use)
    res <- list()
    cnt <- 1
    for (t_val in func.use) {
      mod1_t <- bassfunc2bass_fixed_t(mod1, t_val, verbose)
      mod2_t <- bassfunc2bass_fixed_t(mod2, t_val, verbose)
      res[[cnt]] <- Cfg_bass_univariate(mod1_t, mod2_t, prior, mcmc.use, use_native_scale, verbose)
      cnt <- cnt + 1
    }
    if(nfunc == 1) res <- res[[1]]
    return(res)
  }

  # Case 3: One functional BASS (pfunc > 0) and one scalar BASS (pfunc = 0)
  if ("bass" %in% class(mod1) && "bass" %in% class(mod2) && xor(mod1$func, mod2$func)) {
    if(mod1$func){
      func_mod <- mod1
      scal_mod <- mod2
      swap_ord <- FALSE
    }else{
      func_mod <- mod2
      scal_mod <- mod1
      swap_ord <- TRUE
    }
    if (is.null(func.use)) func.use <- func_mod$xx.func
    nfunc <- length(func.use)
    res <- list()
    cnt <- 1
    for (t_val in func.use) {
      if(verbose & nfunc > 5 & cnt %in% round(seq(0, nfunc, length.out=5))[-1]){
        cat("Processing func value ", t_val, ". ", myTimestamp(), "\n", sep="")
      }
      func_mod_t <- bassfunc2bass_fixed_t(func_mod, t_val, verbose)
      if(swap_ord){
        res[[cnt]] <- Cfg_bass_univariate(scal_mod, func_mod_t, prior, mcmc.use, use_native_scale, verbose)
      }else{
        res[[cnt]] <- Cfg_bass_univariate(func_mod_t, scal_mod, prior, mcmc.use, use_native_scale, verbose)
      }
      cnt <- cnt + 1
    }
    if(nfunc == 1) res <- res[[1]]
    return(res)
  }

  # Case 4: At least one of the models is BASS PCA
  if ("bassBasis" %in% class(mod1) || "bassBasis" %in% class(mod2)) {
    if (is.null(func.use)) {
      pca_mod <- if (inherits(mod1, "bassBasis")) mod1 else mod2
      func.use <- if (is.null(func.true)) seq(0, 1, length.out=nrow(pca_mod$dat$basis)) else func.true
    }
    if (!identical(pca_method, 2) && !identical(pca_method, 2L)) stop("Only pca_method=2 is supported")
    return(Cfg_bass_pca_v2(mod1, mod2, prior, mcmc.use, func.use, func.true, use_native_scale, verbose))
  }
}

Cfg_bass_pca_v1 <- function(mod1, mod2, prior, mcmc.use, func.use, func.true, use_native_scale, verbose){
  stop("Only pca_method=2 is supported")
}

Cfg_bass_pca_v2 <- function(mod1, mod2, prior, mcmc.use, func.use, func.true, use_native_scale, verbose){
  nfunc <- length(func.use)
  if("bassBasis" %in% class(mod1)){
    type1 <- "pca"
  }else if("bass" %in% class(mod1)){
    if(mod1$func){
      type1 <- "func"
    }else{
      type1 <- "bass"
    }
  }else{
    stop("mod1 is not a valid argument")
  }

  if("bassBasis" %in% class(mod2)){
    type2 <- "pca"
  }else if("bass" %in% class(mod2)){
    if(mod2$func){
      type2 <- "func"
    }else{
      type2 <- "bass"
    }
  }else{
    stop("mod1 is not a valid argument")
  }

  # Make list of models for each t_val
  if(type1 == "pca"){
    model_list1 = bassPCA2bass_fixed_t(mod1, func.use=func.use, func.true=func.true)
  }
  if(type1 == "func"){
    model_list1 = bassfunc2bass_fixed_t(mod1, func.use=func.use)
  }
  if(type2 == "pca"){
    model_list2 = bassPCA2bass_fixed_t(mod2, func.use=func.use, func.true=func.true)
  }
  if(type2 == "func"){
    model_list2 = bassfunc2bass_fixed_t(mod2, func.use=func.use)
  }

  res <- list()
  cnt <- 1
  for(t_val in func.use){
    if(type1 == "bass"){
      curr1 <- mod1
    }else{
      if(nfunc == 1){
        curr1 <- model_list1
      }else{
        curr1 <- model_list1[[cnt]]
      }
    }
    if(type2 == "bass"){
      curr2 <- mod2
    }else{
      if(nfunc == 1){
        curr2 <- model_list2
      }else{
        curr2 <- model_list2[[cnt]]
      }
    }

    res[[cnt]] <- Cfg_bass_univariate(curr1, curr2, prior, mcmc.use, use_native_scale, verbose)
    cnt <- cnt + 1
  }

  if(nfunc == 1){
    return(res[[1]])
  }else{
    return(res)
  }
}

Cfg_bass_univariate <- function(mod1, mod2, prior=NULL, mcmc.use=NULL, use_native_scale=FALSE, verbose=FALSE){
  if (isTRUE(mod1$func)) mod1 <- bassfunc2bass(mod1)
  if (isTRUE(mod2$func)) mod2 <- bassfunc2bass(mod2)
  bass_cross_moments(mod1, mod2, prior, mcmc.use, use_native_scale, moments=FALSE, verbose=verbose)
}
