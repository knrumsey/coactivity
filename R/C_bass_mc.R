#' Estimate the Constantine Matrix with BASS using Monte Carlo
#'
#' Monte Carlo Estimator of the C matrix using a BASS model
#'
#' @param mod a fitted BASS model. The output of the bass() or bassPCA() functions.
#' @param prior A function returning one input vector in native coordinates, or a list
#'   from \code{build_prior()} with parameters in native coordinates. The default
#'   is independent uniform inputs over the model's training ranges.
#' @param n_mc number of Monte Carlo samples
#' @param mcmc.use a vector of indices telling which mcmc draws to use
#' @param use_native_scale logical (default `FALSE`). Determines the scale of the inputs for computing the \( C \)-matrix. When `TRUE`, the \( C \)-matrix is computed on the original (native) scale of the input variables. When `FALSE`, the \( C \)-matrix corresponds to the inputs normalized to the \([0, 1]\) range, as used internally by BASS. This also affects derived quantities, such as activity scores..
#' @param func.use a vector indicating which values of the functional variable to compute C for, if applicable
#' @param func.true An optional vector of values for the functional variable in bassPCA. Should have length equal to nrow(bassPCA$dat$basis).
#' @param pca_method takes value 1 or 2 to indicate which method should be used for estimating C. See details.
#' @param verbose logical; should progress be displayed?
#' @return A list representing the posterior distribution of the Constantine matrix.
#' @details Inputs are sampled in native coordinates. With \code{use_native_scale=TRUE}, the matrix uses derivatives with respect to those coordinates. The default \code{FALSE} returns derivatives with respect to inputs normalized to [0, 1] over each model's training ranges.
#'
#' The \code{func.use} argument is used only if \code{mod} is fit to functional response data (using \code{bass()} with \code{xx.func} specified or by using \code{bassPCA}). In the latter case, the functional input is assumed to be between 0 and 1.
#'
#' For bassBasis models, the supported default \code{pca_method=2} converts the model to a scalar BASS model at each requested functional value before estimating C. Method 1 is not currently supported.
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
#' C1 <- C_bass_mc(mod1)
#'
#' @export
C_bass_mc <- function(mod, n_mc = 1e4, prior=NULL, mcmc.use=NULL, use_native_scale=FALSE, func.use=NULL, func.true=NULL, pca_method=2, verbose=FALSE){
  if(inherits(mod, "list")){
    nmods <- length(mod)
    res <- list()
    for(i in seq_len(nmods)){
      res[[i]] <- C_bass_mc(mod[[i]], n_mc=n_mc, prior=prior, mcmc.use=mcmc.use,
                              use_native_scale=use_native_scale, func.use=func.use[i],
                              func.true=func.true, pca_method=pca_method, verbose=verbose)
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
          res[[i]] <- C_bass_univariate_mc(mod_t[[i]], prior, mcmc.use, use_native_scale, verbose, n_mc = n_mc)
        }
      }else{
        res <- C_bass_univariate_mc(mod_t, prior, mcmc.use, use_native_scale, verbose, n_mc = n_mc)
      }
      return(res)
    }else{
      res <- C_bass_univariate_mc(mod, prior, mcmc.use, use_native_scale, verbose, n_mc = n_mc)
      return(res)
    }
  }else if("bassBasis" %in% class(mod)){
    if (is.null(func.use)) func.use <- if (is.null(func.true)) seq(0, 1, length.out=nrow(mod$dat$basis)) else func.true
    if(pca_method == 1){
      C_bass_pca_v1_mc(mod, prior, mcmc.use, func.use, func.true, use_native_scale, verbose, n_mc = n_mc)
    }else{
      C_bass_pca_v2_mc(mod, prior, mcmc.use, func.use, func.true, use_native_scale, verbose, n_mc = n_mc)
    }

  }else{
    return("mod should be a fitted bass model")
  }
}

C_bass_pca_v1_mc <- function(mod, prior, mcmc.use, func.use, func.true, use_native_scale, verbose, n_mc = 1e4){
  warning("Not currently supported. Use pca_method=2")
  return(TRUE)
}

C_bass_pca_v2_mc <- function(mod, prior, mcmc.use, func.use, func.true, use_native_scale, verbose, n_mc = 1e4){
  mod_list <- mod$mod.list
  K <- mod$dat$n.pc
  U <- mod$dat$basis
  nt <- nrow(U)
  # Convert models
  mod_u_list <- bassPCA2bass_fixed_t(mod, func.use, func.true)

  res <- list()
  cnt <- 1
  for(t_val in func.use){
    # Convert linear combination to bass
    mod_curr <- if (length(func.use) == 1L) mod_u_list else mod_u_list[[cnt]]
    res[[cnt]] <- C_bass_univariate_mc(mod_curr, prior, mcmc.use, use_native_scale, verbose, n_mc = n_mc)
    cnt <- cnt + 1
  }

  if(length(func.use) == 1){
    return(res[[1]])
  }else{
    return(res)
  }
}

# Both listed priors and sampler functions describe native-coordinate inputs.
mc_input_samples <- function(mod, prior, n_mc) {
  if (!is.numeric(n_mc) || length(n_mc) != 1L || !is.finite(n_mc) ||
      n_mc < 1 || n_mc != floor(n_mc)) stop("n_mc must be a positive integer")
  p <- mod$pdes
  if (is.null(prior)) prior <- rep(list(list(dist = "uniform")), p)
  if (is.list(prior)) {
    if (length(prior) != p) stop("prior must contain one marginal per input")
    for (i in seq_len(p)) {
      if (is.null(prior[[i]]$trunc)) prior[[i]]$trunc <- mod$range.des[, i]
    }
    rprior <- get_prior_generator(prior)
  } else if (is.function(prior)) {
    rprior <- prior
  } else {
    stop("prior must be a list or a sampling function")
  }
  # vapply enforces a numeric vector of length p; check finiteness once per batch.
  draws <- vapply(seq_len(n_mc), function(i) rprior(), numeric(p))
  if (any(!is.finite(draws))) stop("The prior sampler must return finite input values")
  matrix(draws, nrow = n_mc, ncol = p, byrow = TRUE)
}

C_bass_univariate_mc <- function(mod, prior = NULL, mcmc.use=NULL, use_native_scale=FALSE, verbose=TRUE, n_mc = 1e4){
  if(!is.null(mod$pfunc) && mod$pfunc > 0 && !isTRUE(mod$wasfunc)){
    warning("A functional variable was detected. Model will be converted. Use function bassfunc2bass to suppress this warning.")
    mod <- bassfunc2bass(mod)
  }
  if(is.null(mcmc.use)) mcmc.use <- length(mod$nbasis)
  X_mc <- mc_input_samples(mod, prior, n_mc)
  grads <- gradient_bass(mod, X_mc, mcmc.use=mcmc.use)
  p <- mod$pdes
  widths <- apply(mod$range.des, 2, diff)
  C_out <- lapply(seq_len(dim(grads)[1]), function(i) {
    G <- matrix(grads[i, , , drop=FALSE], nrow=n_mc, ncol=p)
    C <- crossprod(G) / n_mc
    # gradient_bass already returns native derivatives; dz derivatives gain widths.
    if (!use_native_scale) C <- C * tcrossprod(widths)
    C
  })
  if (length(C_out) == 1L) C_out[[1L]] else C_out
}

#' Estimate the Constantine Matrix with BASS using Monte Carlo
#'
#' Monte Carlo estimator of the C matrix using a BASS model
#'
#' @param mod1 a fitted BASS model for the first function.
#' @param mod2 a fitted BASS model for the second function.
#' @param prior A function returning one input vector in native coordinates, or a list
#'   from \code{build_prior()} with parameters in native coordinates. The default
#'   is independent uniform inputs over mod1's training ranges. Both gradients
#'   are evaluated at the same sampled inputs.
#' @param n_mc number of Monte Carlo samples
#' @param mcmc.use a two-column matrix of MCMC indices corresponding to mod1 and mod2 respectively.
#' @param use_native_scale logical (default `FALSE`). Determines the scale of the inputs for computing the \( C \)-matrix. When `TRUE`, the \( C \)-matrix is computed on the original (native) scale of the input variables. When `FALSE`, the \( C \)-matrix corresponds to the inputs normalized to the \([0, 1]\) range, as used internally by BASS. This also affects derived quantities, such as activity scores..
#' @param func.use a vector indicating which values of the functional variable to compute C for, if applicable
#' @param func.true An optional vector of values for the functional variable in bassPCA. Should have length equal to nrow(bassPCA$dat$basis).
#' @param pca_method takes value 1 or 2 to indicate which method should be used for estimating C. See details.
#' @param verbose logical; should progress be displayed?
#' @return A list representing the posterior distribution of the Constantine matrix.
#' @details Inputs are sampled in native coordinates. With \code{use_native_scale=TRUE}, the matrix uses derivatives with respect to those coordinates. The default \code{FALSE} returns derivatives with respect to inputs normalized to [0, 1] over each model's training ranges.
#'
#' The \code{func.use} argument is used only if \code{mod} is fit to functional response data (using \code{bass()} with \code{xx.func} specified or by using \code{bassPCA}). In the latter case, the functional input is assumed to be between 0 and 1.
#'
#' For bassBasis models, the supported default \code{pca_method=2} converts the model to a scalar BASS model at each requested functional value before estimating C. Method 1 is not currently supported.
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
#' C1_fg <- Cfg_bass_mc(mod1_f, mod1_g)
#' @export
Cfg_bass_mc <- function(mod1, mod2, prior=NULL, mcmc.use=NULL, use_native_scale=FALSE, func.use=NULL, func.true=NULL, pca_method=2, verbose=FALSE, n_mc=1e4){
  # HANDLE CASE WHERE mod1 or mod2 IS A LIST
  if(inherits(mod1, "list") && inherits(mod2, "list")){
    nmods <- length(mod1)
    res <- list()
    for(i in seq_len(nmods)){
      res[[i]] <- Cfg_bass_mc(mod1[[i]], mod2[[i]], prior=prior, mcmc.use=mcmc.use,
                                  use_native_scale=use_native_scale, func.use=func.use[i],
                                  func.true=func.true, pca_method=pca_method, verbose=verbose, n_mc=n_mc)
    }
    return(res)
  }else{
    if(inherits(mod1, "list")){
      nmods <- length(mod1)
      res <- list()
      for(i in seq_len(nmods)){
        res[[i]] <- Cfg_bass_mc(mod1[[i]], mod2, prior=prior, mcmc.use=mcmc.use,
                                  use_native_scale=use_native_scale, func.use=func.use[i],
                                  func.true=func.true, pca_method=pca_method, verbose=verbose, n_mc=n_mc)
      }
      return(res)
    }
    if(inherits(mod2, "list")){
      nmods <- length(mod2)
      res <- list()
      for(i in seq_len(nmods)){
        res[[i]] <- Cfg_bass_mc(mod1, mod2[[i]], prior=prior, mcmc.use=mcmc.use,
                                  use_native_scale=use_native_scale, func.use=func.use[i],
                                  func.true=func.true, pca_method=pca_method, verbose=verbose, n_mc=n_mc)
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
    return(Cfg_bass_univariate_mc(mod1, mod2, prior, mcmc.use, use_native_scale, verbose, n_mc=n_mc))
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
      res[[cnt]] <- Cfg_bass_univariate_mc(mod1_t, mod2_t, prior, mcmc.use, use_native_scale, verbose, n_mc=n_mc)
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
        res[[cnt]] <- Cfg_bass_univariate_mc(scal_mod, func_mod_t, prior, mcmc.use, use_native_scale, verbose, n_mc=n_mc)
      }else{
        res[[cnt]] <- Cfg_bass_univariate_mc(func_mod_t, scal_mod, prior, mcmc.use, use_native_scale, verbose, n_mc=n_mc)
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
    if(pca_method == 1){
      return(Cfg_bass_pca_v1_mc(mod1, mod2, prior, mcmc.use, func.use, func.true, use_native_scale, verbose, n_mc=n_mc))
    }else{
      return(Cfg_bass_pca_v2_mc(mod1, mod2, prior, mcmc.use, func.use, func.true, use_native_scale, verbose, n_mc=n_mc))
    }
  }
}

Cfg_bass_pca_v1_mc <- function(mod1, mod2, prior, mcmc.use, func.use, func.true, use_native_scale, verbose, n_mc=1e4){
  warning("Not currently supported. Please use pca_version = 2.")
  return(TRUE)
}

Cfg_bass_pca_v2_mc <- function(mod1, mod2, prior, mcmc.use, func.use, func.true, use_native_scale, verbose, n_mc=1e4){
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

    res[[cnt]] <- Cfg_bass_univariate_mc(curr1, curr2, prior, mcmc.use, use_native_scale, verbose, n_mc=n_mc)
    cnt <- cnt + 1
  }

  if(nfunc == 1){
    return(res[[1]])
  }else{
    return(res)
  }
}

Cfg_bass_univariate_mc <- function(mod1, mod2, prior = NULL, mcmc.use=NULL, use_native_scale=FALSE, verbose=TRUE, n_mc = 1e4){
  if(!is.null(mod1$pfunc) && mod1$pfunc > 0 && !isTRUE(mod1$wasfunc)) mod1 <- bassfunc2bass(mod1)
  if(!is.null(mod2$pfunc) && mod2$pfunc > 0 && !isTRUE(mod2$wasfunc)) mod2 <- bassfunc2bass(mod2)
  if (mod1$pdes != mod2$pdes) stop("Models must have the same number of input variables")
  if (is.null(mcmc.use)) mcmc.use <- min(length(mod1$nbasis), length(mod2$nbasis))
  mcmc.use <- as.matrix(mcmc.use)
  if (ncol(mcmc.use) == 1L) mcmc.use <- cbind(mcmc.use, mcmc.use)
  if (ncol(mcmc.use) != 2L) stop("mcmc.use must have one or two columns")
  # The two gradients are evaluated at the SAME native-coordinate samples.
  X_mc <- mc_input_samples(mod1, prior, n_mc)
  grads1 <- gradient_bass(mod1, X_mc, mcmc.use=mcmc.use[,1])
  grads2 <- gradient_bass(mod2, X_mc, mcmc.use=mcmc.use[,2])
  p <- mod1$pdes
  widths1 <- apply(mod1$range.des, 2, diff)
  widths2 <- apply(mod2$range.des, 2, diff)
  C_out <- lapply(seq_len(nrow(mcmc.use)), function(i) {
    G1 <- matrix(grads1[i, , , drop=FALSE], nrow=n_mc, ncol=p)
    G2 <- matrix(grads2[i, , , drop=FALSE], nrow=n_mc, ncol=p)
    C <- crossprod(G1, G2) / n_mc
    if (!use_native_scale) C <- C * tcrossprod(widths1, widths2)
    C
  })
  if (length(C_out) == 1L) C_out[[1L]] else C_out
}
