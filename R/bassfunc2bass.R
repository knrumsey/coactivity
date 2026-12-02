#' Convert functional BASS model to BASS model
#'
#' The argument to this function is the output of a \code{bass()} call when a single functional variable is specified using the \code{xx.func} argument.
#' Design and functional inputs are combined into a scalar-response model. For prediction, supply the original design inputs followed by the functional inputs, all in their native coordinates. The model can also be passed to \code{coactivity::C_bass()} and related functions.
#'
#' @param bfm an object of class bass, where a functional variable has been specified.
#' @export
#' @examples
#' # simulate data (Friedman function with first variable as functional)
#' f<-function(x){
#' 10*sin(pi*x[,1]*x[,2])+20*(x[,3]-.5)^2+10*x[,4]+5*x[,5]
#' }
#' sigma <- 1 # noise sd
#' n <- 500 # number of observations
#' nfunc <- 50 # size of functional variable grid
#' xfunc <- seq(0,1,length.out=nfunc) # functional grid
#' x <- matrix(runif(n*9),n,9) # 9 non-functional variables, only first 4 matter
#' X <- cbind(rep(xfunc,each=n),kronecker(rep(1,nfunc),x)) # to get y
#' y <- matrix(f(X),nrow=n)+rnorm(n*nfunc,0,sigma)
#'
#' # fit BASS
#' mod_func <- bass(x,y,xx.func=xfunc)
#'
#' # convert to standard BASS model
#' mod <- bassfunc2bass(mod_func)
#'
#' # Estimate C matrix (augmentation approach)
#' C <- C_bass(mod)
#' @export
bassfunc2bass <- function(bfm){
  if (bfm$pfunc == 0) {
    warning("No functional variable detected")
    return(bfm)
  }
  nx <- nrow(bfm$xx.des)
  nt <- nrow(bfm$xx.func)
  pd <- bfm$pdes
  pf <- bfm$pfunc
  out <- bfm
  out$xx.des <- cbind(bfm$xx.des[rep(seq_len(nx), nt), , drop=FALSE],
                      bfm$xx.func[rep(seq_len(nt), each=nx), , drop=FALSE])
  out$range.des <- cbind(bfm$range.des, bfm$range.func)
  out$y <- as.vector(bfm$y)
  if (!is.null(bfm$yhat)) out$yhat <- matrix(bfm$yhat, nrow=length(bfm$nbasis))
  out$yhat.mean <- as.vector(bfm$yhat.mean)
  out$yat.mean <- out$yhat.mean # Retain the historical spelling as a quiet alias.
  maxInt <- dim(bfm$knotInd.des)[3L] + dim(bfm$knotInd.func)[3L]
  dims <- c(dim(bfm$knotInd.des)[1:2], maxInt)
  indices <- signs <- vars <- array(NA_real_, dims)
  out$n.int.des <- bfm$n.int.des + bfm$n.int.func
  for (model in unique(bfm$model.lookup)) {
    M <- bfm$nbasis[match(model, bfm$model.lookup)]
    for (m in seq_len(M)) {
      des <- seq_len(bfm$n.int.des[model, m])
      fun <- seq_len(bfm$n.int.func[model, m])
      dest <- seq_len(length(des) + length(fun))
      # Expanded rows are ordered in blocks of nx, one block per functional row.
      indices[model, m, dest] <- c(bfm$knotInd.des[model, m, des],
                                  (bfm$knotInd.func[model, m, fun] - 1L) * nx + 1L)
      signs[model, m, dest] <- c(bfm$signs.des[model, m, des], bfm$signs.func[model, m, fun])
      vars[model, m, dest] <- c(bfm$vars.des[model, m, des], pd + bfm$vars.func[model, m, fun])
    }
  }
  out$knotInd.des <- indices
  out$signs.des <- signs
  out$vars.des <- vars
  out$knots.des <- conversion_knot_values(out)
  out$maxInt.des <- maxInt
  out$pdes <- pd + pf
  out$cx <- c(bfm$cx, rep("numeric", pf))
  out$p <- length(out$cx)
  if (isTRUE(bfm$cat)) out$xx.cat <- bfm$xx.cat[rep(seq_len(nx), nt), , drop=FALSE]
  conversion_remove_functional(out)
}

conversion_remove_functional <- function(mod) {
  mod$des.basis <- mod$func.basis <- mod$curr.list <- NULL
  mod$n.int.func <- mod$signs.func <- mod$vars.func <- mod$knotInd.func <- NULL
  mod$range.func <- mod$maxInt.func <- NULL
  mod$pfunc <- 0
  mod$func <- FALSE
  mod$wasfunc <- TRUE
  mod$type <- if (isTRUE(mod$cat)) "_des_cat" else "_des"
  mod$des <- TRUE
  class(mod) <- "bass"
  mod
}
