#' Convert a linear combination of BASS models to a single BASS model
#'
#' A linear combination of BASS models with the same spline degree is also a BASS model. This function takes a list of BASS models (all with the same data matrix xx.des and native input ranges)
#' and returns the resulting linear combination as a new BASS model.
#' One useful application of this function is to convert bassPCA to bass for a fixed time point.
#' Does not currently work for bass models with functional or categorical inputs.
#'
#' @param mod_list A list of bass models.
#' @param weights An optional vector of weights.
#' @param offset This value is added to the intercept of the resulting model.
#' @param yy The data vector. When unspecified, y is taken as the linear combination of responses for the individual bass models.
#' @param mcmc.use set of indices telling which mcmc draws to use. The selected order and repeated indices are preserved.
#' @return A scalar BASS model with one stored draw per selected index. Duplicate basis functions are combined and constant terms are included in the intercept.
#' @export
#' @examples
#' #' # simulate data (Friedman function with first variable as functional)
#' n <- 500
#' p <- 2
#' X <- matrix(runif(n*p), ncol=p)
#' y1 <- apply(X, 1, duqling::dms_additive)
#' y2 <- apply(X, 1, duqling::dms_harmonic)
#' z <- y1 + y2
#'
#' # Fit bass models
#' mod1 <- bass(X, y1)
#' mod2 <- bass(X, y2)
#' mod_list <- list(mod1, mod2)
#'
#' # Combine models
#' mod <- basslc2bass(mod_list, yy=z)
#'
#' # Get predictions
#' yhat1 <- colMeans(predict(mod1, X))
#' yhat2 <- colMeans(predict(mod2, X))
#' yhat <- colMeans(predict(mod, X))
#'
#' plot(yhat1 + yhat2, yhat)
#'
#' @export
basslc2bass <- function(mod_list, weights=rep(1, length(mod_list)), offset=0, yy=NULL, mcmc.use=NULL){
  if (!is.list(mod_list) || !length(mod_list) ||
      !all(vapply(mod_list, inherits, logical(1), what="bass"))) {
    stop("mod_list must be a nonempty list of BASS models")
  }
  nmods <- length(mod_list)
  if (!is.numeric(weights) || length(weights) != nmods || any(!is.finite(weights))) {
    stop("weights must contain one finite number per model")
  }
  if (!is.numeric(offset) || length(offset) != 1L || !is.finite(offset)) {
    stop("offset must be a finite number")
  }
  first <- mod_list[[1L]]
  if (is.null(mcmc.use)) mcmc.use <- seq_along(first$nbasis)
  if (!is.numeric(mcmc.use) || !length(mcmc.use) || any(!is.finite(mcmc.use)) ||
      any(mcmc.use < 1 | mcmc.use != floor(mcmc.use))) {
    stop("mcmc.use must contain positive integer draw indices")
  }
  for (mod in mod_list) {
    if (isTRUE(mod$func) || isTRUE(mod$cat) || isTRUE(mod$pfunc > 0) || isTRUE(mod$pcat > 0)) {
      stop("basslc2bass requires scalar BASS models with continuous inputs")
    }
    if (any(mcmc.use > length(mod$nbasis))) stop("mcmc.use exceeds the draws available in a model")
    if (!identical(dim(mod$xx.des), dim(first$xx.des)) ||
        !isTRUE(all.equal(unname(mod$xx.des), unname(first$xx.des), tolerance=0)) ||
        !isTRUE(all.equal(unname(mod$range.des), unname(first$range.des), tolerance=0))) {
      stop("Models must have the same xx.des and range.des")
    }
    if (!isTRUE(all.equal(mod$degree, first$degree))) stop("Models must have the same spline degree")
  }
  if (!is.null(yy) && (!is.numeric(yy) || length(yy) != nrow(first$xx.des))) {
    stop("yy must contain one response per training input")
  }

  ndraw <- length(mcmc.use)
  nbasis <- vapply(mod_list, function(mod) mod$nbasis[mcmc.use], numeric(ndraw))
  lookup <- vapply(mod_list, function(mod) mod$model.lookup[mcmc.use], numeric(ndraw))
  dim(nbasis) <- dim(lookup) <- c(ndraw, nmods)
  maxBasis <- max(1L, rowSums(nbasis[, weights != 0, drop=FALSE]))
  maxInt <- max(1L, vapply(mod_list, function(mod) dim(mod$knotInd.des)[3L], integer(1)))

  # Allocate by runs of source structures, not by the sum of their model counts.
  # Keeping separate runs also preserves draw order in BASS::predict.bass.
  changed <- c(TRUE, if (ndraw > 1L) rowSums(lookup[-1L, , drop=FALSE] !=
                                           lookup[-ndraw, , drop=FALSE]) > 0 else logical())
  run <- cumsum(changed)
  nruns <- max(run)
  n.int <- matrix(NA_real_, nruns, maxBasis)
  knots <- signs <- vars <- array(NA_real_, c(nruns, maxBasis, maxInt))
  beta <- matrix(NA_real_, ndraw, maxBasis + 1L)
  nbasis_out <- integer(ndraw)

  for (r in seq_len(nruns)) {
    rows <- which(run == r)
    draws <- mcmc.use[rows]
    nterms <- sum(nbasis[rows[1L], weights != 0])
    ni <- numeric(nterms)
    ki <- si <- va <- matrix(NA_real_, nterms, maxInt)
    coefs <- matrix(0, length(rows), nterms)
    intercept <- rep(offset, length(rows))
    pos <- 0L
    for (j in seq_len(nmods)) {
      mod <- mod_list[[j]]
      if (weights[j] == 0) next
      intercept <- intercept + weights[j] * mod$beta[draws, 1L]
      M <- nbasis[rows[1L], j]
      if (M == 0) next
      model <- lookup[rows[1L], j]
      dest <- pos + seq_len(M)
      ni[dest] <- mod$n.int.des[model, seq_len(M)]
      width <- dim(mod$knotInd.des)[3L]
      ki[dest, seq_len(width)] <- matrix(mod$knotInd.des[model, seq_len(M), , drop=FALSE], M, width)
      si[dest, seq_len(width)] <- matrix(mod$signs.des[model, seq_len(M), , drop=FALSE], M, width)
      va[dest, seq_len(width)] <- matrix(mod$vars.des[model, seq_len(M), , drop=FALSE], M, width)
      coefs[, dest] <- weights[j] * mod$beta[draws, 1L + seq_len(M), drop=FALSE]
      pos <- pos + M
    }
    # Constant bases (including time-only terms after fixing t) join the intercept.
    constant <- which(ni == 0)
    if (length(constant)) intercept <- intercept + rowSums(coefs[, constant, drop=FALSE])
    keep <- which(ni > 0)
    if (length(keep)) {
      # Ignore unused array slots when identifying otherwise identical bases.
      for (j in keep) {
        unused <- seq_len(maxInt) > ni[j]
        ki[j, unused] <- si[j, unused] <- va[j, unused] <- NA_real_
      }
      descriptors <- cbind(ni[keep], ki[keep, , drop=FALSE], si[keep, , drop=FALSE], va[keep, , drop=FALSE])
      for (group in find_duplicate_groups(descriptors)) {
        members <- keep[group]
        coefs[, members[1L]] <- rowSums(coefs[, members, drop=FALSE])
      }
      keep <- keep[!duplicated(descriptors)]
    }
    M <- length(keep)
    nbasis_out[rows] <- M
    beta[rows, 1L] <- intercept
    if (M > 0) {
      beta[rows, 1L + seq_len(M)] <- coefs[, keep, drop=FALSE]
      n.int[r, seq_len(M)] <- ni[keep]
      knots[r, seq_len(M), ] <- ki[keep, , drop=FALSE]
      signs[r, seq_len(M), ] <- si[keep, , drop=FALSE]
      vars[r, seq_len(M), ] <- va[keep, , drop=FALSE]
    }
  }

  out <- first
  used <- seq_len(max(1L, nbasis_out))
  out$beta <- beta[, seq_len(max(nbasis_out) + 1L), drop=FALSE]
  out$n.int.des <- n.int[, used, drop=FALSE]
  out$knotInd.des <- knots[, used, , drop=FALSE]
  out$signs.des <- signs[, used, , drop=FALSE]
  out$vars.des <- vars[, used, , drop=FALSE]
  out$knots.des <- conversion_knot_values(out)
  out$nbasis <- nbasis_out
  out$n.models <- nruns
  out$model.lookup <- run
  out$maxInt.des <- maxInt
  out$nmcmc <- ndraw
  out$nburn <- 0
  out$thin <- 1
  out$p <- out$pdes <- first$pdes
  out$pfunc <- 0
  out$func <- FALSE
  out$degree.all <- vapply(mod_list, function(mod) mod$degree, numeric(1))
  out$lam <- vapply(mod_list, function(mod) mod$lam[mcmc.use], numeric(ndraw))
  out$beta.prec <- vapply(seq_len(nmods), function(j) mod_list[[j]]$beta.prec[mcmc.use] / weights[j]^2, numeric(ndraw))
  dim(out$lam) <- dim(out$beta.prec) <- c(ndraw, nmods)
  out$s2 <- Reduce(`+`, lapply(seq_len(nmods), function(j) weights[j]^2 * mod_list[[j]]$s2[mcmc.use]))
  out$z <- vapply(seq_len(nmods), function(j) weights[j] * mod_list[[j]]$y, numeric(nrow(first$xx.des)))
  dim(out$z) <- c(nrow(first$xx.des), nmods)
  out$y <- if (is.null(yy)) offset + rowSums(out$z) else yy
  if (all(vapply(mod_list, function(mod) !is.null(mod$yhat), logical(1)))) {
    out$yhat <- offset + Reduce(`+`, lapply(seq_len(nmods), function(j) {
      weights[j] * mod_list[[j]]$yhat[mcmc.use, , drop=FALSE]
    }))
    out$yhat.mean <- colMeans(out$yhat)
  } else {
    out$yhat <- out$yhat.mean <- NULL
  }
  out$des.basis <- out$curr.list <- NULL
  class(out) <- "bass"
  out
}

# Keep both knot representations consistent: BASS predicts using indices while
# coactivity also supports explicit knot values for converted models.
conversion_knot_values <- function(mod) {
  values <- array(NA_real_, dim(mod$knotInd.des))
  used <- which(!is.na(mod$knotInd.des) & !is.na(mod$vars.des))
  values[used] <- mod$xx.des[cbind(mod$knotInd.des[used], mod$vars.des[used])]
  values
}

find_duplicate_groups <- function(A) {
  # Convert rows to strings for easy comparison
  row_strings <- apply(A, 1, paste, collapse = ",")

  # Find unique strings and their indices
  unique_strings <- unique(row_strings)
  duplicate_groups <- list()

  # Loop through each unique string and find all matching row indices
  for (unique_string in unique_strings) {
    matching_indices <- which(row_strings == unique_string)
    if (length(matching_indices) > 1) {
      duplicate_groups <- c(duplicate_groups, list(matching_indices))
    }
  }
  return(duplicate_groups)
}

# This function is inspired by the 'abind' function from the 'abind' package
# Source: https://cran.r-project.org/web/packages/abind/index.html
abind_custom <- function(..., along){
  arrays <- list(...)
  # Check that all arrays have the same dimensions except for the 'along' dimension
  # Implement the binding logic here
  # This is a simplified example and may need more logic to handle all edge cases
  if (length(arrays) == 0) stop("No arrays provided")

  dims <- dim(arrays[[1]])
  for (array in arrays) {
    if (!all(dim(array)[-along] == dims[-along])) {
      stop("All arrays must have the same dimensions except for the 'along' dimension")
    }
  }

  result_dims <- dims
  result_dims[along] <- sum(sapply(arrays, function(x) dim(x)[along]))

  result <- array(NA, dim = result_dims)
  current_pos <- 1
  for (i in seq_along(arrays)){
    array <- arrays[[i]]
    slice <- seq(current_pos, length.out = dim(array)[along])
    index <- rep(list(TRUE), length(result_dims))
    index[[along]] <- slice
    result <- do.call(`[<-`, c(list(result), index, list(array)))
    current_pos <- current_pos + length(slice)
  }
  return(result)
}

