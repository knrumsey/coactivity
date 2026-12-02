#' Activity Scores
#'
#' This function computes the activity scores for main effects of the variables
#'
#' @param obj Either a BASS model, a matrix, or a list of matrices (with one element per MCMC iteration)
#' @param k The number of columns of W to consider
#' @param mcmc.use a vector of indices telling which MCMC draws to use
#' @param norm Logical, should activity scores be normalized to have length one?
#' @param plot_it Logical, should a plot be made?
#' @param ... additional arguments passed to the corresponding `C_bass` function.
#' @return the activity scores
#' @export
activity_scores <- function(obj, k = 1,  mcmc.use = NULL, norm = FALSE, plot_it = FALSE, ...) {
  # Handle case: BASS model object
  if("bass" %in% class(obj) || "bassBasis" %in% class(obj)){
    # Get list of C matrices
    C_list <- C_bass(obj, mcmc.use = mcmc.use, ...)

    # If C_list is a single matrix (not list), coerce into list
    if(is.matrix(C_list)) {
      C_list <- list(C_list)
    }
  }else if(is.matrix(obj)){
    C_list <- list(obj)  # Single matrix as input
  }else if (is.list(obj) && all(sapply(obj, is.matrix))){
    if(is.null(mcmc.use)){
      C_list <- obj
    }else{
      C_list <- obj[mcmc.use]
    }
  }else{
    stop("Input 'obj' must be a BASS model, a matrix, or a list of matrices.")
  }

  if (any(vapply(C_list, is.list, logical(1))))
    return(lapply(C_list, activity_scores, k=k, norm=norm, plot_it=plot_it))

  # Compute activity scores for each matrix
  score_list <- lapply(C_list, function(C){
    validate_score_rank(C, k)
    eig <- eigen(C, symmetric=TRUE)
    W <- eig$vectors
    lam <- eig$values

    # Calculate activity scores
    Lam_k <- diag(pmax(lam[1:k], 0), k)
    W_k <- W[, 1:k, drop=FALSE]
    res <- rowSums(W_k^2 %*% Lam_k)

    # normalize if requested
    if(norm){
      res <- normalize_scores(res)
    }
    return(res)
  })

  # Reduce if only one element
  if(length(score_list) == 1) {
    score_list <- score_list[[1]]
  }else{
    score_list <- do.call(rbind, score_list)
  }

  # Plot if requested (only for single result or averaged)
  if (plot_it) {
    if(is.matrix(score_list)){
      p <- ncol(score_list)
      n <- nrow(score_list)

      plot(NULL,
           xlim=c(1-0.2, p+0.2), ylim=range(score_list),
           xaxt="n",
           ylab=paste0("Activity Score (", k, ")"), xlab="Input")
      axis(1, 1:p, 1:p)
      for(i in 1:p){
        points(rnorm(n, i, 0.025), score_list[,i], col="grey")
        points(i, mean(score_list[,i]), pch=17)
      }
    }else{
      # Single score vector
      plot(score_list,
           xlab = "Inputs", ylab = paste0("Activity Score (", k, ")"),
           pch = 16, cex = 2, col = "black",
           ylim = range(c(0, score_list)))
    }
  }

  return(score_list)
}



#' Co-Activity Scores
#'
#' This function computes the co-activity scores for main effects of the variables
#'
#' @param obj1 Either a BASS model, a matrix, or a list of matrices (with one element per MCMC iteration).
#' @param obj2 Either a BASS model or NULL. If NULL, then \code{obj1} should be a matrix (or list of matrices) corresponding to the Vfg matrix.
#' @param k The number of columns of W to consider
#' @param signed Use signed or unsigned version of coactivity scores?
#' @param mcmc.use a vector of indices telling which MCMC draws to use
#' @param norm Logical, should activity scores be normalized to have length one?
#' @param plot_it Logical, should a plot be made?
#' @param ... additional arguments passed to the corresponding `Cfg_bass` function.
#' @return the co-activity scores
#' @export
coactivity_scores <- function(obj1, obj2 = NULL, k = 1, signed = TRUE, mcmc.use = NULL, norm = FALSE, plot_it = FALSE, ...) {
  # Step 1: Get the co-Constantine matrix/matrices (Vfg)
  if (!is.null(obj2)) {
    # Case: both obj1 and obj2 are BASS models
    Vfg_list <- Cfg_bass(obj1, obj2, mcmc.use = mcmc.use, ...)

    if(is.matrix(Vfg_list)){
      Vfg_list <- list(Vfg_list)
    }

    for(i in seq_along(Vfg_list)){
      VV <- Vfg_list[[i]]
      Vfg_list[[i]] <- score_matrix_map(VV, function(V) (V + t(V))/2)
    }

  }else{
    # Case: Vfg is supplied directly as matrix or list of matrices
    if(is.matrix(obj1)){
      Vfg_list <- list(obj1)
    }else if(is.list(obj1) && all(sapply(obj1, is.matrix))){
      Vfg_list <- if (is.null(mcmc.use)) obj1 else obj1[mcmc.use]
    }else{
      stop("If obj2 is NULL, then obj1 must be a matrix or list of matrices.")
    }
  }

  if (any(vapply(Vfg_list, is.list, logical(1))))
    return(lapply(Vfg_list, coactivity_scores, k=k, signed=signed, norm=norm, plot_it=plot_it))

  # Step 2: Compute co-activity scores for each matrix
  score_list <- lapply(Vfg_list, function(V) {
    validate_score_rank(V, k)
    eig <- eigen(V, symmetric = TRUE)
    W <- eig$vectors
    lam <- eig$values

    if(!signed){
      lam <- abs(lam)
    }

    ord <- rev(order(abs(lam)))
    lam_ord <- lam[ord]
    W_ord <- W[, ord, drop = FALSE]

    Lam_k <- diag(lam_ord[1:k], k)
    W_k <- W_ord[, 1:k, drop = FALSE]
    res <- rowSums(W_k^2 %*% Lam_k)

    if(norm){
      res <- normalize_scores(res)
    }

    return(res)
  })

  # Step 3: Reduce if only one matrix
  if (length(score_list) == 1) {
    score_list <- score_list[[1]]
  } else {
    score_list <- do.call(rbind, score_list)
  }

  # Step 4: Plot if requested
  if (plot_it) {
    if (is.matrix(score_list)) {
      p <- ncol(score_list)
      n <- nrow(score_list)

      plot(NULL,
           xlim = c(1 - 0.2, p + 0.2), ylim = range(score_list),
           xaxt = "n",
           ylab = paste0("Coactivity Score (", k, ")"), xlab = "Input")
      axis(1, 1:p, 1:p)
      for (i in 1:p) {
        points(rnorm(n, i, 0.025), score_list[, i], col = "grey")
        points(i, mean(score_list[, i]), pch = 17)
      }
    } else {
      plot(score_list,
           xlab = "Inputs", ylab = paste0("Coactivity Score (", k, ")"),
           pch = 17, col = "black",
           ylim = range(c(0, score_list)))
    }
  }

  return(score_list)
}


#' Concordance
#'
#' This function computes the concordance between two models
#'
#' @param obj1 Either a BASS model or a matrix (or a list of matrices) with one element per MCMC iteration, corresponding to Cf.
#' @param obj2 Either a BASS model or a matrix (or a list of matrices) with one element per MCMC iteration, corresponding to Cg.
#' @param Cfg A matrix or list of matrices corresponding to Cfg. Required if obj1/obj2 are not both BASS models.
#' @param mcmc.use a two-column matrix of MCMC indices corresponding to mod1 and mod2 respectively.
#' @param ... additional arguments passed to the corresponding `C_bass` or `Cfg_bass` function.
#' @return A scalar or vector of concordance scores, or a list by time when multiple posterior draws are requested at multiple times. All three moments use the same input prior; the default is uniform over the first model's training ranges.
#' @export
concordance <- function(obj1, obj2, Cfg = NULL, mcmc.use = NULL, ...) {
  # Step 1: If both inputs are BASS models
  if (("bass" %in% class(obj1) || "bassBasis" %in% class(obj1)) &&
      ("bass" %in% class(obj2) || "bassBasis" %in% class(obj2))) {

    mcmc.use <- bass_draw_pairs(mcmc.use, obj1, obj2)

    args <- list(...)
    if (is.null(args$func.use)) {
      functional <- if (inherits(obj1, "bassBasis")) obj1 else
        if (inherits(obj2, "bassBasis")) obj2 else
        if (isTRUE(obj1$func)) obj1 else if (isTRUE(obj2$func)) obj2 else NULL
      if (!is.null(functional)) args$func.use <- aggregation_grid(functional, NULL, args$func.true)
    }
    if (is.null(args$prior)) {
      reference <- if (inherits(obj1, "bassBasis")) obj1$mod.list[[1]] else obj1
      args$prior <- bass_native_prior(reference, NULL)
    }
    Cf_list <- do.call(C_bass, c(list(mod=obj1, mcmc.use=mcmc.use[,1]), args))
    Cg_list <- do.call(C_bass, c(list(mod=obj2, mcmc.use=mcmc.use[,2]), args))
    Cfg_list <- do.call(Cfg_bass, c(list(mod1=obj1, mod2=obj2, mcmc.use=mcmc.use), args))

    has_time <- is.list(Cfg_list) && (nrow(mcmc.use) == 1L || is.list(Cfg_list[[1L]]))
    if (has_time) {
      if (inherits(obj1, "bass") && !isTRUE(obj1$func)) Cf_list <- rep(list(Cf_list), length(Cfg_list))
      if (inherits(obj2, "bass") && !isTRUE(obj2$func)) Cg_list <- rep(list(Cg_list), length(Cfg_list))
    }

    # Ensure each is a list
    if (is.matrix(Cf_list)) Cf_list <- list(Cf_list)
    if (is.matrix(Cg_list)) Cg_list <- list(Cg_list)
    if (is.matrix(Cfg_list)) Cfg_list <- list(Cfg_list)

  } else {
    # Otherwise, we expect all to be provided
    if (is.null(Cfg)) stop("If obj1 and obj2 are not both BASS models, Cfg must be supplied.")

    # Coerce each input to a list of matrices
    to_list <- function(x) if (is.matrix(x)) list(x) else if (is.list(x) && all(sapply(x, is.matrix))) x else stop("Each object must be a matrix or list of matrices.")

    Cf_list <- to_list(obj1)
    Cg_list <- to_list(obj2)
    Cfg_list <- to_list(Cfg)
  }

  score_concordance(Cf_list, Cg_list, Cfg_list)
}


#' Gradient-Based Shapley Values
#'
#' This function computes the Shapley Values (gradient-based) as described by Duan and Okten (2023).
#'
#' @param obj Either a BASS model, a matrix, or a list of matrices (with one element per MCMC iteration)
#' @param mcmc.use a vector of indices telling which MCMC draws to use
#' @param norm Logical, should Shapley values be normalized to have length one?
#' @param plot_it Logical, should a plot be made?
#' @param ... additional arguments passed to the corresponding `C_bass` function.
#' @references Duan, Hui, and Giray Okten. "Derivative-based Shapley value for global sensitivity analysis and machine learning explainability." International Journal for Uncertainty Quantification 15.1 (2025).
#' @return the Shapley values
#' @export
shapley_grad <- function(obj, mcmc.use = NULL, norm = FALSE, plot_it = FALSE, ...) {
  # Coerce to list of C matrices
  if ("bass" %in% class(obj) || "bassBasis" %in% class(obj)) {
    C_list <- C_bass(obj, mcmc.use = mcmc.use, ...)
    if (is.matrix(C_list)) C_list <- list(C_list)
  } else if (is.matrix(obj)) {
    C_list <- list(obj)
  } else if (is.list(obj) && all(sapply(obj, is.matrix))) {
    C_list <- if (is.null(mcmc.use)) obj else obj[mcmc.use]
  } else {
    stop("Input 'obj' must be a BASS model, a matrix, or a list of matrices.")
  }

  if (any(vapply(C_list, is.list, logical(1))))
    return(lapply(C_list, shapley_grad, norm=norm, plot_it=plot_it))

  # Compute Shapley values per matrix
  score_list <- lapply(C_list, function(C) {
    absC <- abs(C)
    phi <- rowSums(absC)
    diagC <- diag(C)
    phi <- 0.5 * (phi + diagC)
    if (norm) {
      phi <- normalize_scores(phi)
    }
    return(phi)
  })

  # Reduce
  if (length(score_list) == 1) {
    score_list <- score_list[[1]]
  } else {
    score_list <- do.call(rbind, score_list)
  }

  # Plot if requested
  if (plot_it) {
    if (is.matrix(score_list)) {
      p <- ncol(score_list)
      n <- nrow(score_list)

      plot(NULL,
           xlim = c(1 - 0.2, p + 0.2), ylim = range(score_list),
           xaxt = "n",
           ylab = "Shapley Value", xlab = "Input")
      axis(1, 1:p, 1:p)
      for (i in 1:p) {
        points(rnorm(n, i, 0.025), score_list[, i], col = "grey")
        points(i, mean(score_list[, i]), pch = 17)
      }
    } else {
      plot(score_list,
           xlab = "Inputs", ylab = "Shapley Value",
           pch = 16, col = "black",
           ylim = range(c(0, score_list)))
    }
  }

  return(score_list)
}

#' Derivative-Based Shapley Values (Alias)
#'
#' Alias for [shapley_grad()]. See `?shapley_grad` for documentation.
#'
#' @inheritParams shapley_grad
#' @export
derSHAP <- function(...) {
  shapley_grad(...)
}


#' Gradient-Based Co-Shapley Values
#'
#' This function computes co-Shapley values from the cross-partial covariance matrix Cfg.
#'
#' @param obj1 A BASS model, or a matrix or list of matrices representing Cfg.
#' @param obj2 Either a BASS model (if computing Cfg from two models), or NULL (if Cfg is passed in directly).
#' @param mcmc.use Vector of MCMC draws to use (for BASS models).
#' @param use_Vfg Logical (default FALSE). Should the symmetrized matrix Vfg = (Cfg + Cgf)/2 be used?
#' @param norm Logical. Should values be normalized to unit length?
#' @param plot_it Logical. Should a plot be produced?
#' @param ... Additional arguments passed to \code{Cfg_bass()} if computing from BASS models.
#' @details Each score is the signed diagonal entry plus one quarter of the sum of absolute off-diagonal entries in its row and column. For a self-comparison this reduces to \code{shapley_grad}. With \code{use_Vfg=TRUE}, symmetrization is applied before taking absolute values.
#' @return A vector or matrix of co-Shapley scores.
#' @export
coshapley_grad <- function(obj1, obj2 = NULL, mcmc.use = NULL, use_Vfg=FALSE, norm = FALSE, plot_it = FALSE, ...) {
  # Step 1: Construct the list of Cfg matrices
  if (!is.null(obj2)) {
    # obj1 and obj2 are BASS models — compute Cfg
    Cfg_list <- Cfg_bass(obj1, obj2, mcmc.use = mcmc.use, ...)
    if (is.matrix(Cfg_list)) Cfg_list <- list(Cfg_list)

  } else {
    # Assume obj1 is a matrix or list of matrices representing Cfg
    if (is.matrix(obj1)) {
      Cfg_list <- list(obj1)
    } else if (is.list(obj1) && all(sapply(obj1, is.matrix))) {
      Cfg_list <- obj1
      if (!is.null(mcmc.use)) {
        Cfg_list <- Cfg_list[mcmc.use]
      }
    } else {
      stop("If obj2 is NULL, obj1 must be a matrix or list of matrices representing Cfg.")
    }
  }

  if (use_Vfg) Cfg_list <- score_matrix_map(Cfg_list, function(C) (C+t(C))/2)
  if (any(vapply(Cfg_list, is.list, logical(1))))
    return(lapply(Cfg_list, coshapley_grad, norm=norm, plot_it=plot_it))

  # Step 2: Compute co-Shapley values
  score_list <- lapply(Cfg_list, function(Cfg) {
    # Full signed diagonal plus one quarter of each off-diagonal row/column.
    off_diagonal <- abs(Cfg)
    diag(off_diagonal) <- 0
    phi <- diag(Cfg) + (rowSums(off_diagonal)+colSums(off_diagonal))/4
    if (norm) {
      phi <- normalize_scores(phi)
    }
    return(phi)
  })

  # Step 3: Reduce if single matrix
  if (length(score_list) == 1) {
    score_list <- score_list[[1]]
  } else {
    score_list <- do.call(rbind, score_list)
  }

  # Step 4: Plot if requested
  if (plot_it) {
    if (is.matrix(score_list)) {
      p <- ncol(score_list)
      n <- nrow(score_list)

      plot(NULL,
           xlim = c(1 - 0.2, p + 0.2), ylim = range(score_list),
           xaxt = "n",
           ylab = "Co-Shapley Value", xlab = "Input")
      axis(1, 1:p, 1:p)
      for (i in 1:p) {
        points(rnorm(n, i, 0.025), score_list[, i], col = "grey")
        points(i, mean(score_list[, i]), pch = 17)
      }
    } else {
      plot(score_list,
           xlab = "Inputs", ylab = "Co-Shapley Value",
           pch = 16, col = "black",
           ylim = range(c(0, score_list)))
    }
  }

  return(score_list)
}

#' Derivative-Based Shapley Values (Alias)
#'
#' Alias for [coshapley_grad()]. See `?coshapley_grad` for documentation.
#'
#' @inheritParams coshapley_grad
#' @export
coderSHAP <- function(...) {
  coshapley_grad(...)
}
