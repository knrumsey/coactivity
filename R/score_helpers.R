normalize_scores <- function(x) {
  magnitude <- sqrt(sum(x^2))
  if (magnitude == 0) x else x/magnitude
}

validate_score_rank <- function(C, k) {
  if (!is.matrix(C) || nrow(C) != ncol(C) || any(!is.finite(C)))
    stop("Scores require finite square matrices")
  if (length(k) != 1L || !is.finite(k) || k != floor(k) || k < 1 || k > ncol(C))
    stop("k must be an integer between 1 and the number of inputs")
}

score_matrix_map <- function(x, fun) {
  if (is.matrix(x)) return(fun(x))
  if (!is.list(x) || !length(x)) stop("Expected a matrix or nonempty list of matrices")
  lapply(x, score_matrix_map, fun=fun)
}

score_concordance <- function(Cf, Cg, Cfg) {
  if (is.matrix(Cf) && is.matrix(Cg) && is.matrix(Cfg)) {
    if (!identical(dim(Cf), dim(Cg)) || !identical(dim(Cf), dim(Cfg)))
      stop("Concordance matrices must have matching dimensions")
    a <- sum(diag(Cf)); b <- sum(diag(Cg))
    if (a <= 0 || b <= 0) return(NA_real_)
    return(sum(diag(Cfg))/sqrt(a*b))
  }
  if (!is.list(Cf) || !is.list(Cg) || !is.list(Cfg)) stop("Concordance results have incompatible structure")
  sizes <- c(length(Cf), length(Cg), length(Cfg))
  n <- min(sizes)
  if (length(unique(sizes)) != 1L)
    warning("Cf, Cg, and Cfg have different lengths; truncating to minimum length (", n, ").")
  res <- lapply(seq_len(n), function(i) score_concordance(Cf[[i]], Cg[[i]], Cfg[[i]]))
  if (all(vapply(res, function(x) is.numeric(x) && length(x) == 1L, logical(1))))
    return(unname(unlist(res)))
  res
}
