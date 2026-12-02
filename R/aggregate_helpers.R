aggregation_grid <- function(mod, func.use, func.true) {
  if (!is.null(func.use)) return(func.use)
  if (inherits(mod, "bassBasis")) {
    if (!is.null(func.true)) return(func.true)
    return(seq(0, 1, length.out=nrow(mod$dat$basis)))
  }
  if (inherits(mod, "list")) return(seq(0, 1, length.out=length(mod)))
  if (inherits(mod, "bass") && isTRUE(mod$func)) {
    if (mod$pfunc != 1L) stop("Time aggregation requires one functional coordinate")
    return(as.numeric(mod$xx.func))
  }
  stop("Aggregation requires a functional model or a list of scalar models")
}

aggregation_weights <- function(grid, prior_func, default=FALSE) {
  n <- length(grid)
  if (!is.numeric(grid) || !n || any(!is.finite(grid)) || is.unsorted(grid, strictly=TRUE))
    stop("func.use must be a nonempty, finite, strictly increasing grid")
  if (default) prior_func <- function(t) rep(1, length(t))
  density <- is.function(prior_func)
  weights <- if (density) prior_func(grid) else prior_func
  if (length(weights) != n || any(!is.finite(weights)) || any(weights < 0))
    stop("Time weights must be finite, nonnegative and match func.use")
  if (density && n > 1L) {
    steps <- diff(grid)
    widths <- (c(0, steps)+c(steps, 0))/2
    weights <- weights*widths
  }
  if (sum(weights) <= 0) stop("Time weights must have positive total mass")
  weights/sum(weights)
}

aggregate_matrices <- function(res, weights, list_input=FALSE) {
  n <- length(weights)
  if (n == 1L && !list_input) return(res)
  if (!is.list(res) || length(res) != n) stop("Time grid does not match the matrix output")
  res <- lapply(res, function(x) if (is.matrix(x)) list(x) else x)
  ndraw <- lengths(res)
  if (length(unique(ndraw)) != 1L || ndraw[1] < 1L) stop("Time points have inconsistent posterior draws")
  out <- lapply(seq_len(ndraw[1]), function(r) {
    Reduce(`+`, lapply(seq_len(n), function(i) weights[i]*res[[i]][[r]]))
  })
  if (length(out) == 1L) out[[1L]] else out
}
