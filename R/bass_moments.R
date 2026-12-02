# Shared validation and cross moments for scalar, continuous, degree-one models.
validate_bass_calculus <- function(mod, analytic=TRUE) {
  if (!inherits(mod, "bass")) stop("mod must be a fitted BASS model")
  if (isTRUE(mod$cat) || isTRUE(mod$pcat > 0))
    stop("Gradient calculations require continuous inputs; categorical inputs are not supported")
  if (isTRUE(mod$func)) stop("Convert functional models before scalar gradient calculations")
  if (analytic && !is.null(mod$degree) && mod$degree != 1)
    stop("Analytic moments support degree=1 only; use Monte Carlo for higher spline degrees")
  if (mod$pdes < 1L || any(!is.finite(mod$range.des)) ||
      any(apply(mod$range.des, 2, diff) <= 0)) stop("Input ranges must have positive finite widths")
  invisible(NULL)
}

bass_draw_count <- function(mod) {
  if (inherits(mod, "bassBasis")) {
    if (!length(mod$mod.list)) stop("PCA model must contain component models")
    return(min(vapply(mod$mod.list, bass_draw_count, integer(1))))
  }
  length(mod$nbasis)
}

bass_draws <- function(draws, mod) {
  if (is.null(draws)) draws <- bass_draw_count(mod)
  if (!is.null(dim(draws)) && (length(dim(draws)) != 2L || ncol(draws) != 1L))
    stop("mcmc.use must be a vector or one-column matrix for a single model")
  if (!is.numeric(draws) || !length(draws) || any(!is.finite(draws)) ||
      any(draws != floor(draws) | draws < 1 | draws > bass_draw_count(mod)))
    stop("mcmc.use must index draws available in the model")
  draws
}

bass_draw_pairs <- function(draws, mod1, mod2) {
  if (is.null(draws)) draws <- min(bass_draw_count(mod1), bass_draw_count(mod2))
  draws <- as.matrix(draws)
  if (ncol(draws) == 1L) draws <- cbind(draws, draws)
  if (ncol(draws) != 2L) stop("mcmc.use must have one or two columns")
  bass_draws(draws[, 1], mod1)
  bass_draws(draws[, 2], mod2)
  draws
}

bass_native_prior <- function(mod, prior) {
  p <- mod$pdes
  if (is.null(prior)) prior <- rep(list(list(dist="uniform")), p)
  if (!is.list(prior) || length(prior) != p) stop("prior must contain one marginal per input")
  lapply(seq_len(p), function(j) {
    pr <- prior[[j]]
    if (is.null(pr$trunc)) pr$trunc <- mod$range.des[, j]
    prepare_truncated_prior(pr)
  })
}

# Include the intercept as a constant basis. Each coordinate factor is a*x+b
# on [lower, upper], expressed in shared integration coordinates using its own knots.
bass_basis_factors <- function(mod, draw, intercept=TRUE, reference=mod$range.des) {
  n <- mod$nbasis[draw]
  rows <- n + as.integer(intercept)
  a <- matrix(0, rows, mod$pdes)
  b <- matrix(1, rows, mod$pdes)
  lower <- matrix(-Inf, rows, mod$pdes)
  upper <- matrix(Inf, rows, mod$pdes)
  structure <- mod$model.lookup[draw]
  widths <- apply(mod$range.des, 2, diff)
  for (m in seq_len(n)) {
    nint <- if (is.null(mod$n.int.des)) sum(!is.na(mod$vars.des[structure, m, ])) else mod$n.int.des[structure, m]
    slots <- seq_len(nint)
    vars <- mod$vars.des[structure, m, slots]
    signs <- mod$signs.des[structure, m, slots]
    if (anyDuplicated(vars)) stop("Repeated input variables within a basis are not supported")
    knots <- vapply(seq_along(vars), function(h) {
      if (isTRUE(mod$wasfunc) || inherits(mod, "gbass")) mod$knots.des[structure, m, slots[h]]
      else mod$xx.des[mod$knotInd.des[structure, m, slots[h]], vars[h]]
    }, numeric(1))
    normalizers <- (signs+1)/2 - signs*knots
    # BASS sets the entire product normalizer to one when it is zero.
    if (inherits(mod, "gbass") || any(normalizers == 0)) normalizers[] <- 1
    for (h in seq_along(vars)) {
      j <- vars[h]
      knot <- knots[h]
      slope <- signs[h]/normalizers[h]
      ref_width <- diff(reference[, j])
      ref_knot <- (mod$range.des[1, j]-reference[1, j] + widths[j]*knot)/ref_width
      r <- m + as.integer(intercept)
      a[r, j] <- slope*ref_width/widths[j]
      b[r, j] <- slope*((reference[1, j]-mod$range.des[1, j])/widths[j]-knot)
      if (signs[h] > 0) lower[r, j] <- ref_knot else upper[r, j] <- ref_knot
    }
  }
  list(a=a, b=b, lower=lower, upper=upper)
}

# Work near zero for normal/uniform inputs to avoid cancellation on shifted
# training ranges. Beta/gamma retain their native support and parameterization.
bass_integration_coordinates <- function(mod, prior) {
  prior <- bass_native_prior(mod, prior)
  reference <- mod$range.des
  for (j in seq_len(mod$pdes)) {
    pr <- prior[[j]]
    if (pr$dist %in% c("beta", "gamma")) {
      reference[, j] <- c(0,1)
    } else {
      width <- diff(reference[, j])
      pr$trunc <- (pr$trunc-reference[1, j])/width
      if (pr$dist == "normal") {
        pr$mean <- (pr$mean-reference[1, j])/width
        pr$sd <- pr$sd/width
        # Canonical fields take precedence over retained legacy aliases.
        pr$mu <- pr$sigma <- NULL
      }
      prior[[j]] <- prepare_truncated_prior(pr)
    }
  }
  list(prior=prior, reference=reference)
}

# Cache basis-pair integrals between changes of model structure. Rectangular
# matrices retain their dimensions even for a single basis or input.
bass_cross_moments <- function(mod1, mod2, prior=NULL, mcmc.use=NULL,
                               use_native_scale=FALSE, moments=TRUE, verbose=FALSE) {
  validate_bass_calculus(mod1)
  validate_bass_calculus(mod2)
  p <- mod1$pdes
  if (p != mod2$pdes) stop("Models must have the same number of input variables")
  pairs <- bass_draw_pairs(mcmc.use, mod1, mod2)
  coordinates <- bass_integration_coordinates(mod1, prior)
  prior <- coordinates$prior
  reference <- coordinates$reference
  ref_widths <- apply(reference, 2, diff)
  widths1 <- apply(mod1$range.des, 2, diff)
  widths2 <- apply(mod2$range.des, 2, diff)
  out <- lapply(c("Cfg", "Lfg", "Lgf", "lfg"), function(x) vector("list", nrow(pairs)))
  names(out) <- c("Cfg", "Lfg", "Lgf", "lfg")
  previous <- NULL
  for (r in seq_len(nrow(pairs))) {
    if (verbose && (r == 1L || r == nrow(pairs) || r %% max(1L, floor(nrow(pairs)/5)) == 0L))
      cat("Processing posterior pair", r, "of", nrow(pairs), "\n")
    d1 <- pairs[r, 1]; d2 <- pairs[r, 2]
    key <- c(mod1$model.lookup[d1], mod2$model.lookup[d2])
    beta1 <- mod1$beta[d1, seq_len(mod1$nbasis[d1]+1L)]
    beta2 <- mod2$beta[d2, seq_len(mod2$nbasis[d2]+1L)]
    if (!moments) { beta1 <- beta1[-1]; beta2 <- beta2[-1] }
    n1 <- length(beta1); n2 <- length(beta2)
    if (!identical(key, previous)) {
      f <- bass_basis_factors(mod1, d1, moments, reference)
      g <- bass_basis_factors(mod2, d2, moments, reference)
      H <- Df <- Dg <- DD <- vector("list", p)
      for (j in seq_len(p)) {
        lo <- outer(f$lower[, j], g$lower[, j], pmax)
        hi <- outer(f$upper[, j], g$upper[, j], pmin)
        # Many basis pairs have identical support in a given coordinate.
        bounds <- match(lo, unique(as.vector(lo))) + length(unique(as.vector(lo))) *
          (match(hi, unique(as.vector(hi)))-1L)
        first <- which(!duplicated(bounds))
        index <- match(bounds, bounds[first])
        E <- lapply(0:2, function(pow) {
          values <- vapply(first, function(k) XI_FUNC(pow, lo[k], hi[k], prior[[j]]), numeric(1))
          matrix(values[index], n1, n2)
        })
        aa <- outer(f$a[, j], g$a[, j])
        ab <- outer(f$a[, j], g$b[, j])
        ba <- outer(f$b[, j], g$a[, j])
        bb <- outer(f$b[, j], g$b[, j])
        H[[j]] <- aa*E[[3]] + (ab+ba)*E[[2]] + bb*E[[1]]
        Df[[j]] <- aa*E[[2]] + ab*E[[1]]
        Dg[[j]] <- aa*E[[2]] + ba*E[[1]]
        DD[[j]] <- aa*E[[1]]
      }
      product <- function(exclude) Reduce(`*`, H[setdiff(seq_len(p), exclude)], init=matrix(1, n1, n2))
      entry <- function(i, j) if (i == j) DD[[i]]*product(i) else Df[[i]]*Dg[[j]]*product(c(i,j))
      # Cache small contractions across draws, but avoid p^2*M1*M2 storage
      # for high-dimensional models. Large entries are contracted one at a time.
      C <- NULL
      if (p*p*n1*n2 <= 1e6) {
        C <- vector("list", p*p)
        for (j in seq_len(p)) for (i in seq_len(p)) C[[i+(j-1L)*p]] <- entry(i,j)
      }
      if (moments) {
        FG <- GF <- vector("list", p)
        for (j in seq_len(p)) {
          FG[[j]] <- Dg[[j]]*product(j) # E[f grad(g)]
          GF[[j]] <- Df[[j]]*product(j) # E[g grad(f)]
        }
        FF <- product(integer())
      }
      previous <- key
    }
    weights <- outer(beta1, beta2)
    contract <- function(A) sum(A*weights)
    Cfg <- if (is.null(C)) {
      matrix(vapply(seq_len(p*p), function(k)
        contract(entry((k-1L) %% p+1L, (k-1L) %/% p+1L)), numeric(1)), p, p)
    } else matrix(vapply(C, contract, numeric(1)), p, p)
    Cfg <- Cfg/outer(ref_widths, ref_widths)
    if (!use_native_scale) Cfg <- Cfg*outer(widths1, widths2)
    out$Cfg[[r]] <- Cfg
    if (moments) {
      out$Lfg[[r]] <- vapply(FG, contract, numeric(1))/ref_widths * if (use_native_scale) 1 else widths2
      out$Lgf[[r]] <- vapply(GF, contract, numeric(1))/ref_widths * if (use_native_scale) 1 else widths1
      out$lfg[[r]] <- contract(FF)
    }
  }
  if (!moments) {
    res <- out$Cfg
    names(res) <- paste(pairs[,1], pairs[,2], sep=", ")
    class(res) <- "CoConstantineMatrix"
    return(if (length(res) == 1L) res[[1L]] else res)
  }
  lapply(out, function(x) if (length(x) == 1L) x[[1L]] else x)
}

bass_first_moments <- function(mod, prior, mcmc.use, gradient=FALSE, use_native_scale=FALSE) {
  validate_bass_calculus(mod)
  draws <- bass_draws(mcmc.use, mod)
  coordinates <- bass_integration_coordinates(mod, prior)
  prior <- coordinates$prior
  ref_widths <- apply(coordinates$reference, 2, diff)
  widths <- apply(mod$range.des, 2, diff)
  previous <- NULL
  cached <- NULL
  res <- lapply(draws, function(draw) {
    structure <- mod$model.lookup[draw]
    if (!identical(structure, previous)) {
      f <- bass_basis_factors(mod, draw, reference=coordinates$reference)
      H <- D <- matrix(0, nrow(f$a), mod$pdes)
      for (j in seq_len(mod$pdes)) for (m in seq_len(nrow(H))) {
        if (f$a[m,j] == 0) { H[m,j] <- f$b[m,j]; next }
        E0 <- XI_FUNC(0, f$lower[m,j], f$upper[m,j], prior[[j]])
        E1 <- XI_FUNC(1, f$lower[m,j], f$upper[m,j], prior[[j]])
        H[m,j] <- f$a[m,j]*E1 + f$b[m,j]*E0
        D[m,j] <- f$a[m,j]*E0
      }
      if (gradient) {
        basis <- vapply(seq_len(mod$pdes), function(j) {
          A <- H; A[,j] <- D[,j]
          apply(A, 1, prod)
        }, numeric(nrow(H)))
        dim(basis) <- c(nrow(H), mod$pdes)
      } else basis <- apply(H, 1, prod)
      # Assign into the enclosing frame to reuse across posterior draws.
      cached <<- basis
      previous <<- structure
    }
    beta <- mod$beta[draw, seq_len(mod$nbasis[draw]+1L)]
    value <- as.numeric(crossprod(beta, cached))
    if (!gradient) return(value)
    value <- value/ref_widths * if (use_native_scale) 1 else widths
    matrix(value, mod$pdes, 1L)
  })
  if (length(res) == 1L) return(res[[1L]])
  if (gradient) class(res) <- "ConstantineVector"
  res
}
