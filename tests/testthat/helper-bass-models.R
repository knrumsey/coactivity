# Small, exact BASS objects; predictions from BASS provide the independent oracle.
conversion_fixture <- function(bases, beta, lookup=rep(1L, nrow(beta)), functional=FALSE,
                               degree=1, cache=TRUE) {
  X <- cbind(c(0, 0.2, 0.4, 0.6, 0.8, 1), c(1, 0.2, 0.8, 0.4, 0.6, 0))
  tt <- matrix(c(0, 0.4, 1), ncol=1)
  nb <- lengths(bases)
  M <- max(1L, nb)
  vd <- sd <- kd <- array(NA_real_, c(length(bases), M, 2))
  vf <- sf <- kf <- array(NA_real_, c(length(bases), M, 1))
  nd <- nf <- matrix(NA_real_, length(bases), M)
  for (r in seq_along(bases)) for (m in seq_along(bases[[r]])) {
    b <- bases[[r]][[m]]
    n <- length(b$d)
    nd[r, m] <- n
    nf[r, m] <- as.integer(isTRUE(b$t))
    if (n) {
      vd[r, m, seq_len(n)] <- b$d
      kd[r, m, seq_len(n)] <- b$k
      sd[r, m, seq_len(n)] <- b$s
    }
    if (isTRUE(b$t)) {
      vf[r, m, 1] <- 1
      sf[r, m, 1] <- b$ts
      kf[r, m, 1] <- b$tk
    }
  }
  L <- nrow(beta)
  mod <- structure(list(beta=beta, nbasis=nb[lookup], model.lookup=lookup,
    n.models=length(bases), n.int.des=nd, knotInd.des=kd, vars.des=vd, signs.des=sd,
    xx.des=X, range.des=rbind(c(10, -3), c(14, 3)), maxInt.des=2L,
    p=2L, pdes=2L, pcat=0L, pfunc=as.integer(functional),
    func=functional, cat=FALSE, des=TRUE, cx=rep('numeric', 2), degree=degree,
    type=if (functional) '_des_func' else '_des', nmcmc=L, nburn=0, thin=1,
    s2=seq_len(L)/10, lam=seq_len(L), beta.prec=seq_len(L)+2,
    y=if (functional) outer(seq_len(nrow(X)), c(1, 2, 3)) else seq_len(nrow(X))), class='bass')
  if (functional) {
    mod$xx.func <- tt
    mod$range.func <- matrix(c(2, 6), 2, 1)
    mod$n.int.func <- nf
    mod$knotInd.func <- kf
    mod$vars.func <- vf
    mod$signs.func <- sf
    mod$maxInt.func <- 1L
  }
  if (cache) {
    pred <- BASS:::predict.bass(mod, conversion_native_x(mod))
    if (functional) {
      mod$yhat <- array(pred, c(L, nrow(X), nrow(tt)))
      mod$yhat.mean <- apply(mod$yhat, c(2, 3), mean)
    } else {
      mod$yhat <- matrix(pred, nrow=L)
      mod$yhat.mean <- colMeans(mod$yhat)
    }
  }
  mod
}

conversion_native_x <- function(mod) {
  sweep(sweep(mod$xx.des, 2, apply(mod$range.des, 2, diff), '*'), 2, mod$range.des[1, ], '+')
}
