augmentation_pca <- function(mod, grid, U=rep(1, length(grid)), mu=0, sigma=1) {
  structure(list(mod.list=list(mod), dat=list(n.pc=1L, basis=matrix(U, ncol=1),
    y.m=rep(mu, length.out=length(grid)), y.s=rep(sigma, length.out=length(grid)),
    y=matrix(0, nrow(mod$xx.des), length(grid)), xx=conversion_native_x(mod))),
    class=c('custom_pca', 'bassBasis'))
}

augmentation_scalar <- function(beta=rbind(c(5, 1, 2), c(-2, 3, 1))) {
  conversion_fixture(list(list(list(d=1, k=1, s=1), list(d=2, k=6, s=1))), beta)
}

test_that('augmented component moments retain intercepts and constant-only draws', {
  f <- augmentation_scalar(matrix(c(5,1,2),1))
  z <- basslc2bass(list(f), weights=0, offset=4)
  obj <- Cfg_aug_bass_univariate(f, f)
  expect_equal(obj$Cfg, tcrossprod(c(1,2)))
  expect_equal(obj$Lfg, c(6.5,13))
  expect_equal(obj$Lgf, obj$Lfg)
  expect_equal(obj$lfg, 128/3)
  constant <- Cfg_aug_bass_univariate(z, f)
  expect_equal(constant$Cfg, matrix(0,2,2))
  expect_equal(constant$Lfg, c(4,8))
  expect_equal(constant$Lgf, c(0,0))
  expect_equal(constant$lfg, 26)
  expect_equal(Cfg_aug_bass_univariate(z,z)$lfg, 16)
})

test_that('time priors are continuous probability densities on the actual grid', {
  f <- augmentation_scalar(matrix(c(5,1,2),1))
  grid <- c(2, 2.3, 6)
  mod <- augmentation_pca(f, grid)
  expected <- matrix(0,3,3); expected[1:2,1:2] <- C_bass(f)
  expect_equal(C_aug_bass(mod, func.true=grid), expected)
  px <- lapply(seq_len(2), function(j) list(dist='uniform', trunc=f$range.des[,j]))
  priors <- list(list(dist='uniform',trunc=c(2.4,5.5)),
    list(dist='normal', mean=c(3,5), sd=c(0.5,0.3), weights=c(0.3,0.7), trunc=c(2.4,5.5)),
    list(dist='gamma', shape=3, scale=1, trunc=c(2.4,5.5)))
  for (pr in priors) expect_equal(C_aug_bass(mod, c(px,list(pr)), func.true=grid), expected, tolerance=1e-8)
  unit <- augmentation_pca(f, c(0,0.1,1))
  expect_equal(C_aug_bass(unit, c(px,list(list(dist='beta',shape1=.5,shape2=.5,trunc=c(0,1))))), expected, tolerance=1e-8)
  expect_error(C_aug_bass(mod, c(px,list(list(dist='uniform',trunc=c(0,7)))), func.true=grid), 'within func.true')
  expect_error(C_aug_bass(mod, func.true=c(2,2,6)), 'strictly increasing')
  expect_error(C_aug_bass(augmentation_pca(f, 0)), 'at least two')
})

test_that('PCA time derivatives restore response mean, scale and component intercepts', {
  f <- augmentation_scalar(matrix(c(5,1,2),1))
  # f(x,t) = t + (2+t)*F(x), t in [2,6].
  grid <- c(2,3,6)
  mod <- augmentation_pca(f, grid, mu=grid, sigma=2+grid)
  EF <- 6.5; EF2 <- 128/3
  expected <- matrix(0,3,3)
  grad <- c(1/4,2/6)
  expected[1:2,1:2] <- (112/3)*tcrossprod(grad) # E[(2+t)^2]
  expected[1:2,3] <- expected[3,1:2] <- 6*(1+EF)*grad
  expected[3,3] <- 1+2*EF+EF2
  expect_equal(C_aug_bass(mod, func.true=grid, use_native_scale=TRUE), expected)
  expect_equal(C_aug_bass(mod, func.true=grid), expected*tcrossprod(c(4,6,4)))
  expect_equal(Cfg_aug_bass(mod,mod,func.true=grid), C_aug_bass(mod,func.true=grid))
  # Two grid points suffice for the same interpolated response.
  expect_equal(C_aug_bass(augmentation_pca(f,c(2,6),mu=c(2,6),sigma=c(4,8)),func.true=c(2,6)),
               C_aug_bass(mod,func.true=grid))
})

# Independent tensor Gauss quadrature and finite differences of reconstructed
# BASS predictions; all points lie strictly between time and spline knots.
augmentation_quadrature <- function(a,b,grid,draw1=1,draw2=1) {
  x <- as.matrix(expand.grid((1+c(-1,1)/sqrt(3))/2,(1+c(-1,1)/sqrt(3))/2))
  native <- sweep(sweep(x,2,c(4,6),'*'),2,c(10,-3),'+')
  predict_at <- function(mod, point, draw) {
    tt <- point[3]
    interp <- function(y) approx(grid, y, tt)$y
    scores <- vapply(mod$mod.list, function(m) as.numeric(BASS:::predict.bass(m,matrix(point[1:2],1),mcmc.use=draw)),numeric(1))
    interp(mod$dat$y.m) + interp(mod$dat$y.s)*sum(scores*apply(mod$dat$basis,2,interp))
  }
  grad <- function(mod,point,draw) vapply(1:3,function(j) {
    plus <- minus <- point; plus[j] <- plus[j]+1e-5; minus[j] <- minus[j]-1e-5
    (predict_at(mod,plus,draw)-predict_at(mod,minus,draw))/2e-5
  },numeric(1))
  C <- matrix(0,3,3)
  for (i in seq_len(length(grid)-1)) {
    dt <- diff(grid)[i]; times <- grid[i]+dt*(1+c(-sqrt(3/5),0,sqrt(3/5)))/2
    w <- c(5,8,5)/18*dt/diff(range(grid))
    for (j in seq_along(times)) for (r in seq_len(nrow(native))) {
      point <- c(native[r,],times[j])
      C <- C + w[j]/nrow(native)*tcrossprod(grad(a,point,draw1),grad(b,point,draw2))
    }
  }
  C
}

test_that('PCA cross blocks match prediction quadrature and preserve paired draw order', {
  f <- augmentation_scalar()
  g <- augmentation_scalar(rbind(c(2,-3,4),c(7,2,-1)))
  grid <- c(2,2.3,6)
  a <- augmentation_pca(f,grid,U=c(1,-2,3),mu=c(2,1,4),sigma=c(1,2,3))
  b <- augmentation_pca(g,grid,U=c(2,1,-1),mu=c(-1,3,2),sigma=c(2,1,4))
  pairs <- rbind(c(2,1),c(1,2),c(2,1))
  actual <- Cfg_aug_bass(a,b,mcmc.use=pairs,use_native_scale=TRUE,func.true=grid)
  expect_length(actual,3)
  for (r in 1:2) expect_equal(actual[[r]],augmentation_quadrature(a,b,grid,pairs[r,1],pairs[r,2]),tolerance=1e-7)
  expect_equal(actual[[3]],actual[[1]])
  reverse <- Cfg_aug_bass(b,a,mcmc.use=pairs[,2:1],use_native_scale=TRUE,func.true=grid)
  expect_equal(actual,lapply(reverse,t))
  self <- C_aug_bass(a,mcmc.use=c(2,1,2),func.true=grid)
  expect_equal(self[[1]],self[[3]])
  expect_true(all(eigen(self[[1]],symmetric=TRUE)$values > -1e-9))
})

test_that('nonuniform time moments and one-input augmentation retain all blocks', {
  f <- augmentation_scalar(matrix(c(5,1,2),1))
  grid <- c(0,.2,1)
  mod <- augmentation_pca(f,grid,U=grid)
  px <- lapply(seq_len(2),function(j) list(dist='uniform',trunc=f$range.des[,j]))
  priors <- list(
    list(pr=list(dist='uniform',trunc=c(.13,.84)),density=function(t) dunif(t,.13,.84)),
    list(pr=list(dist='normal',mean=.63,sd=.02,trunc=c(0,1)),density=function(t) dnorm(t,.63,.02)),
    list(pr=list(dist='beta',shape1=.5,shape2=2,trunc=c(0,1)),density=function(t) dbeta(t,.5,2)))
  for (item in priors) {
    bounds <- item$pr$trunc
    mass <- integrate(item$density,bounds[1],bounds[2])$value
    E1 <- integrate(function(t) t*item$density(t)/mass,bounds[1],bounds[2])$value
    E2 <- integrate(function(t) t^2*item$density(t)/mass,bounds[1],bounds[2])$value
    expected <- matrix(0,3,3)
    expected[1:2,1:2] <- E2*tcrossprod(c(1,2))
    expected[3,1:2] <- expected[1:2,3] <- E1*c(6.5,13)
    expected[3,3] <- 128/3
    expect_equal(C_aug_bass(mod,c(px,list(item$pr)),func.true=grid),expected,tolerance=1e-7)
  }
  one <- conversion_fixture(list(list(list(d=1,k=1,s=1))),matrix(c(5,1),1))
  one$xx.des <- one$xx.des[,1,drop=FALSE]; one$range.des <- one$range.des[,1,drop=FALSE]
  one$p <- one$pdes <- 1L; one$cx <- 'numeric'
  pca <- augmentation_pca(one,c(0,1),U=c(0,1))
  expect_equal(C_aug_bass(pca),matrix(c(1/3,2.75,2.75,91/3),2))
})
