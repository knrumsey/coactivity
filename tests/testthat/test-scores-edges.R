test_that('coactivity and co-Shapley self comparisons reduce to their ordinary scores', {
  f <- conversion_fixture(list(list(list(d=1,k=1,s=1),list(d=2,k=6,s=1))),matrix(c(5,1,2),1))
  C <- C_bass(f)
  expect_equal(coactivity_scores(f,f,k=2), c(1,4))
  expect_equal(coactivity_scores(f,f,k=2), activity_scores(f,k=2))
  expect_equal(coactivity_scores(f,f,k=2), coactivity_scores(C,k=2))
  expect_equal(coshapley_grad(f,f), shapley_grad(f))
  expect_equal(coderSHAP(f,f), derSHAP(f))
  expect_equal(coshapley_grad(diag(2)),c(1,1))
  A <- matrix(c(-2,6,-4,3),2)
  expect_equal(coshapley_grad(A),c(0.5,5.5))
  expect_equal(coshapley_grad(A),coshapley_grad(t(A)))
  expect_equal(coshapley_grad(A,use_Vfg=TRUE),coshapley_grad((A+t(A))/2))
  expect_equal(coactivity_scores(list(C,2*C),mcmc.use=2,k=2),coactivity_scores(2*C,k=2))
  for (score in list(activity_scores,coactivity_scores,shapley_grad,coshapley_grad))
    expect_equal(score(matrix(0,2,2),norm=TRUE),c(0,0))
  devices <- grDevices::dev.list()
  activity_scores(C,plot_it=FALSE)
  expect_identical(grDevices::dev.list(),devices)
  expect_error(activity_scores(C,k=0),'k must')
  expect_error(coactivity_scores(C,k=3),'k must')
})

test_that('rectangular cross bases, different designs and posterior duplicates are stable', {
  x <- list(d=1,k=2,s=1)
  f <- conversion_fixture(list(list(x)),rbind(c(3,2),c(4,-1)))
  g <- conversion_fixture(list(list(x,list(d=2,k=5,s=-1))),rbind(c(1,3,4),c(2,2,-3)))
  # Permute the second training design, updating its indices: same function.
  perm <- c(6,2,5,1,4,3)
  shifted <- g; shifted$xx.des <- g$xx.des[perm,]
  used <- !is.na(shifted$knotInd.des)
  shifted$knotInd.des[used] <- match(g$knotInd.des[used],perm)
  pairs <- rbind(c(2,1),c(1,2),c(2,1))
  fg <- Cfg_bass(f,g,mcmc.use=pairs)
  expect_length(fg,3)
  expect_equal(fg[[1]],fg[[3]])
  expect_equal(Cfg_bass(f,shifted,mcmc.use=pairs),fg)
  expect_equal(unname(unclass(fg)),unname(lapply(Cfg_bass(g,f,mcmc.use=pairs[,2:1]),t)))
  # Same native linear function represented on different training ranges.
  a <- conversion_fixture(list(list(list(d=1,k=1,s=1))),matrix(c(2,4),1))
  b <- a; b$range.des[,1] <- c(8,16); b$beta <- matrix(c(0,8),1)
  expect_equal(Cfg_bass(a,b,use_native_scale=TRUE),matrix(c(1,0,0,0),2))
  expect_equal(Cfg_bass(a,b),matrix(c(32,0,0,0),2))
  # Constant-only draws interleaved with active ones.
  constant <- conversion_fixture(list(list(),list(list(d=1,k=1,s=1))),
    rbind(c(7,NA),c(2,4),c(-3,NA)),c(1,2,1))
  expect_equal(E_bass(constant,mcmc.use=1:3),list(7,4,-3))
  expect_equal(as.numeric(Z_bass(constant,mcmc.use=1)),c(0,0))
  expect_equal(C_bass(constant,mcmc.use=1),matrix(0,2,2))
  expect_equal(Cfg_bass(constant,a,mcmc.use=cbind(1,1)),matrix(0,2,2))
  # An interaction array with width one must keep its matrix dimensions.
  g$maxInt.des <- 1L
  for (field in c('vars.des','signs.des','knotInd.des')) g[[field]] <- g[[field]][,,1,drop=FALSE]
  expect_equal(C_bass(g),Cfg_bass(g,g))
  expect_equal(as.numeric(Z_bass(g)),c(2,-3)*c(1,-1))
})

test_that('time/posterior dispatch and continuous versus discrete aggregation are explicit', {
  f <- conversion_fixture(list(list(list(d=1,k=1,s=1))),rbind(c(1,2),c(3,4)))
  grid <- c(2,2.3,6)
  pca <- structure(list(mod.list=list(f),dat=list(n.pc=1L,basis=matrix(c(1,2,3),3,1),
    y.m=rep(0,3),y.s=rep(1,3),y=matrix(0,6,3),xx=conversion_native_x(f))),class=c('custom','bassBasis'))
  expect_equal(concordance(pca,pca,func.true=grid),rep(1,3))
  expect_equal(concordance(f,f,mcmc.use=c(2,1,2)),rep(1,3))
  expect_equal(concordance(pca,pca,func.true=grid,mcmc.use=c(2,1)),rep(list(c(1,1)),3))
  expect_equal(concordance(f,pca,func.true=grid),rep(1,3))
  expect_equal(concordance(pca,f,func.true=grid,mcmc.use=1:2),rep(list(c(1,1)),3))
  expect_length(activity_scores(pca,mcmc.use=1:2),3)
  expect_equal(lapply(coactivity_scores(pca,pca,k=2,mcmc.use=1:2),unname),activity_scores(pca,k=2,mcmc.use=1:2))
  expect_equal(lapply(coshapley_grad(pca,pca,mcmc.use=1:2),unname),shapley_grad(pca,mcmc.use=1:2))
  expect_length(E_bass(pca),3)
  expect_length(Z_bass(pca),3)
  expected_weights <- c(.15,2,1.85)/4
  matrices <- C_bass(pca,func.true=grid)
  weighted <- Reduce(`+`,Map(`*`,matrices,expected_weights))
  expect_equal(C_agg_bass(pca,func.true=grid),weighted)
  expect_equal(Cfg_agg_bass(pca,pca,func.true=grid),weighted)
  expect_equal(C_agg_bass(pca,prior_func=c(1,1,1),func.true=grid),Reduce(`+`,matrices)/3)
  expect_equal(Cfg_agg_bass(list(f,f),list(f,f)),Cfg_bass(f,f))
  expect_equal(Cfg_agg_bass(f,list(f,f)),Cfg_bass(f,f))
  expect_equal(C_agg_bass(list(f),mcmc.use=1:2),unclass(C_bass(f,mcmc.use=1:2)))
  expect_equal(C_agg_bass(pca,func.use=3,func.true=grid,mcmc.use=1:2),C_bass(pca,func.use=3,func.true=grid,mcmc.use=1:2))
  expect_error(C_agg_bass(pca,prior_func=c(0,0,0)),'positive total')
  expect_error(Cfg_bass(list(f),list(f,f)),'same length')
  expect_error(C_bass(pca,pca_method=1),'Only pca_method=2')
  expect_error(Cfg_bass(pca,pca,pca_method=1),'Only pca_method=2')
  expect_error(C_bass_mc(pca,pca_method=1),'Only pca_method=2')
  expect_error(Cfg_bass_mc(pca,pca,pca_method=1),'Only pca_method=2')
  expect_error(C_bass(f,mcmc.use=0),'draws available')
  expect_error(Cfg_bass(f,f,mcmc.use=matrix(1,1,3)),'one or two')
})

test_that('higher-degree and smoothed gradients differentiate the fitted basis', {
  f <- conversion_fixture(list(list(list(d=1,k=1,s=1))),matrix(c(0,1),1),degree=2)
  x <- matrix(c(11.2,0),1)
  expect_equal(as.numeric(gradient_bass(f,x)),c(0.15,0))
  expect_error(C_bass(f),'degree=1')
  expect_error(E_bass(f),'degree=1')
  draws <- (1+c(-1,1)/sqrt(3))/2; i <- 0L
  sampler <- function() { i <<- i+1L; c(10+4*draws[i],0) }
  expect_equal(C_bass_mc(f,prior=sampler,n_mc=2),matrix(c(4/3,0,0,0),2))
  f <- conversion_fixture(list(list(list(d=c(1,2),k=c(1,6),s=c(1,1)))),matrix(c(0,1),1))
  fun <- function(x) prod(.2*log1p(exp(c((x[1]-10)/4,(x[2]+3)/6)/.2)))
  expected <- vapply(1:2,function(j) { plus <- minus <- as.numeric(x); plus[j] <- plus[j]+1e-5; minus[j] <- minus[j]-1e-5; (fun(plus)-fun(minus))/2e-5 },numeric(1))
  expect_equal(as.numeric(gradient_bass(f,x,smoothing_width=.2)),expected,tolerance=1e-8)
  expect_true(all(is.finite(gradient_bass(f,matrix(c(14,3),1),smoothing_width=1e-6))))
  f$cat <- TRUE; f$pcat <- 1
  expect_error(C_bass(f),'categorical')
})

test_that('shifted beta/gamma measures and boundary hinges agree with numerical expectations', {
  f <- conversion_fixture(list(list(list(d=1,k=1,s=1))),matrix(c(0,1),1))
  f$xx.des <- f$xx.des[,1,drop=FALSE]; f$range.des <- matrix(c(.2,.8),2)
  f$p <- f$pdes <- 1L; f$cx <- 'numeric'
  for (pr in list(list(dist='beta',shape1=2,shape2=3,trunc=c(.2,.8)),
                  list(dist='gamma',shape=3,rate=2,trunc=c(.2,.8)))) {
    density <- if(pr$dist=='beta') function(x) dbeta(x,2,3) else function(x) dgamma(x,3,rate=2)
    mass <- integrate(density,.2,.8)$value
    mean <- integrate(function(x) (x-.2)/.6*density(x)/mass,.2,.8)$value
    expect_equal(E_bass(f,list(pr)),mean,tolerance=1e-10)
    expect_equal(C_bass(f,list(pr)),matrix(1))
    expect_equal(Z_bass(f,list(pr)),matrix(1))
    expect_equal(C_bass(f,list(pr)),Cfg_bass(f,f,list(pr)))
  }
  f$range.des <- matrix(c(1e9,1e9+4),2)
  expect_equal(E_bass(f),.5)
  expect_equal(C_bass(f),matrix(1))
  f$knotInd.des[1,1,1] <- 6 # outward-pointing hinge at the right endpoint
  expect_equal(C_bass(f),matrix(0))
  expect_equal(E_bass(f),0)
  expect_equal(as.numeric(gradient_bass(f,matrix(1e9+2,1))),0)
})
