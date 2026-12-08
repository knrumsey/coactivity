# Finite differences of BASS predictions provide an independent derivative check.
gradient_prediction_fd <- function(mod, x, draws, h=1e-5) {
  out <- array(0, c(length(draws), nrow(x), ncol(x)))
  for (j in seq_len(ncol(x))) {
    plus <- minus <- x
    plus[, j] <- plus[, j] + h
    minus[, j] <- minus[, j] - h
    # BASS batches by structure internally; individual calls preserve our order.
    for (ell in seq_along(draws))
      out[ell, , j] <- (BASS:::predict.bass(mod, plus, mcmc.use=draws[ell]) -
                         BASS:::predict.bass(mod, minus, mcmc.use=draws[ell]))/(2*h)
  }
  out
}

test_that('batched gradients preserve draw ordering, duplicates and singleton dimensions', {
  xy <- list(d=c(1,2), k=c(2,5), s=c(1,-1))
  f <- conversion_fixture(list(list(xy), list(list(d=2,k=3,s=-1)), list()),
    rbind(c(1,2), c(3,-4), c(-2,-3), c(7,NA)), lookup=c(1,2,1,3))
  x <- rbind(c(11.4,-1.3), c(13.1,.2), c(10.3,2.1))
  draws <- c(3,2,1,4,3)
  actual <- gradient_bass(f,x,mcmc.use=draws)
  expect_equal(actual,gradient_prediction_fd(f,x,draws),tolerance=1e-8)
  expect_identical(dim(actual),c(5L,3L,2L))
  expect_equal(actual[1,,],actual[5,,])
  expect_equal(as.numeric(actual[4,,]),rep(0,6))
  expect_equal(gradient_bass(f,x),gradient_prediction_fd(f,x,1:4),tolerance=1e-8)
  expect_equal(gradient_bass(f,x[1,,drop=FALSE],mcmc.use=3),
               gradient_prediction_fd(f,x[1,,drop=FALSE],3),tolerance=1e-8)
  one <- conversion_fixture(list(list(list(d=1,k=1,s=1))),rbind(c(0,8),c(0,-12)))
  one$xx.des <- one$xx.des[,1,drop=FALSE]
  one$range.des <- one$range.des[,1,drop=FALSE]
  one$p <- one$pdes <- 1L; one$cx <- 'numeric'
  expect_equal(gradient_bass(one,matrix(11,1),mcmc.use=c(2,1,2)),
               array(c(-3,2,-3),c(3,1,1)))
})

test_that('three-factor smoothed and higher-degree products have correct native derivatives', {
  term <- list(d=c(1,2),k=c(2,5),s=c(1,-1),t=TRUE,tk=2,ts=1)
  x <- rbind(c(11.4,-1.3,4.2),c(13.1,.2,5.3),c(10.3,2.1,2.5))
  for (degree in c(1,2,3)) {
    f <- bassfunc2bass(conversion_fixture(list(list(term)),matrix(c(1,2),1),
                                         functional=TRUE,degree=degree))
    expect_equal(gradient_bass(f,x),gradient_prediction_fd(f,x,1),tolerance=1e-8)
    # Independently evaluate the smoothed scalar response, then differentiate it.
    response <- function(x) {
      u <- (x-c(10,-3,2))/c(4,6,4)
      z <- c((u[1]-.2)/.8,(.6-u[2])/.6,(u[3]-.4)/.6)
      1+2*prod((.15*log1p(exp(z/.15)))^degree)
    }
    expected <- matrix(0,nrow(x),ncol(x))
    for (i in seq_len(nrow(x))) for (j in seq_len(ncol(x))) {
      plus <- minus <- x[i,]
      plus[j] <- plus[j]+1e-5; minus[j] <- minus[j]-1e-5
      expected[i,j] <- (response(plus)-response(minus))/2e-5
    }
    expect_equal(gradient_bass(f,x,smoothing_width=.15),
                 array(expected,c(1,nrow(x),ncol(x))),tolerance=1e-8)
  }
})

test_that('zero hinges and explicit knots retain their derivative conventions', {
  xy <- list(d=c(1,2),k=c(2,5),s=c(1,-1))
  f <- conversion_fixture(list(list(xy)),matrix(c(0,2),1))
  # Use exactly representable endpoint knots for checking the derivative at zero.
  f$knotInd.des[1,1,] <- c(1,1)
  x <- rbind(c(10,3),c(10,0),c(12,3),c(9,4),c(12,0))
  expected <- rbind(c(0,0),c(0,0),c(0,0),c(0,0),c(.25,-1/6))
  expect_equal(gradient_bass(f,x),array(expected,c(1,5,2)))
  combined <- basslc2bass(list(f,f),weights=c(2,-.5))
  points <- rbind(c(11.4,-1.3),c(13.1,.2))
  expect_equal(gradient_bass(combined,points),gradient_prediction_fd(combined,points,1),
               tolerance=1e-8)
  # Legacy gbass objects store explicit, unnormalized hinges.
  legacy <- combined
  class(legacy) <- c('gbass','bass')
  legacy$knots.des[1,1,] <- c(.2,.6)
  legacy$knotInd.des <- NULL
  u <- sweep(sweep(points,2,c(10,-3),'-'),2,c(4,6),'/')
  expected <- cbind(3*(.6-u[,2])/4,-3*(u[,1]-.2)/6)
  expect_equal(gradient_bass(legacy,points),array(expected,c(1,2,2)))
  # A zero normalizer on one factor makes BASS use unit normalizers for the term.
  f$knotInd.des[1,1,] <- c(6,5)
  points <- rbind(c(15,-1.3),c(13,.2))
  expect_equal(gradient_bass(f,points),gradient_prediction_fd(f,points,1),tolerance=1e-8)
  expect_true(all(is.finite(gradient_bass(f,points,smoothing_width=1e-6))))
})
