coactivity: Active and Co-active Subspaces in R
================

[![License: BSD
3-Clause](https://img.shields.io/badge/License-BSD_3--Clause-blue.svg)](LICENSE)
[![](https://img.shields.io/badge/version-1.0.0-purple.svg)](https://github.com/knrumsey/coactivity)

<!-- README.md is generated from README.Rmd. Please edit that file -->

<div class="figure">

<img src="inst/logos/Coactivity.png" alt="&lt;span style='font-size:50%;'&gt;This logo was designed by Imagine AI Art Studio.&lt;/span&gt;" width="50%" />
<p class="caption">

<span style="font-size:50%;">This logo was designed by Imagine AI Art
Studio.</span>
</p>

</div>

### Description

`coactivity` is an R package for performing concordance analyses and for
the [discovery of active subspaces in
high-dimensions](https://arxiv.org/pdf/2307.11241.pdf) (described in K.
Rumsey et al. (2024)). The “workhorse” of the package is the `C_bass()`
function, which estimates *Constantine’s* $C$ matrix (see Constantine
(2015)) for a given computer model and behaves similarly to the
`activegp::C_gp()` function (described in Wycoff et al. (2021)). The
`C_bass()` function, which relies on a Bayesian MARS emulator (as
described in Francom and Sansó (2020) and implemented in the [BASS
package](https://CRAN.R-project.org/package=BASS)) is likely to be more
efficient and accurate when the dimension of the input space is large
and admits a large class of *measures* for the inputs.

The package can also be used to estimate *co-active subspaces*, as
described in K. N. Rumsey et al. (2024). These describe input directions
along which two computer models change together (or in opposite
directions). Both active and co-active subspaces can be computed for
scalar or functional responses, with uncertainty propagated through
posterior draws of the BASS emulator.

To install this package, use

``` r
# install.packages("devtools")
devtools::install_github("knrumsey/coactivity")
```

This R package is based on the method described
[here](https://www.tandfonline.com/doi/pdf/10.1080/10618600.2023.2277297)
and
[here](https://www.tandfonline.com/doi/pdf/10.1080/00401706.2024.2407314).
See the function help pages (e.g., `?C_bass`) and the scripts in
[inst/](inst/) for additional examples.

### Example Usage

Traditional active subspaces can be computed using the `C_bass()`
function.

``` r
# Load libraries
library(BASS)
library(coactivity)

# Generate data
f <- function(x, t) { 
  10 * sin(pi * t * x[1]) + 20 * (x[2] - 0.5)^2 + 10 * x[3] + 5 * x[4]
}
X <- lhs::randomLHS(500, 5)
y <- apply(X, 1, f, t = 0.5)

# Fit BASS model (scalar response)
mod <- BASS::bass(X, y)

# Estimate C matrix at 10 stored posterior draws
draws <- unique(round(seq(1, length(mod$nbasis), length.out=10)))
C <- coactivity::C_bass(mod, mcmc.use=draws)

# Combine (or alternatively, study the samples)
C_post_mean <- apply(simplify2array(C), 1:2, mean)

# Get active subspace
W <- eigen(C_post_mean)$vectors
Lambda <- eigen(C_post_mean)$values
```

By default, the matrix functions use the last stored posterior draw. A
single draw returns a matrix; multiple draws return a list. For
functional response, multiple requested time points add an outer list
indexed by time.

To compare two computer models, use `Cfg_bass()`. Its output is the
generally nonsymmetric cross-gradient matrix; the co-active subspace is
based on its symmetrized version, $V = (C_{fg} + C_{fg}^T)/2$.

``` r
# Fit a second model on the same inputs
z <- y + 5 * X[, 1] * X[, 5]
mod_g <- BASS::bass(X, z)

# Joint analysis of the two models
Cfg <- Cfg_bass(mod, mod_g)
V <- (Cfg + t(Cfg)) / 2
coactivity_scores(V, k=2)
concordance(mod, mod_g)
```

### Functional Response

For functional response, we can do this three different ways.

1.  A list of scalar-response BASS models
2.  A functional response BASS model with the `bass()` function.
3.  A functional response BASS model using orthogonal basis
    decomposition, e.g., via `bassPCA()`.

Methods 2 and 3 are often preferable, though method 1 is useful if you
already have a collection of scalar-response models. Note that method 3
is likely to be much more efficient for functional response, though
method 2 can lead to better model fits in some circumstances.

For functional response, we can study the subspace at selected values of
$t$, average over $t$ using the Zahm matrix, or treat $t$ as just
another input to the model.

``` r
# Fit a functional response model using PCA
xfunc <- seq(0, 1, length.out=25)
yfunc <- t(apply(X, 1, f, t=xfunc))
mod_func <- BASS::bassPCA(X, yfunc)

# Pointwise, aggregated, and augmented analyses
C_t <- C_bass(mod_func, func.use=c(0, 0.5, 1), func.true=xfunc)
C_agg <- C_agg_bass(mod_func, func.true=xfunc)
C_aug <- C_aug_bass(mod_func, func.true=xfunc)
```

The corresponding two-model calculations use `Cfg_bass()`,
`Cfg_agg_bass()`, and `Cfg_aug_bass()`. The older names `K_bass()` and
`Kfg_bass()` remain as deprecated aliases for the aggregated matrices.
The augmented matrices include derivatives with respect to $t$,
including contributions from the PCA response mean and scale.

For PCA models, `func.true` gives the functional grid in its original
units (equally spaced on $[0,1]$ by default). For direct functional BASS
models, fixed-time `func.use` values use BASS’s normalized $[0,1]$
coordinates. In aggregation, `prior_func` can be a continuous density
function or a vector of discrete weights over the requested times.

### Input Measures and Other Quantities

The default input measure is independent uniform distributions over the
training ranges. Use `build_prior()` for uniform, normal, beta, or gamma
marginals, including truncated distributions and mixtures within a
family. For example,

``` r
prior <- build_prior(rep("normal", 5), lower=0, upper=1,
                     mu=0.5, sigma=0.2)
C_normal <- C_bass(mod, prior=prior)
```

Prior parameters are supplied in the original input units. By default,
the matrix functions (and scores computed from them) use inputs
normalized to $[0,1]$; set `use_native_scale=TRUE` for derivatives in
the original units. When comparing models, use the same input measure
for both. For PCA augmentation, the prior list includes one additional
marginal for time.

A few other useful functions:

- `activity_scores()` and `coactivity_scores()` summarize the
  contribution of each input. `concordance()` summarizes overall
  gradient alignment between two models.
- `shapley_grad()` and `coshapley_grad()` compute derivative-based
  Shapley and co-Shapley scores (also available as `derSHAP()` and
  `coderSHAP()`).
- `E_bass()`, `Z_bass()`, and `gradient_bass()` compute the expected
  response, expected gradient, and gradients at specified inputs,
  respectively. `gradient_bass()` uses original input units.
- `C_bass_mc()` and `Cfg_bass_mc()` provide Monte Carlo alternatives to
  the analytic matrix calculations, including support for custom input
  samplers.
- `bassfunc2bass_fixed_t()` and `bassPCA2bass_fixed_t()` extract scalar
  models at fixed times; `bassfunc2bass()` treats the functional
  coordinates as additional inputs; `basslc2bass()` combines scalar
  models into a single linear combination.

The analytic calculations assume independent continuous inputs and
degree-one splines. Higher spline degrees are supported by
`gradient_bass()` and the Monte Carlo matrix functions. Functional PCA
augmentation integrates the interpolated basis expansion between grid
points; time aggregation uses weighted averages of the pointwise
matrices.

## Copyright Notice

© *2023. Triad National Security, LLC. All rights reserved.*

*This program was produced under U.S. Government contract
89233218CNA000001 for Los Alamos National Laboratory (LANL), which is
operated by Triad National Security, LLC for the U.S. Department of
Energy/National Nuclear Security Administration. All rights in the
program are reserved by Triad National Security, LLC, and the U.S.
Department of Energy/National Nuclear Security Administration. The
Government is granted for itself and others acting on its behalf a
nonexclusive, paid-up, irrevocable worldwide license in this material to
reproduce, prepare derivative works, distribute copies to the public,
perform publicly and display publicly, and to permit others to do so.*

## References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-constantine2015active" class="csl-entry">

Constantine, Paul G. 2015. *Active Subspaces: Emerging Ideas for
Dimension Reduction in Parameter Studies*. SIAM.

</div>

<div id="ref-francom2020bass" class="csl-entry">

Francom, Devin, and Bruno Sansó. 2020. “Bass: An r Package for Fitting
and Performing Sensitivity Analysis of Bayesian Adaptive Spline
Surfaces.” *Journal of Statistical Software* 94 (LA-UR-20-23587).

</div>

<div id="ref-rumsey2024co" class="csl-entry">

Rumsey, Kellin N, Zachary K Hardy, Cory Ahrens, and Scott Vander Wiel.
2024. “Co-Active Subspace Methods for the Joint Analysis of Adjacent
Computer Models.” *Technometrics*, nos. just-accepted: 1–24.

</div>

<div id="ref-rumsey2024discovering" class="csl-entry">

Rumsey, Kellin, Devin Francom, and Scott Vander Wiel. 2024. “Discovering
Active Subspaces for High-Dimensional Computer Models.” *Journal of
Computational and Graphical Statistics* 33 (3): 896–908.

</div>

<div id="ref-wycoff2021sequential" class="csl-entry">

Wycoff, Nathan, Mickael Binois, and Stefan M Wild. 2021. “Sequential
Learning of Active Subspaces.” *Journal of Computational and Graphical
Statistics* 30 (4): 1224–37.

</div>

</div>
