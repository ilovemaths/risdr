# Getting Started with risdr

## Purpose

Sufficient dimension reduction seeks a low-dimensional projection
`\mathbf{B}^{\mathsf{T}}\mathbf{X}` that retains the information in the
predictors `\mathbf{X}` about a response `Y`. The working condition is

``` math
Y \perp\!\!\!\perp \mathbf{X}\mid \mathbf{B}^{\mathsf{T}}\mathbf{X}.
```

`risdr` combines classical inverse-regression estimators with covariance
regularisation, structural dimension criteria, prediction, and
resampling. The implemented SDR methods are SIR (Li 1991), SAVE (Cook
1998), DR (Li and Wang 2007), and pHd (Li 1992).

## A reproducible example

``` r

library(risdr)

sim <- simulate_risdr_data(
  n = 160,
  p = 20,
  d = 2,
  rho = 0.6,
  sigma = 0.7,
  model = "linear_quadratic",
  seed = 2026
)
```

The simulation object contains the predictor matrix, response, true
central subspace basis, sufficient predictors, population covariance
matrix, signal, noise, and generation settings.

``` r

str(sim[c("X", "y", "beta", "Sigma", "n", "p", "d")], max.level = 1)
#> List of 7
#>  $ X    : num [1:160, 1:20] 1.021 -0.851 0.59 -0.572 -0.784 ...
#>   ..- attr(*, "dimnames")=List of 2
#>  $ y    : num [1:160] -0.3833 1.7907 -0.1092 2.1811 0.0928 ...
#>  $ beta : num [1:20, 1:2] -1 0 0 0 0 0 0 0 0 0 ...
#>   ..- attr(*, "dimnames")=List of 2
#>  $ Sigma: num [1:20, 1:20] 1 0.6 0.36 0.216 0.13 ...
#>  $ n    : int 160
#>  $ p    : int 20
#>  $ d    : int 2
```

## Fit an SDR model

``` r

fit <- fit_risdr(
  X = sim$X,
  y = sim$y,
  sdr_method = "dr",
  cov_method = "oas",
  nslices = 6,
  d_max = 6,
  selector = "cicomp",
  standardize = TRUE,
  stabilize = TRUE
)

fit
#> Regularised and Information-Theoretic SDR fit
#> --------------------------------------------------
#> SDR method       : DR 
#> Covariance       : OAS 
#> Stabilised       : TRUE 
#> Stabilisation    : eigenfloor 
#> Selected d       : 5 
#> Selector         : CICOMP 
#> Number of slices : 6 
#> Observations     : 160 
#> Predictors       : 20
summary(fit)
#> Summary of risdr fit
#> --------------------------------------------------
#> Method              : DR 
#> Covariance          : OAS 
#> Selected dimension  : 5 
#> Selector            : CICOMP 
#> 
#> Leading eigenvalues:
#>  [1] 3.986465 2.268705 2.135433 1.972723 1.823248 1.701542 1.549269 1.441778
#>  [9] 1.379080 1.282730
#> 
#> Dimension selection table:
#>   d      AIC      BIC     CAIC    ICOMP   CICOMP
#> 1 1 664.7404 673.9659 676.9659 658.7406 676.9661
#> 2 2 666.7002 679.0009 683.0009 658.7010 683.0017
#> 3 3 651.3882 666.7641 671.7641 641.3991 671.7750
#> 4 4 653.3639 671.8149 677.8149 641.3790 677.8301
#> 5 5 641.0691 662.5954 669.5954 627.0899 669.6162
#> 6 6 640.7639 665.3653 673.3653 624.7902 673.3916
#> 
#> Covariance diagnostics:
#> $min_eigenvalue
#> [1] 0.2577695
#> 
#> $max_eigenvalue
#> [1] 3.841819
#> 
#> $condition_number
#> [1] 14.90409
#> 
#> $effective_rank
#> [1] 20
```

The fitted object stores the training transformations, covariance
estimate, kernel, eigenvalues, directions, scores, dimension-selection
table, and downstream linear model.

## Inspect the structural dimension

``` r

fit$d_table
#>   d      AIC      BIC     CAIC    ICOMP   CICOMP
#> 1 1 664.7404 673.9659 676.9659 658.7406 676.9661
#> 2 2 666.7002 679.0009 683.0009 658.7010 683.0017
#> 3 3 651.3882 666.7641 671.7641 641.3991 671.7750
#> 4 4 653.3639 671.8149 677.8149 641.3790 677.8301
#> 5 5 641.0691 662.5954 669.5954 627.0899 669.6162
#> 6 6 640.7639 665.3653 673.3653 624.7902 673.3916
criterion_weights(fit$d_table, criterion = "CICOMP")
#>   d criterion    value     delta       weight
#> 1 1    CICOMP 676.9661  7.349934 0.0165228535
#> 2 2    CICOMP 683.0017 13.385543 0.0008081076
#> 3 3    CICOMP 671.7750  2.158842 0.2214707486
#> 4 4    CICOMP 677.8301  8.213916 0.0107268870
#> 5 5    CICOMP 669.6162  0.000000 0.6517827447
#> 6 6    CICOMP 673.3916  3.775483 0.0986886587
```

Information criteria answer a model-selection question, while predictive
cross-validation estimates out-of-fold error. Both should be considered
when the selected dimension is consequential.

``` r

cv <- select_dimension_cv(
  X = sim$X,
  y = sim$y,
  sdr_method = "dr",
  cov_method = "oas",
  d_max = 5,
  v = 5,
  nslices = 6,
  metric = "RMSE",
  seed = 2026
)

cv$selected_d
#> [1] 4
cv$cv_table
#>   d     RMSE      MAE     MAPE          R2 Adjusted_R2 Correlation   RMSE_SD
#> 1 1 1.975858 1.420966 249.4173 -0.11037306  -0.1473855   0.2959843 0.4324583
#> 2 2 1.990824 1.422826 248.4546 -0.13113317  -0.2091424   0.2751279 0.4158640
#> 3 3 1.973994 1.393688 239.2781 -0.09200713  -0.2090079   0.2968274 0.4606426
#> 4 4 1.960906 1.381985 286.1855 -0.05653849  -0.2130627   0.2618804 0.5445168
#> 5 5 1.965343 1.370746 261.5861 -0.07336347  -0.2797795   0.2478805 0.5110941
#>      MAE_SD   MAPE_SD     R2_SD Adjusted_R2_SD Correlation_SD
#> 1 0.1968495  32.13335 0.1874681      0.1937170      0.2385200
#> 2 0.2055459  35.17096 0.1905761      0.2037192      0.2274984
#> 3 0.2461898  39.46026 0.1160855      0.1285232      0.2434111
#> 4 0.2908810 117.86578 0.1162510      0.1334734      0.1898929
#> 5 0.2557604  77.30276 0.1165536      0.1389677      0.1462953
```

## Prediction

Prediction applies the training centre, scale, SDR centre, and estimated
directions to new observations before invoking the downstream model.

``` r

predicted <- predict(fit, sim$X[1:12, , drop = FALSE])
evaluate_prediction(
  y_true = sim$y[1:12],
  y_pred = predicted,
  d = fit$d
)
#>       RMSE      MAE     MAPE        R2 Adjusted_R2 Correlation
#> 1 1.681846 1.201072 1457.406 0.5440515   0.1640944   0.7850108
```

Named columns may be supplied in a different order. They are checked and
reordered to the training layout. A single new observation is also
valid.

## Component-specific controls

Arguments for covariance estimation, covariance stabilisation, and SDR
kernels are supplied separately. This prevents a control intended for
one component from being passed to another component.

``` r

fit_ridge <- fit_risdr(
  X = sim$X,
  y = sim$y,
  sdr_method = "sir",
  cov_method = "ridge",
  d = 2,
  d_max = 5,
  cov_args = list(lambda = 0.15),
  stabilization_args = list(eps = 1e-7),
  sdr_args = list(slice_type = "quantile")
)
```

## Diagnostics

``` r

plot_scree(fit, n_eigen = 10)
plot_sufficient(fit, direction = 1)
plot_dimension_selection(fit)
```

![](getting-started_files/figure-html/unnamed-chunk-8-1.png)![](getting-started_files/figure-html/unnamed-chunk-8-2.png)![](getting-started_files/figure-html/unnamed-chunk-8-3.png)

Loadings and sufficient summary plots are descriptive. Signs of
eigenvectors are not identified, so sign reversals across numerically
equivalent fits do not change the estimated subspace.

## Current scope

The verified modelling interface is for continuous responses. The
standalone MEC covariance helper accepts additional working response
forms, but binary, multiclass, and censored survival modelling are not
yet claimed as complete `risdr` workflows.

## References

Cook, R. Dennis. 1998. *Regression Graphics: Ideas for Studying
Regressions Through Graphics*. Wiley.
<https://doi.org/10.1002/9780470316931>.

Li, Bing, and Shaoli Wang. 2007. “On Directional Regression for
Dimension Reduction.” *Journal of the American Statistical Association*
102 (479): 997–1008. <https://doi.org/10.1198/016214507000000536>.

Li, Ker-Chau. 1991. “Sliced Inverse Regression for Dimension Reduction.”
*Journal of the American Statistical Association* 86 (414): 316–27.
<https://doi.org/10.1080/01621459.1991.10475035>.

Li, Ker-Chau. 1992. “On Principal Hessian Directions for Data
Visualization and Dimension Reduction: Another Application of Stein’s
Lemma.” *Journal of the American Statistical Association* 87 (420):
1025–39. <https://doi.org/10.1080/01621459.1992.10476258>.
