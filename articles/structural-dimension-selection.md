# Structural Dimension Selection

## Selection problem

An SDR kernel produces an ordered basis, but the structural dimension
`d` must still be selected. `risdr` supports AIC, BIC, CAIC, ICOMP,
CICOMP, predictive cross-validation, a complexity-aware cross-validation
family, and a bootstrap ladle diagnostic. ICOMP adds a
covariance-complexity penalty to fit (Bozdogan 2000).

## Information criteria

``` r

library(risdr)

sim <- simulate_risdr_data(
  n = 150,
  p = 18,
  d = 2,
  rho = 0.6,
  seed = 8101
)

fit <- fit_risdr(
  sim$X,
  sim$y,
  sdr_method = "dr",
  cov_method = "oas",
  d_max = 6,
  selector = "cicomp"
)

fit$d_table
#>   d      AIC      BIC     CAIC    ICOMP   CICOMP
#> 1 1 673.0716 682.1035 685.1035 667.0716 685.1035
#> 2 2 675.0677 687.1102 691.1102 667.0693 691.1118
#> 3 3 673.9763 689.0294 694.0294 663.9906 694.0438
#> 4 4 673.2532 691.3170 697.3170 661.2725 697.3363
#> 5 5 675.1713 696.2458 703.2458 661.1971 703.2715
#> 6 6 675.4952 699.5803 707.5803 659.5244 707.6095
fit$d
#> [1] 1
```

Criterion weights provide a relative summary within the candidate set:

``` r

criterion_weights(fit$d_table, criterion = "CICOMP")
#>   d criterion    value     delta       weight
#> 1 1    CICOMP 685.1035  0.000000 9.404167e-01
#> 2 2    CICOMP 691.1118  6.008332 4.662593e-02
#> 3 3    CICOMP 694.0438  8.940302 1.076362e-02
#> 4 4    CICOMP 697.3363 12.232835 2.074885e-03
#> 5 5    CICOMP 703.2715 18.168025 1.067048e-04
#> 6 6    CICOMP 707.6095 22.506024 1.219549e-05
```

They are not posterior probabilities and do not establish that a
candidate set contains the true dimension.

## Predictive cross-validation

``` r

cv <- select_dimension_cv(
  sim$X,
  sim$y,
  sdr_method = "dr",
  cov_method = "oas",
  d_max = 5,
  v = 5,
  metric = "RMSE",
  seed = 8101
)

cv$selected_d
#> [1] 1
cv$cv_table
#>   d     RMSE      MAE     MAPE         R2 Adjusted_R2 Correlation   RMSE_SD
#> 1 1 2.415827 1.698577 692.3963 -0.1658866  -0.2075254   0.3319187 0.6386883
#> 2 2 2.418764 1.691178 675.6429 -0.1663244  -0.2527188   0.3290998 0.6455610
#> 3 3 2.452974 1.727617 714.1173 -0.1763634  -0.3120977   0.2929375 0.6711700
#> 4 4 2.420466 1.731713 713.9548 -0.1489635  -0.3327976   0.3208695 0.6548293
#> 5 5 2.430392 1.744561 703.7598 -0.1549770  -0.3955972   0.3190141 0.6339362
#>      MAE_SD  MAPE_SD     R2_SD Adjusted_R2_SD Correlation_SD
#> 1 0.4201301 1120.623 0.6380776      0.6608661      0.3659022
#> 2 0.4287001 1088.636 0.6400656      0.6874778      0.3592177
#> 3 0.4194841 1116.958 0.6184383      0.6897966      0.2853334
#> 4 0.4453614 1116.991 0.6067571      0.7038382      0.2924814
#> 5 0.4333033 1070.198 0.5816820      0.7028658      0.2820174
```

All standardisation and covariance estimation occur inside the training
fold. This prevents validation observations from influencing the fitted
projection.

## Complexity-aware cross-validation

For candidate `d`, the combined criterion rescales prediction error and
an information criterion to `[0,1]`, then uses

``` math
\operatorname{CVIC}(d)
= \widetilde{\operatorname{RMSE}}(d)
+ \lambda\widetilde{\operatorname{IC}}(d).
```

``` r

cv_icomp <- select_dimension_cv_icomp(
  sim$X,
  sim$y,
  sdr_method = "dr",
  cov_method = "oas",
  d_max = 5,
  v = 5,
  lambda = 1,
  seed = 8101
)

cv_icomp$cv_table
#>   d mean_RMSE mean_MAE    mean_R2 mean_Adjusted_R2 mean_Correlation mean_AIC
#> 1 1  2.415827 1.698577 -0.1658866       -0.2075254        0.3319187 533.5684
#> 2 2  2.418764 1.691178 -0.1663244       -0.2527188        0.3290998 535.2657
#> 3 3  2.452974 1.727617 -0.1763634       -0.3120977        0.2929375 534.7858
#> 4 4  2.420466 1.731713 -0.1489635       -0.3327976        0.3208695 534.4286
#> 5 5  2.430392 1.744561 -0.1549770       -0.3955972        0.3190141 534.5344
#>   mean_BIC mean_CAIC mean_ICOMP mean_CICOMP   sd_RMSE RMSE_scaled BIC_scaled
#> 1 541.9308  544.9308   527.5684    544.9309 0.6386883  0.00000000  0.0000000
#> 2 546.4157  550.4157   527.2703    550.4202 0.6455610  0.07908251  0.3701549
#> 3 548.7233  553.7233   524.7964    553.7339 0.6711700  1.00000000  0.5606157
#> 4 551.1535  557.1535   522.4457    557.1706 0.6548293  0.12490198  0.7611944
#> 5 554.0469  561.0469   520.5639    561.0764 0.6339362  0.39209645  1.0000000
#>   CAIC_scaled CICOMP_scaled     CVBIC   CVCAIC  CVCICOMP
#> 1   0.0000000     0.0000000 0.0000000 0.000000 0.0000000
#> 2   0.3403325     0.3399923 0.4492374 0.419415 0.4190748
#> 3   0.5455709     0.5452290 1.5606157 1.545571 1.5452290
#> 4   0.7584160     0.7580903 0.8860964 0.883318 0.8829923
#> 5   1.0000000     1.0000000 1.3920964 1.392096 1.3920964
cv_icomp[c(
  "selected_d_rmse",
  "selected_d_cvbic",
  "selected_d_cvcaic",
  "selected_d_cvcicomp"
)]
#> $selected_d_rmse
#> [1] 1
#> 
#> $selected_d_cvbic
#> [1] 1
#> 
#> $selected_d_cvcaic
#> [1] 1
#> 
#> $selected_d_cvcicomp
#> [1] 1
```

`lambda` should be examined through sensitivity analysis. It is a
decision weight, not a parameter estimated by the likelihood.

## Ladle diagnostic

``` r

ladle <- select_dimension_ladle(
  sim$X,
  sim$y,
  sdr_method = "dr",
  cov_method = "oas",
  d_max = 4,
  B = 20,
  seed = 8101
)

ladle$selected_d
#> [1] 1
ladle$ladle_table
#>    d eigen_part stability_part     ladle
#> d1 1 0.09205096     0.09599542 0.1880464
#> d2 2 0.07557777     0.57881141 0.6543892
#> d3 3 0.06979746     0.83346873 0.9032662
#> d4 4 0.06196039     0.91507154 0.9770319
```

The implemented ladle is a diagnostic combining residual eigenvalue mass
with bootstrap subspace instability. It should be reported as a
complementary diagnostic rather than treated as an infallible selector.

## Decision protocol

A defensible selection report should state:

1.  the candidate range for `d`;
2.  the SDR and covariance estimators;
3.  the slicing and stabilisation settings;
4.  every criterion examined;
5.  the resampling design and seed;
6.  whether selectors agree;
7.  the sensitivity of substantive conclusions to `d`.

## References

Bozdogan, Hamparsum. 2000. “Akaike’s Information Criterion and Recent
Developments in Information Complexity.” *Journal of Mathematical
Psychology* 44 (1): 62–91. <https://doi.org/10.1006/jmps.1999.1277>.
