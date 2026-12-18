Demin_functions
================
2026-12-17

## Upload gridded Data to Your Local Opal Instance

To upload the Merseyside demonstration data to your local Opal instance,
follow the steps below. 1. Clone the Merseyside Demo repository
<https://github.com/Healthy-Urban-Places/Merseyside-Demo-National-Grid/tree/main>
2. Source 99_upload_data_to_opal.R , do this once, next time to login
and assign resources just execute lines after line 186
(<https://github.com/Healthy-Urban-Places/Merseyside-Demo-National-Grid/blob/main/99_upload_data_to_opal.R#L186>)

## Verify the uploaded data

Once the script finishes: 1. Open your local Opal instance. 2. Log in
using your Opal credentials. 3. Navigate to Projects → GROVE. 4. Verify
that the expected tables and resources have been created.

## Run functions

Global and residual spatial autocorrelation (Moran’s I)

``` r
ds.moransI(
  x = "obesity_qof_2024_25",
  listw = "W_band800",
  nsim = 199,
  datasources = conns
)
```

    ## $`mersey-demo`
    ##     moran_I           z        p_mc 
    ##   0.8172541 508.7584479   0.0050000

Endogenous or residual dependence

``` r
ds.lagsarlm(obesity_qof_2024_25 ~ dist_food_fastfood + obesity_qof_2023_24,
            data = "cells_object", listw = "W_band800", datasources = conns)
```

    ## $`mersey-demo`
    ##                      rho         coef.(Intercept)  coef.dist_food_fastfood 
    ##             0.6838956027            -0.9094153933             0.0003122188 
    ## coef.obesity_qof_2023_24 
    ##             0.3837826747

Spatial lag of X (SLX) models

``` r
ds.lmSLX(obesity_qof_2024_25 ~ dist_food_fastfood + obesity_qof_2023_24,
            data = "cells_object", listw = "W_band800", datasources = conns)
```

    ## $`mersey-demo`
    ##             coef.(Intercept)      coef.dist_food_fastfood 
    ##                 2.241648e+00                -3.558169e-05 
    ##     coef.obesity_qof_2023_24  coef.lag.dist_food_fastfood 
    ##                 7.781686e-01                 7.953673e-04 
    ## coef.lag.obesity_qof_2023_24 
    ##                 1.027082e-01

Geographically weighted regression

``` r
ds.gwrbasic(obesity_qof_2024_25 ~ dist_food_fastfood, 
            data = "cells_object", dMat = NULL, datasources= conns)
```

    ## $`mersey-demo`
    ## $`mersey-demo`$global_coefficients
    ##        (Intercept) dist_food_fastfood 
    ##       1.559556e+01       6.529935e-04 
    ## 
    ## $`mersey-demo`$global_summary
    ##                        Estimate   Std. Error   t value    Pr(>|t|)
    ## (Intercept)        1.559556e+01 4.321454e-02 360.88689 0.00000e+00
    ## dist_food_fastfood 6.529935e-04 6.926299e-05   9.42774 4.76149e-21
    ## 
    ## $`mersey-demo`$gwr_diagnostics
    ## $`mersey-demo`$gwr_diagnostics$RSS.gw
    ## [1] 66680.72
    ## 
    ## $`mersey-demo`$gwr_diagnostics$AIC
    ## [1] 67477.88
    ## 
    ## $`mersey-demo`$gwr_diagnostics$AICc
    ## [1] 67563.19
    ## 
    ## $`mersey-demo`$gwr_diagnostics$enp
    ## [1] 110.7056
    ## 
    ## $`mersey-demo`$gwr_diagnostics$edf
    ## [1] 15630.29
    ## 
    ## $`mersey-demo`$gwr_diagnostics$gw.R2
    ## [1] 0.5869361
    ## 
    ## $`mersey-demo`$gwr_diagnostics$gwR2.adj
    ## [1] 0.5840103
    ## 
    ## $`mersey-demo`$gwr_diagnostics$BIC
    ## [1] 52450.88
    ## 
    ## 
    ## $`mersey-demo`$gwr_coefficient_summary
    ##        Intercept dist_food_fastfood
    ## Q1      14.95764      -0.0015317185
    ## Median  16.16112      -0.0004622057
    ## Mean    16.02553      -0.0002753566
    ## Q3      17.45334       0.0005657066

Distance-decaying residual correlation

``` r
ds.conleyreg(formula = obesity_qof_2024_25 ~ dist_food_fastfood,
             data = "cells_object", dist_cutoff = 1000, datasources = conns)
```

Space + time dependence

``` r
ds.splm(formula = obesity_qof_2024_25 ~ dist_food_fastfood,
        data = "cells_object", datasources = conns)
```

    ## $`mersey-demo`
    ## $`mersey-demo`$fixed
    ##        (Intercept) dist_food_fastfood 
    ##       1.583831e+01      -2.855062e-07 
    ## 
    ## $`mersey-demo`$spcov
    ##           de           ie        range       rotate        scale 
    ## 1.022836e+01 1.022836e-03 2.918864e+03 0.000000e+00 1.000000e+00 
    ## attr(,"class")
    ## [1] "exponential"
    ## 
    ## $`mersey-demo`$randcov
    ## NULL

Residual spatial structure

``` r
ds.weigen(x = "cells_object", datasources=conns)
```

    ## $`mersey-demo`
    ## $`mersey-demo`$n_eigenvectors
    ## [1] 100
    ## 
    ## $`mersey-demo`$eigenvalue_summary
    ##       Q1   Median     Mean       Q3 
    ## 4.487158 4.544898 4.582119 4.616324 
    ## 
    ## $`mersey-demo`$spectrum
    ##   [1] 5.068769 5.056614 5.053382 4.902919 4.902639 4.833217 4.822242 4.817580
    ##   [9] 4.798358 4.786232 4.785058 4.776740 4.775512 4.773802 4.736249 4.711106
    ##  [17] 4.675342 4.674482 4.665628 4.640188 4.638641 4.630664 4.628413 4.625270
    ##  [25] 4.623592 4.613901 4.613589 4.607724 4.602775 4.594578 4.591602 4.585307
    ##  [33] 4.576061 4.573271 4.572653 4.570234 4.567080 4.563884 4.563115 4.562979
    ##  [41] 4.560196 4.558024 4.556439 4.554896 4.550933 4.550279 4.549355 4.548426
    ##  [49] 4.546171 4.545883 4.543913 4.541836 4.539545 4.538879 4.531351 4.530342
    ##  [57] 4.529849 4.527401 4.526118 4.519037 4.517960 4.515203 4.514601 4.514407
    ##  [65] 4.514092 4.513566 4.506786 4.503410 4.499610 4.497261 4.497237 4.495635
    ##  [73] 4.491087 4.488362 4.487380 4.486491 4.482536 4.481462 4.481369 4.480791
    ##  [81] 4.478389 4.478362 4.475817 4.475252 4.471331 4.469195 4.468194 4.465518
    ##  [89] 4.465191 4.464246 4.463777 4.460375 4.456476 4.455897 4.455618 4.451645
    ##  [97] 4.449889 4.447402 4.440050 4.439765

## Spatial visualisation

Risk surface

``` r
library(ggplot2)
ds.spatialPlot(
  D = "D_object",
  study = "study1_object",
  mapping = "mapping_object",
  pos = "pos_object",
  basemap = "basemap_object",
  area = "east",
  case_var = "case",
  h = 800,
  statistic = "risk",
  shape = "surface",
  min_count = 5,
  xmin = 334000,
  ymin = 388500,
  xmax = 339000,
  ymax = 393500,
  datasources = conns
)
```

![](Demin_functions_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->

Point plot

``` r
ds.spatialPlot(
    D = "D_object",
    study = "study1_object",
    mapping = "mapping_object",
    pos = "pos_object",
    basemap = "basemap_object",
    area = "east",
    case_var = "case",
    h = 800,
    statistic = "risk",
    shape = "point",
    min_count = 5,
    xmin = 334000,
    ymin = 388500,
    xmax = 339000,
    ymax = 393500,
    datasources = conns
)
```

![](Demin_functions_files/figure-gfm/unnamed-chunk-10-1.png)<!-- -->

Hexagon plot

``` r
ds.spatialPlot(
    D = "D_object",
    study = "study1_object",
    mapping = "mapping_object",
    pos = "pos_object",
    basemap = "basemap_object",
    area = "east",
    case_var = "case",
    h = 500,
    statistic = "prevalence",
    shape = "hexagon",
    min_count = 5,
    xmin = 334000,
    ymin = 388500,
    xmax = 339000,
    ymax = 393500,
    datasources = conns
)
```
