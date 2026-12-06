<!-- badges: starts -->
[![R-CMD-check](https://github.com/resplab/predtools/workflows/R-CMD-check/badge.svg)](https://github.com/resplab/predtools/actions)
[![CRAN_Status_Badge](https://www.r-pkg.org/badges/version/predtools)](https://cran.r-project.org/package=predtools)
[![metacran
downloads](https://cranlogs.r-pkg.org/badges/predtools)](https://cran.r-project.org/package=predtools)
[![Project Status: Active – The project has reached a stable, usable
state and is being actively
developed.](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active)
<!-- badges: end -->

# Overview

`predtools` provides miscellaneous tools for developing and evaluating
prediction models.

# Table of Contents

-   [Installation](#installation)
-   [Example](#example)
-   [Bias-corrected calibration error](#bias-corrected-calibration-error)
-   [Model-based
    ROC](https://resplab.github.io/predtools/articles/mROC.html)
-   [Intercept
    Adjustment](https://resplab.github.io/predtools/articles/interceptAdj.html)
-   [Calibration
    Plot](https://resplab.github.io/predtools/articles/calibPlot.html)
-   [Unit Normal Loss Integral in Two Dimensions](https://resplab.github.io/predtools/articles/UNLI2D.html)

## Installation

You can install the released version of predtools from
[CRAN](https://CRAN.R-project.org) with:

``` r
install.packages("predtools")
```

Install the development version with its vignettes from GitHub.

``` r
# install.packages("remotes")
remotes::install_github("resplab/predtools", build_vignettes = TRUE)
```

## Example

The function `calibration_plot` takes observed and predicted values from
a prediction model and uses ggplot2 to produce a calibration plot:

    library(predtools)
    library(dplyr)
    x <- rnorm(100, 10, 2)
    y <- x + rnorm(100,0, 1)
    data <- tibble(x,y)
    calibration_plot(data, obs = "x", pred = "y")

See vignettes for more advanced functionalities, including [model-based
ROC](https://resplab.github.io/predtools/articles/mROC.html), [intercept
adjustment](https://resplab.github.io/predtools/articles/interceptAdj.html), [calibration
plot](https://resplab.github.io/predtools/articles/calibPlot.html), and [unit normal loss integral in two dimensions](https://resplab.github.io/predtools/articles/UNLI2D.html).

You can also access the vignettes from R:

    browseVignettes("predtools")

## Bias-corrected calibration error

`cal_summary()` estimates the integrated calibration index (ICI), the
mean absolute gap between the fitted calibration curve and model
predictions. The example predicts 30-day mortality from age and Killip
class in GUSTO. A random fifth of the trial is held out for validation.

``` r
library(predtools)
set.seed(2026)
holdout <- sample.int(nrow(gusto), nrow(gusto) %/% 5)
validation <- gusto[holdout, ]
risk_model <- glm(day30 ~ age + Killip, data = gusto[-holdout, ],
                  family = binomial())
validation$risk <- predict(risk_model, newdata = validation, type = "response")
```

``` r
curve <- glm(day30 ~ splines::ns(qlogis(risk), df = 3),
             data = validation, family = binomial())
fit <- predict(curve, type = "response", se.fit = TRUE)
ehat <- fit$fit - validation$risk
se <- fit$se.fit
```

``` r
cal_summary(ehat, se)
#>  Metric           Method         Raw   Corrected Amount subtracted
#>     ICI Global inversion 0.008632706 0.007911956      0.0007207495
```

Global inversion is the default. The printout uses probabilities. This
table compares all four methods in **percentage points**.

| Method           | Raw ICI | Corrected ICI | Amount subtracted |
|:-----------------|--------:|--------------:|------------------:|
| Global inversion |   0.863 |         0.791 |             0.072 |
| Local inversion  |   0.863 |         0.798 |             0.065 |
| Global plug-in   |   0.863 |         0.797 |             0.066 |
| Local plug-in    |   0.863 |         0.821 |             0.042 |

Run `example("cal_summary", package = "predtools")` for raw and
corrected percentiles. Open the walkthrough with
`vignette("cal-summary", package = "predtools")` or read the [online
vignette](https://resplab.github.io/predtools/articles/cal-summary.html).
