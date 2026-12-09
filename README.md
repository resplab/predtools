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
predictions. The example develops a model for 30-day mortality in 500
GUSTO patients and validates it in another 1,000.

``` r
library(predtools)
set.seed(2026)
rows <- sample.int(nrow(gusto))
development <- gusto[rows[1:500], ]
validation <- gusto[rows[501:1500], ]
risk_model <- glm(day30 ~ age + sho + hig + dia + hyp + hrt + sex,
                  data = development, family = binomial())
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
#>  Metric           Method        Raw   Corrected Amount subtracted
#>     ICI Global inversion 0.01229684 0.007038186       0.005258653
```

Global inversion is the default. The printout uses probabilities. This
table compares all four methods in **percentage points**.

| Method           | Raw ICI | Corrected ICI | Amount subtracted |
|:-----------------|--------:|--------------:|------------------:|
| Global inversion |   1.230 |         0.704 |             0.526 |
| Local inversion  |   1.230 |         0.877 |             0.352 |
| Global plug-in   |   1.230 |         0.868 |             0.361 |
| Local plug-in    |   1.230 |         1.007 |             0.223 |

Run `example("cal_summary", package = "predtools")` for raw and
corrected percentiles. Open the walkthrough with
`vignette("cal-summary", package = "predtools")` or read the [online
vignette](https://resplab.github.io/predtools/articles/cal-summary.html).
