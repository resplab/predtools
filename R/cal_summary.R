#' Summarize absolute calibration error
#'
#' Estimate the integrated calibration index (ICI) and, optionally, percentiles
#' of absolute calibration error, both raw and bias-corrected. Global inversion
#' is the default bias correction.
#'
#' @param ehat Signed errors, one per validation observation. Subtract each
#'   model prediction from its fitted calibration curve value.
#' @param se Positive standard errors of those fitted values, in the same order.
#'   Supply both inputs as finite numeric vectors or one-column matrices of
#'   equal, nonzero length. For binary outcomes, use the probability scale.
#' @param method `"gi"` (global inversion, the default), `"li"` (local
#'   inversion), `"gp"` (global plug-in), or `"lp"` (local plug-in).
#' @param q Optional percentile probabilities from 0 to 1. For example,
#'   `q = c(0.5, 0.9)` adds E50 and E90, and `q = 0.975` adds E97.5.
#' @param details If `TRUE`, also return the noise floor, the GI multiplier and
#'   the pointwise values.
#'
#' @details The raw ICI is `mean(abs(ehat))`. Sampling noise can change the
#'   sign of an estimated gap, inflating its absolute value on average. The
#'   corrections assume approximately normal estimates centered on the true
#'   signed gaps.
#'
#'   Global inversion (GI) scales the absolute gaps by one multiplier so their
#'   expected mean absolute value under sampling noise matches the raw ICI.
#'   If the raw ICI is at or below the noise floor, `sqrt(2 / pi) * mean(se)`,
#'   GI returns zero for the ICI and its percentiles. Local inversion (LI)
#'   solves this equation separately for each observation.
#'
#'   Both plug-in methods subtract the estimated folding bias at each point.
#'   LP clips negative values to zero before averaging. GP clips the mean after
#'   averaging. Both use the LP values for percentiles. All percentiles use
#'   [stats::quantile()] with `type = 7`.
#'
#' @return An object of class `"cal_summary"`, a list with elements
#'   * `estimate`: the bias-corrected statistics, a named numeric vector with
#'     `ICI` first and then one percentile per `q` level (`E50`, `E90`,
#'     `E97.5`, ...).
#'   * `raw`: the same statistics without correction.
#'   * `method`: the bias correction used.
#'   * `details`: with `details = TRUE` only, a list with `n_used` (the sample
#'     size), `floor` (the expected raw ICI under perfect calibration,
#'     `sqrt(2 / pi) * mean(se)`), `k` (the GI multiplier, `NA` for other
#'     methods) and `curves`, a data frame with one row per observation: the
#'     signed error (`e_hat`), `se`, the absolute error (`abs_error`), the
#'     estimated plug-in bias (`b_hat`), and the corrected value in a column
#'     named after `method`. LI also returns its pointwise multipliers (`k_li`);
#'     GP keeps its unclipped values.
#'
#'   Printing shows the raw and corrected statistics and the amount subtracted.
#'
#' @section GUSTO example:
#' The model predicts 30-day mortality from seven patient characteristics. It is
#' developed in 500 randomly selected GUSTO patients and validated in another 1,000.
#' Values are in percentage points.
#'
#' ```{r, echo = FALSE, results = "asis", message = FALSE, warning = FALSE}
#' script <- system.file("examples", "cal-summary.R", package = "predtools", mustWork = TRUE)
#' tab <- source(script, local = TRUE)$value
#' knitr::kable(tab, format = "pipe", digits = 3, format.args = list(nsmall = 3))
#' ```
#'
#' @references
#' Austin PC, Steyerberg EW (2019). The Integrated Calibration Index (ICI) and
#' related metrics for quantifying the calibration of logistic regression models.
#' \doi{10.1002/sim.8281}.
#'
#' Sadatsafavi M, Rezaeianzadeh R, Sadatsafavi H (2026). Simple, general
#' strategies for correcting the upward bias of calibration summaries of
#' prediction models. \doi{10.48550/arXiv.2611.33846}.
#' @seealso [calibration_plot()], `vignette("cal-summary", package = "predtools")`
#' @example inst/examples/cal-summary.R
#' @md
#' @export
cal_summary <- function(ehat, se, method = "gi", q = NULL, details = FALSE) {
  if (!is.character(method) || length(method) != 1L ||
      !method %in% c("gi", "li", "gp", "lp")) {
    stop("method must be one of 'gi', 'li', 'gp', or 'lp'.")
  }
  if (!is.logical(details) || length(details) != 1L || is.na(details)) {
    stop("details must be TRUE or FALSE.")
  }
  check_calibration_probs(q, "q")
  if (length(q)) q <- unique(q)

  fit <- calibration_estimates(ehat, se, method, probs = if (length(q)) q,
                               curves = details)
  estimate <- c(ICI = fit$ici[[method]])
  raw <- c(ICI = fit$ici[["raw"]])
  if (length(q)) {
    labels <- rownames(fit$quantiles)
    estimate <- c(estimate, stats::setNames(fit$quantiles[, method], labels))
    raw <- c(raw, stats::setNames(fit$quantiles[, "raw"], labels))
  }
  result <- list(estimate = estimate, raw = raw, method = method)
  if (details) result$details <- fit[c("n_used", "floor", "k", "curves")]
  structure(result, class = "cal_summary")
}
