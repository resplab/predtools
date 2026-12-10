#' Summarize absolute calibration error
#'
#' Estimate the integrated calibration index (ICI) and, optionally, percentiles
#' of absolute calibration error, both raw and bias-corrected. Global inversion
#' is the default bias correction.
#'
#' @param ehat Signed errors, one per validation observation. Subtract each
#'   model prediction from its fitted calibration curve value.
#' @param se Positive standard errors of those fitted values, in the same order.
#'   Supply `ehat` and `se` as finite numeric vectors or one-column matrices of
#'   equal, nonzero length. For binary outcomes, use the probability scale.
#' @param curve Instead of `ehat` and `se`, a fitted calibration curve: a
#'   [stats::loess()] fit, a binomial [stats::glm()] or `mgcv::gam()` fit, an
#'   `rms::lrm()` fit, or a `pmcalibration` object. See Details.
#' @param p Optional, with a fitted smoother as `curve`: the predicted risks of
#'   the observations used to fit it, in the same order. By default they are
#'   recovered from the curve's data.
#' @param method `"gi"` (global inversion, the default), `"li"` (local
#'   inversion), `"gp"` (global plug-in), or `"lp"` (local plug-in).
#' @param q Optional percentile probabilities from 0 to 1. For example,
#'   `q = c(0.5, 0.9)` adds E50 and E90, and `q = 0.975` adds E97.5.
#' @param details If `TRUE`, also return the noise floor, the GI multiplier and
#'   the pointwise values.
#'
#' @details Supply the calibration curve in one of three ways:
#'
#'   | Call | Input |
#'   |:-----|:------|
#'   | `cal_summary(ehat = , se = )` | fitted values and SEs from any smoother |
#'   | `cal_summary(curve = )` | a fitted smoother object (e.g., LOESS) |
#'   | `cal_summary(curve = )` | the calibration curve object from another package (currently pmcalibration) |
#'
#'   * **Fitted values and SEs.** This is the general form, as in the paper.
#'     Only values impossible on the probability scale (`abs(ehat) > 1`) are
#'     rejected; the scale, the sign convention and whether `se` holds standard
#'     errors cannot be checked.
#'   * **A fitted smoother.** The predicted risk, or its log-odds, must be the
#'     curve's only predictor. `cal_summary()` takes the fitted values and their
#'     standard errors from the curve's `predict()` method. Unless `p` is
#'     supplied, it looks up the predicted risks in the curve's data. Either
#'     way, it re-predicts the curve at `p` and stops unless this reproduces
#'     the curve's fitted values, so risks of other observations, in another
#'     order or on another scale, are rejected. Rows the curve dropped for
#'     missing values are dropped from `p`. Supply `p` if the curve's
#'     predictor is a precomputed log-odds, or its data are no longer available.
#'   * **A pmcalibration object.** Create it with
#'     `pmcalibration::pmcalibration(y, p, ci = "pw", eval = p)`, so that the
#'     curve and its standard errors are evaluated at each prediction. Binary
#'     and time-to-event outcomes are supported.
#'
#'   The raw ICI is `mean(abs(ehat))`. Sampling noise can change the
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
cal_summary <- function(ehat = NULL, se = NULL, curve = NULL, p = NULL,
                        method = "gi", q = NULL, details = FALSE) {
  if (is.character(curve)) {
    stop('Name the method argument, for example cal_summary(ehat, se, method = "',
         curve[[1]], '").')
  }
  forms <- paste0("Supply one of: cal_summary(ehat = , se = ); ",
                  "cal_summary(curve = <fitted smoother>), optionally with p; ",
                  "cal_summary(curve = <pmcalibration object>).")
  if (inherits(ehat, c("loess", "glm", "lrm", "pmcalibration"))) {
    stop("ehat must hold signed errors. To pass a fitted calibration curve, ",
         "name it: cal_summary(curve = fit).")
  }
  if (is.null(curve)) {
    if (is.null(ehat) || is.null(se)) stop(forms)
    if (!is.null(p)) stop("p is used only with curve. ", forms)
  } else {
    if (!is.null(ehat) || !is.null(se)) {
      stop("Supply either ehat and se, or curve, not both. ", forms)
    }
    if (inherits(curve, "pmcalibration")) {
      if (!is.null(p)) {
        stop("Do not supply p with a pmcalibration object; it holds its own predictions.")
      }
      inputs <- pmcalibration_inputs(curve)
    } else if (inherits(curve, c("loess", "glm", "lrm"))) {
      inputs <- fitted_curve_inputs(curve, p)
    } else {
      stop("curve must be a loess, binomial glm or mgcv::gam, or rms::lrm fit, ",
           "or a pmcalibration object.")
    }
    ehat <- inputs$ehat
    se <- inputs$se
  }
  check_probability_scale(ehat, se)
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

# Calibration errors and standard errors from a pmcalibration object, evaluated
# at the patients' own predictions: pmcalibration(y, p, ci = "pw", eval = p).
# Works for binary and time-to-event outcomes.
pmcalibration_inputs <- function(x) {
  how <- 'Call pmcalibration() with ci = "pw" and eval = p.'
  curve <- x$plot
  if (is.null(curve$p_c_plot_se)) {
    stop(call. = FALSE, "The pmcalibration object has no pointwise standard errors. ", how)
  }
  patients <- x$p_c
  if (length(curve$p) != nrow(patients) ||
      !isTRUE(all.equal(unname(curve$p), unname(patients$p)))) {
    stop(call. = FALSE, "The pmcalibration curve was not evaluated at the observed predictions. ", how)
  }
  fit <- curve$p_c_plot
  se <- curve$p_c_plot_se
  same_curve <- function(f) isTRUE(all.equal(unname(f), unname(patients$p_c)))
  # For time-to-event outcomes with spline smoothers, pmcalibration 0.2.0
  # returns the cumulative hazard H at eval; convert to risk 1 - exp(-H).
  if (identical(x$outcome, "tte") && !same_curve(fit) && same_curve(1 - exp(-fit))) {
    se <- exp(-fit) * se
    fit <- 1 - exp(-fit)
  }
  if (!same_curve(fit)) {
    stop(call. = FALSE, "The pmcalibration curve at eval = p does not match its curve for each patient.")
  }
  list(ehat = fit - curve$p, se = se)
}

# Reject signed errors that cannot be differences of probabilities, and warn
# about standard errors that are implausible on the probability scale. Inputs on
# the log-odds scale often pass both checks, so these catch only gross errors.
check_probability_scale <- function(ehat, se) {
  if (is.numeric(ehat) && any(abs(ehat[is.finite(ehat)]) > 1)) {
    stop(call. = FALSE, "ehat must be on the probability scale: a difference between two ",
         "probabilities lies between -1 and 1.")
  }
  if (is.numeric(se) && any(se[is.finite(se)] > 0.5)) {
    warning(call. = FALSE, "Some standard errors exceed 0.5, which is implausible on the ",
            "probability scale. Check that se holds standard errors of fitted ",
            "probabilities.")
  }
  invisible(NULL)
}

# Calibration errors and standard errors from a calibration curve the user has
# fitted (loess, rms::lrm, or a binomial glm or mgcv::gam) with the predicted
# risk as its only predictor. p holds the predicted risks of the observations
# used to fit it. To confirm that p belongs to the curve (same observations,
# same order, probability scale), re-predict the curve at p, or at qlogis(p),
# and require it to reproduce the curve's own fitted values.
fitted_curve_inputs <- function(fit, p = NULL) {
  if (inherits(fit, "lrm") && !identical(as.integer(fit$non.slopes), 1L)) {
    stop(call. = FALSE, "An lrm calibration curve must be for a binary outcome.")
  }
  if (inherits(fit, "loess") && !all(fit$y %in% c(0, 1))) {
    stop(call. = FALSE, "A loess calibration curve must be fitted to a binary (0/1) outcome.")
  }
  if (inherits(fit, "glm") && !inherits(fit, "lrm") &&
      !stats::family(fit)$family %in% c("binomial", "quasibinomial")) {
    stop(call. = FALSE, "A glm or gam calibration curve must use a binomial family.")
  }
  formula <- if (!is.null(fit$pred.formula)) fit$pred.formula else
    stats::delete.response(stats::terms(fit))
  variable <- all.vars(formula)
  if (length(variable) != 1L) {
    stop(call. = FALSE, "The calibration curve must have one predictor, the predicted risk ",
         "(found: ", paste(variable, collapse = ", "), "). Fit it as, for example, ",
         "glm(y ~ splines::ns(qlogis(p), 3), family = binomial).")
  }
  recovered <- is.null(p)
  if (recovered) {
    p <- curve_predictor(fit, variable)
    if (is.null(p)) {
      stop(call. = FALSE, "Could not recover the predicted risks from the curve: its predictor ",
           "is not a risk between 0 and 1, or its data are no longer available. ",
           "Supply them: cal_summary(curve = fit, p = p).")
    }
  }
  if (!is.numeric(p)) stop(call. = FALSE, "p must be a numeric vector of predicted risks.")
  p <- as.vector(p)
  if (any(p < 0 | p > 1, na.rm = TRUE)) {
    stop(call. = FALSE, "p must hold predicted risks between 0 and 1, not log-odds or percentages.")
  }
  own <- curve_fitted(fit)
  omitted <- curve_omitted(fit)
  if (length(omitted) && length(p) == length(own) + length(omitted)) {
    p <- p[-omitted]
  }
  if (length(p) != length(own)) {
    stop(call. = FALSE, "p must hold one predicted risk for each observation used to fit the curve.")
  }
  at <- function(x, se = FALSE) {
    curve_predict(fit, stats::setNames(data.frame(x), variable), se)
  }
  for (x in list(p, stats::qlogis(p))) {
    trial <- suppressWarnings(at(x)$fit)
    if (isTRUE(all.equal(trial, own, tolerance = 1e-6))) {
      curve <- at(x, se = TRUE)
      return(list(ehat = curve$fit - p, se = curve$se))
    }
  }
  if (recovered) {
    stop(call. = FALSE, "The predicted risks found in the curve's data do not reproduce the ",
         "curve; the data may have changed since it was fitted. Supply them: ",
         "cal_summary(curve = fit, p = p).")
  }
  stop(call. = FALSE, "p does not reproduce the fitted curve. Supply the predicted risks of ",
       "the observations used to fit it, in the same order.")
}

# The values of the curve's predictor, looked up where the curve was fitted:
# in its data argument, or else in the environment of its formula. NULL unless
# they are numeric risks between 0 and 1 and the curve was not fitted to a
# subset. The caller confirms them by re-predicting the curve.
curve_predictor <- function(fit, variable) {
  if (!is.null(fit$call$subset)) return(NULL)
  env <- environment(stats::terms(fit))
  if (is.null(env)) env <- parent.frame()
  data <- fit$data
  if (!is.data.frame(data) && !is.null(fit$call$data)) {
    data <- tryCatch(eval(fit$call$data, env), error = function(e) NULL)
  }
  if (!is.data.frame(data) && !is.list(data)) data <- NULL
  values <- tryCatch(eval(as.name(variable), data, env), error = function(e) NULL)
  if (!is.numeric(values) || !length(values)) return(NULL)
  values <- as.vector(values)
  if (any(values < 0 | values > 1, na.rm = TRUE)) return(NULL)
  values
}

# The curve's own fitted probabilities at the observations used to fit it.
curve_fitted <- function(fit) {
  if (inherits(fit, "loess")) return(as.vector(fit$fitted))
  if (inherits(fit, "lrm")) return(stats::plogis(as.vector(fit$linear.predictors)))
  as.vector(fit$fitted.values)
}

# Rows the curve dropped because of missing values.
curve_omitted <- function(fit) {
  na <- if (inherits(fit, "lrm")) fit$na.action$omit else fit$na.action
  as.integer(na)
}

# The curve and, optionally, its standard errors at new predictor values, both
# on the probability scale.
curve_predict <- function(fit, newdata, se = FALSE) {
  if (inherits(fit, "loess")) {
    pr <- stats::predict(fit, newdata, se = se)
    if (!se) return(list(fit = as.vector(pr)))
    return(list(fit = as.vector(pr$fit), se = as.vector(pr$se.fit)))
  }
  if (inherits(fit, "lrm")) {
    pr <- stats::predict(fit, newdata, type = "lp", se.fit = se)
    lp <- as.vector(if (se) pr$linear.predictors else pr)
    risk <- stats::plogis(lp)
    return(list(fit = risk, se = if (se) as.vector(pr$se.fit) * risk * (1 - risk)))
  }
  pr <- stats::predict(fit, newdata, type = "response", se.fit = se)
  if (!se) return(list(fit = as.vector(pr)))
  list(fit = as.vector(pr$fit), se = as.vector(pr$se.fit))
}
