#' Summarize absolute calibration error
#'
#' Estimate the integrated calibration index (ICI) and percentiles of absolute
#' calibration error. Global inversion is the default bias correction.
#'
#' @param ehat Signed errors, one per validation observation. Subtract each
#'   model prediction from its fitted calibration curve value.
#' @param se Positive standard errors of those fitted values, in the same order.
#'   Supply both inputs as finite numeric vectors or one-column matrices of
#'   equal, nonzero length. For binary outcomes, use the probability scale.
#' @param method `"gi"` (global inversion), `"li"` (local inversion), `"gp"`
#'   (global plug-in), `"lp"` (local plug-in), or `"raw"` (unadjusted).
#' @param metric Statistics to return. `"ici"` selects the ICI for `method`,
#'   `"raw"` selects the unadjusted ICI, and `"E50"` and `"E90"` select
#'   percentiles for `method`. Use `NULL` with `q` for percentiles alone.
#' @param q Optional percentile probabilities from 0 to 1. For example,
#'   `q = c(0.5, 0.9)` adds E50 and E90, and `q = 0.975` adds E97.5.
#'   The combined form `metric = c("ici", q = c(0.5, 0.9))` also works.
#' @param details If `TRUE`, retain diagnostics for `method`, even when
#'   requesting only the raw ICI.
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
#' @return A named numeric vector in the requested order, followed by additional
#'   `q` levels, with duplicates removed. Printing compares the raw estimate,
#'   corrected estimate, and amount subtracted (raw minus corrected).
#'   Raw-only statistics show their unadjusted values. Use `result[["ici"]]`
#'   to extract the selected ICI or `result[]` for a plain named vector.
#'
#'   With `details = TRUE`, `attr(result, "details")` contains `n_used`,
#'   `floor`, `k` (the GI multiplier, otherwise `NA`), and `curves`.
#'   Each row of `curves` gives one observation's signed error (`e_hat`),
#'   `se`, absolute error (`abs_error`), and estimated plug-in bias (`b_hat`).
#'   The selected correction adds a `gi`, `li`, `gp`, or `lp` column. LI also
#'   returns pointwise multipliers (`k_li`). GP retains its unclipped values.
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
#' prediction models. [arXiv:2611.33846](https://arxiv.org/abs/2611.33846).
#' @seealso [calibration_plot()], `vignette("cal-summary", package = "predtools")`
#' @example inst/examples/cal-summary.R
#' @md
#' @export
cal_summary <- function(ehat, se, method = "gi", metric = "ici", q = NULL,
                        details = FALSE) {
  if (!is.character(method) || length(method) != 1L ||
      !method %in% c("gi", "li", "lp", "gp", "raw")) {
    stop("method must be one of 'gi', 'li', 'lp', 'gp', or 'raw'.")
  }
  if (!is.null(metric) && (!is.character(metric) || !is.null(dim(metric)))) {
    stop("metric must be a character vector or NULL.")
  }
  if (!is.logical(details) || length(details) != 1L || is.na(details)) {
    stop("details must be TRUE or FALSE.")
  }
  check_calibration_probs(q, "q")
  metric_probs <- unname(c(E50 = 0.5, E90 = 0.9)[metric])

  # c("ici", q = c(...)) turns the probabilities into named strings.
  custom <- grep("^q([0-9]+|\\..+)?$", names(metric))
  if (length(custom)) {
    text_q <- sub(getOption("OutDec"), ".", metric[custom], fixed = TRUE)
    inline_q <- suppressWarnings(as.numeric(text_q))
    check_calibration_probs(inline_q, "q")
    metric_probs[custom] <- inline_q
  }
  if (any(is.na(metric_probs) & !metric %in% c("ici", "raw"))) {
    stop("metric must select 'ici', 'raw', 'E50', or 'E90'. Use q for other quantiles.")
  }

  requested <- data.frame(metric = c(unname(metric), rep("q", length(q))),
                          prob = c(metric_probs, unname(q)), stringsAsFactors = FALSE)
  requested$metric[!is.na(requested$prob)] <- "q"
  requested <- unique(requested)
  if (!nrow(requested)) stop("Supply at least one metric or quantile probability.")
  if (!details && all(requested$metric == "raw")) method <- "raw"

  quantiles <- requested$metric == "q"
  probs <- requested$prob[quantiles]
  corrections <- setdiff(method, "raw")
  fit <- calibration_estimates(ehat, se, corrections, probs = if (length(probs)) probs,
                               curves = details)
  means <- c(ici = fit$ici[[method]], raw = fit$ici[["raw"]])
  values <- means[requested$metric]
  raw <- rep(fit$ici[["raw"]], length(values))
  if (length(probs)) {
    values[quantiles] <- fit$quantiles[, method]
    names(values)[quantiles] <- rownames(fit$quantiles)
    raw[quantiles] <- fit$quantiles[, "raw"]
  }
  result <- structure(values, class = c("predtools_cal_summary", "numeric"),
                      method = method, raw = raw, estimate = values)
  if (details) attr(result, "details") <- fit[c("n_used", "floor", "k", "curves")]
  result
}
