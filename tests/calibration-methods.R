library(predtools)

# LOESS and the logistic GAM use the same predicted risks.
d <- datasets::infert
p <- with(d, plogis(-3 + 0.05 * age - 0.7 * parity +
                     1.2 * induced + 1.9 * spontaneous))
y <- d$case

fit <- loess(y ~ p, degree = 2, span = 0.75)
g <- predict(fit, se = TRUE)
methods <- c("raw", "lp", "li", "gp", "gi")
expected <- rbind(
  ici = c(0.05550, 0.04698, 0.04106, 0.04317, 0.03761),
  E50 = c(0.05017, 0.04151, 0.03575, 0.04151, 0.03400),
  E90 = c(0.11671, 0.11528, 0.11519, 0.11528, 0.07909)
)
colnames(expected) <- methods
estimates <- vapply(methods, function(method) {
  cal_summary(g$fit - p, g$se.fit, method, q = c(0.5, 0.9))[]
}, numeric(3))
gi <- cal_summary(g$fit - p, g$se.fit, details = TRUE)
details <- attr(gi, "details")
stopifnot(identical(round(estimates, 5), expected),
          identical(round(details$k, 8), 0.67770000),
          identical(round(details$floor, 8), 0.04330491), details$n_used == 248L)

if (requireNamespace("mgcv", quietly = TRUE)) {
  lp <- qlogis(p)
  fit <- mgcv::gam(y ~ s(lp), family = binomial(), method = "REML")
  g <- predict(fit, type = "response", se.fit = TRUE)
  gam_ici <- vapply(methods, function(method) {
    cal_summary(g$fit - p, g$se.fit, method)[["ici"]]
  }, numeric(1))
  expected_ici <- c(raw = 0.04117, lp = 0.03396, li = 0.02981,
                    gp = 0.02744, gi = 0.01983)
  stopifnot(identical(round(gam_ici, 5), expected_ici))
}

# GP clips the mean after averaging. Both plug-in methods use clipped errors for quantiles.
gp <- cal_summary(c(0, -0.1), c(0.05, 0.05), "gp", q = 0.5, details = TRUE)
lp <- cal_summary(c(0, -0.1), c(0.05, 0.05), "lp", q = 0.5, details = TRUE)
gp_details <- attr(gp, "details")
stopifnot(
  identical(round(gp[["ici"]], 5), 0.02963), gp[["ici"]] < lp[["ici"]],
  identical(round(gp[["E50"]], 5), 0.04958), identical(gp[["E50"]], lp[["E50"]]),
  identical(lp[["E50"]], median(attr(lp, "details")$curves$lp)),
  gp_details$curves$gp[1] < 0, attr(lp, "details")$curves$lp[1] == 0,
  is.na(gp_details$k), is.null(gp_details$curves$k_li)
)

# Both inversions return zero at the noise floor and under perfect calibration.
se <- c(0.1, 0.2)
for (errors in list(se * sqrt(2 / pi), c(0, 0))) {
  gi <- cal_summary(errors, se, "gi", details = TRUE)
  li <- cal_summary(errors, se, "li", details = TRUE)
  stopifnot(gi[["ici"]] == 0, li[["ici"]] == 0, attr(gi, "details")$k == 0,
            all(attr(li, "details")$curves$k_li == 0))
}

# A negligible positive SE leaves a finite estimate for every method.
for (method in methods) {
  precise <- cal_summary(c(-1, 1), rep(1e-310, 2), method)
  perfect <- cal_summary(c(0, 0), se, method)
  stopifnot(identical(precise[["ici"]], 1), identical(perfect[["ici"]], 0))
}

# A single column represents the predictions of one model.
errors <- c(0.02, 0.06, 0.80, 0.90)
std_errors <- rep(0.01, length(errors))
stopifnot(
  identical(cal_summary(matrix(errors, ncol = 1), matrix(std_errors, ncol = 1), details = TRUE),
            cal_summary(errors, std_errors, details = TRUE)),
  inherits(try(cal_summary(matrix(errors, ncol = 2), std_errors), silent = TRUE), "try-error"),
  inherits(try(cal_summary(errors, matrix(std_errors, ncol = 2)), silent = TRUE), "try-error"),
  inherits(try(cal_summary(array(errors, c(2, 1, 2)), std_errors), silent = TRUE), "try-error")
)

# Check the values reported in the GUSTO example, in percentage points.
demo <- new.env()
sys.source(system.file("examples", "cal-summary.R", package = "predtools",
                       mustWork = TRUE), envir = demo)
expected_pp <- rbind(c(1.230, 0.704, 0.526), c(1.230, 0.877, 0.352),
                     c(1.230, 0.868, 0.361), c(1.230, 1.007, 0.223))
stopifnot(demo$info$n_used == 1000L,
          identical(demo$comparison$Method, c("Global inversion", "Local inversion",
                                              "Global plug-in", "Local plug-in")),
          identical(unname(as.matrix(demo$comparison[-1L])), expected_pp))

# The installed help table must agree with the runnable example.
rd <- tools::Rd_db("predtools")[["cal_summary.Rd"]]
help_text <- capture.output(tools::Rd2txt(rd, options = list(width = 100)))
help_rows <- trimws(gsub("[[:space:]]+", " ", help_text))
points <- lapply(demo$comparison[-1L], function(x) sprintf("%.3f", x))
rows <- do.call(paste, c(list(demo$comparison$Method), unname(points)))
stopifnot(all(rows %in% help_rows))
