library(predtools)

# LOESS and the logistic GAM use the same predicted risks.
d <- datasets::infert
p <- with(d, plogis(-3 + 0.05 * age - 0.7 * parity +
                     1.2 * induced + 1.9 * spontaneous))
y <- d$case

fit <- loess(y ~ p, degree = 2, span = 0.75)
g <- predict(fit, se = TRUE)
methods <- c("lp", "li", "gp", "gi")
expected <- rbind(
  ICI = c(0.04698, 0.04106, 0.04317, 0.03761),
  E50 = c(0.04151, 0.03575, 0.04151, 0.03400),
  E90 = c(0.11528, 0.11519, 0.11528, 0.07909)
)
colnames(expected) <- methods
estimates <- vapply(methods, function(method) {
  cal_summary(g$fit - p, g$se.fit, method = method, q = c(0.5, 0.9))$estimate
}, numeric(3))
raw <- cal_summary(g$fit - p, g$se.fit, q = c(0.5, 0.9))$raw
gi <- cal_summary(g$fit - p, g$se.fit, details = TRUE)
details <- gi$details
stopifnot(identical(round(estimates, 5), expected),
          identical(round(raw, 5), c(ICI = 0.05550, E50 = 0.05017, E90 = 0.11671)),
          identical(round(details$k, 8), 0.67770000),
          identical(round(details$floor, 8), 0.04330491), details$n_used == 248L)

if (requireNamespace("mgcv", quietly = TRUE)) {
  lp <- qlogis(p)
  fit <- mgcv::gam(y ~ s(lp), family = binomial(), method = "REML")
  g <- predict(fit, type = "response", se.fit = TRUE)
  gam_ici <- c(raw = cal_summary(g$fit - p, g$se.fit)$raw[["ICI"]],
               vapply(methods, function(method) {
                 cal_summary(g$fit - p, g$se.fit, method = method)$estimate[["ICI"]]
               }, numeric(1)))
  expected_ici <- c(raw = 0.04117, lp = 0.03396, li = 0.02981,
                    gp = 0.02744, gi = 0.01983)
  stopifnot(identical(round(gam_ici, 5), expected_ici))
}

# GP clips the mean after averaging. Both plug-in methods use clipped errors for quantiles.
gp <- cal_summary(c(0, -0.1), c(0.05, 0.05), method = "gp", q = 0.5, details = TRUE)
lp <- cal_summary(c(0, -0.1), c(0.05, 0.05), method = "lp", q = 0.5, details = TRUE)
stopifnot(
  identical(round(gp$estimate[["ICI"]], 5), 0.02963),
  gp$estimate[["ICI"]] < lp$estimate[["ICI"]],
  identical(round(gp$estimate[["E50"]], 5), 0.04958),
  identical(gp$estimate[["E50"]], lp$estimate[["E50"]]),
  identical(lp$estimate[["E50"]], median(lp$details$curves$lp)),
  gp$details$curves$gp[1] < 0, lp$details$curves$lp[1] == 0,
  is.na(gp$details$k), is.null(gp$details$curves$k_li)
)

# Both inversions return zero at the noise floor and under perfect calibration.
se <- c(0.1, 0.2)
for (errors in list(se * sqrt(2 / pi), c(0, 0))) {
  gi <- cal_summary(errors, se, method = "gi", details = TRUE)
  li <- cal_summary(errors, se, method = "li", details = TRUE)
  stopifnot(gi$estimate[["ICI"]] == 0, li$estimate[["ICI"]] == 0, gi$details$k == 0,
            all(li$details$curves$k_li == 0))
}

# A negligible positive SE leaves a finite estimate for every method.
for (method in methods) {
  precise <- cal_summary(c(-1, 1), rep(1e-310, 2), method = method)
  perfect <- cal_summary(c(0, 0), se, method = method)
  stopifnot(identical(precise$estimate[["ICI"]], 1), identical(precise$raw[["ICI"]], 1),
            identical(perfect$estimate[["ICI"]], 0))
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
