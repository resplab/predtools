library(predtools)

# Keep the predictor calculation in a fixed order for LOESS with tied risks.
d <- datasets::infert
p <- with(d, plogis(-3 + 0.05 * age - 0.7 * parity +
                     1.2 * induced + 1.9 * spontaneous))
g <- predict(loess(case ~ p, data = d, degree = 2, span = 0.75), se = TRUE)
ehat <- g$fit - p
se <- g$se.fit
expected <- c(raw = 0.05549991, lp = 0.04698188, gp = 0.04317347,
              li = 0.04105747, gi = 0.03761229)
methods <- names(expected)
fits <- lapply(setNames(methods, methods), function(method) {
  cal_summary(ehat, se, method = method, details = TRUE)
})
ici <- vapply(fits, function(fit) fit[["ici"]], numeric(1))
details <- lapply(fits, attr, which = "details")
abs_err <- data.frame(raw = details$raw$curves$abs_error, lp = details$lp$curves$lp,
                      li = details$li$curves$li, gi = details$gi$curves$gi)
stopifnot(
  identical(round(ici, 8), expected),
  nrow(abs_err) == length(ehat), all(abs_err$raw == abs(ehat)),
  all(abs_err$gi == details$gi$k * abs(ehat)), all(abs_err >= 0),
  abs(details$gi$floor - mean(se) * sqrt(2 / pi)) < 1e-14,
  identical(cal_summary(ehat, se)[], c(ici = ici[["gi"]])),
  is.null(attr(cal_summary(ehat, se), "details"))
)

# Check the actual pointwise inversion and the global moment equation.
folded_mean <- function(x, s) {
  z <- x / s
  2 * s * dnorm(z) + x * (2 * pnorm(z) - 1)
}
above <- abs(ehat) > se * sqrt(2 / pi)
stopifnot(
  all(abs_err$li[!above] == 0),
  max(abs(folded_mean(abs_err$li[above], se[above]) - abs(ehat[above]))) < 1e-10,
  abs(mean(folded_mean(abs_err$gi, se)) - mean(abs(ehat))) < 1e-10
)

# The raw method applies to every statistic. The raw metric adds just the raw ICI.
raw_summary <- cal_summary(ehat = ehat, se = se, method = "raw", q = 0.9)
mixed_summary <- cal_summary(ehat = ehat, se = se, metric = "raw", q = 0.9)
raw_e90 <- cal_summary(ehat = ehat, se = se, method = "raw", metric = NULL, q = 0.9)
stopifnot(
  identical(round(raw_summary, 8), c(ici = 0.05549991, E90 = 0.11670638)),
  identical(round(mixed_summary, 8), c(raw = 0.05549991, E90 = 0.07909192)),
  identical(raw_e90[], c(E90 = quantile(abs(ehat), 0.9, names = FALSE, type = 7))),
  identical(cal_summary(ehat, se, method = "raw")[], c(ici = mean(abs(ehat)))),
  identical(cal_summary(ehat, se, metric = "raw")[], c(raw = mean(abs(ehat))))
)

# Both quantile spellings preserve order and read from the selected errors.
for (method in c("raw", "lp", "gp", "li", "gi")) {
  pointwise <- abs_err[[if (method == "gp") "lp" else method]]
  qs <- quantile(pointwise, c(0.9, 0.5, 0.975), names = FALSE, type = 7)
  expected <- c(E90 = qs[1], raw = ici[["raw"]], ici = ici[[method]],
                E50 = qs[2], E97.5 = qs[3])
  separate <- cal_summary(ehat, se, method, c("E90", "raw", "ici", "E50"),
                          q = c(0.975, 0.9))
  combined <- cal_summary(ehat, se, method, c("E90", "raw", "ici", q = c(0.5, 0.975)))
  stopifnot(identical(separate[], expected), identical(combined[], expected))
}
q <- c(0, 0.501, 0.504, 1)
only <- cal_summary(ehat, se, metric = NULL, q = q)
nearby <- c(0.5, 0.5 + .Machine$double.eps)
close_quantiles <- cal_summary(ehat, se, metric = "E50", q = nearby)
stopifnot(
  identical(names(only), c("E0", "E50.1", "E50.4", "E100")),
  identical(unname(only), quantile(abs_err$gi, q, names = FALSE, type = 7)),
  !anyDuplicated(names(close_quantiles)),
  identical(unname(close_quantiles), quantile(abs_err$gi, nearby, names = FALSE))
)

# Names and the combined q syntax are stable across display settings.
local({
  old <- options(OutDec = ",", scipen = -100, digits = 3)
  on.exit(options(old))
  probs <- c(0.5, 0.9, 0.975)
  separate <- cal_summary(ehat, se, q = probs)[]
  inline <- cal_summary(ehat, se, metric = c("ici", q = probs))[]
  stopifnot(identical(names(separate), c("ici", "E50", "E90", "E97.5")),
            identical(inline, separate),
            identical(cal_summary(ehat, se, metric = "E50", q = nearby)[], close_quantiles[]))
  options(scipen = 0)
  stopifnot(identical(cal_summary(ehat, se, metric = c("ici", q = probs))[], separate))
})

# Requesting only the raw ICI still retains diagnostics for the selected method.
for (method in methods) {
  raw_only <- cal_summary(ehat, se, method, metric = "raw", details = TRUE)
  stopifnot(identical(raw_only[], c(raw = ici[["raw"]])),
            identical(attr(raw_only, "details"), details[[method]]))
}

# The sample has a nonzero raw error even though GI is below its floor.
below <- cal_summary(c(0, -0.1), c(0.2, 0.2), metric = c("raw", "ici", "E90"))
stopifnot(identical(below[], c(raw = 0.05, ici = 0, E90 = 0)))

fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(
  fails(cal_summary(numeric(), numeric())), fails(cal_summary(1:2, 1)),
  fails(cal_summary(c(0, NA), c(1, 1))), fails(cal_summary(c(0, 1), c(1, Inf))),
  fails(cal_summary(c(0, 1), c(1, 0))), fails(cal_summary(0, -1)),
  fails(cal_summary(matrix(1:4, 2), rep(1, 4))), fails(cal_summary("0.5", 1)),
  fails(cal_summary(0, 1, method = "unknown")),
  fails(cal_summary(0, 1, method = c("li", "gi"))),
  fails(cal_summary(c(0, 1), c(1, NA), method = "raw")),
  fails(cal_summary(0, 1, metric = "unknown")),
  fails(cal_summary(0, 1, metric = NULL)),
  fails(cal_summary(0, 1, q = c(0.5, NA))),
  fails(cal_summary(0, 1, q = "0.9")),
  fails(cal_summary(0, 1, q = -0.1)),
  fails(cal_summary(0, 1, metric = c("ici", q = 1.1))),
  fails(cal_summary(0, 1, details = NA)), fails(cal_summary(0, 1, details = 1)),
  fails(cal_summary(0, 1, details = c(TRUE, FALSE)))
)
