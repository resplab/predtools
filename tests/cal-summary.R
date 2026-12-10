library(predtools)

# Keep the predictor calculation in a fixed order for LOESS with tied risks.
d <- datasets::infert
p <- with(d, plogis(-3 + 0.05 * age - 0.7 * parity +
                     1.2 * induced + 1.9 * spontaneous))
g <- predict(loess(case ~ p, data = d, degree = 2, span = 0.75), se = TRUE)
ehat <- g$fit - p
se <- g$se.fit
expected <- c(lp = 0.04698188, gp = 0.04317347, li = 0.04105747, gi = 0.03761229)
methods <- names(expected)
fits <- lapply(setNames(methods, methods), function(method) {
  cal_summary(ehat, se, method = method, details = TRUE)
})
ici <- vapply(fits, function(fit) fit$estimate[["ICI"]], numeric(1))
raw_ici <- vapply(fits, function(fit) fit$raw[["ICI"]], numeric(1))
stopifnot(
  identical(round(ici, 8), expected),
  all(raw_ici == mean(abs(ehat))), identical(round(raw_ici[[1]], 8), 0.05549991),
  inherits(fits$gi, "cal_summary"), is.list(fits$gi),
  identical(names(fits$gi), c("estimate", "raw", "method", "details")),
  identical(fits$gi$method, "gi"),
  identical(cal_summary(ehat, se)$estimate, c(ICI = ici[["gi"]])),
  identical(names(cal_summary(ehat, se)), c("estimate", "raw", "method"))
)

# Pointwise values in the details.
details <- lapply(fits, `[[`, "details")
abs_err <- data.frame(raw = details$gi$curves$abs_error, lp = details$lp$curves$lp,
                      li = details$li$curves$li, gi = details$gi$curves$gi)
stopifnot(
  nrow(abs_err) == length(ehat), all(abs_err$raw == abs(ehat)),
  all(abs_err$gi == details$gi$k * abs(ehat)), all(abs_err >= 0),
  abs(details$gi$floor - mean(se) * sqrt(2 / pi)) < 1e-14,
  is.na(details$li$k), details$gi$n_used == length(ehat)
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

# Percentiles follow q, read from the selected errors, each with its raw counterpart.
probs <- c(0.9, 0.5, 0.975)
for (method in methods) {
  pointwise <- abs_err[[if (method == "gp") "lp" else method]]
  r <- cal_summary(ehat, se, method = method, q = probs)
  stopifnot(
    identical(names(r$estimate), c("ICI", "E90", "E50", "E97.5")),
    identical(names(r$raw), names(r$estimate)),
    identical(unname(r$estimate[-1]), quantile(pointwise, probs, names = FALSE, type = 7)),
    identical(unname(r$raw[-1]), quantile(abs(ehat), probs, names = FALSE, type = 7)),
    identical(r$estimate[["ICI"]], ici[[method]])
  )
}
q <- c(0, 0.501, 0.504, 1)
only <- cal_summary(ehat, se, q = q)
nearby <- c(0.5, 0.5 + .Machine$double.eps)
stopifnot(
  identical(names(only$estimate), c("ICI", "E0", "E50.1", "E50.4", "E100")),
  identical(unname(only$estimate[-1]), quantile(abs_err$gi, q, names = FALSE, type = 7)),
  !anyDuplicated(names(cal_summary(ehat, se, q = nearby)$estimate)),
  identical(cal_summary(ehat, se, q = c(0.5, 0.5)), cal_summary(ehat, se, q = 0.5))
)

# Names are stable across display settings.
local({
  old <- options(OutDec = ",", scipen = -100, digits = 3)
  on.exit(options(old))
  stopifnot(identical(names(cal_summary(ehat, se, q = c(0.5, 0.9, 0.975))$estimate),
                      c("ICI", "E50", "E90", "E97.5")))
})

# The sample has a nonzero raw error even though GI is below its floor.
below <- cal_summary(c(0, -0.1), c(0.2, 0.2), q = 0.9)
stopifnot(identical(below$raw[["ICI"]], 0.05), identical(below$estimate, c(ICI = 0, E90 = 0)))

fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(
  fails(cal_summary(numeric(), numeric())), fails(cal_summary(1:2, 1)),
  fails(cal_summary(c(0, NA), c(1, 1))), fails(cal_summary(c(0, 1), c(1, Inf))),
  fails(cal_summary(c(0, 1), c(1, 0))), fails(cal_summary(0, -1)),
  fails(cal_summary(matrix(1:4, 2), rep(1, 4))), fails(cal_summary("0.5", 1)),
  fails(cal_summary(0, 1, method = "unknown")), fails(cal_summary(0, 1, method = "raw")),
  fails(cal_summary(0, 1, method = c("li", "gi"))),
  fails(cal_summary(0, 1, q = c(0.5, NA))), fails(cal_summary(0, 1, q = "0.9")),
  fails(cal_summary(0, 1, q = -0.1)), fails(cal_summary(0, 1, q = 1.1)),
  fails(cal_summary(0, 1, details = NA)), fails(cal_summary(0, 1, details = 1)),
  fails(cal_summary(0, 1, details = c(TRUE, FALSE)))
)
