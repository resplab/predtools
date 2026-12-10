library(predtools)

# The three ways to supply a calibration curve, and the checks on each.
fails <- function(expr, pattern) {
  msg <- tryCatch({ expr; "" }, error = function(e) conditionMessage(e))
  nzchar(msg) && grepl(pattern, msg, fixed = TRUE)
}
same <- function(a, b) isTRUE(all.equal(a$estimate, b$estimate)) &&
  isTRUE(all.equal(a$raw, b$raw))

set.seed(1)
n <- 400
p <- plogis(rnorm(n, -1.5, 1))
y <- rbinom(n, 1, plogis(1.2 * qlogis(p)))
d <- data.frame(y = y, risk = p, age = rnorm(n, 60, 10))

# Input method 1 and input method 2 give the same result for the same curve.
curve <- glm(y ~ splines::ns(qlogis(risk), 3), data = d, family = binomial())
fit <- predict(curve, type = "response", se.fit = TRUE)
by_errors <- cal_summary(fit$fit - p, fit$se.fit, q = c(0.5, 0.9))
stopifnot(
  same(cal_summary(curve = curve, p = p, q = c(0.5, 0.9)), by_errors),
  same(cal_summary(curve = curve, q = c(0.5, 0.9)), by_errors),
  same(cal_summary(curve = glm(y ~ splines::ns(qlogis(p), 3), family = binomial())),
       cal_summary(fit$fit - p, fit$se.fit))
)

# loess: recovered and supplied p agree with the manual inputs.
lo <- loess(y ~ risk, data = d)
lf <- predict(lo, se = TRUE)
stopifnot(
  same(cal_summary(curve = lo), cal_summary(lf$fit - p, lf$se.fit)),
  same(cal_summary(curve = lo, p = p), cal_summary(lf$fit - p, lf$se.fit))
)

# mgcv::gam, if available.
if (requireNamespace("mgcv", quietly = TRUE)) {
  gm <- mgcv::gam(y ~ s(qlogis(risk)), data = d, family = binomial(), method = "REML")
  gf <- predict(gm, type = "response", se.fit = TRUE)
  stopifnot(same(cal_summary(curve = gm), cal_summary(as.vector(gf$fit) - p,
                                                       as.vector(gf$se.fit))))
}

# A curve on precomputed log-odds needs p; with p it matches.
lp <- qlogis(p)
on_lp <- glm(y ~ splines::ns(lp, 3), family = binomial())
stopifnot(
  fails(cal_summary(curve = on_lp), "Could not recover the predicted risks"),
  same(cal_summary(curve = on_lp, p = p), cal_summary(fit$fit - p, fit$se.fit))
)

# Rows dropped for missing values are dropped from p, supplied or recovered.
p_na <- p
p_na[c(3, 30)] <- NA
with_na <- glm(y ~ splines::ns(qlogis(p_na), 3), family = binomial())
na_fit <- predict(with_na, type = "response", se.fit = TRUE)
reference <- cal_summary(na_fit$fit - p[-c(3, 30)], na_fit$se.fit)
stopifnot(
  same(cal_summary(curve = with_na, p = p_na), reference),
  same(cal_summary(curve = with_na), reference)
)

# Mismatched or invalid p, and unsuitable curves, are rejected.
stopifnot(
  fails(cal_summary(curve = curve, p = rev(p)), "does not reproduce the fitted curve"),
  fails(cal_summary(curve = curve, p = p[-1]), "one predicted risk for each observation"),
  fails(cal_summary(curve = curve, p = qlogis(p)), "between 0 and 1"),
  fails(cal_summary(curve = curve, p = 100 * p), "between 0 and 1"),
  fails(cal_summary(curve = glm(y ~ splines::ns(qlogis(risk), 3) + age,
                                data = d, family = binomial())), "one predictor"),
  fails(cal_summary(curve = glm(y ~ risk, data = d)), "binomial family"),
  fails(cal_summary(curve = loess(rnorm(n) ~ risk, data = d)), "binary (0/1) outcome"),
  fails(cal_summary(curve = glm(y ~ splines::ns(qlogis(risk), 3), data = d,
                                subset = risk > 0.1, family = binomial())),
        "Could not recover the predicted risks"),
  fails(cal_summary(curve = lm(y ~ risk, data = d)), "curve must be")
)

# Wrong combinations of arguments.
e <- fit$fit - p
s <- fit$se.fit
stopifnot(
  fails(cal_summary(curve, p), "name it: cal_summary(curve = fit)"),
  fails(cal_summary(), "Supply one of"),
  fails(cal_summary(ehat = e), "Supply one of"),
  fails(cal_summary(e, s, curve = curve), "not both"),
  fails(cal_summary(e, s, p = p), "p is used only with curve"),
  fails(cal_summary(e, s, "li"), "Name the method argument"),
  same(cal_summary(e, s, method = "li"), cal_summary(ehat = e, se = s, method = "li"))
)

# Scale checks for errors and standard errors.
stopifnot(fails(cal_summary(c(0.2, 1.5), c(0.1, 0.1)), "probability scale"))
warned <- FALSE
withCallingHandlers(cal_summary(c(0.1, -0.1), c(0.6, 0.1)),
                    warning = function(w) {
                      warned <<- grepl("exceed 0.5", conditionMessage(w))
                      invokeRestart("muffleWarning")
                    })
stopifnot(warned)

# pmcalibration objects, built by hand so that the test needs no extra package.
pc <- p[1:5]
curve_pc <- pc + c(0.02, -0.01, 0.03, 0, 0.01)
se_pc <- rep(0.02, 5)
pmc <- structure(list(
  outcome = "binary",
  p_c = data.frame(p = pc, p_c = curve_pc),
  plot = list(p = pc, p_c_plot = curve_pc, p_c_plot_se = se_pc)),
  class = "pmcalibration")
stopifnot(
  same(cal_summary(curve = pmc), cal_summary(curve_pc - pc, se_pc)),
  fails(cal_summary(curve = pmc, p = pc), "Do not supply p"),
  fails(cal_summary(pmc), "name it: cal_summary(curve = fit)")
)
no_se <- pmc
no_se$plot$p_c_plot_se <- NULL
on_grid <- pmc
on_grid$plot$p <- seq(0.1, 0.5, length.out = 5)
stopifnot(
  fails(cal_summary(curve = no_se), "no pointwise standard errors"),
  fails(cal_summary(curve = on_grid), "not evaluated at the observed predictions")
)
# Time-to-event curves returned as cumulative hazards are converted to risks.
hazard <- -log(1 - curve_pc)
tte <- pmc
tte$outcome <- "tte"
tte$plot$p_c_plot <- hazard
tte$plot$p_c_plot_se <- se_pc / exp(-hazard)
stopifnot(same(cal_summary(curve = tte), cal_summary(curve_pc - pc, se_pc)))

# When global inversion returns zero, the printout says why.
zero <- cal_summary(c(0.01, -0.01), c(0.2, 0.2))
stopifnot(zero$estimate[["ICI"]] == 0,
          any(grepl("noise floor", capture.output(print(zero)))))
