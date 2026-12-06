calibration_estimates <- function(e_hat, se, methods, probs = NULL, curves = FALSE) {
  if (is.matrix(e_hat) && ncol(e_hat) == 1L) e_hat <- e_hat[, 1L]
  if (is.matrix(se) && ncol(se) == 1L) se <- se[, 1L]
  if (!is.numeric(e_hat) || !is.numeric(se) || length(e_hat) != length(se)) {
    stop("Calibration errors and standard errors must be numeric and of equal length.")
  }
  if (length(dim(e_hat)) > 1L || length(dim(se)) > 1L) {
    stop("Supply one vector of calibration errors and one vector of standard errors.")
  }
  if (!length(e_hat) || any(!is.finite(e_hat)) || any(!is.finite(se)) || any(se <= 0)) {
    stop("Supply finite calibration errors and positive finite standard errors for every observation.")
  }
  e_hat <- as.numeric(e_hat)
  se <- as.numeric(se)
  abs_error <- abs(e_hat)
  noise_floor <- se * sqrt(2 / pi)
  if (length(methods) || curves) bias <- folded_normal_bias(abs_error, se)
  adjusted <- list(raw = abs_error)
  k <- NA_real_

  if ("lp" %in% methods) adjusted$lp <- pmax(0, abs_error - bias)
  if ("li" %in% methods) {
    k_li <- vapply(seq_along(abs_error), function(i) {
      inversion_multiplier(abs_error[i], se[i], noise_floor[i], bias[i])
    }, numeric(1))
    adjusted$li <- k_li * abs_error
  }
  if ("gp" %in% methods) adjusted$gp <- abs_error - bias
  if ("gi" %in% methods) {
    k <- inversion_multiplier(abs_error, se, noise_floor, bias)
    adjusted$gi <- k * abs_error
  }

  ici <- vapply(adjusted[c("raw", methods)], mean, numeric(1))
  if ("gp" %in% methods) ici["gp"] <- max(0, ici["gp"])
  if ("gi" %in% methods) ici["gi"] <- k * ici["raw"]
  result <- list(ici = ici, k = k, floor = mean(noise_floor), n_used = length(e_hat))

  if (!is.null(probs)) {
    pointwise <- adjusted[names(ici)]
    if ("gp" %in% methods) pointwise$gp <- pmax(0, pointwise$gp)
    q <- vapply(pointwise, stats::quantile, numeric(length(probs)),
                probs = probs, names = FALSE, type = 7)
    result$quantiles <- matrix(q, nrow = length(probs), ncol = length(ici),
                               dimnames = list(calibration_quantile_names(probs), names(ici)))
  }
  if (curves) {
    points <- data.frame(e_hat = e_hat, se = se, abs_error = abs_error,
                         b_hat = bias, row.names = NULL)
    columns <- setdiff(names(adjusted), "raw")
    points[columns] <- adjusted[columns]
    if ("li" %in% methods) points$k_li <- k_li
    result$curves <- points
  }
  result
}

check_calibration_probs <- function(probs, argument) {
  if (!is.null(probs) &&
      (!is.numeric(probs) || length(dim(probs)) > 1L ||
       any(!is.finite(probs)) || any(probs < 0 | probs > 1))) {
    stop(argument, " must contain finite numeric probabilities between 0 and 1.")
  }
}

calibration_quantile_names <- function(probs) {
  levels <- unique(probs)
  labels <- paste0("E", formatC(100 * levels, format = "g", digits = 15,
                                width = 1, decimal.mark = "."))
  collision <- duplicated(labels)
  if (any(collision)) {
    # Shift the decimal exponent of p to label 100*p without losing precision.
    precise <- formatC(levels[collision], format = "e", digits = 16,
                       width = 1, decimal.mark = ".")
    mantissa <- sub("e.*", "", precise)
    exponent <- as.integer(sub(".*e", "", precise)) + 2L
    labels[collision] <- sprintf("E%se%+d", mantissa, exponent)
  }
  labels[match(probs, levels)]
}

# E|N(a, s^2)| - a for a >= 0. The upper-tail form remains finite even
# when a / s overflows, and avoids subtracting a from a nearly equal mean.
folded_normal_bias <- function(deviation, se) {
  z <- deviation / se
  pmax(0, se * (2 * stats::dnorm(z)) -
         deviation * (2 * stats::pnorm(z, lower.tail = FALSE)))
}

# LI uses one observation and GI uses the whole sample. In both cases the
# root satisfies mean(k * deviation + bias(k * deviation, se)) = target.
inversion_multiplier <- function(deviation, se, noise_floor, bias) {
  target <- mean(deviation)
  floor <- mean(noise_floor)
  if (target <= floor) return(0)
  gap <- function(k) {
    mean(folded_normal_bias(k * deviation, se)) - (1 - k) * target
  }
  stats::uniroot(gap, c(0, 1), f.lower = floor - target,
                 f.upper = mean(bias), tol = 1e-10)$root
}
