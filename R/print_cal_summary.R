#' @export
print.cal_summary <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  labels <- c(gi = "global inversion", li = "local inversion",
              gp = "global plug-in", lp = "local plug-in")
  cat("Raw and bias-corrected calibration error (", labels[[x$method]], ")\n\n", sep = "")
  tab <- data.frame(Raw = unname(x$raw), Corrected = unname(x$estimate),
                    Subtracted = unname(x$raw - x$estimate),
                    row.names = names(x$estimate))
  print(tab, digits = digits, ...)
  if (!is.null(x$details)) {
    d <- x$details
    cat("\nObservations: ", d$n_used,
        "; noise floor: ", format(d$floor, digits = digits), sep = "")
    if (!is.na(d$k)) cat("; GI multiplier k: ", format(d$k, digits = digits), sep = "")
    cat("\n")
  }
  if (x$method == "gi" && x$estimate[["ICI"]] == 0 && x$raw[["ICI"]] > 0) {
    cat("\nThe raw ICI is at or below the noise floor, its expected value under\n",
        "perfect calibration, so global inversion returns zero.\n", sep = "")
  }
  invisible(x)
}
