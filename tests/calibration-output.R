library(predtools)

# Read one statistic's row (Raw, Corrected, Subtracted) independently of column widths.
row_values <- function(lines, statistic) {
  prefix <- paste0("^[[:space:]]*", statistic, "[[:space:]]+")
  row <- grep(prefix, lines, value = TRUE)
  stopifnot(length(row) == 1L)
  as.numeric(strsplit(trimws(sub(prefix, "", row)), "[[:space:]]+")[[1L]])
}

e <- c(0, -0.1)
se <- c(0.05, 0.05)
stopifnot(!length(capture.output(result <- cal_summary(e, se))))
lines <- capture.output(returned <- withVisible(print(result, digits = 10)))
stopifnot(
  identical(returned$value, result), !returned$visible,
  any(grepl("(global inversion)", lines, fixed = TRUE)),
  any(grepl("Raw.*Corrected.*Subtracted", lines)),
  isTRUE(all.equal(row_values(lines, "ICI"),
                   unname(c(result$raw, result$estimate, result$raw - result$estimate)))),
  !any(grepl("Observations", lines))
)

# The numbers are ordinary named vectors: arithmetic behaves as usual.
stopifnot(is.numeric(result$estimate), identical(class(result$estimate), "numeric"),
          identical(100 * result$estimate, c(ICI = 100 * result$estimate[["ICI"]])))

# Each method labels its output, and every statistic prints with its raw value.
labels <- c(lp = "local plug-in", gp = "global plug-in", li = "local inversion",
            gi = "global inversion")
for (method in names(labels)) {
  fit <- cal_summary(e, se, method = method, q = 0.5, details = TRUE)
  lines <- capture.output(print(fit, digits = 10))
  stopifnot(any(grepl(labels[[method]], lines, fixed = TRUE)),
            any(grepl("Observations: 2", lines, fixed = TRUE)),
            identical(any(grepl("GI multiplier", lines)), method == "gi"))
  for (statistic in c("ICI", "E50")) {
    observed <- if (statistic == "ICI") mean(abs(e)) else median(abs(e))
    correct <- fit$estimate[[statistic]]
    stopifnot(isTRUE(all.equal(row_values(lines, statistic),
                               c(observed, correct, observed - correct))))
  }
}

# Below the noise floor, GI subtracts the whole raw value.
below <- capture.output(print(cal_summary(e, c(0.2, 0.2))))
stopifnot(identical(row_values(below, "ICI"), c(0.05, 0, 0.05)))
