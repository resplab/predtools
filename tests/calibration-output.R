library(predtools)

# Read a single comparison row independently of the console's column widths.
row_values <- function(lines, metric, method) {
  prefix <- paste0("^[[:space:]]*", metric, "[[:space:]]+", method, "[[:space:]]+")
  row <- grep(prefix, lines, value = TRUE)
  stopifnot(length(row) == 1L)
  as.numeric(strsplit(trimws(sub(prefix, "", row)), "[[:space:]]+")[[1L]])
}

e <- c(0, -0.1)
se <- c(0.05, 0.05)
stopifnot(!length(capture.output(result <- cal_summary(e, se))))
lines <- capture.output(returned <- withVisible(print(result, digits = 10)))
reference <- cal_summary(e, se, metric = c("raw", "ici"))[]
expected <- unname(c(reference, reference[["raw"]] - reference[["ici"]]))
stopifnot(
  identical(returned$value, result), !returned$visible,
  any(grepl("Raw.*Corrected.*Amount subtracted", lines)),
  isTRUE(all.equal(row_values(lines, "ICI", "Global inversion"), expected)),
  identical(result[], c(ici = reference[["ici"]])), is.numeric(result),
  identical(100 * result, 100 * result[]), identical(result - result, result[] - result[]),
  identical(round(result, 3), round(result[], 3))
)
edited <- result
edited[["ici"]] <- 1
stopifnot(identical(edited, c(ici = 1)))

# Transformations print numeric values even when base R restores the class or attributes.
both <- cal_summary(e, se, metric = c("raw", "ici"), details = TRUE)
stopifnot(identical(diff(both), diff(both[])),
          identical(diff(result), diff(result[])))
for (bound in list(pmax, pmin)) {
  limit <- mean(both[])
  changed <- bound(both, limit)
  plain <- bound(both[], limit)
  stopifnot(identical(changed[], plain),
            identical(capture.output(print(changed)), capture.output(print(plain))))
}

# Raw-only selections show the unadjusted statistic. A percentile uses its own raw reference.
raw <- capture.output(print(cal_summary(e, se, method = "raw")))
stopifnot(!any(grepl("Corrected", raw)), identical(row_values(raw, "ICI", "Unadjusted"), 0.05))
mixed <- cal_summary(e, se, metric = "raw", q = 0.9)
lines <- capture.output(print(mixed, digits = 10))
qraw <- unname(quantile(abs(e), 0.9))
stopifnot(identical(row_values(lines, "ICI", "Unadjusted"), 0.05),
          isTRUE(all.equal(row_values(lines, "E90", "Global inversion"),
                           c(qraw, mixed[["E90"]], qraw - mixed[["E90"]]))))
only_q <- capture.output(print(cal_summary(e, se, metric = NULL, q = 0.5)))
stopifnot(!any(grepl("ICI", only_q)), any(grepl("E50", only_q)))
below <- capture.output(print(cal_summary(e, c(0.2, 0.2), metric = c("raw", "ici"))))
stopifnot(identical(row_values(below, "ICI", "Global inversion"), c(0.05, 0, 0.05)))

# Each method labels its raw and corrected values for both ICI and percentiles.
labels <- c(lp = "Local plug-in", gp = "Global plug-in", li = "Local inversion",
            gi = "Global inversion")
for (method in names(labels)) {
  fit <- cal_summary(e, se, method, q = 0.5, details = TRUE)
  lines <- capture.output(print(fit, digits = 10))
  for (metric in c("ici", "E50")) {
    correct <- fit[[metric]]
    observed <- if (metric == "ici") mean(abs(e)) else median(abs(e))
    label <- if (metric == "ici") "ICI" else metric
    stopifnot(isTRUE(all.equal(row_values(lines, label, labels[[method]]),
                               c(observed, correct, observed - correct))))
  }
}
