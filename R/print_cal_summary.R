print_calibration_comparison <- function(metric, method, raw, corrected, digits,
                                         row.names = FALSE, na.print = "", ...) {
  labels <- c(raw = "Unadjusted", lp = "Local plug-in", li = "Local inversion",
              gp = "Global plug-in", gi = "Global inversion")
  tab <- data.frame(Metric = metric, Method = unname(labels[method]),
                    Raw = as.numeric(raw), stringsAsFactors = FALSE)
  if (any(method != "raw")) {
    corrected[method == "raw"] <- NA_real_
    tab$Corrected <- as.numeric(corrected)
    tab[["Amount subtracted"]] <- tab$Raw - tab$Corrected
  }
  display <- format(tab, digits = digits, trim = TRUE)
  display[is.na(tab)] <- na.print
  print(display, row.names = row.names, ...)
}

#' @export
print.predtools_cal_summary <- function(x, digits = getOption("digits"), ...) {
  # Base functions such as pmax() can copy attributes onto changed values.
  values <- c(x)
  if (!identical(values, attr(x, "estimate", exact = TRUE))) {
    print(values, digits = digits, ...)
    return(invisible(x))
  }
  metric <- names(x)
  # An explicit raw ICI and a selected ICI fit on the same comparison row.
  keep <- metric != "raw" | !("ici" %in% metric)
  metric <- metric[keep]
  method <- rep(attr(x, "method", exact = TRUE), length(metric))
  method[metric == "raw"] <- "raw"
  metric[metric %in% c("raw", "ici")] <- "ICI"
  print_calibration_comparison(metric, method, attr(x, "raw", exact = TRUE)[keep],
                               values[keep], digits, ...)
  invisible(x)
}

# Subsets and transformations are ordinary numbers. The original raw
# estimates describe the fitted result and only apply when printing it.
#' @export
diff.predtools_cal_summary <- function(x, ...) {
  diff(c(x), ...)
}

#' @export
`[.predtools_cal_summary` <- function(x, ...) {
  x <- c(x)
  NextMethod()
}

#' @export
`[<-.predtools_cal_summary` <- function(x, ..., value) {
  x <- c(x)
  NextMethod()
}

#' @export
`[[<-.predtools_cal_summary` <- function(x, ..., value) {
  x <- c(x)
  NextMethod()
}

#' @export
`names<-.predtools_cal_summary` <- function(x, value) {
  x <- c(x)
  NextMethod()
}

#' @export
Math.predtools_cal_summary <- function(x, ...) {
  x <- c(x)
  NextMethod()
}

#' @export
Ops.predtools_cal_summary <- function(e1, e2) {
  if (inherits(e1, "predtools_cal_summary")) e1 <- c(e1)
  if (!missing(e2) && inherits(e2, "predtools_cal_summary")) e2 <- c(e2)
  NextMethod()
}
