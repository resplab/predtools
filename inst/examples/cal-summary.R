# Fit the mortality model
library(predtools)
set.seed(2026)
rows <- sample.int(nrow(gusto))
development <- gusto[rows[1:500], ]
validation <- gusto[rows[501:1500], ]
risk_model <- glm(day30 ~ age + sho + hig + dia + hyp + hrt + sex,
                  data = development, family = binomial())
validation$risk <- predict(risk_model, newdata = validation, type = "response")

# Fit the calibration curve
curve <- glm(day30 ~ splines::ns(qlogis(risk), df = 3),
             data = validation, family = binomial())
fit <- predict(curve, type = "response", se.fit = TRUE)
ehat <- fit$fit - validation$risk
se <- fit$se.fit

# Default ICI
cal_summary(ehat, se)

# Local inversion
cal_summary(ehat, se, method = "li")

# Add percentiles
cal_summary(ehat, se, method = "li", q = c(0.5, 0.9))

# Extract the numbers
result <- cal_summary(ehat, se, q = c(0.5, 0.9))
result$estimate  # bias-corrected
result$raw       # unadjusted

# Inspect diagnostics
result <- cal_summary(ehat, se, details = TRUE)
result
info <- result$details
names(info$curves)

# Inspect individual estimates
head(info$curves, 3)

# Pass the fitted curve
cal_summary(curve = curve)  # same as above

# Use a loess curve
smooth <- loess(day30 ~ risk, data = validation)
cal_summary(curve = smooth)

# Compare methods in percentage points
get_ici <- function(method) {
  r <- cal_summary(ehat, se, method = method)
  c(r$raw[["ICI"]], r$estimate[["ICI"]])
}
ici <- rbind("Global inversion" = get_ici("gi"),
             "Local inversion"  = get_ici("li"),
             "Global plug-in"   = get_ici("gp"),
             "Local plug-in"    = get_ici("lp"))
ici <- cbind(ici, ici[, 1] - ici[, 2])
colnames(ici) <- c("Raw ICI", "Corrected ICI", "Amount subtracted")
comparison <- data.frame(Method = rownames(ici), round(100 * ici, 3),
                         row.names = NULL, check.names = FALSE)
comparison
