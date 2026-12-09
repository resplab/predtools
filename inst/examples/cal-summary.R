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

# Select raw or corrected statistics
cal_summary(ehat, se, method = "raw", q = 0.9)  # Raw ICI and raw E90
cal_summary(ehat, se, metric = "raw", q = 0.9)  # Raw ICI and GI-corrected E90
cal_summary(ehat, se, metric = NULL, q = 0.975) # GI-corrected E97.5 alone

# Inspect diagnostics
result <- cal_summary(ehat, se, details = TRUE)
info <- attr(result, "details")
info[c("n_used", "k", "floor")]
names(info$curves)

# Inspect individual estimates
head(info$curves, 3)

# Compare methods in percentage points
get_ici <- function(method) {
  cal_summary(ehat, se, method = method, metric = c("raw", "ici"))[]
}
ici <- rbind("Global inversion" = get_ici("gi"),
             "Local inversion"  = get_ici("li"),
             "Global plug-in"   = get_ici("gp"),
             "Local plug-in"    = get_ici("lp"))
ici <- cbind(ici, ici[, "raw"] - ici[, "ici"])
colnames(ici) <- c("Raw ICI", "Corrected ICI", "Amount subtracted")
comparison <- data.frame(Method = rownames(ici), round(100 * ici, 3),
                         row.names = NULL, check.names = FALSE)
comparison
