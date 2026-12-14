library(dplyr)
library(mmrm)

d <- advl3 %>%                       # long data, one row per visit, incl. month 0
  filter(!is.na(bmi)) %>%
  mutate(id_f = factor(lopnr))

fit <- mmrm(bmi ~ months_from_baseline + sp_exp(months_from_baseline | id_f),
            data = d, method = "Kenward-Roger")

# Estimate + 95% CI for any linear combination of coefficients
est <- function(L, label) {
  r <- df_1d(fit, L)
  tibble(term = label, estimate = r$est,
         lower = r$est - qt(0.975, r$df) * r$se,
         upper = r$est + qt(0.975, r$df) * r$se,
         p = r$p_val)
}

bind_rows(
  est(c(1, 0),  "BMI at baseline"),
  est(c(1, 6),  "BMI at 6 months"),
  est(c(1, 12), "BMI at 12 months"),
  est(c(1, 24), "BMI at 24 months"),
  est(c(0, 6),  "Change at 6 months"),
  est(c(0, 12), "Change at 12 months"),
  est(c(0, 24), "Change at 24 months")
)
