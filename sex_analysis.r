library(haven)
library(dplyr)
library(splines)
library(nlme)
library(ggplot2)

path <- "/safe/data/APNC/SCARP ACRO-DM/Data/Derived/"
adsl <- read_sas(paste0(path, "adsl.sas7bdat")) %>% select(LopNr, bl_hba1c, randgrp, N_disp, Sex)

advl <- read_sas(paste0(path, "advl.sas7bdat")) %>%
  transmute(LopNr, randgrp, hba1c, Months_from_baseline = Days_from_baseline / 30.4) %>%
  left_join(adsl, by = c("LopNr", "randgrp")) %>%
  mutate(hba1c_ch = hba1c - bl_hba1c,
         SEX = factor(Sex, levels = 1:2, labels = c("Male", "Female")),
         TRT = factor(as.numeric(randgrp))) %>%
  filter(N_disp > 1) %>%
  na.omit() %>%
  # one row per person and time point (avoids the zero-distance error)
  mutate(ID = paste(LopNr, TRT, sep = "_")) %>%
  group_by(ID, Months_from_baseline) %>%
  mutate(hba1c_ch = mean(hba1c_ch)) %>% slice(1) %>% ungroup()

# Common spline basis so curves are comparable across groups and sexes
bknots <- range(advl$Months_from_baseline)
spl <- function(x) setNames(as.data.frame(unclass(ns(x, knots = c(6, 12), Boundary.knots = bknots))[, 1:3, drop = FALSE]),
                            c("spl1", "spl2", "spl3"))
advl <- bind_cols(advl, spl(advl$Months_from_baseline))
t0   <- bknots[1]
sex_lv <- levels(advl$SEX); trt_lv <- levels(advl$TRT)

# ---- One model per treatment group: time curve allowed to differ by sex ----
rhs <- ~ bl_hba1c + (spl1 + spl2 + spl3) * SEX
fit_group <- function(g) {
  fit <- lme(update(rhs, hba1c_ch ~ .), random = ~ 1 | ID,
             correlation = corExp(form = ~ Months_from_baseline | ID),
             method = "REML", data = filter(advl, TRT == g))
  list(fit = fit, b = fixef(fit), V = vcov(fit))
}
fits <- setNames(lapply(trt_lv, fit_group), trt_lv)

# Design rows for given times and sex
X <- function(t, sex) {
  nd <- data.frame(bl_hba1c = mean(advl$bl_hba1c), SEX = factor(sex, levels = sex_lv))
  model.matrix(rhs, bind_cols(nd[rep(1, length(t)), , drop = FALSE], spl(t)))
}
stopifnot(identical(colnames(X(t0, "Male")), names(fits[[1]]$b)))
D <- function(t) X(t, "Female") - X(t, "Male")   # female minus male

# Estimate and CI for contrast L, given coefficients b and covariance V
est <- function(L, b, V) {
  e <- drop(L %*% b); se <- sqrt(rowSums((L %*% V) * L))
  data.frame(est = e, se = se, lwr = e - 1.96 * se, upr = e + 1.96 * se,
             p = 2 * pnorm(-abs(e / se)), row.names = NULL)
}
# Global Wald test over the whole curve
wald <- function(L, b, V, name) {
  q <- qr(t(L)); L <- L[q$pivot[seq_len(q$rank)], , drop = FALSE]
  e <- L %*% b
  chi <- drop(t(e) %*% solve(L %*% V %*% t(L)) %*% e)
  data.frame(Test = name, df = nrow(L), chisq = round(chi, 2),
             p = pchisq(chi, nrow(L), lower.tail = FALSE))
}
f1 <- fits[[trt_lv[1]]]; f2 <- fits[[trt_lv[2]]]

# ---- 1. Global tests ----
# Interaction: the two models are independent, so their variances add
grid <- seq(t0, max(advl$Months_from_baseline), by = 1)
tests <- bind_rows(
  wald(D(grid), f1$b, f1$V, paste0("Sex difference over follow-up, group ", trt_lv[1])),
  wald(D(grid), f2$b, f2$V, paste0("Sex difference over follow-up, group ", trt_lv[2])),
  wald(D(grid), f2$b - f1$b, f1$V + f2$V, "Sex difference differs between groups (interaction)")
)
print(tests)

# ---- 2. Estimates at 6 months, 1 year, 2 years ----
tt  <- t0 + c(6, 12, 24)
lab <- c("6 months", "1 year", "2 years")
fmt <- function(d) d %>% mutate(`Estimate (95% CI)` = sprintf("%.2f (%.2f, %.2f)", est, lwr, upr),
                                p = format.pval(p, digits = 2, eps = 0.001)) %>%
  select(-est, -se, -lwr, -upr)

means <- bind_rows(lapply(trt_lv, function(g) bind_rows(lapply(sex_lv, function(s)
  data.frame(Group = g, SEX = s, Time = lab, est(X(tt, s), fits[[g]]$b, fits[[g]]$V)))))) %>% fmt()
print(means)

contrasts_tab <- bind_rows(
  data.frame(Comparison = paste0("Female - Male, group ", trt_lv[1]), Time = lab, est(D(tt), f1$b, f1$V)),
  data.frame(Comparison = paste0("Female - Male, group ", trt_lv[2]), Time = lab, est(D(tt), f2$b, f2$V)),
  data.frame(Comparison = "Difference between groups (interaction)", Time = lab,
             est(D(tt), f2$b - f1$b, f1$V + f2$V))
) %>% fmt()
print(contrasts_tab)

print(advl %>% group_by(TRT, SEX) %>% summarise(Patients = n_distinct(LopNr), Obs = n(), .groups = "drop"))

# ---- 3. Plot ----
fu_max <- advl %>% group_by(TRT, SEX) %>% summarise(mx = max(Months_from_baseline), .groups = "drop") %>%
  mutate(across(c(TRT, SEX), as.character))
pred_all <- bind_rows(lapply(trt_lv, function(g) bind_rows(lapply(sex_lv, function(s)
  data.frame(Months_from_baseline = grid, SEX = s, TRT = g, est(X(grid, s), fits[[g]]$b, fits[[g]]$V)))))) %>%
  left_join(fu_max, by = c("TRT", "SEX")) %>% filter(Months_from_baseline <= mx)

ggplot(pred_all, aes(Months_from_baseline, est, colour = SEX, fill = SEX)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  facet_wrap(~ TRT, labeller = label_both) +
  labs(x = "Months from baseline", y = "Change in HbA1c from baseline", colour = "Sex", fill = "Sex") +
  theme_minimal()

# ---- 4. Table: treatment effect (group 2 minus group 1) by sex, and interaction ----
n_sex <- advl %>% group_by(SEX, TRT) %>% summarise(n = n_distinct(LopNr), .groups = "drop") %>%
  group_by(SEX) %>% summarise(N = paste(n, collapse = " / "))
db <- f2$b - f1$b; dV <- f1$V + f2$V
eff_m <- est(X(tt, "Male"),   db, dV)
eff_f <- est(X(tt, "Female"), db, dV)
int   <- est(D(tt),           db, dV)
ci <- function(d) sprintf("%.2f (%.2f, %.2f)", d$est, d$lwr, d$upr)

tab_int <- data.frame(
  "Description" = paste("Change in HbA1c at", lab),
  "Male: N" = n_sex$N[n_sex$SEX == "Male"],
  "Male: treatment effect (95% CI)" = ci(eff_m),
  "Female: N" = n_sex$N[n_sex$SEX == "Female"],
  "Female: treatment effect (95% CI)" = ci(eff_f),
  "Difference, female - male (95% CI)" = ci(int),
  "P for interaction" = format.pval(int$p, digits = 2, eps = 0.001),
  check.names = FALSE)
print(tab_int)
