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
         TRT = factor(as.numeric(randgrp))) %>%   # first level = reference group
  filter(N_disp > 1) %>%                          # BOTH treatment groups now
  na.omit()

# ---- Common spline basis (same as before) ----
bknots <- range(advl$Months_from_baseline)
spl <- function(x) setNames(as.data.frame(unclass(ns(x, knots = c(6, 12), Boundary.knots = bknots))[, 1:3, drop = FALSE]),
                            c("spl1", "spl2", "spl3"))
advl <- bind_cols(advl, spl(advl$Months_from_baseline))
t0   <- bknots[1]

# ---- One model for everyone: time curve allowed to differ by sex, treatment, and sex x treatment ----
rhs <- ~ bl_hba1c + (spl1 + spl2 + spl3) * SEX * TRT
fit <- lme(update(rhs, hba1c_ch ~ .), random = ~ 1 | LopNr,
           correlation = corExp(form = ~ Months_from_baseline | LopNr),
           method = "REML", data = advl)

b <- fixef(fit); V <- vcov(fit)
sex_lv <- levels(advl$SEX); trt_lv <- levels(advl$TRT)

# Design rows for given times, sex and treatment
X <- function(t, sex, trt) {
  nd <- data.frame(bl_hba1c = mean(advl$bl_hba1c),
                   SEX = factor(sex, levels = sex_lv), TRT = factor(trt, levels = trt_lv))
  nd <- bind_cols(nd[rep(1, length(t)), , drop = FALSE], spl(t))
  model.matrix(rhs, nd)
}
stopifnot(identical(colnames(X(t0, "Male", trt_lv[1])), names(b)))

# Estimate, 95% CI and p-value for each row of a contrast matrix
est <- function(L) {
  e <- drop(L %*% b); se <- sqrt(rowSums((L %*% V) * L))
  data.frame(est = e, se = se, lwr = e - 1.96 * se, upr = e + 1.96 * se, p = 2 * pnorm(-abs(e / se)), row.names = NULL)
}

# Global Wald test over the whole follow-up curve
wald <- function(L, name) {
  q <- qr(t(L)); L <- L[q$pivot[seq_len(q$rank)], , drop = FALSE]
  e <- L %*% b
  chi <- drop(t(e) %*% solve(L %*% V %*% t(L)) %*% e)
  data.frame(Test = name, df = nrow(L), chisq = round(chi, 2),
             p = pchisq(chi, nrow(L), lower.tail = FALSE))
}

# Female minus male, within one treatment group, at times t
D <- function(t, g) X(t, "Female", g) - X(t, "Male", g)

# ---- 1. Global tests ----
grid <- seq(t0, max(advl$Months_from_baseline), by = 1)
tests <- bind_rows(
  wald(D(grid, trt_lv[1]), paste0("Sex difference over follow-up, group ", trt_lv[1])),
  wald(D(grid, trt_lv[2]), paste0("Sex difference over follow-up, group ", trt_lv[2])),
  wald(D(grid, trt_lv[2]) - D(grid, trt_lv[1]), "Sex x treatment interaction")
)
print(tests)

# ---- 2. Estimates at 6 months, 1 year, 2 years ----
tt  <- t0 + c(6, 12, 24)
lab <- c("6 months", "1 year", "2 years")
fmt <- function(d) d %>% mutate(`Estimate (95% CI)` = sprintf("%.2f (%.2f, %.2f)", est, lwr, upr),
                                p = format.pval(p, digits = 2, eps = 0.001)) %>%
  select(-est, -se, -lwr, -upr)

# Change from baseline by sex and treatment
means <- bind_rows(lapply(trt_lv, function(g) bind_rows(lapply(sex_lv, function(s)
  data.frame(Group = g, SEX = s, Time = lab, est(X(tt, s, g))))))) %>% fmt()
print(means)

# Sex differences and the interaction (difference in sex differences between groups)
contrasts_tab <- bind_rows(
  data.frame(Comparison = paste0("Female - Male, group ", trt_lv[1]), Time = lab, est(D(tt, trt_lv[1]))),
  data.frame(Comparison = paste0("Female - Male, group ", trt_lv[2]), Time = lab, est(D(tt, trt_lv[2]))),
  data.frame(Comparison = paste0("Interaction: (F - M, group ", trt_lv[2], ") - (F - M, group ", trt_lv[1], ")"),
             Time = lab, est(D(tt, trt_lv[2]) - D(tt, trt_lv[1])))
) %>% fmt()
print(contrasts_tab)

# Number of patients and observations per group
print(advl %>% group_by(TRT, SEX) %>% summarise(Patients = n_distinct(LopNr), Obs = n(), .groups = "drop"))

# ---- 3. Plot: curves by sex, one panel per treatment group ----
fu_max <- advl %>% group_by(TRT, SEX) %>% summarise(mx = max(Months_from_baseline), .groups = "drop")
pred_all <- bind_rows(lapply(trt_lv, function(g) bind_rows(lapply(sex_lv, function(s)
  data.frame(Months_from_baseline = grid, SEX = s, TRT = g, est(X(grid, s, g))))))) %>%
  left_join(fu_max %>% mutate(across(c(TRT, SEX), as.character)), by = c("TRT", "SEX")) %>%
  filter(Months_from_baseline <= mx)

ggplot(pred_all, aes(Months_from_baseline, est, colour = SEX, fill = SEX)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  facet_wrap(~ TRT, labeller = label_both) +
  labs(x = "Months from baseline", y = "Change in HbA1c from baseline", colour = "Sex", fill = "Sex") +
  theme_minimal()
