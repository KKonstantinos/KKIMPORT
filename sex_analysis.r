library(haven)
library(dplyr)
library(tidyr)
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
  filter(N_disp > 1) %>%                                   # no randgrp filter: both groups
  na.omit() %>%
  mutate(ID = paste(LopNr, TRT, sep = "_")) %>%            # one row per person and time point
  group_by(ID, Months_from_baseline) %>%
  mutate(hba1c_ch = mean(hba1c_ch)) %>% slice(1) %>% ungroup()

bknots <- range(advl$Months_from_baseline)
spl <- function(x) setNames(as.data.frame(unclass(ns(x, knots = c(6, 12), Boundary.knots = bknots))[, 1:3, drop = FALSE]),
                            c("spl1", "spl2", "spl3"))
advl <- bind_cols(advl, spl(advl$Months_from_baseline))
t0   <- bknots[1]

# ---- Adjusted fit_sex: one model per sex AND treatment group ----
fit_sex <- function(d) {
  mod <- lme(hba1c_ch ~ bl_hba1c + spl1 + spl2 + spl3, random = ~ 1 | ID,
             correlation = corExp(form = ~ Months_from_baseline | ID),
             method = "REML", data = d)
  grid <- seq(t0, max(d$Months_from_baseline), by = 1)
  pred <- bind_cols(data.frame(Months_from_baseline = grid, bl_hba1c = mean(advl$bl_hba1c)), spl(grid))
  mm   <- model.matrix(~ bl_hba1c + spl1 + spl2 + spl3, pred)
  pred %>% mutate(fit = predict(mod, pred, level = 0),
                  se  = sqrt(rowSums((mm %*% vcov(mod)) * mm)),
                  lwr = fit - 1.96 * se, upr = fit + 1.96 * se,
                  SEX = d$SEX[1], TRT = d$TRT[1],
                  N = n_distinct(d$LopNr), Nobs = nobs(mod))
}

pred_all <- advl %>% group_split(SEX, TRT) %>% lapply(fit_sex) %>% bind_rows()

# ---- Table: treatment effect (group 2 minus group 1) by sex, and interaction ----
ci <- function(e, s) sprintf("%.2f (%.2f, %.2f)", e, e - 1.96 * s, e + 1.96 * s)

tab <- pred_all %>%
  mutate(offset = round(Months_from_baseline - t0),
         TRT = paste0("g", as.integer(TRT))) %>%            # g1 = reference group, g2 = other group
  filter(offset %in% c(6, 12, 24)) %>%
  select(offset, SEX, TRT, fit, se, N) %>%
  pivot_wider(names_from = TRT, values_from = c(fit, se, N)) %>%
  mutate(eff = fit_g2 - fit_g1, eff_se = sqrt(se_g1^2 + se_g2^2)) %>%
  select(offset, SEX, eff, eff_se, N_g1, N_g2) %>%
  pivot_wider(names_from = SEX, values_from = c(eff, eff_se, N_g1, N_g2)) %>%
  mutate(diff = eff_Female - eff_Male,
         diff_se = sqrt(eff_se_Female^2 + eff_se_Male^2),
         p_int = 2 * pnorm(-abs(diff / diff_se))) %>%
  arrange(offset) %>%
  transmute(
    Description = paste("Change in HbA1c at", c(`6` = "6 months", `12` = "1 year", `24` = "2 years")[as.character(offset)]),
    `Male: N` = paste(N_g1_Male, "/", N_g2_Male),
    `Male: treatment effect (95% CI)` = ci(eff_Male, eff_se_Male),
    `Female: N` = paste(N_g1_Female, "/", N_g2_Female),
    `Female: treatment effect (95% CI)` = ci(eff_Female, eff_se_Female),
    `Difference, female - male (95% CI)` = ci(diff, diff_se),
    `P for interaction` = format.pval(p_int, digits = 2, eps = 0.001))
print(tab)

# ---- Plot ----
ggplot(pred_all, aes(Months_from_baseline, fit, colour = SEX, fill = SEX)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  facet_wrap(~ TRT, labeller = label_both) +
  labs(x = "Months from baseline", y = "Change in HbA1c from baseline", colour = "Sex", fill = "Sex") +
  theme_minimal()
