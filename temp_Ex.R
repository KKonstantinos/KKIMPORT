library(haven)
library(dplyr)
library(splines)
library(nlme)
library(ggplot2)
library(patchwork)

# ---- Covariates -------------------------------------------------------------
# Put ALL adjustment covariates here (baseline HbA1c first). They must exist in adsl.
# Do NOT include Sex / SEX or TRT / randgrp here - they are already in the model.
# Categorical covariates coded as numbers in SAS should be converted with
# factor() or haven::as_factor() in the "Clean" step below.
covs <- c("bl_hba1c"
          # , "age", "bmi", "diab_duration", ...
)

# ---- Data -------------------------------------------------------------------
path <- "/safe/data/APNC/SCARP ACRO-DM/Data/Derived/"

adsl <- read_sas(paste0(path, "adsl.sas7bdat")) %>%
  select(LopNr, randgrp, N_disp, Sex, all_of(covs))

advl <- read_sas(paste0(path, "advl.sas7bdat")) %>%
  transmute(LopNr, randgrp, hba1c,
            Months_from_baseline = Days_from_baseline / 30.4) %>%
  left_join(adsl, by = c("LopNr", "randgrp")) %>%
  filter(N_disp > 1)

# ---- Clean ------------------------------------------------------------------
# Average repeated HbA1c measurements at the same time point
# (corExp cannot handle zero distances within a patient)
advl <- advl %>%
  group_by(LopNr, Months_from_baseline) %>%
  summarise(hba1c = mean(hba1c, na.rm = TRUE),
            across(c(randgrp, N_disp, Sex, all_of(covs)), first),
            .groups = "drop") %>%
  mutate(hba1c_ch = hba1c - bl_hba1c,
         SEX = factor(Sex, levels = 1:2, labels = c("Male", "Female")),
         TRT = factor(randgrp)) %>%
  # Example conversions of categorical covariates:
  # mutate(smoking = factor(smoking)) %>%
  filter(if_all(c(hba1c_ch, Months_from_baseline, SEX, TRT, all_of(covs)),
                ~ !is.na(.))) %>%
  mutate(TRT = droplevels(TRT), SEX = droplevels(SEX))

# Quick checks
print(table(advl$TRT, advl$SEX))
print(advl %>% distinct(LopNr, SEX, TRT) %>% count(SEX, TRT, name = "patients"))

# ---- Common spline basis ----------------------------------------------------
bknots <- range(advl$Months_from_baseline)
spl <- function(x) setNames(
  as.data.frame(unclass(ns(x, knots = c(6, 12), Boundary.knots = bknots))[, 1:3]),
  c("spl1", "spl2", "spl3"))

advl <- bind_cols(advl, spl(advl$Months_from_baseline))
t0   <- bknots[1]

# ---- Model: spline x TRT x SEX interaction, adjusted for covariates ---------
f <- as.formula(paste("hba1c_ch ~", paste(covs, collapse = " + "),
                      "+ (spl1 + spl2 + spl3) * TRT * SEX"))
# If this does not converge / is singular, use the simpler interaction:
# f <- as.formula(paste("hba1c_ch ~", paste(covs, collapse = " + "),
#   "+ (spl1 + spl2 + spl3) * TRT + (spl1 + spl2 + spl3) * SEX + TRT:SEX"))

mod <- lme(f,
           random      = ~ 1 | LopNr,
           correlation = corExp(form = ~ Months_from_baseline | LopNr),
           method      = "REML", data = advl,
           control     = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200))

# Overall Wald tests (rows containing TRT:SEX test the interaction)
print(anova(mod, type = "marginal"))

tt <- delete.response(terms(formula(mod)))
b  <- fixef(mod)
V  <- vcov(mod)

# ---- Prediction grid --------------------------------------------------------
# Covariates held at mean (numeric) or reference level (factor)
cov_vals <- lapply(advl[covs], function(x) {
  if (is.numeric(x)) mean(x) else factor(levels(x)[1], levels = levels(x))
})

make_grid <- function(months) {
  g <- expand.grid(Months_from_baseline = months,
                   TRT = levels(advl$TRT),
                   SEX = levels(advl$SEX),
                   stringsAsFactors = FALSE)
  g$TRT <- factor(g$TRT, levels = levels(advl$TRT))
  g$SEX <- factor(g$SEX, levels = levels(advl$SEX))
  for (v in covs) g[[v]] <- cov_vals[[v]]
  bind_cols(g, spl(g$Months_from_baseline))
}

grid     <- seq(t0, max(advl$Months_from_baseline), by = 1)
pred_all <- make_grid(grid)
mm       <- model.matrix(tt, pred_all)

N_tab <- advl %>%
  group_by(SEX, TRT) %>%
  summarise(N = n_distinct(LopNr), .groups = "drop")

pred_all <- pred_all %>%
  mutate(fit = drop(mm %*% b),
         se  = sqrt(rowSums((mm %*% V) * mm)),
         lwr = fit - 1.96 * se,
         upr = fit + 1.96 * se) %>%
  left_join(N_tab, by = c("SEX", "TRT"))

# ---- Helpers for the table --------------------------------------------------
ci     <- function(e, s) sprintf("%.2f (%.2f, %.2f)", e, e - 1.96 * s, e + 1.96 * s)
p_fmt  <- function(e, s) format.pval(unname(2 * pnorm(-abs(e / s))), digits = 2, eps = 0.001)
est_se <- function(L) c(est = drop(L %*% b), se = sqrt(drop(L %*% V %*% L)))

# Patients with a measurement within +/- win months of the time point
getN <- function(s, t, o, win = 2) {
  advl %>%
    filter(SEX == s, TRT == t,
           abs(Months_from_baseline - (t0 + o)) <= win) %>%
    summarise(n = n_distinct(LopNr)) %>%
    pull(n)
}

# ---- Table: change within each group, difference, by sex, and interaction --
tl       <- levels(advl$TRT)   # tl[1] = group 1 (reference), tl[2] = group 2
offsets  <- c(6, 12, 24)
off_labs <- c(`6` = "6 months", `12` = "1 year", `24` = "2 years")

tab <- bind_rows(lapply(offsets, function(o) {
  nd  <- make_grid(t0 + o)
  X   <- model.matrix(tt, nd)
  row <- function(t, s) X[nd$TRT == t & nd$SEX == s, ]

  out    <- tibble(Description = paste("Change in HbA1c at", off_labs[as.character(o)]))
  L_diff <- list()

  for (s in c("Male", "Female")) {
    g1 <- est_se(row(tl[1], s))           # change from baseline, group 1
    g2 <- est_se(row(tl[2], s))           # change from baseline, group 2
    Ld <- row(tl[2], s) - row(tl[1], s)   # group 2 minus group 1
    d  <- est_se(Ld)
    L_diff[[s]] <- Ld

    out[[paste0(s, ": N")]]                            <- paste(getN(s, tl[1], o), "/", getN(s, tl[2], o))
    out[[paste0(s, ": group 1 change (95% CI)")]]      <- ci(g1["est"], g1["se"])
    out[[paste0(s, ": group 2 change (95% CI)")]]      <- ci(g2["est"], g2["se"])
    out[[paste0(s, ": difference, g2 - g1 (95% CI)")]] <- ci(d["est"], d["se"])
    out[[paste0(s, ": P")]]                            <- p_fmt(d["est"], d["se"])
  }

  int <- est_se(L_diff$Female - L_diff$Male)   # interaction
  out$`Difference, female - male (95% CI)` <- ci(int["est"], int["se"])
  out$`P for interaction`                  <- p_fmt(int["est"], int["se"])
  out
}))

print(tab)

# ---- Plot -------------------------------------------------------------------
ggplot(pred_all, aes(Months_from_baseline, fit, colour = SEX, fill = SEX)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  facet_wrap(~ TRT, labeller = label_both) +
  labs(x = "Months from baseline", y = "Change in HbA1c from baseline",
       colour = "Sex", fill = "Sex") +
  theme_minimal()
