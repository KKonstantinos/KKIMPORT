library(haven)
library(dplyr)
library(splines)
library(nlme)
library(ggplot2)

# =============================================================================
# Constrained longitudinal data analysis (cLDA) mixed model
#  - Outcome: HbA1c itself, with baseline HbA1c included as the time-0 outcome
#    -> patients with missing baseline OR missing follow-up values still contribute
#  - Treatment groups constrained equal at baseline (randomization)
#  - All HbA1c measurements used: baseline period, same-day repeats, all follow-up
#  - Missing baseline covariates handled with the missing-indicator method
#    (valid for randomized comparisons) -> no imputation, no patients dropped
# =============================================================================

# ---- Covariates -------------------------------------------------------------
# Adjustment covariates. Do NOT include bl_hba1c (it is part of the outcome now),
# Sex or randgrp.
covs <- c(
  # "age", "bmi", "diab_duration", ...
)
# Which of the covariates above are categorical
cat_covs <- c(
  # "smoking", "insulin", ...
)

# ---- Data -------------------------------------------------------------------
path <- "/safe/data/APNC/SCARP ACRO-DM/Data/Derived/"

# Population restriction from the original analysis (patients with N_disp > 1).
# Set to FALSE to include everyone.
restrict_ndisp <- TRUE

adsl_raw <- read_sas(paste0(path, "adsl.sas7bdat")) %>% zap_labels()
advl_raw <- read_sas(paste0(path, "advl.sas7bdat")) %>% zap_labels()

adsl <- adsl_raw %>%
  select(LopNr, randgrp, N_disp, Sex, bl_hba1c, all_of(covs))
if (restrict_ndisp) adsl <- adsl %>% filter(N_disp > 1)

# All HbA1c measurements - nothing averaged, nothing dropped except rows
# with no HbA1c value or no measurement date (they carry no information).
# randgrp is taken from adsl (the randomized assignment), so a mismatching
# randgrp in advl does not drop records.
meas <- advl_raw %>%
  transmute(LopNr, hba1c,
            Months_from_baseline = Days_from_baseline / 30.4) %>%
  filter(!is.na(hba1c), !is.na(Months_from_baseline))

# Baseline period: every measurement at or before baseline (time <= 0) is used.
# If a patient has no such measurement in advl, bl_hba1c from adsl is used
# as the time-0 value instead (avoids counting the same value twice).
has_base <- meas %>% filter(Months_from_baseline <= 0) %>% distinct(LopNr)
base_from_adsl <- adsl %>%
  filter(!is.na(bl_hba1c), !LopNr %in% has_base$LopNr) %>%
  transmute(LopNr, hba1c = bl_hba1c, Months_from_baseline = 0)

all_meas <- bind_rows(meas, base_from_adsl)

# ---- Missing-indicator method for covariates --------------------------------
# Numeric: missing values set to the mean + 0/1 indicator "<var>_miss"
# Categorical: missing values become their own level "Missing"
adj_terms <- character(0)
for (v in covs) {
  x <- adsl[[v]]
  if (v %in% cat_covs) {
    x  <- as.character(x)
    lv <- sort(unique(x[!is.na(x)]))
    if (anyNA(x)) { x[is.na(x)] <- "Missing"; lv <- c(lv, "Missing") }
    adsl[[v]] <- factor(x, levels = lv)
    adj_terms <- c(adj_terms, v)
  } else {
    if (anyNA(x)) {
      ind <- paste0(v, "_miss")
      adsl[[ind]] <- as.integer(is.na(x))
      adsl[[v]][is.na(x)] <- mean(x, na.rm = TRUE)
      adj_terms <- c(adj_terms, v, ind)
    } else {
      adj_terms <- c(adj_terms, v)
    }
  }
}

# ---- Analysis dataset -------------------------------------------------------
advl <- all_meas %>%
  inner_join(adsl %>% select(LopNr, randgrp, Sex, all_of(adj_terms)),
             by = "LopNr") %>%
  mutate(SEX = factor(Sex, levels = 1:2, labels = c("Male", "Female")),
         TRT = factor(randgrp)) %>%
  filter(!is.na(SEX), !is.na(TRT)) %>%              # sex/group needed for this analysis
  arrange(LopNr, Months_from_baseline) %>%
  # Measurements on the same day are ALL kept: a negligible offset
  # (0.001 month = ~45 minutes) separates them so the exponential correlation
  # can be computed; the nugget below models within-day measurement variation.
  group_by(LopNr, Months_from_baseline) %>%
  mutate(Months_from_baseline = Months_from_baseline + (row_number() - 1) * 0.001) %>%
  ungroup()

# ---- Data accounting: what is (not) included and why -------------------------
acct <- tibble(
  step = c("HbA1c measurements in advl (non-missing value)",
           "  ... without a measurement date",
           "  ... from patients excluded by population (N_disp) or not in adsl",
           "  ... from patients with missing Sex / randgrp",
           "Baseline values added from adsl bl_hba1c",
           "Measurements in analysis"),
  n = c(sum(!is.na(advl_raw$hba1c)),
        sum(!is.na(advl_raw$hba1c) & is.na(advl_raw$Days_from_baseline)),
        sum(!meas$LopNr %in% adsl$LopNr),
        sum(meas$LopNr %in% adsl$LopNr) + nrow(base_from_adsl) - nrow(advl),
        nrow(base_from_adsl),
        nrow(advl)))
print(acct, width = Inf)

print(advl %>%
        group_by(SEX, TRT) %>%
        summarise(patients      = n_distinct(LopNr),
                  with_baseline = n_distinct(LopNr[Months_from_baseline < 0.01]),
                  with_followup = n_distinct(LopNr[Months_from_baseline >= 0.01]),
                  observations  = n(),
                  .groups = "drop"))

# ---- Spline basis -----------------------------------------------------------
# Time is truncated at 0 for the mean curve: all pre-baseline measurements share
# the baseline mean (the actual times are still used for the correlation).
bknots <- c(0, max(advl$Months_from_baseline))
spl <- function(x) setNames(
  as.data.frame(unclass(ns(pmax(x, 0), knots = c(6, 12), Boundary.knots = bknots))[, 1:3]),
  c("spl1", "spl2", "spl3"))
t0 <- 0

advl <- bind_cols(advl, spl(advl$Months_from_baseline))

# ---- Model ------------------------------------------------------------------
# No TRT main effect -> groups equal at baseline within each sex (cLDA).
# Time curve differs by SEX, by TRT, and by TRT x SEX (the interaction).
sp  <- "(spl1 + spl2 + spl3)"
rhs <- c(adj_terms,
         paste0(sp, " * SEX"),
         paste0(sp, ":TRT"),
         paste0(sp, ":TRT:SEX"))
f <- as.formula(paste("hba1c ~", paste(rhs, collapse = " + ")))
print(f)
# If the model is singular / does not converge: use one interior knot
# (knots = 12, columns 1:2, spl1 + spl2) to reduce the number of parameters.

mod <- lme(f,
           random      = ~ 1 | LopNr,
           correlation = corExp(form = ~ Months_from_baseline | LopNr, nugget = TRUE),
           method      = "REML", data = advl,
           control     = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200))

print(anova(mod, type = "marginal"))

tt <- delete.response(terms(formula(mod)))
b  <- fixef(mod)
V  <- vcov(mod)

# Overall Wald test of all TRT x SEX interaction terms
idx    <- which(grepl("TRT", names(b)) & grepl("SEX", names(b)))
w_stat <- drop(t(b[idx]) %*% solve(V[idx, idx]) %*% b[idx])
cat("Overall TRT x SEX interaction: chi2 =", round(w_stat, 2),
    "df =", length(idx),
    "p =", format.pval(pchisq(w_stat, length(idx), lower.tail = FALSE), digits = 2), "\n")

# ---- Prediction grid --------------------------------------------------------
# Covariates: patient-level mean (numeric), indicators = 0, factors = reference level
pat <- advl %>% distinct(LopNr, .keep_all = TRUE)
cov_vals <- lapply(adj_terms, function(v) {
  x <- pat[[v]]
  if (grepl("_miss$", v)) 0
  else if (is.numeric(x)) mean(x)
  else factor(levels(x)[1], levels = levels(x))
})
names(cov_vals) <- adj_terms

make_grid <- function(months) {
  g <- expand.grid(Months_from_baseline = months,
                   TRT = levels(advl$TRT),
                   SEX = levels(advl$SEX),
                   stringsAsFactors = FALSE)
  g$TRT <- factor(g$TRT, levels = levels(advl$TRT))
  g$SEX <- factor(g$SEX, levels = levels(advl$SEX))
  for (v in adj_terms) g[[v]] <- cov_vals[[v]]
  bind_cols(g, spl(g$Months_from_baseline))
}

# Change from baseline = prediction at time t minus prediction at time 0
grid     <- seq(0, max(advl$Months_from_baseline), by = 1)
pred_all <- make_grid(grid)
mm  <- model.matrix(tt, pred_all)
mm0 <- model.matrix(tt, pred_all %>% mutate(spl1 = 0, spl2 = 0, spl3 = 0))
D   <- mm - mm0

N_tab <- advl %>%
  group_by(SEX, TRT) %>%
  summarise(N = n_distinct(LopNr), .groups = "drop")

pred_all <- pred_all %>%
  mutate(fit = drop(D %*% b),
         se  = sqrt(rowSums((D %*% V) * D)),
         lwr = fit - 1.96 * se,
         upr = fit + 1.96 * se) %>%
  left_join(N_tab, by = c("SEX", "TRT"))

# ---- Helpers for the table --------------------------------------------------
ci     <- function(e, s) sprintf("%.2f (%.2f, %.2f)", e, e - 1.96 * s, e + 1.96 * s)
p_fmt  <- function(e, s) format.pval(unname(2 * pnorm(-abs(e / s))), digits = 2, eps = 0.001)
est_se <- function(L) c(est = drop(L %*% b), se = sqrt(drop(L %*% V %*% L)))

# Patients per group. Default win = Inf gives all patients in the group;
# set e.g. win = 3 to count only patients measured within +/- 3 months of the time point
getN <- function(s, t, o, win = Inf) {
  advl %>%
    filter(SEX == s, TRT == t,
           abs(Months_from_baseline - (t0 + o)) <= win) %>%
    summarise(n = n_distinct(LopNr)) %>%
    pull(n)
}

# ---- Table: female vs male within each treatment group, and interaction ----
# Answers: "compare the HbA1c response between males and females across the
# two treatment groups"
#  - within each group: change in males, change in females, female - male (P)
#  - across groups: does the female - male difference differ between groups?
#    (TRT x SEX interaction)
tl       <- levels(advl$TRT)   # tl[1] = group 1, tl[2] = group 2
offsets  <- c(6, 12, 24)
off_labs <- c(`6` = "6 months", `12` = "1 year", `24` = "2 years")

tab <- bind_rows(lapply(offsets, function(o) {
  nd <- make_grid(c(0, t0 + o))
  X  <- model.matrix(tt, nd)
  # contrast vector for change from baseline in group t, sex s
  chg <- function(t, s) {
    X[nd$TRT == t & nd$SEX == s & nd$Months_from_baseline == t0 + o, ] -
      X[nd$TRT == t & nd$SEX == s & nd$Months_from_baseline == 0, ]
  }

  out   <- tibble(Description = paste("Change in HbA1c at", off_labs[as.character(o)]))
  L_sex <- list()

  for (g in seq_along(tl)) {
    t  <- tl[g]
    Lm <- chg(t, "Male"); Lf <- chg(t, "Female")
    m  <- est_se(Lm)                      # change from baseline, males
    f  <- est_se(Lf)                      # change from baseline, females
    d  <- est_se(Lf - Lm)                 # female minus male
    L_sex[[g]] <- Lf - Lm

    lab <- paste0("Group ", g)
    out[[paste0(lab, ": N (M / F)")]]                  <- paste(getN("Male", t, o), "/", getN("Female", t, o))
    out[[paste0(lab, ": male change (95% CI)")]]       <- ci(m["est"], m["se"])
    out[[paste0(lab, ": male P")]]                     <- p_fmt(m["est"], m["se"])
    out[[paste0(lab, ": female change (95% CI)")]]     <- ci(f["est"], f["se"])
    out[[paste0(lab, ": female P")]]                   <- p_fmt(f["est"], f["se"])
    out[[paste0(lab, ": difference, F - M (95% CI)")]] <- ci(d["est"], d["se"])
    out[[paste0(lab, ": P for F - M")]]                <- p_fmt(d["est"], d["se"])
  }

  int <- est_se(L_sex[[2]] - L_sex[[1]])   # (F - M in group 2) - (F - M in group 1)
  out$`Difference in F - M, group 2 - group 1 (95% CI)` <- ci(int["est"], int["se"])
  out$`P for interaction`                               <- p_fmt(int["est"], int["se"])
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
