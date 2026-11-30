# Make sure TRT and SEX are factors (reference = first level)
advl <- advl %>% mutate(TRT = factor(TRT), SEX = factor(SEX, levels = c("Male", "Female")))

# ---- One model with full spline x TRT x SEX interaction ----
mod <- lme(hba1c_ch ~ bl_hba1c + (spl1 + spl2 + spl3) * TRT * SEX,
           random      = ~ 1 | LopNr,
           correlation = corExp(form = ~ Months_from_baseline | LopNr),
           method      = "REML", data = advl)

tt <- delete.response(terms(formula(mod)))   # fixed-effects design for prediction
b  <- fixef(mod)
V  <- vcov(mod)

# Prediction grid for every TRT x SEX combination
make_grid <- function(months) {
  g <- expand.grid(Months_from_baseline = months,
                   TRT = levels(advl$TRT),
                   SEX = levels(advl$SEX))
  g$TRT <- factor(g$TRT, levels = levels(advl$TRT))
  g$SEX <- factor(g$SEX, levels = levels(advl$SEX))
  g$bl_hba1c <- mean(advl$bl_hba1c)
  bind_cols(g, spl(g$Months_from_baseline))
}

# Number of observations per SEX x TRT cell
N_tab <- advl %>% count(SEX, TRT, name = "N")

grid     <- seq(t0, max(advl$Months_from_baseline), by = 1)
pred_all <- make_grid(grid)
mm       <- model.matrix(tt, pred_all)

pred_all <- pred_all %>%
  mutate(fit = drop(mm %*% b),
         se  = sqrt(rowSums((mm %*% V) * mm)),
         lwr = fit - 1.96 * se,
         upr = fit + 1.96 * se) %>%
  left_join(N_tab, by = c("SEX", "TRT"))

# ---- Overall test of the interaction terms ----
anova(mod, type = "marginal")   # rows containing TRT:SEX

# ---- Table: treatment effect (group 2 minus group 1) by sex, and interaction ----
ci <- function(e, s) sprintf("%.2f (%.2f, %.2f)", e, e - 1.96 * s, e + 1.96 * s)

est_se <- function(L) c(est = drop(L %*% b), se = sqrt(drop(L %*% V %*% L)))
getN   <- function(s, t) N_tab$N[N_tab$SEX == s & N_tab$TRT == t]

tl       <- levels(advl$TRT)   # tl[1] = reference group (g1), tl[2] = other group (g2)
offsets  <- c(6, 12, 24)
off_labs <- c(`6` = "6 months", `12` = "1 year", `24` = "2 years")

tab <- bind_rows(lapply(offsets, function(o) {
  nd  <- make_grid(t0 + o)
  X   <- model.matrix(tt, nd)
  row <- function(t, s) X[nd$TRT == t & nd$SEX == s, ]
  L_m <- row(tl[2], "Male")   - row(tl[1], "Male")     # treatment effect, males
  L_f <- row(tl[2], "Female") - row(tl[1], "Female")   # treatment effect, females
  m <- est_se(L_m); f <- est_se(L_f); d <- est_se(L_f - L_m)

  tibble(
    Description = paste("Change in HbA1c at", off_labs[as.character(o)]),
    `Male: N`   = paste(getN("Male", tl[1]), "/", getN("Male", tl[2])),
    `Male: treatment effect (95% CI)`   = ci(m["est"], m["se"]),
    `Female: N` = paste(getN("Female", tl[1]), "/", getN("Female", tl[2])),
    `Female: treatment effect (95% CI)` = ci(f["est"], f["se"]),
    `Difference, female - male (95% CI)` = ci(d["est"], d["se"]),
    `P for interaction` = format.pval(unname(2 * pnorm(-abs(d["est"] / d["se"]))),
                                      digits = 2, eps = 0.001)
  )
}))
print(tab)

# ---- Plot ----
ggplot(pred_all, aes(Months_from_baseline, fit, colour = SEX, fill = SEX)) +
  geom_ribbon(aes(ymin = lwr, ymax = upr), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  facet_wrap(~ TRT, labeller = label_both) +
  labs(x = "Months from baseline", y = "Change in HbA1c from baseline",
       colour = "Sex", fill = "Sex") +
  theme_minimal()
