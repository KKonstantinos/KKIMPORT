library(dplyr)
library(ggplot2)
library(mmrm)       # MMRM with Kenward-Roger, like PROC MIXED
library(patchwork)  # combine ggplots into panels

# ---- 1. Fit model + estimates (= PROC MIXED part of the macro) ----
fit_mmrm <- function(dat, bl_var = "bl_hba1c", var = "hba1c_ch",
                     time = "months_from_baseline", id = "lopnr",
                     times = c(6, 12, 24)) {

  mean_bl <- mean(dat[[bl_var]], na.rm = TRUE)        # proc sql mean
  rng     <- range(dat[[time]], na.rm = TRUE)         # min_day / max_day

  d <- dat %>%
    filter(!is.na(.data[[var]]), !is.na(.data[[bl_var]])) %>%
    mutate(id_f = factor(.data[[id]]))

  # sp(pow)(time) in SAS = spatial exponential (rho^distance) in mmrm
  f <- as.formula(sprintf("%s ~ %s + %s + sp_exp(%s | id_f)",
                          var, bl_var, time, time))
  fit <- mmrm(f, data = d, method = "Kenward-Roger")

  # contrast: intercept 1, baseline = mean_bl, time = t  (= ESTIMATE statement)
  b <- coef(fit)
  est_at <- function(t) {
    L <- setNames(rep(0, length(b)), names(b))
    L["(Intercept)"] <- 1; L[bl_var] <- mean_bl; L[time] <- t
    r <- df_1d(fit, L)
    tibble(months = t, estimate = r$est, se = r$se, df = r$df, p = r$p_val,
           lower = r$est - qt(0.975, r$df) * r$se,
           upper = r$est + qt(0.975, r$df) * r$se)
  }

  list(fit     = fit,
       nobs    = nrow(d),
       data    = d,
       est     = bind_rows(lapply(times, est_at)),                  # table
       pred    = bind_rows(lapply(seq(rng[1], rng[2], 1), est_at)), # trend line
       time    = time, var = var)
}

fmt_p <- function(p) ifelse(p < 0.0001, "p < 0.0001",
                            paste0("p = ", formatC(p, format = "f", digits = 4)))

# ---- 2. Plot one group (= PROC SGPLOT part) ----
plot_mmrm <- function(res, title, col, ylab = "Change in HbA1c (mmol/mol)",
                      ylim = NULL) {
  lab <- res$est %>%
    mutate(label = sprintf("%.2f (%.2f, %.2f)\n%s", estimate, lower, upper, fmt_p(p)),
           hjust = ifelse(months == max(months), 1, 0.5))

  ggplot() +
    geom_point(data = res$data,
               aes(x = .data[[res$time]], y = .data[[res$var]]),
               colour = col, alpha = 0.2, size = 2) +
    geom_ribbon(data = res$pred, aes(x = months, ymin = lower, ymax = upper),
                fill = col, alpha = 0.2) +
    geom_line(data = res$pred, aes(x = months, y = estimate),
              colour = col, linewidth = 1) +
    geom_hline(yintercept = 0, colour = "gray") +
    geom_point(data = lab, aes(months, estimate), colour = col, size = 2.5) +
    geom_text(data = lab, aes(months, estimate, label = label, hjust = hjust),
              vjust = -0.8, size = 3.2, lineheight = 0.9) +
    scale_x_continuous(limits = c(0, 24), breaks = seq(0, 24, 6),
                       expand = c(0, 0)) +
    coord_cartesian(ylim = ylim, clip = "off") +
    labs(x = "Months from baseline", y = ylab, title = title) +
    theme_minimal(base_size = 12) +
    theme(panel.grid = element_blank(),
          plot.title = element_text(hjust = 0.5),
          axis.line  = element_line(colour = "black", linewidth = 0.5),
          plot.margin = margin(10, 20, 10, 10))
}

# ---- 3. Run for both groups ----
res1 <- fit_mmrm(advl3)   # SGLT2i
res2 <- fit_mmrm(advl4)   # GLP-1

# Results table (= est_results / TABLE_REPORT)
table_report <- bind_rows(
  res1$est %>% mutate(randgrp = "SGLT2i", nobs = res1$nobs),
  res2$est %>% mutate(randgrp = "GLP-1",  nobs = res2$nobs)
) %>%
  mutate(description = "HbA1c",
         est = sprintf("%.2f (%.2f, %.2f)\n%s", estimate, lower, upper, fmt_p(p)))

# ---- 4. Two panels, same y-axis ----
yl <- c(-30, 10)   # adjust so both panels share the same scale
p1 <- plot_mmrm(res1, "SGLT2i", "#D55E00", ylim = yl)
p2 <- plot_mmrm(res2, "GLP-1",  "#0071B2", ylim = yl)

p_comb <- p1 + p2 + plot_layout(ncol = 2, axes = "collect")
p_comb
ggsave("Figure_HbA1c.png", p_comb, width = 10, height = 4.5, dpi = 300)
