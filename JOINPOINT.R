jp_ci_plot <- function(data, k = 1, B = 1000,
                       year = "AR", events = "Events", pop = "Population_size",
                       obs = "UNadjrate_model", scale = 1e5,
                       cols = c("#396742", "#D62728", "#1F77B4", "#FF7F0E")) {

  yrs <- data[[year]]; n <- data[[pop]]; y <- data[[events]]; K <- length(yrs)

  # Fitted curve for any number of joinpoints
  curve <- function(f) {
    b <- unlist(f$Coef); J <- sort(unlist(f$Joinpoints))[1:k]
    eta <- b[1] + yrs * b[2]
    for (j in seq_len(k)) eta <- eta + pmax(yrs - J[j], 0) * b[2 + j]
    list(pred = plogis(eta) * scale, J = J)
  }
  # Segment end indices: first year, last year before each joinpoint, last year
  ends   <- function(J) c(1, sapply(J, function(j) max(which(yrs <= j))), K)
  slopes <- function(pred, J) { e <- ends(J); diff(pred[e]) / diff(yrs[e]) }

  # Original fit
  fit <- ljrk(k = k, y = y, n = n, tm = yrs)
  est <- curve(fit)
  p_hat <- est$pred / scale

  # Parametric bootstrap (joinpoints re-estimated each time)
  boot <- replicate(B, tryCatch({
    f  <- ljrk(k = k, y = rbinom(K, n, p_hat), n = n, tm = yrs)
    cv <- curve(f)
    c(cv$pred, slopes(cv$pred, cv$J), cv$J)
  }, error = function(e) rep(NA_real_, K + 2 * k + 1)))

  q <- function(rows) t(apply(boot[rows, , drop = FALSE], 1, quantile,
                              c(.025, .975), na.rm = TRUE))
  band <- q(1:K); s_ci <- q(K + 1:(k + 1)); j_ci <- q(K + k + 1 + 1:k)

  # Tables
  e  <- ends(est$J)
  sl <- slopes(est$pred, est$J)
  slope_tab <- data.frame(start = yrs[head(e, -1)], end = yrs[e[-1]],
                          change_per_year = sl, lwr = s_ci[, 1], upr = s_ci[, 2])
  jp_tab <- data.frame(joinpoint = est$J, lwr = j_ci[, 1], upr = j_ci[, 2])

  # Plot
  seg <- data.frame(x = yrs[head(e, -1)], xend = yrs[e[-1]],
                    y = est$pred[head(e, -1)], yend = est$pred[e[-1]])
  seg$lab <- factor(sprintf("%g–%g: %.2f (95%% CI %.2f to %.2f)",
                            seg$x, seg$xend, sl, s_ci[, 1], s_ci[, 2]))
  seg$lab <- factor(seg$lab, levels = seg$lab)

  pd <- data.frame(yr = yrs, obs = data[[obs]], pred = est$pred,
                   lwr = band[, 1], upr = band[, 2])

  p <- ggplot(pd, aes(x = yr)) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), fill = "grey70", alpha = 0.4) +
    geom_point(aes(y = obs)) +
    geom_segment(data = seg, aes(x = x, y = y, xend = xend, yend = yend, color = lab),
                 linewidth = 1.5, inherit.aes = FALSE) +
    scale_color_manual(values = cols[1:(k + 1)], name = "Change per year") +
    scale_x_continuous(breaks = seq(min(yrs), max(yrs), by = 5)) +
    labs(x = "Year", y = "Incidence per 100,000 Swedish inhabitants",
         caption = paste0("Joinpoint(s): ",
                          paste(sprintf("%.1f (95%% CI %.1f–%.1f)",
                                        jp_tab$joinpoint, jp_tab$lwr, jp_tab$upr),
                                collapse = "; "),
                          ". Shaded area: 95% bootstrap CI.")) +
    theme(legend.position = "bottom", legend.direction = "vertical")

  list(plot = p, slopes = slope_tab, joinpoints = jp_tab, data = pd, fit = fit)
}


                                Inc.adj <- read.csv(".../Incidence_ageadg2_.csv") %>% filter(Group == "Total_CM1")

res <- jp_ci_plot(Inc.adj, k = 2, B = 1000)
res$plot         # figure with CI band and slope CIs in the legend
res$slopes       # table: change per year + 95% CI per segment
res$joinpoints   # joinpoint years + 95% CI
