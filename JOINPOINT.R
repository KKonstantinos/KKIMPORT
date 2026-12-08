jp_ci_plot <- function(data, k = 1, J = NULL, B = 1000,
                       year = "AR", events = "Events", pop = "Population_size",
                       obs = "UNadjrate_model", scale = 1e5,
                       cols = c("#396742", "#D62728", "#1F77B4", "#FF7F0E")) {

  yrs <- data[[year]]; n <- data[[pop]]; y <- data[[events]]; K <- length(yrs)

  ## 1. Joinpoints: supplied, or estimated with ljr
  if (is.null(J)) {
    fit <- ljrk(k = k, y = y, n = n, tm = yrs)
    J   <- sort(unlist(fit$Joinpoints))[1:k]
  } else { fit <- NULL; J <- sort(J); k <- length(J) }

  ## 2. Logistic model with joinpoints fixed
  mk <- function(t) {
    d <- data.frame(yrs = t)
    for (j in 1:k) d[[paste0("h", j)]] <- pmax(t - J[j], 0)
    d
  }
  d <- cbind(mk(yrs), y = y, n = n)
  g <- glm(reformulate(c("yrs", paste0("h", 1:k)), "cbind(y, n - y)"),
           family = binomial, data = d)

  ## 3. Fitted curve + 95% CI on a fine grid that includes the joinpoints
  tt <- sort(unique(c(seq(min(yrs), max(yrs), by = 0.05), J)))
  pr <- predict(g, newdata = mk(tt), se.fit = TRUE)
  curve_df <- data.frame(yr = tt,
                         pred = plogis(pr$fit) * scale,
                         lwr  = plogis(pr$fit - 1.96 * pr$se.fit) * scale,
                         upr  = plogis(pr$fit + 1.96 * pr$se.fit) * scale)

  ## 4. Slopes between exact breakpoints (start, joinpoints, end) + CIs
  bps <- c(min(yrs), J, max(yrs))
  Xb  <- model.matrix(delete.response(terms(g)), mk(bps))
  sl_fun <- function(b) { p <- plogis(drop(Xb %*% b)) * scale; diff(p) / diff(bps) }
  sl   <- sl_fun(coef(g))
  sims <- MASS::mvrnorm(B, coef(g), vcov(g))
  s_ci <- t(apply(matrix(apply(sims, 1, sl_fun), nrow = k + 1), 1,
                  quantile, c(.025, .975)))

  ## 5. Joinpoint CI: parametric bootstrap of ljrk
  p_obs <- plogis(predict(g))
  jb <- replicate(B, tryCatch(
    sort(unlist(ljrk(k = k, y = rbinom(K, n, p_obs), n = n, tm = yrs)$Joinpoints))[1:k],
    error = function(e) rep(NA_real_, k)))
  j_ci <- t(apply(matrix(jb, nrow = k), 1, quantile, c(.025, .975), na.rm = TRUE))

  ## Tables
  slope_tab <- data.frame(start = head(bps, -1), end = bps[-1],
                          change_per_year = sl, lwr = s_ci[, 1], upr = s_ci[, 2])
  jp_tab <- data.frame(joinpoint = J, lwr = j_ci[, 1], upr = j_ci[, 2])

  ## Coloured line pieces (each segment includes its joinpoint so they connect)
  labs_txt <- sprintf("%.1f–%.1f: %.2f (95%% CI %.2f to %.2f)",
                      head(bps, -1), bps[-1], sl, s_ci[, 1], s_ci[, 2])
  line_df <- do.call(rbind, lapply(1:(k + 1), function(s) {
    x <- curve_df[curve_df$yr >= bps[s] & curve_df$yr <= bps[s + 1], ]
    x$lab <- labs_txt[s]; x
  }))
  line_df$lab <- factor(line_df$lab, levels = labs_txt)

  pts <- data.frame(yr = yrs, obs = data[[obs]])

  p <- ggplot() +
    geom_ribbon(data = curve_df, aes(x = yr, ymin = lwr, ymax = upr),
                fill = "grey70", alpha = 0.4) +
    geom_line(data = line_df, aes(x = yr, y = pred, color = lab), linewidth = 1.5) +
    geom_point(data = pts, aes(x = yr, y = obs)) +
    scale_color_manual(values = cols[1:(k + 1)], name = "Change per year") +
    scale_x_continuous(breaks = seq(min(yrs), max(yrs), by = 5)) +
    labs(x = "Year", y = "Incidence per 100,000 Swedish inhabitants",
         caption = paste0("Joinpoint(s): ",
                          paste(sprintf("%.1f (95%% CI %.1f–%.1f)", J, j_ci[, 1], j_ci[, 2]),
                                collapse = "; "),
                          ". Shaded area: 95% CI for the fitted trend.")) +
    theme(legend.position = "bottom", legend.direction = "vertical")

  list(plot = p, slopes = slope_tab, joinpoints = jp_tab,
       curve = curve_df, fit = fit, glm = g)
}
