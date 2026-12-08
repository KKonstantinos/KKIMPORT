jp_ci_plot <- function(data, k = 1, B = 1000,
                       year = "AR", events = "Events", pop = "Population_size",
                       obs = "UNadjrate_model", scale = 1e5,
                       cols = c("#396742", "#D62728", "#1F77B4", "#FF7F0E")) {

  yrs <- data[[year]]; n <- data[[pop]]; y <- data[[events]]; K <- length(yrs)
  ends <- function(J) c(1, sapply(J, function(j) max(which(yrs <= j))), K)

  ## 1. Joinpoints from ljr
  fit <- ljrk(k = k, y = y, n = n, tm = yrs)
  J   <- sort(unlist(fit$Joinpoints))[1:k]

  ## 2. Logistic model with joinpoints fixed (quasibinomial handles overdispersion)
  H <- matrix(sapply(J, function(j) pmax(yrs - j, 0)), ncol = k,
              dimnames = list(NULL, paste0("h", 1:k)))
  d <- data.frame(y = y, n = n, yrs = yrs, H)
  g <- glm(reformulate(c("yrs", colnames(H)), "cbind(y, n - y)"),
           family = quasibinomial, data = d)

  pr   <- predict(g, se.fit = TRUE)                       # logit scale
  pred <- plogis(pr$fit) * scale
  lwr  <- plogis(pr$fit - 1.96 * pr$se.fit) * scale
  upr  <- plogis(pr$fit + 1.96 * pr$se.fit) * scale

  ## 3. Slope CIs: simulate coefficients from the fitted model
  e      <- ends(J)
  sl_fun <- function(p) diff(p[e]) / diff(yrs[e])
  sl     <- sl_fun(pred)
  Xm     <- model.matrix(g)
  sims   <- MASS::mvrnorm(B, coef(g), vcov(g))
  sl_sim <- apply(sims, 1, function(b) sl_fun(plogis(drop(Xm %*% b)) * scale))
  s_ci   <- t(apply(matrix(sl_sim, nrow = k + 1), 1, quantile, c(.025, .975)))

  ## 4. Joinpoint CIs: parametric bootstrap of ljrk
  jb <- replicate(B, tryCatch(
    sort(unlist(ljrk(k = k, y = rbinom(K, n, pred / scale), n = n, tm = yrs)$Joinpoints))[1:k],
    error = function(e) rep(NA_real_, k)))
  j_ci <- t(apply(matrix(jb, nrow = k), 1, quantile, c(.025, .975), na.rm = TRUE))

  ## Tables
  slope_tab <- data.frame(start = yrs[head(e, -1)], end = yrs[e[-1]],
                          change_per_year = sl, lwr = s_ci[, 1], upr = s_ci[, 2])
  jp_tab <- data.frame(joinpoint = J, lwr = j_ci[, 1], upr = j_ci[, 2])

  ## Plot
  seg <- data.frame(x = yrs[head(e, -1)], xend = yrs[e[-1]],
                    y = pred[head(e, -1)], yend = pred[e[-1]])
  labs_txt <- sprintf("%g–%g: %.2f (95%% CI %.2f to %.2f)",
                      seg$x, seg$xend, sl, s_ci[, 1], s_ci[, 2])
  seg$lab <- factor(labs_txt, levels = labs_txt)

  pd <- data.frame(yr = yrs, obs = data[[obs]], pred = pred, lwr = lwr, upr = upr)

  p <- ggplot(pd, aes(x = yr)) +
    geom_ribbon(aes(ymin = lwr, ymax = upr), fill = "grey70", alpha = 0.4) +
    geom_point(aes(y = obs)) +
    geom_segment(data = seg, aes(x = x, y = y, xend = xend, yend = yend, color = lab),
                 linewidth = 1.5, inherit.aes = FALSE) +
    scale_color_manual(values = cols[1:(k + 1)], name = "Change per year") +
    scale_x_continuous(breaks = seq(min(yrs), max(yrs), by = 5)) +
    labs(x = "Year", y = "Incidence per 100,000 Swedish inhabitants",
         caption = paste0("Joinpoint(s): ",
                          paste(sprintf("%.1f (95%% CI %.1f–%.1f)", J, j_ci[, 1], j_ci[, 2]),
                                collapse = "; "),
                          ". Shaded area: 95% CI for the fitted trend.")) +
    theme(legend.position = "bottom", legend.direction = "vertical")

  list(plot = p, slopes = slope_tab, joinpoints = jp_tab, data = pd, fit = fit, glm = g)
}

    
