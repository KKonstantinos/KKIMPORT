p_fmt <- function(e, s) format.pval(unname(2 * pnorm(-abs(e / s))), digits = 2, eps = 0.001)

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
    g1 <- est_se(row(tl[1], s))                 # change from baseline, group 1
    g2 <- est_se(row(tl[2], s))                 # change from baseline, group 2
    Ld <- row(tl[2], s) - row(tl[1], s)         # group 2 minus group 1
    d  <- est_se(Ld)
    L_diff[[s]] <- Ld

    out[[paste0(s, ": N")]]                              <- paste(getN(s, tl[1], o), "/", getN(s, tl[2], o))
    out[[paste0(s, ": group 1 change (95% CI)")]]        <- ci(g1["est"], g1["se"])
    out[[paste0(s, ": group 2 change (95% CI)")]]        <- ci(g2["est"], g2["se"])
    out[[paste0(s, ": difference, g2 - g1 (95% CI)")]]   <- ci(d["est"], d["se"])
    out[[paste0(s, ": P")]]                              <- p_fmt(d["est"], d["se"])
  }

  int <- est_se(L_diff$Female - L_diff$Male)    # interaction
  out$`Difference, female - male (95% CI)` <- ci(int["est"], int["se"])
  out$`P for interaction`                  <- p_fmt(int["est"], int["se"])
  out
}))

print(tab)
