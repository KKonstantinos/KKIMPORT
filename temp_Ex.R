# ---- Table: female vs male within each treatment group, and interaction ----
tab <- bind_rows(lapply(offsets, function(o) {
  nd  <- make_grid(t0 + o)
  X   <- model.matrix(tt, nd)
  row <- function(t, s) X[nd$TRT == t & nd$SEX == s, ]

  out    <- tibble(Description = paste("Change in HbA1c at", off_labs[as.character(o)]))
  L_diff <- list()

  for (g in seq_along(tl)) {
    t  <- tl[g]
    m  <- est_se(row(t, "Male"))                   # change from baseline, males
    f  <- est_se(row(t, "Female"))                 # change from baseline, females
    Ld <- row(t, "Female") - row(t, "Male")        # female minus male
    d  <- est_se(Ld)
    L_diff[[g]] <- Ld

    lab <- paste0("Group ", g)
    out[[paste0(lab, ": N (M / F)")]]                  <- paste(getN("Male", t), "/", getN("Female", t))
    out[[paste0(lab, ": male change (95% CI)")]]       <- ci(m["est"], m["se"])
    out[[paste0(lab, ": female change (95% CI)")]]     <- ci(f["est"], f["se"])
    out[[paste0(lab, ": difference, F - M (95% CI)")]] <- ci(d["est"], d["se"])
    out[[paste0(lab, ": P")]]                          <- p_fmt(d["est"], d["se"])
  }

  int <- est_se(L_diff[[2]] - L_diff[[1]])         # (F - M in group 2) - (F - M in group 1)
  out$`Difference in F - M, group 2 - group 1 (95% CI)` <- ci(int["est"], int["se"])
  out$`P for interaction`                               <- p_fmt(int["est"], int["se"])
  out
}))
print(tab)
