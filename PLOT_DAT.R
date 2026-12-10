ev <- which(Surv_curv2$states == "Event")   # safer than hard-coding column 2

plot_data <- rbind(
  data.frame(time  = Surv_curv2$time,
             cif   = Surv_curv2$pstate[, ev],
             lower = Surv_curv2$lower[, ev],
             upper = Surv_curv2$upper[, ev],
             group = "Overall"),
  data.frame(time  = Surv_curv_Kon$time,
             cif   = Surv_curv_Kon$pstate[, ev],
             lower = Surv_curv_Kon$lower[, ev],
             upper = Surv_curv_Kon$upper[, ev],
             group = rep(sub("Kon=", "", names(Surv_curv_Kon$strata)),
                         Surv_curv_Kon$strata))
)
plot_data$lower[is.na(plot_data$lower)] <- 0   # first time point has no CI
plot_data$upper[is.na(plot_data$upper)] <- 0
