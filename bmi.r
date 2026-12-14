

library(ggplot2)

months <- 0:24

plot_df <- bind_rows(
  lapply(months, \(t) est(c(1, t, 0, 0), "Group 1") %>% mutate(month = t)),
  lapply(months, \(t) est(c(1, t, 1, t), "Group 2") %>% mutate(month = t))
)

p1 <- ggplot(filter(plot_df, term == "Group 1"), aes(month, estimate)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#D55E00", alpha = 0.2) +
  geom_line(colour = "#D55E00", linewidth = 1) +
  scale_x_continuous(limits = c(0, 24), breaks = seq(0, 24, 6), expand = c(0, 0)) +
  labs(x = NULL, y = expression("BMI (kg/m"^2*")"), title = "SGLT2i") +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(),
        axis.line = element_line(colour = "black", linewidth = 0.5))

p2 <- p1 %+% filter(plot_df, term == "Group 2") + labs(title = "GLP-1")
p2$layers[[1]]$aes_params$fill   <- "#0071B2"
p2$layers[[2]]$aes_params$colour <- "#0071B2"

p1 + p2 + plot_annotation(caption = "Months from baseline",
  theme = theme(plot.caption = element_text(hjust = 0.5, size = 12)))
