miss <- adsl %>%
  filter(N_disp > 1, is.na(bl_bmi)) %>%
  transmute(LopNr, randgrp = factor(randgrp),
            Months_from_baseline = 0, bmi = NA_real_)

newd <- bind_rows(d, miss) %>%
  mutate(id_f = factor(LopNr, levels = levels(d$id_f))) %>%
  filter(!is.na(id_f))            # patients must have at least one follow-up value

pr <- predict(fit2, newdata = newd, conditional = TRUE,
              interval = "prediction", level = 0.95)

base_pred <- bind_cols(newd, as.data.frame(pr)) %>%
  filter(Months_from_baseline == 0, is.na(bmi)) %>%
  select(LopNr, randgrp, fit, lwr, upr)

confint(emmeans(fit2, ~ randgrp, at = list(Months_from_baseline = 0)))

