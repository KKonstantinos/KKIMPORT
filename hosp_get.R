library(dplyr)

df <- df %>%
  mutate(across(c(INDATUM, UTDATUM), as.Date)) %>%   # use format = "%Y%m%d" if stored as 20201231
  arrange(LopNr, INDATUM, UTDATUM) %>%
  group_by(LopNr) %>%
  mutate(prev_max_ut = lag(cummax(as.numeric(UTDATUM))),
         new_hosp    = is.na(prev_max_ut) | as.numeric(INDATUM) - prev_max_ut > 1) %>%
  ungroup() %>%
  mutate(hosp_id = cumsum(new_hosp))                  # unique across the whole dataset


BASELINE_DATES <- df_LVAD %>%
  select(LopNr, hosp_id, OPD1:OPD30, op1:op30) %>%          # keep hosp_id
  rename_with(toupper, matches("^OPd?\\d+$")) %>%
  pivot_longer(
    cols = matches("^OPD?\\d+$"),
    names_to = c(".value", "n"),
    names_pattern = "^(OPD?)(\\d+)$"
  ) %>%
  filter(str_detect(OP, "^FXL30|^FXL60|^FXL00")) %>%
  mutate(OPD = ymd(OPD)) %>%
  group_by(LopNr) %>%
  # keep only the hospitalization with the first implantation ever
  filter(if (all(is.na(OPD))) TRUE else hosp_id == hosp_id[which.min(OPD)]) %>%
  # take the last implantation date within that hospitalization
  summarise(BASELINE_DATE = suppressWarnings(max(OPD, na.rm = TRUE)), .groups = "drop") %>%
  mutate(IMPUTED_BASELINE = if_else(is.infinite(BASELINE_DATE), 1, 0))
         
