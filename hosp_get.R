library(dplyr)

df <- df %>%
  mutate(across(c(INDATUM, UTDATUM), as.Date)) %>%   # use format = "%Y%m%d" if stored as 20201231
  arrange(LopNr, INDATUM, UTDATUM) %>%
  group_by(LopNr) %>%
  mutate(prev_max_ut = lag(cummax(as.numeric(UTDATUM))),
         new_hosp    = is.na(prev_max_ut) | as.numeric(INDATUM) - prev_max_ut > 1) %>%
  ungroup() %>%
  mutate(hosp_id = cumsum(new_hosp))                  # unique across the whole dataset
