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


         proc_seq <- df_LVAD %>%
  select(LopNr, hosp_id, INDATUM, op1:op30, starts_with("OPD")) %>%
  mutate(across(OPD1:OPD30, as.Date)) %>%          # or ymd() as before
  pivot_longer(
    cols          = -c(LopNr, hosp_id, INDATUM),
    names_to      = c(".value", "pos"),
    names_pattern = "^(op|OPD)(\\d+)$"
  ) %>%
  mutate(
    op   = toupper(trimws(op)),
    pos  = as.integer(pos),
    type = case_when(
      grepl("^FXL(30|60|00)", op) ~ "implant",
      grepl("^FXM", op)           ~ "explant"
    )
  ) %>%
  filter(!is.na(type)) %>%
  arrange(LopNr, OPD, INDATUM, pos) %>%            # date first, then visit, then position
  group_by(LopNr) %>%
  filter(hosp_id == hosp_id[type == "implant"][1]) %>%   # baseline hospitalization only
  mutate(ord = row_number()) %>%
  summarise(
    baseline_hosp  = first(hosp_id),
    last_fxm_ord   = if (any(type == "explant")) max(ord[type == "explant"]) else NA_integer_,
    last_impl_ord  = if (any(type == "implant")) max(ord[type == "implant"]) else NA_integer_,
    last_impl_date = OPD[ord == last_impl_ord],
    .groups = "drop"
  ) %>%
  mutate(
    # FXM not followed by an implant in the same hospitalization -> exclude
    excl_explant = if_else(!is.na(last_fxm_ord) & last_impl_ord < last_fxm_ord, 1, 0),
    # FXM followed by an implant in the same hospitalization -> flag
    flag_baseline_reimplant = if_else(!is.na(last_fxm_ord) & last_impl_ord > last_fxm_ord, 1, 0)
  )

df_LVAD <- df_LVAD %>%
  left_join(proc_seq, by = "LopNr")
# then e.g. filter(excl_explant == 0)

         
         
