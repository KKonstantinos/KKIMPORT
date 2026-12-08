## =============================================================================
## Life-years lost vs controls by age at initial diagnosis (<=55, <=65, <=75, all)
## Overall CM, DCM, HCM, RCM - overall and by sex
## =============================================================================

library(arrow)
library(duckdb)
library(tidyverse)
library(haven)
library(tictoc)
library(readxl)
library(stringr)
library(survival)
library(zoo)
library(lillies)
library(pracma)
set.seed(123)

## ---- Settings ---------------------------------------------------------------
index_age   <- 0
cutoffs     <- c(55, 65, 75, 94)   # 94 = all ages (reproduces original Table 3.2)
niter       <- 100
Disease_set <- c("Total_CM1", "DCM1", "HCM1", "RCM1")
out_dir     <- "/safe/data/APNC/SCARP-Lifecourse CM/Data/Derived/ltr/plot_data/"

## =============================================================================
## 1. Load shared data ONCE
## =============================================================================

message("Loading TPR")
TPR <- open_dataset("/safe/data/SCARP/DATA_2024/PARQUET/ar_lev_grunduppgifter.parquet") %>%
  collect()

message("Loading CDR")
CDR <- open_dataset("/safe/data/SCARP/DATA_2024/PARQUET/ut_r_dors_19328_2023.parquet") %>%
  collect() %>%
  mutate(Death_Year = as.numeric(substr(DODSDAT, 1, 4)),
         Death_dt   = as.yearmon(DODSDAT, "%Y%m")) %>%
  select(LopNr, Death_Year, Death_dt) %>%
  rename(lopnr = LopNr)

message("Loading CDR_avi")
CDR_avi <- open_dataset("/safe/data/SCARP/DATA_2024/PARQUET/ut_r_dors_avi_19328_2023.parquet") %>%
  collect() %>%
  mutate(Death_Year = as.numeric(substr(DODSDAT, 1, 4)),
         Death_dt   = as.yearmon(DODSDAT, "%Y%m")) %>%
  select(LopNr, Death_Year, Death_dt) %>%
  rename(lopnr = LopNr) %>%
  anti_join(CDR, by = "lopnr")

CDR <- rbind(CDR, CDR_avi)
rm(CDR_avi); gc()

message("Loading immigration data")
imig <- open_dataset("/safe/data/SCARP/DATA_2024/PARQUET/ar_lev_migrationer.parquet") %>%
  collect() %>%
  filter(posttyp == "Utv") %>%
  mutate(imig_Dates = as.Date(datum, "%Y%m%d"),
         imig_Yr    = year(imig_Dates)) %>%
  select(lopnr, imig_Dates, imig_Yr) %>%
  group_by(lopnr) %>%
  left_join(TPR, by = "lopnr") %>%
  mutate(Age_2000 = 2000 - as.numeric(Fodelsear),
         imig_age = imig_Yr - as.numeric(Fodelsear),
         imigrated = TRUE,
         older_than_index_age = Age_2000 > index_age)
imig$entry_age <- imig$Age_2000
imig$entry_age[!imig$older_than_index_age] <- index_age
imig <- imig %>% group_by(lopnr)

## =============================================================================
## 2. LYL for one cutoff (female / male / overall)
## =============================================================================

lyl_by_cutoff <- function(analysis_set, ctrl, cutoff, niter = 100) {
  age_end <- min(cutoff, 94)
  cs <- analysis_set %>% filter(FIRST_alder <= cutoff)
  ct <- ctrl         %>% filter(alder <= cutoff)

  run <- function(sex, label) {
    c1 <- if (is.null(sex)) cs else filter(cs, Kon == sex)
    k1 <- if (is.null(sex)) ct else filter(ct, Kon == sex)
    if (nrow(c1) < 10 || nrow(k1) < 10) {
      message("  skipped ", label, " (too few individuals)")
      return(NULL)
    }

    lyl_p <- lyl_ci(lyl_range(data = c1, t0 = FIRST_alder, t = Death_age, status = Died,
                              age_begin = 0, age_end = age_end, tau = 95),
                    niter = niter)
    lyl_c <- lyl_range(data = k1, t0 = alder, t = Death_age, status = Died,
                       age_begin = 0, age_end = age_end, tau = 95)
    lyl_p$LYL_ci[is.na(lyl_p$LYL_ci)] <- 0
    lyl_c$LYL_ci[is.na(lyl_c$LYL_ci)] <- 0

    res <- as.data.frame(lyl_diff(lyl_p, lyl_c, weights = c1$FIRST_alder))
    res$Group   <- label
    res$N_cases <- nrow(c1)
    res
  }

  out <- bind_rows(run(2, "Female"), run(1, "Male"), run(NULL, "Overall"))
  out$Cutoff <- if (cutoff >= 94) "All ages" else paste0("<=", cutoff)
  out
}

## =============================================================================
## 3. Prepare cases + controls for one disease, then loop over cutoffs
## =============================================================================

calculate_LYL <- function(Disease, index_age = 0, cutoffs = c(55, 65, 75, 94), niter = 100) {
  message("==== ", Disease, " ====")

  ## ---- Load disease data
  file_path      <- paste0("/safe/data/APNC/DATA/ANALYSIS DATA/ICD_",
                           paste(Disease, "all_unique", "2", "1987", "2024", sep = "_"), ".parquet")
  file_path_ctrl <- paste0("/safe/data/APNC/DATA/Controls/Controls_", Disease, ".parquet")
  if (!file.exists(file_path) || !file.exists(file_path_ctrl)) {
    warning("Missing data for ", Disease); return(NULL)
  }
  dat  <- read_parquet(file_path) %>% group_by(AR) %>% unique() %>% filter(aterpnr == 0)
  ctrl <- read_parquet(file_path_ctrl)

  ## ---- CASES
  dat <- dat %>% left_join(CDR, by = "lopnr")

  cases <- dat %>%
    left_join(TPR %>% select(lopnr, Doddatum), by = "lopnr") %>%
    filter(FIRST_alder >= index_age) %>%
    mutate(ev_Death = if_else(Doddatum == "" | alder >= 95, 0, 1),
           group    = Disease) %>%
    mutate(Death_Age = if_else(Doddatum == "",
                               pmin(2024 - B_Year, 95),
                               pmin(Death_Year - B_Year, 95))) %>%
    mutate(Death_dt = as.Date(Death_dt),
           EOS_date = as.Date("2024-01-01")) %>%
    ungroup() %>%
    select(lopnr, FIRST_alder, group, FIRST_DATE, UTDATUM, EOS_date,
           Death_dt, B_Year, Kon, FIRST_AR) %>%
    unique()
  dup <- cases$lopnr[duplicated(cases$lopnr)]
  cases <- cases %>% filter(!lopnr %in% dup)

  temp <- cases %>%
    filter(FIRST_AR >= 1990) %>%
    select(lopnr, FIRST_alder, B_Year, FIRST_DATE, UTDATUM, EOS_date, Death_dt, Kon) %>%
    left_join(imig %>% ungroup() %>% select(lopnr, imig_Dates, imig_Yr), by = "lopnr") %>%
    mutate(imig_Dates = if_else(is.na(imig_Dates), EOS_date, imig_Dates)) %>%
    mutate(imig_Dates = if_else(imig_Dates >= FIRST_DATE, imig_Dates, EOS_date)) %>%
    mutate(Time_Death = as.numeric(pmin(Death_dt, imig_Dates, na.rm = TRUE) - FIRST_DATE + 1),
           ev_Death   = if_else(is.na(Death_dt), "NO", "YES")) %>%
    rename(Diag_Date = FIRST_DATE) %>%
    filter(Time_Death > 0)

  analysis_set <- temp %>%
    mutate(Died      = if_else(ev_Death == "YES", 1, 0),
           Death_age = if_else(ev_Death == "YES",
                               year(Death_dt) - B_Year,
                               year(imig_Dates) - B_Year),
           Death_age = if_else(Death_age == FIRST_alder, Death_age + 1, Death_age)) %>%
    as.data.frame()

  ## ---- CONTROLS
  ctrl <- ctrl %>%
    left_join(imig %>% ungroup() %>% select(lopnr, imig_Dates, imig_Yr), by = "lopnr") %>%
    mutate(imig_Dates = if_else(is.na(imig_Dates), EOS_date, imig_Dates)) %>%
    mutate(Died      = if_else(ev_Death == "YES", 1, 0),
           Death_age = if_else(ev_Death == "YES",
                               year(Death_dt) - B_Year,
                               year(imig_Dates) - B_Year),
           alder     = year(FIRST_DATE) - B_Year,
           Death_age = if_else(Death_age == alder, Death_age + 1, Death_age)) %>%
    as.data.frame()

  ## ---- LYL for each cutoff
  result <- bind_rows(lapply(cutoffs, function(cu) {
    message(Disease, ": diagnosed at/before ", cu)
    lyl_by_cutoff(analysis_set, ctrl, cu, niter = niter)
  }))
  result$Comparison <- Disease

  write.csv(result, paste0(out_dir, Disease, "_LYL_by_age_cutoff.csv"), row.names = FALSE)
  result
}

## =============================================================================
## 4. Run for all diseases and save combined table
## =============================================================================

tic()
all_res <- bind_rows(lapply(Disease_set, calculate_LYL,
                            index_age = index_age, cutoffs = cutoffs, niter = niter))
toc()

write.csv(all_res, paste0(out_dir, "Table3_2_LYL_by_age_cutoff.csv"), row.names = FALSE)
print(all_res)



# Excess lifetime years lost: figure per cutoff + CI table
# Expects columns: group (female/male/overall), comparison, cutoff,
#                  total_lyl, total_lyl_left, total_lyl_right

library(ggplot2)
library(dplyr)
library(tidyr)

# ---- Load data (edit) -------------------------------------------------------
# df <- readr::read_csv("lyl_results.csv")
# df <- readRDS("lyl_results.rds")

# ---- Settings ---------------------------------------------------------------
show_ci  <- FALSE   # TRUE = add CI error bars to the figure
n_digits <- 1       # decimals in the table

# ---- Prepare ----------------------------------------------------------------
df <- df %>%
  mutate(
    group = tolower(trimws(group)),
    group = factor(group, levels = c("female", "male", "overall"),
                   labels = c("Female", "Male", "Overall")),
    # keep comparisons in data order, first one at the top of the plot
    comparison = factor(comparison, levels = rev(unique(comparison))),
    cutoff = factor(cutoff, levels = unique(cutoff))
  )

# ---- Figure -----------------------------------------------------------------
p <- ggplot(df, aes(x = total_lyl, y = comparison, fill = group)) +
  geom_col(position = position_dodge(width = 0.9), width = 0.9,
           colour = "black", linewidth = 0.3) +
  facet_wrap(~ cutoff, labeller = label_both) +
  scale_fill_manual(values = c(Female = "#386641", Male = "#641220",
                               Overall = "#9FB8B8"),
                    breaks = c("Female", "Male", "Overall"),
                    name = "Group") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Excess lifetime years lost (years)", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        panel.grid.major.y = element_blank(),
        strip.text = element_text(face = "bold"),
        panel.spacing = unit(1.5, "lines"))

if (show_ci) {
  p <- p + geom_errorbar(aes(xmin = total_lyl_left, xmax = total_lyl_right),
                         position = position_dodge(width = 0.9),
                         width = 0.3, linewidth = 0.4)
}

print(p)
ggsave("lyl_by_cutoff.png", p, width = 10, height = 7, dpi = 300)
ggsave("lyl_by_cutoff.pdf", p, width = 10, height = 7)

# ---- Table: estimate (95% CI) -----------------------------------------------
fmt <- function(x) formatC(x, format = "f", digits = n_digits)

tab <- df %>%
  mutate(value = paste0(fmt(total_lyl), " (", fmt(total_lyl_left),
                        ", ", fmt(total_lyl_right), ")")) %>%
  select(cutoff, comparison, group, value) %>%
  mutate(comparison = factor(comparison, levels = rev(levels(comparison)))) %>%
  arrange(cutoff, comparison, group) %>%
  pivot_wider(names_from = group, values_from = value) %>%
  rename(Cutoff = cutoff, Comparison = comparison)

print(tab, n = Inf)
write.csv(tab, "lyl_table_ci.csv", row.names = FALSE, fileEncoding = "UTF-8")

# Optional Word table (needs flextable + officer):
# library(flextable)
# ft <- flextable(tab) |> merge_v(j = "Cutoff") |> autofit()
# save_as_docx(ft, path = "lyl_table_ci.docx")
