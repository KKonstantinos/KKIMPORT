library(data.table)
setDTthreads(0)
set.seed(2026)
setDT(deso); setDT(study_group)

k <- 5

# 0. Harmonise names/types between the two tables
setnames(study_group, "B_YEAR", "b_year")
deso <- unique(deso, by = c("LopNr", "region_ar"))      # one row per person-year

# 1. Strata = region_ar x b_year x sex x region
setkey(deso, region_ar, b_year, sex, region)
strata <- deso[, .(start = .I[1L], n = .N), by = .(region_ar, b_year, sex, region)]

# 2. Cases (one row = one matched set)
cases <- study_group[excl == 0,
                     .(case_id = LopNr, region_ar, b_year, sex, region,
                       index_date = baseline_date, death_date)]
cases <- strata[cases, on = .(region_ar, b_year, sex, region)]
cases[is.na(n), n := 0L]
cases[, set := .I]

# 3. Risk-set sampling: random draws within stratum, keep eligible, repeat if short
sel  <- data.table(set = integer(), row = integer())
todo <- cases[n > 0L]
m    <- 4L * k
for (it in 1:10) {
  if (nrow(todo) == 0L) break
  cand <- todo[rep(seq_len(.N), times = pmin(m, 5L * n)),
               .(set, case_id, index_date, start, n)]
  cand[, row := start + as.integer(runif(.N) * n)]
  cand <- cand[deso$LopNr[row] != case_id &
               deso$excl[row] == 0 &
               (is.na(deso$death_dt[row])  | deso$death_dt[row]  > index_date) &
               (is.na(deso$case_date[row]) | deso$case_date[row] > index_date)]
  sel  <- unique(rbind(sel, cand[, .(set, row)]))
  full <- sel[, .N, by = set][N >= k, set]
  todo <- cases[n > 0L & !set %in% full]
  m    <- m * 2L
}
sel <- sel[sel[, .I[seq_len(min(.N, k))], by = set]$V1]   # keep k per set

# 4. Build the matched dataset
ctrl <- sel[, .(set,
                LopNr           = deso$LopNr[row],
                death_date      = deso$death_dt[row],
                later_case_date = deso$case_date[row])]   # censor date if diseased later
ctrl <- cases[, .(set, region_ar, b_year, sex, region, index_date)][ctrl, on = "set"]
ctrl[, case := 0L]

cs <- cases[, .(set, LopNr = case_id, region_ar, b_year, sex, region, index_date,
                death_date, later_case_date = as.Date(NA), case = 1L)]

ncc <- rbind(cs, ctrl, use.names = TRUE)
setorder(ncc, set, -case)

# 5. Check: number of cases with fewer than k controls
nctrl <- ctrl[, .N, by = set]
cases[!nctrl[N == k], on = "set", .N]


