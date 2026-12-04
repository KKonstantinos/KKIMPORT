library(data.table)
setDTthreads(0)
set.seed(2026)
setDT(dat)                          # id, var1, var2, death_date, case_date, excl

k <- 5                              # controls per case

# 1. Sort by matching vars and record each stratum's row range (no copy)
setkey(dat, var1, var2)
strata <- dat[, .(start = .I[1L], n = .N), by = .(var1, var2)]

# 2. Cases: one row = one matched set
cases <- dat[!is.na(case_date) & excl == 0,
             .(case_id = id, var1, var2, index_date = case_date, death_date)]
cases <- strata[cases, on = .(var1, var2)]
cases[, set := .I]

# 3. Draw random rows within the stratum, keep eligible ones,
#    and repeat for sets that still have fewer than k
sel  <- data.table(set = integer(), row = integer())
todo <- cases
m    <- 4L * k
for (it in 1:10) {
  if (nrow(todo) == 0L) break
  cand <- todo[rep(seq_len(.N), times = pmin(m, 5L * n)),
               .(set, case_id, index_date, start, n)]
  cand[, row := start + as.integer(runif(.N) * n)]
  ok <- with(cand,
    dat$id[row] != case_id &
    dat$excl[row] == 0 &
    (is.na(dat$death_date[row]) | dat$death_date[row] > index_date) &
    (is.na(dat$case_date[row])  | dat$case_date[row]  > index_date))
  sel  <- unique(rbind(sel, cand[ok, .(set, row)]))
  full <- sel[, .N, by = set][N >= k, set]
  todo <- cases[!set %in% full]
  m    <- m * 2L
}
sel <- sel[sel[, .I[seq_len(min(.N, k))], by = set]$V1]   # keep k per set

# 4. Build the matched dataset
ctrl <- sel[, .(set,
                id              = dat$id[row],
                death_date      = dat$death_date[row],
                later_case_date = dat$case_date[row])]   # censor date if it becomes a case later
ctrl <- cases[, .(set, var1, var2, index_date)][ctrl, on = "set"]
ctrl[, case := 0L]

cs <- cases[, .(set, id = case_id, var1, var2, index_date, death_date,
                later_case_date = as.Date(NA), case = 1L)]

ncc <- rbind(cs, ctrl, use.names = TRUE)
setorder(ncc, set, -case)

# 5. Sets that got fewer than k controls
nctrl <- ctrl[, .N, by = set]
cases[!nctrl[N == k], on = "set", .N]
