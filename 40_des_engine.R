# 40_des_engine.R
# Part II, discrete event simulation of the MRI booking system. Functions only: sourcing this
# file runs nothing except loading the Part I input generators.
#
# Clock: working minutes since 8:00 on day 1, 540 per working day (as in Part I, time outside
# 8:00-17:00 does not count). A slot start is stored as minutes after 8:00 on its day.
#
# Rules (as agreed in the team):
#   - a call on day d can be booked on day d + 1 at the earliest;
#   - the patient gets the earliest slot (day first, then start time) on the allowed machine(s):
#       "old": Type k only on machine k;  "new": either machine, a tie goes to machine 1;
#   - a slot is only booked if it ENDS by 17:00 (offset + slot <= 540), so overtime can only come
#     from earlier scans that overran their slot;
#   - slots are filled back to back from 8:00; Type k always has slot length slot[k];
#   - a scan starts at max(planned start, end of the previous scan on that machine that day), so an
#     overrun delays the next patient and a short scan leaves the machine idle until the next slot;
#   - a machine stops when its day's patients are done, the next day starts fresh at 8:00.
# Output of simulate(): one named vector of KPIs (see kpis_of_run()).

DAY <- 540                                     # working minutes per day, 8:00-17:00

# Input generators (minutes) come from Part I: 10_type1.R and 11_type2.R. Under run_all.R they are
# in the workspace already; run on its own, the scripts read them from the .rds files.
if (!exists("type1_inputs")) type1_inputs <- readRDS("output/type1.rds")$inputs
if (!exists("type2_inputs")) type2_inputs <- readRDS("output/type2.rds")$inputs
# One list per quantity, index = patient type. To use another model for Type 2 (or one bootstrap
# draw of the inputs), pass a different `inputs` to simulate(): the engine only needs these four.
default_inputs <- list(dur = list(type1_inputs$dur1, type2_inputs$dur2),
                       gap = list(type1_inputs$gap1, type2_inputs$gap2))

# ---- Calls ------------------------------------------------------------------------------------
# All calls of days 1..n_days, both types, in the order they come in. A call has a type, a time on
# the working clock, its day, and the duration its scan will take (drawn here, so that the same
# calls can be run through every policy and slot length: common random numbers).
generate_calls <- function(n_days, inputs = default_inputs) {
  horizon <- n_days * DAY
  one <- function(k) {
    t <- numeric(0)
    while (length(t) == 0 || t[length(t)] <= horizon)
      t <- c(t, (if (length(t)) t[length(t)] else 0) + cumsum(inputs$gap[[k]](500)))
    t <- t[t <= horizon]
    data.frame(type = k, t = t, dur = inputs$dur[[k]](length(t)))
  }
  calls <- rbind(one(1), one(2))
  calls <- calls[order(calls$t, calls$type), ]
  calls$day <- floor(calls$t / DAY) + 1
  rownames(calls) <- NULL
  calls
}

# ---- Booking ----------------------------------------------------------------------------------
# Books every call, in the order of the calls, and returns the calls with machine, day and planned
# start (minutes after 8:00). D is the last day that can be booked; a call that finds no room
# before D stays unbooked (mach = NA) and counts as backlog.
book_calls <- function(calls, policy = c("old", "new"), slot, D) {
  policy <- match.arg(policy)
  n <- nrow(calls)
  load <- matrix(0, 2, D)                      # booked minutes per machine and day
  ptr <- matrix(1, 2, 2)                       # [machine, type]: days before ptr have no room for that type
  mach <- day <- plan <- rep(NA_real_, n)
  for (i in seq_len(n)) {
    k <- calls$type[i]; s <- slot[k]; d0 <- calls$day[i] + 1
    best_d <- Inf; best_off <- Inf; best_m <- NA
    for (m in if (policy == "old") k else 1:2) {
      while (ptr[m, k] <= D && load[m, ptr[m, k]] + s > DAY) ptr[m, k] <- ptr[m, k] + 1
      d <- max(ptr[m, k], d0)
      while (d <= D && load[m, d] + s > DAY) d <- d + 1
      if (d <= D && (d < best_d || (d == best_d && load[m, d] < best_off))) {
        best_d <- d; best_off <- load[m, d]; best_m <- m
      }
    }
    if (!is.na(best_m)) {
      mach[i] <- best_m; day[i] <- best_d; plan[i] <- best_off
      load[best_m, best_d] <- best_off + s
    }
  }
  calls$mach <- mach; calls$appt_day <- day; calls$plan <- plan
  calls
}

# ---- Running the days -------------------------------------------------------------------------
# Actual start and end of every booked scan that takes place on a day <= n_days.
run_scans <- function(booked, n_days) {
  b <- booked[!is.na(booked$mach) & booked$appt_day <= n_days, ]
  b <- b[order(b$mach, b$appt_day, b$plan), ]
  key <- (b$mach - 1) * 1e6 + b$appt_day
  start <- end <- numeric(nrow(b))
  prev_end <- 0
  for (j in seq_len(nrow(b))) {
    start[j] <- if (j > 1 && key[j] == key[j - 1]) max(b$plan[j], prev_end) else b$plan[j]
    prev_end <- end[j] <- start[j] + b$dur[j]
  }
  b$start <- start; b$end <- end
  b
}

# ---- KPIs -------------------------------------------------------------------------------------
# Measured over the working days warmup + 1, ..., n_days - cooldown: the first days start from an
# empty booking list, and the last days have no calls booked ahead of them. Patient KPIs use the
# scans on those days; machine KPIs use every machine-day in them (a day without scans counts).
# Waiting times: call to planned start in working days (on the working clock), planned to actual
# start in minutes. Utilisation is scan time / reserved slot time; util_team is the team's formula
# 1 - (unused - overtime) / scheduled, only for comparison (see the notes in the answer).
kpis_of_run <- function(done, n_calls, slot, n_days, warmup, cooldown, bench_days, cutoff) {
  W <- (warmup + 1):(n_days - cooldown); nW <- length(W)
  d <- done[done$appt_day %in% W, ]
  d$slot <- slot[d$type]
  idx <- factor((d$mach - 1) * nW + match(d$appt_day, W), levels = seq_len(2 * nW))
  per_md <- function(x, f) { r <- tapply(x, idx, f); r[is.na(r)] <- 0; as.numeric(r) }
  busy <- per_md(d$dur, sum); sched <- per_md(d$slot, sum)
  unused <- per_md(pmax(d$slot - d$dur, 0), sum); overrun <- per_md(pmax(d$dur - d$slot, 0), sum)
  last_end <- per_md(d$end, max)
  overtime <- pmax(last_end - DAY, 0)
  wb <- (d$appt_day - 1) * DAY + d$plan - d$t         # call to planned start, working minutes
  ws <- d$start - d$plan                               # planned to actual start, minutes
  by_type <- function(x, f, k) { v <- x[d$type == k]; if (length(v)) f(v) else NA_real_ }
  out <- c(seen_per_day = nrow(d) / nW,
           seen_per_day_1 = sum(d$type == 1) / nW, seen_per_day_2 = sum(d$type == 2) / nW,
           overtime_min = mean(overtime), overtime_share = mean(overtime > 0),
           past_cutoff_share = mean(last_end > cutoff - 480),   # cutoff = 20:00 -> 720 min after 8:00
           wait_book_days_mean_1 = by_type(wb / DAY, mean, 1), wait_book_days_mean_2 = by_type(wb / DAY, mean, 2),
           wait_book_days_max_1 = by_type(wb / DAY, max, 1), wait_book_days_max_2 = by_type(wb / DAY, max, 2),
           wait_start_min_mean_1 = by_type(ws, mean, 1), wait_start_min_mean_2 = by_type(ws, mean, 2),
           wait_start_min_max_1 = by_type(ws, max, 1), wait_start_min_max_2 = by_type(ws, max, 2),
           unused_slot_min = mean(unused), overrun_min = mean(overrun),
           utilisation = sum(busy) / sum(sched),
           util_team = 1 - (sum(unused) - sum(overtime)) / sum(sched),
           idle_min = mean(pmax(DAY, last_end) - busy),
           backlog = n_calls - nrow(done))                       # called, not yet scanned at the end
  c(out, setNames(sapply(bench_days, function(x) mean(wb / DAY > x)), paste0("share_wait_over_", bench_days, "d")))
}

# One simulation. `calls` can be passed in to run the same calls through several policies.
# slot = c(Type 1, Type 2) in minutes. Defaults are choices of ours, not of the case: 520 days is
# two years, warm-up and cool-down 60 and 20 days, bench_days the thresholds for the share of
# patients who wait longer than x working days (still to be decided by the team).
simulate <- function(policy, slot, calls = NULL, n_days = 520, warmup = 60, cooldown = 20,
                     inputs = default_inputs, bench_days = c(1, 2, 5), cutoff = 20 * 60) {
  if (is.null(calls)) calls <- generate_calls(n_days, inputs)
  done <- run_scans(book_calls(calls, policy, slot, D = n_days + 300), n_days)
  kpis_of_run(done, nrow(calls), slot, n_days, warmup, cooldown, bench_days, cutoff)
}

# Performance index: linear combination of KPIs. The weights are still to be decided, so there is
# no default; pass a named vector, e.g. perf_index(k, c(seen_per_day = 1, overtime_min = -0.1)).
perf_index <- function(kpis, weights) sum(weights * kpis[names(weights)])
