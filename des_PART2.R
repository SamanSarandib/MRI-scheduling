# des_part2.R
# Part II, discrete event simulation of the MRI booking system. One file with everything so far:
#   A. engine (calls, booking, running the days, KPIs)
#   B. validation checks of the engine
#   C. experiments: capacity check, slot lengths, old against new, warm-up figure,
#      optional runs for input uncertainty (bootstrap), Type 2 model and the 17:00 rule
# All figures are saved to output/ as PDF; nothing opens a window.
#
# Needs from Part I (as before):
#   type1_inputs, type2_inputs : lists with generator functions dur1/gap1 and dur2/gap2 (minutes).
#                                If they are not in the workspace they are read from output/type1.rds
#                                and output/type2.rds.
#   daily                      : data frame with calls1, calls2 per day (output/clean.rds, $daily).
# Optional:
#   boot_inputs                : list of bootstrap input sets, each with $dur and $gap (two generator
#                                functions each, as default_inputs below). Also read from
#                                output/boot_inputs.rds if that file exists.
#   type2_inputs_alt           : another model for Type 2 (same shape as type2_inputs).
#
# Clock: working minutes since 8:00 on day 1, 540 per working day. A slot start is stored as
# minutes after 8:00 on its day.
#
# Rules:
#   - a call on day d can be booked on day d + 1 at the earliest;
#   - the patient gets the earliest slot (day first, then start time, then machine 1) on the allowed
#     machine(s): "old" = Type k only on machine k, "new" = either machine;
#   - a slot is booked only if it ends by 17:00 (strict_end = TRUE). With strict_end = FALSE a slot
#     may start before 17:00 and end after it (sensitivity run);
#   - slots are filled back to back from 8:00, Type k has slot length slot[k];
#   - a scan starts at max(planned start, end of the previous scan on that machine that day);
#   - the next day starts fresh at 8:00.

DAY <- 540                                     # working minutes per day, 8:00-17:00

# ============================================================================================
# A. ENGINE
# ============================================================================================

make_inputs <- function(t1, t2)
  list(dur = list(t1$dur1, t2$dur2), gap = list(t1$gap1, t2$gap2))

if (!exists("type1_inputs")) type1_inputs <- readRDS("output/type1.rds")$inputs
if (!exists("type2_inputs")) type2_inputs <- readRDS("output/type2.rds")$inputs
default_inputs <- make_inputs(type1_inputs, type2_inputs)

# ---- Calls ----------------------------------------------------------------------------------
# All calls of days 1..n_days, both types, in the order they come in, each with the duration its
# scan will take. The same calls can be run through every policy and slot length (common random
# numbers). Durations of zero or below are set to zero; their number is stored in attr "n_nonpos".
generate_calls <- function(n_days, inputs = default_inputs) {
  horizon <- n_days * DAY
  one <- function(k) {
    tt <- numeric(0)
    while (length(tt) == 0 || tt[length(tt)] <= horizon) {
      last <- if (length(tt)) tt[length(tt)] else 0
      tt <- c(tt, last + cumsum(inputs$gap[[k]](500)))
    }
    tt <- tt[tt <= horizon]
    data.frame(type = rep(k, length(tt)), t = tt, dur = inputs$dur[[k]](length(tt)))
  }
  calls <- rbind(one(1), one(2))
  calls <- calls[order(calls$t, calls$type), ]
  calls$day <- floor(calls$t / DAY) + 1
  n_nonpos <- sum(calls$dur <= 0)
  calls$dur <- pmax(calls$dur, 0)
  rownames(calls) <- NULL
  attr(calls, "n_nonpos") <- n_nonpos
  calls
}

# ---- Booking --------------------------------------------------------------------------------
# Books every call in the order of the calls. Returns the calls with machine, appointment day and
# planned start. D is the last day that can be booked; a call with no room before D stays
# unbooked (mach = NA).
book_calls <- function(calls, policy = c("old", "new"), slot, D, strict_end = TRUE) {
  policy <- match.arg(policy)
  n <- nrow(calls)
  load <- matrix(0, 2, D)                      # booked minutes per machine and day
  ptr <- matrix(1, 2, 2)                       # [machine, type]: days before ptr have no room for that type
  mach <- day <- plan <- rep(NA_real_, n)
  full <- function(m, d, s) if (strict_end) load[m, d] + s > DAY else load[m, d] >= DAY
  for (i in seq_len(n)) {
    k <- calls$type[i]; s <- slot[k]; d0 <- calls$day[i] + 1
    best_d <- Inf; best_off <- Inf; best_m <- NA
    for (m in if (policy == "old") k else 1:2) {
      while (ptr[m, k] <= D && full(m, ptr[m, k], s)) ptr[m, k] <- ptr[m, k] + 1
      d <- max(ptr[m, k], d0)
      while (d <= D && full(m, d, s)) d <- d + 1
      # earliest day first, then earlier start on that day; a full tie goes to machine 1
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

# ---- Running the days -----------------------------------------------------------------------
# Actual start and end of every booked scan on a day <= n_days.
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

# ---- KPIs -----------------------------------------------------------------------------------
# Measured over the appointment days warmup + 1, ..., n_days - cooldown. Patient KPIs use the
# scans on those days; machine KPIs use every machine-day in them (a day without scans counts).
#   wait_book_*   : call to planned start, in working days (working clock)
#   wait_start_*  : planned start to actual start, in minutes
#   *_q95         : 95th percentile (instead of the maximum, which depends on the run length)
#   wait_drift_days : mean booking wait in the last third of the window minus the first third;
#                   clearly above zero means the waits are still growing (overloaded cell)
#   util_machine  : scan time / (540 minutes x machine-days); the main utilisation measure
#   util_slot     : scan time / booked slot time (ignores capacity that was never booked)
#   share_late    : share of machine-days whose last scan ends after `late_after` minutes after 8:00
#                   (720 = 20:00; our own choice, not in the case)
#   backlog       : called but not scanned by the end of the run (a stable system also has some)
#   unbooked      : calls that found no room before day n_days + 300 (above zero = overloaded)
kpis_of_run <- function(done, n_calls, n_unbooked, slot, n_days, warmup, cooldown,
                        bench_days, late_after) {
  W <- (warmup + 1):(n_days - cooldown); nW <- length(W)
  d <- done[done$appt_day %in% W, ]
  d$slot <- slot[d$type]
  idx <- factor((d$mach - 1) * nW + match(d$appt_day, W), levels = seq_len(2 * nW))
  per_md <- function(x, f) { r <- tapply(x, idx, f); r[is.na(r)] <- 0; as.numeric(r) }
  busy <- per_md(d$dur, sum); sched <- per_md(d$slot, sum)
  unused <- per_md(pmax(d$slot - d$dur, 0), sum); overrun <- per_md(pmax(d$dur - d$slot, 0), sum)
  last_end <- per_md(d$end, max)
  overtime <- pmax(last_end - DAY, 0)
  wbd <- ((d$appt_day - 1) * DAY + d$plan - d$t) / DAY   # booking wait, working days
  ws <- d$start - d$plan                                  # planned to actual start, minutes
  q95 <- function(v) as.numeric(quantile(v, 0.95))
  by_type <- function(x, f, k) { v <- x[d$type == k]; if (length(v)) f(v) else NA_real_ }
  all_q95 <- function(v) if (length(v)) q95(v) else NA_real_
  third <- floor(nW / 3)
  early <- d$appt_day %in% W[seq_len(third)]
  late <- d$appt_day %in% W[(nW - third + 1):nW]
  out <- c(seen_per_day = nrow(d) / nW,
           seen_per_day_1 = sum(d$type == 1) / nW, seen_per_day_2 = sum(d$type == 2) / nW,
           wait_book_days_mean = mean(wbd),
           wait_book_days_mean_1 = by_type(wbd, mean, 1), wait_book_days_mean_2 = by_type(wbd, mean, 2),
           wait_book_days_q95 = all_q95(wbd),
           wait_book_days_q95_1 = by_type(wbd, q95, 1), wait_book_days_q95_2 = by_type(wbd, q95, 2),
           wait_start_min_mean = mean(ws),
           wait_start_min_mean_1 = by_type(ws, mean, 1), wait_start_min_mean_2 = by_type(ws, mean, 2),
           wait_start_min_q95 = all_q95(ws),
           wait_start_min_q95_1 = by_type(ws, q95, 1), wait_start_min_q95_2 = by_type(ws, q95, 2),
           wait_drift_days = mean(wbd[late]) - mean(wbd[early]),
           overtime_min = mean(overtime), overtime_share = mean(overtime > 0),
           share_late = mean(last_end > late_after),
           unused_slot_min = mean(unused), overrun_min = mean(overrun),
           util_machine = sum(busy) / (2 * nW * DAY), util_slot = sum(busy) / sum(sched),
           idle_min = mean(pmax(DAY, last_end) - busy),
           backlog = n_calls - nrow(done), unbooked = n_unbooked)
  c(out, setNames(sapply(bench_days, function(x) mean(wbd > x)), paste0("share_wait_over_", bench_days, "d")))
}

# One simulation. `calls` can be passed in to run the same calls through several policies.
# slot = c(Type 1, Type 2) in minutes. Defaults are our own choices, not the case's: 520 days is
# two years, warm-up and cool-down 60 and 20 days.
# return_daily = TRUE also returns the mean booking wait (working days) per appointment day,
# for all days 1..n_days (for the warm-up figure).
simulate <- function(policy, slot, calls = NULL, n_days = 520, warmup = 60, cooldown = 20,
                     inputs = default_inputs, bench_days = c(1, 2, 5), late_after = 720,
                     strict_end = TRUE, return_daily = FALSE) {
  if (is.null(calls)) calls <- generate_calls(n_days, inputs)
  booked <- book_calls(calls, policy, slot, D = n_days + 300, strict_end = strict_end)
  done <- run_scans(booked, n_days)
  k <- kpis_of_run(done, nrow(calls), sum(is.na(booked$mach)), slot, n_days, warmup, cooldown,
                   bench_days, late_after)
  if (!return_daily) return(k)
  w <- ((done$appt_day - 1) * DAY + done$plan - done$t) / DAY
  list(kpis = k, daily_wait = as.numeric(tapply(w, factor(done$appt_day, levels = seq_len(n_days)), mean)))
}

# Performance index: linear combination of KPIs. The weights are still to be decided, so there is
# no default; pass a named vector, e.g. perf_index(k, c(seen_per_day = 1, overtime_min = -0.1)).
perf_index <- function(kpis, weights) sum(weights * kpis[names(weights)])

# ============================================================================================
# B. VALIDATION OF THE ENGINE
# ============================================================================================
# Simple cases where the answer is known. The script stops with a message if one fails.
run_validation <- function() {
  ok <- function(name, cond) {
    cat(sprintf("  [%s] %s\n", if (isTRUE(cond)) "ok" else "FAIL", name))
    if (!isTRUE(cond)) stop("validation failed: ", name, call. = FALSE)
  }
  cat("Validation of the engine\n")

  # 1. One call per type at the start of every day, scans exactly as long as the slots:
  #    everyone waits exactly one working day, no one waits at the machine, no overtime.
  det <- list(dur = list(function(n) rep(30, n), function(n) rep(45, n)),
              gap = list(function(n) rep(DAY, n), function(n) rep(DAY, n)))
  for (pol in c("old", "new")) {
    k <- simulate(pol, c(30, 45), n_days = 100, warmup = 10, cooldown = 5, inputs = det)
    ok(paste0(pol, ": wait is exactly one working day"), abs(k["wait_book_days_mean"] - 1) < 1e-9)
    ok(paste0(pol, ": no wait at the machine, no overtime"),
       k["wait_start_min_mean"] == 0 && k["overtime_min"] == 0)
    ok(paste0(pol, ": two patients seen per day, none left unbooked"),
       abs(k["seen_per_day"] - 2) < 1e-9 && k["unbooked"] == 0)
  }

  # 2. In a stable cell the number of patients seen per day equals the arrival rate.
  set.seed(1)
  expo <- list(dur = list(function(n) rep(30, n), function(n) rep(45, n)),
               gap = list(function(n) rexp(n, rate = 5 / DAY), function(n) rexp(n, rate = 3 / DAY)))
  k <- simulate("old", c(30, 45), n_days = 2000, warmup = 100, cooldown = 20, inputs = expo)
  ok("old: seen per day is about 5 (Type 1) and 3 (Type 2)",
     abs(k["seen_per_day_1"] - 5) < 0.25 && abs(k["seen_per_day_2"] - 3) < 0.25)

  # 3. Only Type 1 patients, fairly busy: the new system is a pool of two machines, so with the same
  #    calls it should not wait longer than the old one, and machine 2 is not needed in the old one.
  only1 <- list(dur = list(function(n) rep(30, n), function(n) numeric(n)),
                gap = list(function(n) rexp(n, rate = 14 / DAY), function(n) rep(1e9, n)))
  calls <- generate_calls(1000, only1)
  ko <- simulate("old", c(30, 45), calls = calls, n_days = 1000, warmup = 60, cooldown = 20)
  kn <- simulate("new", c(30, 45), calls = calls, n_days = 1000, warmup = 60, cooldown = 20)
  ok("no Type 2 patients in this test", ko["seen_per_day_2"] == 0)
  ok("new waits no longer than old when only Type 1 calls", kn["wait_book_days_mean"] <= ko["wait_book_days_mean"] + 1e-9)

  # 4. Structure of the bookings and of the scans on random calls.
  calls <- generate_calls(300, expo)
  for (pol in c("old", "new")) {
    b <- book_calls(calls, pol, c(30, 45), D = 600)
    bk <- b[!is.na(b$mach), ]
    ok(paste0(pol, ": every slot ends by 17:00"), all(bk$plan + c(30, 45)[bk$type] <= DAY + 1e-9))
    ok(paste0(pol, ": nobody is booked on the day of the call"), all(bk$appt_day > bk$day))
    if (pol == "old") ok("old: each type stays on its own machine", all(bk$mach == bk$type))
    sc <- run_scans(b, 300); n <- nrow(sc)
    same <- sc$mach[-1] == sc$mach[-n] & sc$appt_day[-1] == sc$appt_day[-n]
    ok(paste0(pol, ": planned slots do not overlap"),
       all(sc$plan[-1][same] >= (sc$plan + c(30, 45)[sc$type])[-n][same] - 1e-9))
    ok(paste0(pol, ": scans on a machine never overlap and never start early"),
       all(sc$start[-1][same] >= sc$end[-n][same] - 1e-9) && all(sc$start >= sc$plan - 1e-9))
  }
  cat("All checks passed.\n\n")
  invisible(TRUE)
}

# ============================================================================================
# C. EXPERIMENTS
# ============================================================================================
if (!exists("run_checks")) run_checks <- TRUE
if (run_checks) run_validation()

dir.create("output", showWarnings = FALSE)
if (!exists("daily")) daily <- tryCatch(readRDS("output/clean.rds")$daily, error = function(e) NULL)

# ---- Settings -------------------------------------------------------------------------------
set.seed(2031)
n_rep    <- if (exists("n_rep")) n_rep else 100          # replications per cell (20 to test the script)
n_days   <- if (exists("n_days")) n_days else 520        # working days per run (two years)
warmup   <- 60; cooldown <- 20
bench    <- c(1, 2, 5)       # working days: share of patients who wait longer (benchmark still open)
max_load <- 0.90             # a slot pair above this combined load gets a warning (our own choice)
# Slot lengths: quantiles of the scan duration of the Part I model, rounded up to whole minutes.
# To use fixed values instead, set slots1_manual / slots2_manual, e.g. c(25, 28, 30) and c(45, 49, 54).
slot_q        <- c(0.50, 0.75, 0.90)
slots1_manual <- NULL
slots2_manual <- NULL
# Smallest differences (new minus old) that we call relevant. PLACEHOLDERS, still to be decided.
min_effect <- c(wait_book_days_mean = 0.5, wait_start_min_mean = 5, overtime_min = 5)
run_relaxed <- FALSE         # TRUE: also run the grid with strict_end = FALSE (slot may end after 17:00)
n_rep_warm  <- 20            # replications for the warm-up figure
B_max       <- 50            # bootstrap input sets used at most
n_rep_in    <- 5             # replications per bootstrap input set

slot_from_q <- function(gen, q) ceiling(as.numeric(quantile(gen(1e5), q)))
slots1 <- if (is.null(slots1_manual)) unique(slot_from_q(default_inputs$dur[[1]], slot_q)) else slots1_manual
slots2 <- if (is.null(slots2_manual)) unique(slot_from_q(default_inputs$dur[[2]], slot_q)) else slots2_manual
cat("Slot lengths (minutes): Type 1 =", slots1, "; Type 2 =", slots2, "\n\n")

# ---- Capacity check -------------------------------------------------------------------------
# Old system: Type k alone on machine k, load = calls per day / slots per day.
# New system: both types on both machines, load = booked minutes per day / (2 x 540).
# Above 1 the booking list grows without limit; close to 1 the waits are very long.
calls_per_day <- if (!is.null(daily)) c(mean(daily$calls1), mean(daily$calls2)) else
  DAY / c(mean(default_inputs$gap[[1]](2e4)), mean(default_inputs$gap[[2]](2e4)))
load_new_of <- function(lam, s1, s2) (lam[1] * s1 + lam[2] * s2) / (2 * DAY)

cap_old <- data.frame(type = rep(1:2, c(length(slots1), length(slots2))), slot = c(slots1, slots2))
cap_old$slots_per_day <- floor(DAY / cap_old$slot)
cap_old$calls_per_day <- calls_per_day[cap_old$type]
cap_old$load_old <- cap_old$calls_per_day / cap_old$slots_per_day
cap_new <- expand.grid(s1 = slots1, s2 = slots2)
cap_new$load_new <- load_new_of(calls_per_day, cap_new$s1, cap_new$s2)
cat("Capacity, old system (per type, own machine):\n"); print(round(cap_old, 3), row.names = FALSE)
cat("\nCapacity, new system (combined, both machines):\n"); print(round(cap_new, 3), row.names = FALSE)
if (any(cap_old$load_old > max_load) || any(cap_new$load_new > max_load))
  cat(sprintf("\nWARNING: some loads are above %.2f; waits in those cells will be long and unstable.\n", max_load))
write.csv(round(cap_old, 3), "output/tab40_capacity_old.csv", row.names = FALSE)
write.csv(round(cap_new, 3), "output/tab40_capacity_new.csv", row.names = FALSE)

# ---- Grid of slot lengths, old and new on the same calls ------------------------------------
grid <- expand.grid(policy = c("old", "new"), s1 = slots1, s2 = slots2, stringsAsFactors = FALSE)
slot_pairs <- unique(grid[c("s1", "s2")])
key <- c("seen_per_day", "wait_book_days_mean", "wait_book_days_mean_1", "wait_book_days_mean_2",
         "wait_start_min_mean", "overtime_min", "util_machine", "util_slot", "idle_min",
         "wait_drift_days", "unbooked")

one_cell <- function(g, calls, strict_end = TRUE)
  simulate(grid$policy[g], c(grid$s1[g], grid$s2[g]), calls = calls, n_days = n_days, warmup = warmup,
           cooldown = cooldown, bench_days = bench, strict_end = strict_end)

# Replication x cell x KPI. The same calls go through every cell of one replication.
run_grid <- function(inputs, n_rep, strict_end = TRUE) {
  kn <- names(one_cell(1, generate_calls(n_days, inputs), strict_end))
  res <- array(NA_real_, c(n_rep, nrow(grid), length(kn)), list(NULL, NULL, kn))
  for (r in seq_len(n_rep)) {
    calls <- generate_calls(n_days, inputs)
    for (g in seq_len(nrow(grid))) res[r, g, ] <- one_cell(g, calls, strict_end)
    if (r %% 10 == 0) cat(sprintf("replication %d of %d\n", r, n_rep))
  }
  res
}

# Means and Monte Carlo errors per cell, and new minus old (paired on the same calls).
summarise_grid <- function(res) {
  mean_tab <- apply(res, 2:3, mean, na.rm = TRUE)
  se_tab <- apply(res, 2:3, sd, na.rm = TRUE) / sqrt(dim(res)[1])
  diffs <- do.call(rbind, lapply(seq_len(nrow(slot_pairs)), function(p) {
    o <- which(grid$policy == "old" & grid$s1 == slot_pairs$s1[p] & grid$s2 == slot_pairs$s2[p])
    nw <- which(grid$policy == "new" & grid$s1 == slot_pairs$s1[p] & grid$s2 == slot_pairs$s2[p])
    d <- res[, nw, ] - res[, o, ]
    data.frame(s1 = slot_pairs$s1[p], s2 = slot_pairs$s2[p], kpi = colnames(d),
               diff = colMeans(d, na.rm = TRUE),
               mcse = apply(d, 2, sd, na.rm = TRUE) / sqrt(nrow(d)), row.names = NULL)
  }))
  me <- unname(min_effect[diffs$kpi])
  diffs$relevant <- !is.na(me) & abs(diffs$diff) > 2 * diffs$mcse & abs(diffs$diff) > me
  list(mean = data.frame(grid, round(mean_tab, 3)), mcse = data.frame(grid, round(se_tab, 4)), diffs = diffs)
}

save_grid <- function(s, label) {
  write.csv(s$mean, sprintf("output/tab41_des_grid%s.csv", label), row.names = FALSE)
  write.csv(s$mcse, sprintf("output/tab41_des_grid_mcse%s.csv", label), row.names = FALSE)
  write.csv(transform(s$diffs, diff = round(diff, 3), mcse = round(mcse, 4)),
            sprintf("output/tab42_des_new_minus_old%s.csv", label), row.names = FALSE)
}

res <- run_grid(default_inputs, n_rep)
s <- summarise_grid(res); save_grid(s, "")
tab41 <- s$mean; diffs <- s$diffs

cat("\nMean KPIs per policy and slot pair (Type 1 slot, Type 2 slot):\n")
print(tab41[c("policy", "s1", "s2", key)], row.names = FALSE)
cat("\nNew minus old (paired), key KPIs; relevant = beyond 2 x mcse and beyond min_effect:\n")
print(transform(subset(diffs, kpi %in% key), diff = round(diff, 3), mcse = round(mcse, 4)), row.names = FALSE)

# Figure 41: three KPIs over the slot pairs, old (open) against new (filled).
lab <- paste0(slot_pairs$s1, "/", slot_pairs$s2)
pdf("output/fig41_des_grid.pdf", width = 9, height = 8)
par(mfrow = c(3, 1), mar = c(4, 4, 2, 1))
for (k in c("wait_book_days_mean", "wait_start_min_mean", "overtime_min")) {
  y <- sapply(c("old", "new"), function(p) sapply(seq_len(nrow(slot_pairs)), function(i)
    tab41[[k]][tab41$policy == p & tab41$s1 == slot_pairs$s1[i] & tab41$s2 == slot_pairs$s2[i]]))
  matplot(seq_along(lab), y, type = "b", pch = c(1, 16), lty = 1, col = c("grey40", "steelblue4"), xaxt = "n",
          xlab = "Slot length Type 1 / Type 2 (minutes)",
          ylab = switch(k, wait_book_days_mean = "Call to appointment (working days)",
                        wait_start_min_mean = "Planned to actual start (minutes)",
                        overtime_min = "Overtime per machine-day (minutes)"))
  axis(1, seq_along(lab), lab, cex.axis = 0.8)
  if (k == "wait_book_days_mean") legend("topleft", c("old", "new"), pch = c(1, 16), col = c("grey40", "steelblue4"), lty = 1, bty = "n")
}
invisible(dev.off())

# ---- Warm-up check --------------------------------------------------------------------------
# Mean booking wait per appointment day over replications, for the slot pair with the highest
# combined load. The line should be flat well before the dashed line (end of the warm-up).
busy_pair <- cap_new[which.max(cap_new$load_new), ]
cat(sprintf("\nWarm-up figure for slots %d/%d (combined load %.2f)\n", busy_pair$s1, busy_pair$s2, busy_pair$load_new))
dw <- list(old = NULL, new = NULL)
for (r in seq_len(n_rep_warm)) {
  calls <- generate_calls(n_days, default_inputs)
  for (p in c("old", "new")) {
    v <- simulate(p, c(busy_pair$s1, busy_pair$s2), calls = calls, n_days = n_days, warmup = warmup,
                  cooldown = cooldown, return_daily = TRUE)$daily_wait
    dw[[p]] <- cbind(dw[[p]], v)
  }
}
pdf("output/fig42_warmup.pdf", width = 8, height = 4.5)
par(mar = c(4, 4, 2, 1))
ma <- function(x, w = 10) as.numeric(stats::filter(x, rep(1 / w, w), sides = 1))
yo <- rowMeans(dw$old, na.rm = TRUE); yn <- rowMeans(dw$new, na.rm = TRUE)
plot(ma(yo), type = "l", col = "grey40", ylim = range(c(ma(yo), ma(yn)), na.rm = TRUE),
     xlab = "Appointment day", ylab = "Mean wait, call to appointment (working days)",
     main = sprintf("Slots %d/%d, 10-day moving average over %d replications", busy_pair$s1, busy_pair$s2, n_rep_warm))
lines(ma(yn), col = "steelblue4"); abline(v = warmup, lty = 2)
legend("bottomright", c("old", "new"), col = c("grey40", "steelblue4"), lty = 1, bty = "n")
invisible(dev.off())

# ---- Optional: other Type 2 model -----------------------------------------------------------
# Same grid with another model for Type 2 (for instance a fitted distribution instead of plug-in).
if (exists("type2_inputs_alt")) {
  cat("\nRunning the grid with the alternative Type 2 model\n")
  res_alt <- run_grid(make_inputs(type1_inputs, type2_inputs_alt), n_rep)
  s_alt <- summarise_grid(res_alt); save_grid(s_alt, "_type2alt")
  cat("New minus old with the alternative Type 2 model, key KPIs:\n")
  print(transform(subset(s_alt$diffs, kpi %in% key), diff = round(diff, 3), mcse = round(mcse, 4)), row.names = FALSE)
}

# ---- Optional: slot may end after 17:00 -----------------------------------------------------
if (run_relaxed) {
  cat("\nRunning the grid with strict_end = FALSE\n")
  res_rel <- run_grid(default_inputs, n_rep, strict_end = FALSE)
  s_rel <- summarise_grid(res_rel); save_grid(s_rel, "_relaxed")
}

# ---- Optional: uncertainty in the inputs ----------------------------------------------------
# For each bootstrap input set b: n_rep_in replications of every cell. The spread of the set means
# is the effect of input uncertainty, the spread within a set is simulation noise. input_sd is the
# spread between sets after taking out the part that comes from simulation noise.
# share_below0 = share of input sets in which new minus old is below zero (good for waits and overtime).
# share_overloaded = share of input sets in which the combined load of the new system is at least 1.
if (!exists("boot_inputs") && file.exists("output/boot_inputs.rds")) boot_inputs <- readRDS("output/boot_inputs.rds")
if (exists("boot_inputs")) {
  B <- min(length(boot_inputs), B_max)
  cat(sprintf("\nInput uncertainty: %d bootstrap input sets x %d replications x %d cells\n", B, n_rep_in, nrow(grid)))
  kn <- names(one_cell(1, generate_calls(n_days, boot_inputs[[1]])))
  ub <- array(NA_real_, c(B, n_rep_in, nrow(grid), length(kn)), list(NULL, NULL, NULL, kn))
  lam_b <- matrix(NA_real_, B, 2)
  for (b in seq_len(B)) {
    lam_b[b, ] <- DAY / c(mean(boot_inputs[[b]]$gap[[1]](2e4)), mean(boot_inputs[[b]]$gap[[2]](2e4)))
    for (r in seq_len(n_rep_in)) {
      calls <- generate_calls(n_days, boot_inputs[[b]])
      for (g in seq_len(nrow(grid))) ub[b, r, g, ] <- one_cell(g, calls)
    }
    if (b %% 5 == 0) cat(sprintf("input set %d of %d\n", b, B))
  }
  unc <- do.call(rbind, lapply(seq_len(nrow(slot_pairs)), function(p) {
    o <- which(grid$policy == "old" & grid$s1 == slot_pairs$s1[p] & grid$s2 == slot_pairs$s2[p])
    nw <- which(grid$policy == "new" & grid$s1 == slot_pairs$s1[p] & grid$s2 == slot_pairs$s2[p])
    over <- mean(sapply(seq_len(B), function(b) load_new_of(lam_b[b, ], slot_pairs$s1[p], slot_pairs$s2[p]) >= 1))
    do.call(rbind, lapply(key, function(k) {
      d <- ub[, , nw, k] - ub[, , o, k]               # B x n_rep_in
      mb <- rowMeans(d, na.rm = TRUE)
      within <- mean(apply(d, 1, var, na.rm = TRUE), na.rm = TRUE)
      data.frame(s1 = slot_pairs$s1[p], s2 = slot_pairs$s2[p], kpi = k, diff = mean(mb, na.rm = TRUE),
                 lo95 = unname(quantile(mb, 0.025, na.rm = TRUE)), hi95 = unname(quantile(mb, 0.975, na.rm = TRUE)),
                 input_sd = sqrt(max(var(mb, na.rm = TRUE) - within / n_rep_in, 0)), sim_sd = sqrt(within),
                 share_below0 = mean(mb < 0, na.rm = TRUE), share_overloaded = over)
    }))
  }))
  num <- sapply(unc, is.numeric)
  write.csv(cbind(unc[!num], round(unc[num], 3)), "output/tab43_input_uncertainty.csv", row.names = FALSE)
  cat("New minus old over bootstrap input sets (lo95/hi95 = middle 95% of set means):\n")
  print(cbind(unc[!num], round(unc[num], 3))[unc$kpi %in% c("wait_book_days_mean", "wait_start_min_mean", "overtime_min"), ], row.names = FALSE)
  saveRDS(list(unc = unc, lam = lam_b), "output/des_uncertainty.rds")
} else {
  cat("\nNo bootstrap input sets found (boot_inputs); the input-uncertainty run is skipped.\n")
}

saveRDS(list(grid = grid, results = res, mean = tab41, mcse = s$mcse, diffs = diffs,
             capacity_old = cap_old, capacity_new = cap_new, slots = list(slots1, slots2),
             settings = list(n_rep = n_rep, n_days = n_days, warmup = warmup, cooldown = cooldown)),
        "output/des_grid.rds")
