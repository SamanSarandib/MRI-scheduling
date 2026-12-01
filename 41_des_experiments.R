# 41_des_experiments.R
# Part II, experiments with the engine of 40_des_engine.R: a grid of slot lengths, the old and the
# new policy on the same calls, KPIs with Monte Carlo errors. Inputs are the Part I point
# estimates (type1_inputs, type2_inputs); input uncertainty is not in yet.
# Output: output/tab40_capacity.csv, output/tab41_des_grid.csv (mean and Monte Carlo se of every
# KPI per policy and slot pair), output/tab42_des_new_minus_old.csv (paired differences),
# output/fig41_des_grid.pdf, output/des_grid.rds.

if (!exists("generate_calls")) source("R/40_des_engine.R")
if (!exists("daily")) daily <- readRDS("output/clean.rds")$daily
dir.create("output", showWarnings = FALSE)

set.seed(2031)
n_rep    <- 100              # replications per cell; 20 is enough to test the script (about a minute)
n_days   <- 520              # working days per run (two years)
warmup   <- 60; cooldown <- 20
slots1   <- c(25, 28, 30)    # Type 1 slot lengths to compare, minutes
slots2   <- c(45, 49, 54)    # Type 2
bench    <- c(1, 2, 5)       # working days: share of patients who wait longer (benchmark still open)

# Capacity check: a slot length of s minutes gives floor(540 / s) slots per machine and day. If that
# is below the calls per day, the booking list grows without bound whatever else happens.
calls_per_day <- c(mean(daily$calls1), mean(daily$calls2))
cap_tab <- data.frame(type = rep(1:2, c(length(slots1), length(slots2))), slot = c(slots1, slots2))
cap_tab$slots_per_day <- floor(DAY / cap_tab$slot)
cap_tab$calls_per_day <- calls_per_day[cap_tab$type]
cap_tab$load <- cap_tab$calls_per_day / cap_tab$slots_per_day
print(round(cap_tab, 3), row.names = FALSE)
write.csv(round(cap_tab, 3), "output/tab40_capacity.csv", row.names = FALSE)

# The same calls go through every policy and slot pair in a replication (common random numbers), so
# differences between cells are not blurred by different draws.
grid <- expand.grid(policy = c("old", "new"), s1 = slots1, s2 = slots2, stringsAsFactors = FALSE)
one_cell <- function(g, calls) simulate(grid$policy[g], c(grid$s1[g], grid$s2[g]), calls = calls, n_days = n_days,
                                        warmup = warmup, cooldown = cooldown, bench_days = bench)
kn <- names(one_cell(1, generate_calls(n_days)))
res <- array(NA_real_, c(n_rep, nrow(grid), length(kn)), list(NULL, NULL, kn))
for (r in seq_len(n_rep)) {
  calls <- generate_calls(n_days)
  for (g in seq_len(nrow(grid))) res[r, g, ] <- one_cell(g, calls)
  if (r %% 10 == 0) cat(sprintf("replication %d of %d\n", r, n_rep))
}

# Overall waits over both types (weighted by the patients seen), added as KPIs.
overall <- function(a, b, w1, w2) (w1 * a + w2 * b) / (w1 + w2)
add_overall <- function(x) {                  # x: replication x cell x KPI
  w1 <- x[, , "seen_per_day_1"]; w2 <- x[, , "seen_per_day_2"]
  new <- abind3(x, list(wait_book_days_mean = overall(x[, , "wait_book_days_mean_1"], x[, , "wait_book_days_mean_2"], w1, w2),
                        wait_start_min_mean = overall(x[, , "wait_start_min_mean_1"], x[, , "wait_start_min_mean_2"], w1, w2)))
  new
}
abind3 <- function(x, extra) {
  out <- array(NA_real_, dim(x) + c(0, 0, length(extra)), list(NULL, NULL, c(dimnames(x)[[3]], names(extra))))
  out[, , seq_len(dim(x)[3])] <- x
  for (j in seq_along(extra)) out[, , dim(x)[3] + j] <- extra[[j]]
  out
}
res <- add_overall(res)

mean_tab <- apply(res, 2:3, mean)
se_tab   <- apply(res, 2:3, sd) / sqrt(n_rep)
tab41 <- data.frame(grid, round(mean_tab, 3)); se <- data.frame(grid, round(se_tab, 4))
write.csv(tab41, "output/tab41_des_grid.csv", row.names = FALSE)
write.csv(se, "output/tab41_des_grid_mcse.csv", row.names = FALSE)

# New minus old, paired on the same calls: mean and Monte Carlo se per slot pair and KPI.
pairs <- unique(grid[c("s1", "s2")])
diffs <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(p) {
  o <- which(grid$policy == "old" & grid$s1 == pairs$s1[p] & grid$s2 == pairs$s2[p])
  n <- which(grid$policy == "new" & grid$s1 == pairs$s1[p] & grid$s2 == pairs$s2[p])
  d <- res[, n, ] - res[, o, ]
  data.frame(s1 = pairs$s1[p], s2 = pairs$s2[p], kpi = colnames(d), diff = colMeans(d, na.rm = TRUE),
             mcse = apply(d, 2, sd, na.rm = TRUE) / sqrt(n_rep), row.names = NULL)
}))
write.csv(transform(diffs, diff = round(diff, 3), mcse = round(mcse, 4)), "output/tab42_des_new_minus_old.csv", row.names = FALSE)

key <- c("seen_per_day", "wait_book_days_mean", "wait_start_min_mean", "overtime_min", "utilisation", "idle_min", "backlog")
cat("\nMean KPIs per policy and slot pair (Type 1 slot, Type 2 slot):\n")
print(tab41[c("policy", "s1", "s2", key)], row.names = FALSE)
cat("\nNew minus old (paired), key KPIs:\n")
print(transform(subset(diffs, kpi %in% key), diff = round(diff, 3), mcse = round(mcse, 4)), row.names = FALSE)

# Figure 41: three KPIs over the slot pairs, old (open) against new (filled).
lab <- paste0(pairs$s1, "/", pairs$s2)
pdf("output/fig41_des_grid.pdf", width = 9, height = 8)
par(mfrow = c(3, 1), mar = c(4, 4, 2, 1))
for (k in c("wait_book_days_mean", "wait_start_min_mean", "overtime_min")) {
  y <- sapply(c("old", "new"), function(p) sapply(seq_len(nrow(pairs)), function(i)
    tab41[[k]][tab41$policy == p & tab41$s1 == pairs$s1[i] & tab41$s2 == pairs$s2[i]]))
  matplot(seq_along(lab), y, type = "b", pch = c(1, 16), lty = 1, col = c("grey40", "steelblue4"), xaxt = "n",
          xlab = "Slot length Type 1 / Type 2 (minutes)", ylab = switch(k, wait_book_days_mean = "Call to appointment (working days)",
                                                                        wait_start_min_mean = "Planned to actual start (minutes)",
                                                                        overtime_min = "Overtime per machine-day (minutes)"))
  axis(1, seq_along(lab), lab, cex.axis = 0.8)
  if (k == "wait_book_days_mean") legend("topleft", c("old", "new"), pch = c(1, 16), col = c("grey40", "steelblue4"), lty = 1, bty = "n")
}
invisible(dev.off())

saveRDS(list(grid = grid, results = res, mean = tab41, mcse = se, diffs = diffs, capacity = cap_tab,
             settings = list(n_rep = n_rep, n_days = n_days, warmup = warmup, cooldown = cooldown)), "output/des_grid.rds")
