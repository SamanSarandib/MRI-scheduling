# 41_des_experiments.R

# ============================================================
# 1. LOAD SIMULATION ENGINE
# ============================================================

source("R/40_sim_engine.R")

dir.create("output", showWarnings = FALSE)


# ============================================================
# 2. EXPERIMENT SETTINGS
# ============================================================

set.seed(2031)

n_rep <- 20
n_days <- 520

warmup <- 60
cooldown <- 20

slots1 <- c(25, 28, 30)
slots2 <- c(45, 49, 54)

policies <- c("policy1", "policy2")

bench_days <- c(1, 2, 5)
cutoff <- 20 * 60

confidence_level <- 0.95

weights <- NULL

# Example of performance index weights:
#
# weights <- c(
#     patients_per_day = 1,
#     booking_wait_mean = -2,
#     scan_wait_mean = -0.1,
#     overtime_mean = -0.5
# )

use_perf_index <- !is.null(weights)

stopifnot(
    n_rep >= 2,
    n_days > 0,
    warmup >= 0,
    cooldown >= 0,
    warmup + cooldown < n_days,
    all(slots1 > 0 & slots1 <= DAY),
    all(slots2 > 0 & slots2 <= DAY),
    all(is.finite(bench_days)),
    all(bench_days >= 0),
    !anyDuplicated(bench_days),
    length(cutoff) == 1,
    cutoff >= 17 * 60,
    cutoff < 24 * 60,
    confidence_level > 0,
    confidence_level < 1
)

grid <- expand.grid(
    policy = policies,
    slot1 = slots1,
    slot2 = slots2,
    stringsAsFactors = FALSE
)

cat("\nEXPERIMENT SETTINGS\n")

cat("Replications:", n_rep, "\n")
cat("Working days:", n_days, "\n")
cat("Warm-up:", warmup, "\n")
cat("Cool-down:", cooldown, "\n")
cat("Observation days:", n_days - warmup - cooldown, "\n")
cat("Scenarios:", nrow(grid), "\n")
cat("Total simulations:", n_rep * nrow(grid), "\n")

print(grid)


# ============================================================
# 3. CAPACITY CHECK
# ============================================================

lambda1 <- 356 / 21
lambda2 <- 209 / 21

capacity <- data.frame(
    type = rep(
        c(1, 2),
        c(length(slots1), length(slots2))
    ),
    slot = c(slots1, slots2)
)

capacity$slots_per_day <- floor(
    DAY / capacity$slot
)

capacity$calls_per_day <- c(lambda1, lambda2)[
    capacity$type
]

capacity$load <- capacity$calls_per_day /
                 capacity$slots_per_day

capacity$load_below_one <- capacity$load < 1

cat("\nCAPACITY CHECK: OLD POLICY\n")

print(capacity)

write.csv(
    capacity,
    "output/des_capacity.csv",
    row.names = FALSE
)


# ============================================================
# 4. MONTE CARLO SIMULATION
# ============================================================

experiment_results <- vector(
    "list",
    n_rep * nrow(grid)
)

counter <- 1

for (r in seq_len(n_rep)) {

    # Generate the same patients for every scenario

    patients <- generate_patients(n_days, inputs)

    for (g in seq_len(nrow(grid))) {

        pol <- grid$policy[g]

        slots <- c(
            grid$slot1[g],
            grid$slot2[g]
        )

        # Run the discrete event simulation

        state <- simulate(
            pol,
            patients,
            n_days,
            slots
        )

        # Validate simulation

        validate_simulation(state, pol)

        # Calculate performance measures

        kpi <- calculate_kpis(
            state = state,
            n_days = n_days,
            warmup = warmup,
            cooldown = cooldown,
            bench_days = bench_days,
            cutoff = cutoff
        )

        # Calculate performance index if weights are defined

        if (use_perf_index) {

            PI <- perf_index(kpi, weights)

            kpi <- c(
                kpi,
                performance_index = PI
            )
        }

        # Store results

        experiment_results[[counter]] <- data.frame(
            replication = r,
            policy = pol,
            slot1 = slots[1],
            slot2 = slots[2],
            as.list(kpi)
        )

        counter <- counter + 1
    }

    cat(
        "Replication:",
        r,
        "of",
        n_rep,
        "completed\n"
    )
}

experiment_results <- do.call(
    rbind,
    experiment_results
)

rownames(experiment_results) <- NULL


# ============================================================
# 5. MONTE CARLO MEANS AND STANDARD ERRORS
# ============================================================

groups <- c(
    "policy",
    "slot1",
    "slot2"
)

kpi_names <- setdiff(
    names(experiment_results),
    c("replication", groups)
)

safe_mean <- function(x) {

    x <- x[is.finite(x)]

    if (length(x) == 0) {
        return(NA_real_)
    }

    return(mean(x))
}

mcse <- function(x) {

    x <- x[is.finite(x)]

    if (length(x) < 2) {
        return(NA_real_)
    }

    return(sd(x) / sqrt(length(x)))
}

effective_n <- function(x) {
    sum(is.finite(x))
}

mean_results <- aggregate(
    experiment_results[kpi_names],
    by = experiment_results[groups],
    FUN = safe_mean
)

se_results <- aggregate(
    experiment_results[kpi_names],
    by = experiment_results[groups],
    FUN = mcse
)

n_results <- aggregate(
    experiment_results[kpi_names],
    by = experiment_results[groups],
    FUN = effective_n
)

sort_results <- function(x) {

    x <- x[
        order(
            x$slot1,
            x$slot2,
            x$policy
        ),
    ]

    rownames(x) <- NULL

    return(x)
}

mean_results <- sort_results(mean_results)
se_results <- sort_results(se_results)
n_results <- sort_results(n_results)

cat("\nMONTE CARLO MEANS\n")

print(mean_results)

cat("\nMONTE CARLO STANDARD ERRORS\n")

print(se_results)


# ============================================================
# 6. CONFIDENCE INTERVALS
# ============================================================

alpha <- 1 - confidence_level

calculate_ci <- function(means, ses, counts, kpi_names) {

    lower <- means
    upper <- means

    for (k in kpi_names) {

        n <- counts[[k]]

        critical <- rep(NA_real_, length(n))

        valid <- n >= 2

        critical[valid] <- qt(
            1 - alpha / 2,
            df = n[valid] - 1
        )

        lower[[k]] <- means[[k]] -
                      critical * ses[[k]]

        upper[[k]] <- means[[k]] +
                      critical * ses[[k]]
    }

    return(list(
        lower = lower,
        upper = upper
    ))
}

ci_results <- calculate_ci(
    mean_results,
    se_results,
    n_results,
    kpi_names
)

lower_results <- ci_results$lower
upper_results <- ci_results$upper


# ============================================================
# 7. PAIRED COMPARISON OF POLICIES
# ============================================================

old <- subset(
    experiment_results,
    policy == "policy1"
)

new <- subset(
    experiment_results,
    policy == "policy2"
)

paired <- merge(
    old,
    new,
    by = c(
        "replication",
        "slot1",
        "slot2"
    ),
    suffixes = c("_old", "_new")
)

stopifnot(
    nrow(paired) ==
    n_rep * length(slots1) * length(slots2)
)

differences <- paired[c(
    "replication",
    "slot1",
    "slot2"
)]

for (k in kpi_names) {

    differences[[k]] <-
        paired[[paste0(k, "_new")]] -
        paired[[paste0(k, "_old")]]
}

mean_diff <- aggregate(
    differences[kpi_names],
    by = differences[c("slot1", "slot2")],
    FUN = safe_mean
)

se_diff <- aggregate(
    differences[kpi_names],
    by = differences[c("slot1", "slot2")],
    FUN = mcse
)

n_diff <- aggregate(
    differences[kpi_names],
    by = differences[c("slot1", "slot2")],
    FUN = effective_n
)

sort_differences <- function(x) {

    x <- x[order(x$slot1, x$slot2), ]

    rownames(x) <- NULL

    return(x)
}

mean_diff <- sort_differences(mean_diff)
se_diff <- sort_differences(se_diff)
n_diff <- sort_differences(n_diff)

ci_diff <- calculate_ci(
    mean_diff,
    se_diff,
    n_diff,
    kpi_names
)

lower_diff <- ci_diff$lower
upper_diff <- ci_diff$upper

cat("\nPAIRED DIFFERENCES: NEW MINUS OLD\n")

print(mean_diff)


# ============================================================
# 8. SUMMARY TABLES
# ============================================================

main_kpis <- c(
    "patients_per_day",
    "patients_per_day_1",
    "patients_per_day_2",

    "booking_wait_mean",
    "booking_wait_1",
    "booking_wait_2",

    "scan_wait_mean",
    "scan_wait_1",
    "scan_wait_2",

    "overtime_mean",
    "overtime_probability",
    "past_cutoff_share",

    "idle_time_mean",
    "unused_slot_mean",
    "overrun_mean",

    "utilisation",
    "slot_utilisation",

    "backlog",

    paste0(
        "share_wait_over_",
        bench_days,
        "d"
    )
)

if (use_perf_index) {

    main_kpis <- c(
        main_kpis,
        "performance_index"
    )
}

stopifnot(
    all(main_kpis %in% names(mean_results))
)

summary_table <- mean_results[c(
    "policy",
    "slot1",
    "slot2",
    main_kpis
)]

summary_diff <- mean_diff[c(
    "slot1",
    "slot2",
    main_kpis
)]

summary_table[main_kpis] <- round(
    summary_table[main_kpis],
    3
)

summary_diff[main_kpis] <- round(
    summary_diff[main_kpis],
    3
)

cat("\nSUMMARY TABLE\n")

print(summary_table, row.names = FALSE)

cat("\nPOLICY DIFFERENCES\n")

print(summary_diff, row.names = FALSE)


# ============================================================
# 9. PERFORMANCE INDEX AND SLOT OPTIMISATION
# ============================================================

ranking <- NULL
best_slots <- NULL

if (use_perf_index) {

    ranking <- mean_results

    ranking <- ranking[
        is.finite(ranking$performance_index),
    ]

    ranking <- ranking[
        order(
            ranking$policy,
            -ranking$performance_index
        ),
    ]

    rownames(ranking) <- NULL

    best_slots <- do.call(
        rbind,
        lapply(policies, function(pol) {

            candidates <- subset(
                ranking,
                policy == pol
            )

            if (nrow(candidates) == 0) {
                return(NULL)
            }

            candidates[
                which.max(candidates$performance_index),
            ]
        })
    )

    if (!is.null(best_slots)) {
        rownames(best_slots) <- NULL
    }

    cat("\nPERFORMANCE INDEX RANKING\n")

    print(
        ranking[c(
            "policy",
            "slot1",
            "slot2",
            "performance_index"
        )],
        row.names = FALSE
    )

    cat("\nBEST SLOT LENGTHS FOR EACH POLICY\n")

    print(
        best_slots,
        row.names = FALSE
    )

    write.csv(
        ranking,
        "output/des_performance_ranking.csv",
        row.names = FALSE
    )

    write.csv(
        best_slots,
        "output/des_best_slots.csv",
        row.names = FALSE
    )

} else {

    cat(
        "\nPerformance index not calculated:",
        "weights have not been defined.\n"
    )
}


# ============================================================
# 10. PLOTS
# ============================================================

plot_kpi <- function(kpi, ylab) {

    old <- subset(
        mean_results,
        policy == "policy1"
    )

    new <- subset(
        mean_results,
        policy == "policy2"
    )

    old <- old[order(old$slot1, old$slot2), ]
    new <- new[order(new$slot1, new$slot2), ]

    labels <- paste0(
        old$slot1,
        "/",
        old$slot2
    )

    x <- seq_along(labels)

    values <- c(
        old[[kpi]],
        new[[kpi]]
    )

    values <- values[is.finite(values)]

    if (length(values) == 0) {

        plot.new()

        title(main = ylab)

        text(
            0.5,
            0.5,
            "No finite results"
        )

        return(invisible(NULL))
    }

    ylim <- range(values)

    if (ylim[1] == ylim[2]) {

        margin <- max(
            abs(ylim[1]) * 0.05,
            0.01
        )

        ylim <- ylim + c(-margin, margin)
    }

    plot(
        x,
        old[[kpi]],

        type = "b",
        pch = 16,
        col = "grey40",
        lwd = 2,

        ylim = ylim,
        xaxt = "n",

        xlab = "Slot length Type 1 / Type 2",
        ylab = ylab
    )

    lines(
        x,
        new[[kpi]],

        type = "b",
        pch = 16,
        col = "steelblue4",
        lwd = 2
    )

    axis(
        1,
        at = x,
        labels = labels
    )

    legend(
        "topright",

        legend = c(
            "Old policy",
            "New policy"
        ),

        col = c(
            "grey40",
            "steelblue4"
        ),

        lty = 1,
        pch = 16,
        bty = "n"
    )
}

pdf(
    "output/des_policy_comparison.pdf",
    width = 10,
    height = 12
)

par(mfrow = c(3, 2))

plot_kpi(
    "booking_wait_mean",
    "Booking waiting time (working days)"
)

plot_kpi(
    "scan_wait_mean",
    "On-site waiting time (minutes)"
)

plot_kpi(
    "overtime_mean",
    "Overtime per machine-day (minutes)"
)

plot_kpi(
    "idle_time_mean",
    "Idle time per machine-day (minutes)"
)

plot_kpi(
    "utilisation",
    "Regular-hours utilisation"
)

plot_kpi(
    "backlog",
    "Patients remaining in the system"
)

par(mfrow = c(3, 2))

plot_kpi(
    "booking_wait_1",
    "Type 1 booking waiting time"
)

plot_kpi(
    "booking_wait_2",
    "Type 2 booking waiting time"
)

plot_kpi(
    "scan_wait_1",
    "Type 1 on-site waiting time"
)

plot_kpi(
    "scan_wait_2",
    "Type 2 on-site waiting time"
)

plot_kpi(
    "patients_per_day",
    "Patients per day"
)

plot_kpi(
    "slot_utilisation",
    "Slot utilisation"
)

par(mfrow = c(3, 2))

plot_kpi(
    "overtime_probability",
    "Probability of overtime"
)

plot_kpi(
    "past_cutoff_share",
    paste0(
        "Probability of finishing after ",
        sprintf(
            "%02d:%02d",
            as.integer(cutoff %/% 60),
            as.integer(cutoff %% 60)
        )
    )
)

for (b in bench_days) {

    plot_kpi(
        paste0("share_wait_over_", b, "d"),
        paste0(
            "Share waiting more than ",
            b,
            " working days"
        )
    )
}

if (use_perf_index) {

    plot_kpi(
        "performance_index",
        "Performance index"
    )
}

dev.off()


# ============================================================
# 11. SAVE RESULTS
# ============================================================

write.csv(
    experiment_results,
    "output/des_all_replications.csv",
    row.names = FALSE
)

write.csv(
    mean_results,
    "output/des_mean_results.csv",
    row.names = FALSE
)

write.csv(
    se_results,
    "output/des_standard_errors.csv",
    row.names = FALSE
)

write.csv(
    n_results,
    "output/des_effective_replications.csv",
    row.names = FALSE
)

write.csv(
    lower_results,
    "output/des_ci_lower.csv",
    row.names = FALSE
)

write.csv(
    upper_results,
    "output/des_ci_upper.csv",
    row.names = FALSE
)

write.csv(
    differences,
    "output/des_paired_differences.csv",
    row.names = FALSE
)

write.csv(
    mean_diff,
    "output/des_mean_differences.csv",
    row.names = FALSE
)

write.csv(
    se_diff,
    "output/des_difference_standard_errors.csv",
    row.names = FALSE
)

write.csv(
    n_diff,
    "output/des_difference_effective_replications.csv",
    row.names = FALSE
)

write.csv(
    lower_diff,
    "output/des_difference_ci_lower.csv",
    row.names = FALSE
)

write.csv(
    upper_diff,
    "output/des_difference_ci_upper.csv",
    row.names = FALSE
)

write.csv(
    summary_table,
    "output/des_summary.csv",
    row.names = FALSE
)

write.csv(
    summary_diff,
    "output/des_summary_differences.csv",
    row.names = FALSE
)


# ============================================================
# 12. SAVE COMPLETE R OBJECT
# ============================================================

saveRDS(

    list(

        settings = list(
            seed = 2031,
            n_rep = n_rep,
            n_days = n_days,
            warmup = warmup,
            cooldown = cooldown,
            slots1 = slots1,
            slots2 = slots2,
            policies = policies,
            bench_days = bench_days,
            cutoff = cutoff,
            confidence_level = confidence_level,
            weights = weights
        ),

        grid = grid,

        capacity = capacity,

        replications = experiment_results,

        means = mean_results,
        mcse = se_results,
        effective_n = n_results,

        lower = lower_results,
        upper = upper_results,

        differences = differences,

        mean_diff = mean_diff,
        se_diff = se_diff,
        effective_n_diff = n_diff,

        lower_diff = lower_diff,
        upper_diff = upper_diff,

        summary = summary_table,
        summary_diff = summary_diff,

        ranking = ranking,
        best_slots = best_slots
    ),

    "output/des_results.rds"
)

cat("\nSIMULATION COMPLETED\n")

cat("All results saved in the output folder.\n")