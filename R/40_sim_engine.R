
# ============================================================
# 1. INPUTS
# ============================================================

DAY <- 540 #minutes, from 8:00 to 17:00 
CLOCK_DAY <- 1440 #minutes, from 0:00 to 24:00 (scans can take longer than 17:00)

type1_inputs <- readRDS("output/type1.rds")$inputs
type2_inputs <- readRDS("output/type2.rds")$inputs

inputs <- list(
    gap = list(type1_inputs$gap1, type2_inputs$gap2),
    dur = list(type1_inputs$dur1, type2_inputs$dur2)
) #time between calls and scan durations for each patient type


# ============================================================
# 2. TIME CONVERSION
# ============================================================

to_clock <- function(t) {
    floor(t / DAY) * CLOCK_DAY + t %% DAY
}

to_working_time <- function(t) {
    floor(t / CLOCK_DAY) * DAY +
        pmin(t %% CLOCK_DAY, DAY)
} #during the day, time is capped at 17:00 (540 minutes)


# ============================================================
# 3. GENERATE PATIENTS
# ============================================================

generate_patients <- function(n_days, inputs) {
    patient_type <- integer(0)
    call_time <- numeric(0)
    duration <- numeric(0)
    #For each patient type, generate call times and durations until the end of the simulation horizon
    for (k in 1:2) {
        t <- 0
        repeat {
            t <- t + inputs$gap[[k]](1)

            if (t >= n_days * DAY) {
                break
            }

            d <- inputs$dur[[k]](1)
            while (d <= 0) {
                d <- inputs$dur[[k]](1)
            }

            patient_type <- c(patient_type, k)
            call_time <- c(call_time, to_clock(t))
            duration <- c(duration, d)
        }
    }
    #Sort patients by call time
    idx <- order(call_time)
    return(list(
        type = patient_type[idx],
        call_time = call_time[idx],
        duration = duration[idx]
    ))
}

#We will use same sample of patients for both simultations.

# ============================================================
# 4. INITIALISATION
# ============================================================

initialise <- function(patients, n_days, slots) {

    N <- length(patients$type)

    state <- list(
        #Fixed and known information
        N = N,
        slots = slots,
        type = patients$type,
        call_time = patients$call_time,
        duration = patients$duration,

        #Vectors of information for patient i
        machine = rep(NA_integer_, N), #assigened machine for patient i
        slot = rep(NA_real_, N), #reserved time slot for patient i
        planned_start = rep(NA_real_, N), #planned start time for patient i
        planned_end = rep(NA_real_, N), #planned end time for patient i

        actual_start = rep(NA_real_, N), #actual start time for patient i
        actual_end = rep(NA_real_, N), #actual end time for patient i

        status = rep("not_called", N), #they are either not_called (stating point), booked, waiting, in_scan, completed

        next_event_time = patients$call_time,
        next_event_type = rep("call", N),
        
        #Information about the machines
        machine_busy = c(FALSE, FALSE),
        machine_patient = c(NA_integer_, NA_integer_),
        machine_free_time = c(0, 0),
        #state$queues[[1]] indices of patients waiting for machine 1, state$queues[[2]] indices of patients waiting for machine 2
        queues = list(integer(0), integer(0)),
        
        #This matrix keeps track of the next available time for each machine on each day. The first row corresponds to machine 1, and the second row corresponds to machine 2. Each column corresponds to a day, and the value in each cell represents the next available time for that machine on that day.
        calendar = matrix(
            0,
            nrow = 2,
            ncol = n_days + 30
        )
    )

    return(state)
}


# ============================================================
# 5. CALL EVENT
# ============================================================

call <- function(pol, T, i, state) {

    k <- state$type[i]
    s <- state$slots[k]

    if (pol == "policy1") {
        allowed_machines <- k
    } else if (pol == "policy2") {
        allowed_machines <- c(1, 2)
    }
    # A patient can be scheduled on the first available day after their call time.
    day <- floor(T / CLOCK_DAY) + 2
    #Search for next available slot for the patient on the allowed machines, starting from the day after their call time.
    repeat {
        if (day > ncol(state$calendar)) {
            state$calendar <- cbind(
                state$calendar,
                matrix(0, nrow = 2, ncol = 30)
            )
        }
        available <- state$calendar[allowed_machines, day]

        idx <- which.min(available)

        m <- allowed_machines[idx]
        start <- available[idx]
        #The patient can be scheduled if the start time plus the required slot duration does not exceed the end of the working day (DAY). If it does exceed, we move to the next day and check again.
        if (start + s <= DAY) {

            appointment <- (day - 1) * CLOCK_DAY + start

            state$machine[i] <- m
            state$slot[i] <- s

            state$planned_start[i] <- appointment
            state$planned_end[i] <- appointment + s

            state$calendar[m, day] <- start + s

            state$status[i] <- "booked"

            state$next_event_time[i] <- appointment
            state$next_event_type[i] <- "scan_start"

            break

        } else {

            day <- day + 1
        }
    }
    return(state)
}


# ============================================================
# 6. SCAN START EVENT
# ============================================================

scan_start <- function(T, i, state) {

    m <- state$machine[i]

    if (state$machine_busy[m]) {
        state$queues[[m]] <- c(state$queues[[m]], i)
        state$status[i] <- "waiting"
        state$next_event_time[i] <- Inf
        state$next_event_type[i] <- "waiting"

    } else {
        d <- state$duration[i]
        state$machine_busy[m] <- TRUE
        state$machine_patient[m] <- i
        state$machine_free_time[m] <- T + d
        state$actual_start[i] <- T
        state$status[i] <- "in_scan"
        state$next_event_time[i] <- T + d
        state$next_event_type[i] <- "scan_end"
    }
    return(state)
}


# ============================================================
# 7. SCAN END EVENT
# ============================================================

scan_end <- function(T, i, state) {

    m <- state$machine[i]

    state$actual_end[i] <- T
    state$status[i] <- "completed"

    state$machine_busy[m] <- FALSE
    state$machine_patient[m] <- NA_integer_
    state$machine_free_time[m] <- T

    state$next_event_time[i] <- Inf
    state$next_event_type[i] <- "completed"

    if (length(state$queues[[m]]) > 0) {

        j <- state$queues[[m]][1]

        state$queues[[m]] <- state$queues[[m]][-1]
        #The moment a scan ends, the next patient in the queue for that machine is scheduled to start their scan immediately.
        state <- scan_start(T, j, state)
    }
    return(state)
}


# ============================================================
# 8. SELECT NEXT EVENT
# ============================================================

select_event <- function(state) {

    T <- min(state$next_event_time)

    if (!is.finite(T)) {
        return(NA_integer_)
    }

    candidates <- which(state$next_event_time == T)
    #If multiple events are scheduled to occur at the same time, we prioritize them in the following order: scan_end, scan_start, and call. This ensures that if a scan ends and a new scan is scheduled to start at the same time, the scan_end event is processed first, allowing the next patient in the queue to start their scan immediately.
    priority <- match(
        state$next_event_type[candidates],
        c("scan_end", "scan_start", "call")
    )

    i <- candidates[which.min(priority)]

    return(i)
}


# ============================================================
# 9. MAIN SIMULATION
# ============================================================

simulate <- function(pol, patients, n_days, slots) {
    #old <- simulate("policy1",patients,100,c(30, 45)) example 
    stopifnot(
        pol %in% c("policy1", "policy2"),
        length(slots) == 2,
        all(slots > 0),
        all(slots <= DAY),
        length(patients$type) > 0
    )
    #Initialisation
    T <- 0
    state <- initialise(patients, n_days, slots)
    #Simulate while there exists at least one event that has not been processed (i.e., its next_event_time is finite). The simulation continues until all events have been processed, and all patients have completed their scans.
    while (any(is.finite(state$next_event_time))) {
        i <- select_event(state)
        #Update simulation clock to the time of the next event
        T <- state$next_event_time[i]
        event <- state$next_event_type[i]

        if (event == "call") {
            state <- call(pol, T, i, state)
        } else if (event == "scan_start") {
            state <- scan_start(T, i, state)
        } else if (event == "scan_end") {
            state <- scan_end(T, i, state)
        }
    }

    stopifnot(all(state$status == "completed"))

    return(state)
}


# ============================================================
# 10. PATIENT RESULTS
# ============================================================

get_patients <- function(state) {

    data.frame(
        id = seq_len(state$N),
        type = state$type,
        machine = state$machine,

        call_day = floor(state$call_time / CLOCK_DAY) + 1,
        call_time = state$call_time,
        appointment_day = floor(
            state$planned_start / CLOCK_DAY
        ) + 1,

        duration = state$duration,
        slot = state$slot,
        planned_start = state$planned_start,
        planned_end = state$planned_end,
        actual_start = state$actual_start,
        actual_end = state$actual_end,
        booking_wait = (
            to_working_time(state$planned_start) -
            to_working_time(state$call_time)
        ) / DAY,
        scan_wait = state$actual_start -
                    state$planned_start,
        
        #Overrun is the amount of time by which the actual scan duration exceeds the reserved slot duration. If the actual scan duration is less than or equal to the reserved slot duration, overrun is 0.
        overrun = pmax(
            state$duration - state$slot, 0
        ),

        status = state$status
    )
}


# ============================================================
# 11. PERFORMANCE MEASURES
# ============================================================

calculate_kpis <- function(state, n_days, #bench_days, this way we calculate the percentage of patients waiting more than 2,4,10 days
                           warmup = 0, cooldown = 0, bench_days = c(2, 4, 10),cutoff = 20 * 60){

    stopifnot(warmup + cooldown < n_days)

    days <- seq.int(warmup + 1, n_days - cooldown)

    appointment_day <- floor(
        state$planned_start / CLOCK_DAY
    ) + 1

    selected <- appointment_day %in% days

    booking_wait <- (
        to_working_time(state$planned_start) -
        to_working_time(state$call_time)
    ) / DAY

    scan_wait <- state$actual_start -
                 state$planned_start

    overtime <- matrix(0, 2, length(days))
    busy_time <- matrix(0, 2, length(days))
    regular_busy <- matrix(0, 2, length(days))
    reserved_time <- matrix(0, 2, length(days))
    idle_time <- matrix(0, 2, length(days))
    unused_slot <- matrix(0, 2, length(days))
    overrun <- matrix(0, 2, length(days))
    past_cutoff <- matrix(FALSE, 2, length(days))

    stopifnot(all(
        state$actual_end <= appointment_day * CLOCK_DAY
    ))

    for (j in seq_along(days)) {

        day <- days[j]

        opening <- (day - 1) * CLOCK_DAY
        closing <- opening + DAY

        for (m in 1:2) {

            idx <- which(
                state$machine == m &
                appointment_day == day
            )

            if (length(idx) > 0) {

                overtime[m, j] <- max(
                    0,
                    max(state$actual_end[idx]) - closing
                )

                busy_time[m, j] <- sum(
                    state$duration[idx]
                )

                reserved_time[m, j] <- sum(
                    state$slot[idx]
                )

                regular_busy[m, j] <- sum(
                    pmax(
                        0,
                        pmin(state$actual_end[idx], closing) -
                        pmax(state$actual_start[idx], opening)
                    )
                )

                unused_slot[m, j] <- sum(
                    pmax(
                        state$slot[idx] - state$duration[idx],
                        0
                    )
                )

                overrun[m, j] <- sum(
                    pmax(
                        state$duration[idx] - state$slot[idx],
                        0
                    )
                )

                past_cutoff[m, j] <- any(
                    state$actual_end[idx] > opening + cutoff - 480
                )
            }

            idle_time[m, j] <- DAY - regular_busy[m, j]
        }
    }

    horizon <- (n_days - cooldown - 1) * CLOCK_DAY + DAY

    safe_mean <- function(x) {
        if (length(x) > 0) mean(x) else NA_real_
    }

    safe_max <- function(x) {
        if (length(x) > 0) max(x) else NA_real_
    }

    bench_kpis <- setNames(
        sapply(bench_days, function(x) {
            safe_mean(booking_wait[selected] > x)
        }),
        paste0("share_wait_over_", bench_days, "d")
    )
    return(c(

        patients_per_day =
            sum(selected) / length(days),

        patients_per_day_1 =
            sum(selected & state$type == 1) / length(days),

        patients_per_day_2 =
            sum(selected & state$type == 2) / length(days),

        booking_wait_mean =
            safe_mean(booking_wait[selected]),

        booking_wait_1 =
            safe_mean(booking_wait[selected & state$type == 1]),

        booking_wait_2 =
            safe_mean(booking_wait[selected & state$type == 2]),

        booking_wait_max =
            safe_max(booking_wait[selected]),

        util_team =
             1 - (sum(unused_slot) - sum(overtime)) / sum(reserved_time),

        booking_wait_max_1 =
            safe_max(booking_wait[selected & state$type == 1]),

        booking_wait_max_2 =
            safe_max(booking_wait[selected & state$type == 2]),

        scan_wait_mean =
            safe_mean(scan_wait[selected]),

        scan_wait_1 =
            safe_mean(scan_wait[selected & state$type == 1]),

        scan_wait_2 =
            safe_mean(scan_wait[selected & state$type == 2]),

        scan_wait_max =
            safe_max(scan_wait[selected]),

        scan_wait_max_1 =
            safe_max(scan_wait[selected & state$type == 1]),

        scan_wait_max_2 =
            safe_max(scan_wait[selected & state$type == 2]),

        overtime_mean =
            mean(overtime),

        overtime_probability =
            mean(overtime > 0),

        past_cutoff_share =
             mean(past_cutoff),

        idle_time_mean =
            mean(idle_time),

        unused_slot_mean =
            mean(unused_slot),

        overrun_mean =
            mean(overrun),

        utilisation =
            sum(regular_busy) / (2 * length(days) * DAY),

        slot_utilisation =
            if (sum(reserved_time) > 0) {
                sum(busy_time) / sum(reserved_time)
            } else {
                NA_real_
            },

        backlog =
            sum(
                state$call_time < horizon &
                state$actual_end > horizon
            ),

        bench_kpis

        ))
}


# ============================================================
# 12. VALIDATE SIMULATION
# ============================================================

validate_simulation <- function(state, pol) {

    stopifnot(

        all(state$status == "completed"),

        all(state$actual_start >= state$planned_start),

        all(state$actual_end >= state$actual_start),

        all(
            abs(
                state$actual_end -
                state$actual_start -
                state$duration
            ) < 1e-8
        ),

        all(
            floor(state$planned_start / CLOCK_DAY) >
            floor(state$call_time / CLOCK_DAY)
        ),

        all(
            state$planned_start %% CLOCK_DAY +
            state$slot <= DAY
        )
    )

    if (pol == "policy1") {
        stopifnot(all(state$machine == state$type))
    }

    for (m in 1:2) {

        idx <- which(state$machine == m)

        idx <- idx[order(state$actual_start[idx])]

        if (length(idx) > 1) {

            stopifnot(all(
                state$actual_start[idx[-1]] >=
                state$actual_end[idx[-length(idx)]] - 1e-8
            ))
        }
    }

    return(TRUE)
}

# ============================================================
# 13. PERFORMANCE INDEX
# ============================================================

perf_index <- function(kpis, weights) {

    stopifnot(
        !is.null(names(weights)),
        all(names(weights) %in% names(kpis)),
        all(is.finite(weights))
    )

    return(sum(weights * kpis[names(weights)]))
}