library(Rcpp)

# The ONE place the C++ path is set. The parent and the PSOCK workers both use
# it, so they can never end up on different versions of the simulation.
CPP_PATH <- "~/Downloads/rl_core-4.cpp"
sourceCpp(CPP_PATH)

output_dir <- file.path("~/Documents/NTU/Projects/Individual_Rt/Manuscript",
                        "royal society interface/revisions/output_unnormalized")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
message("writing to ", output_dir)

# ---- Output and instrumentation ---------------------------------------------
# What each file is for:
#   metrics_<i>.csv        one row: MAE, percent error, AUC-ROC. All the tables
#                          and the percent-error figure are built from these.
#   daily_Rt_CI_<i>.csv    <= sim_days rows: R_t, true R_t, bootstrap CI.
#                          Needed for the per-simulation R_t figures.
#   simulation_<i>.csv     10,000 rows, one per individual. Only needed to
#                          recompute individual-level metrics or for archiving.
#   transmission_tree_<i>  who infected whom. Not used by any analysis script.
#   bootstrap_results_<i>  every bootstrap draw: up to sim_days x n_bootstraps
#                          rows (~5 MB/job, ~100 GB over the grid). The
#                          percentiles are already in daily_Rt_CI.
WRITE_METRICS         <- TRUE
WRITE_DAILY_RT        <- TRUE
WRITE_SIMULATION      <- FALSE
WRITE_TREE            <- FALSE
WRITE_BOOTSTRAP_DRAWS <- FALSE

SKIP_EXISTING <- TRUE    # resume: skip jobs whose metrics file already exists
TIME_PHASES   <- FALSE   # TRUE prints a per-phase timing breakdown

# AUC-ROC by the rank identity (ties handled as average ranks)
auc_roc <- function(label, score) {
  pos <- sum(label); neg <- length(label) - pos
  if (pos == 0 || neg == 0) return(NA_real_)
  r <- rank(score, ties.method = "average")
  (sum(r[label]) - pos * (pos + 1) / 2) / (pos * neg)
}

# data.table::fwrite is 10-50x faster than write.csv for numeric frames
.write <- if (requireNamespace("data.table", quietly = TRUE)) {
  function(x, f) data.table::fwrite(x, f)
} else {
  function(x, f) write.csv(x, f, row.names = FALSE)
}

.phase <- local({
  t0 <- NULL
  function(reset = FALSE) {
    now <- proc.time()[["elapsed"]]
    if (reset || is.null(t0)) { t0 <<- now; return(0) }
    d <- now - t0; t0 <<- now; d
  }
})

sim_func <- function(job, output_directory, n_bootstraps = 1000) {
  
  kernel <- job$kernel; sim_index <- job$sim_index
  spec   <- KERNELS[[kernel]]
  scen   <- scenario_for(sim_index)
  temps  <- get_temperature(job$temp_src, sim_days)
  sim_gt <- gt_model(scen$sim_gt, job$gt_max, temps)
  inf_gt <- gt_model(scen$inf_gt, job$gt_max, temps)
  g_fun  <- h_fun(spec$kind, job$d_max, job$g_amp)
  phi    <- spec$phi
  tm     <- c()
  
  if ((sim_gt$temp_dependent || inf_gt$temp_dependent) && job$gt_max > nrow(gt))
    stop("gt has ", nrow(gt), " rows but gt_max is ", job$gt_max,
         "; extend the generation time table before using this cutoff")
  
  set.seed(base_seed + 1e6 * match(kernel, names(KERNELS)) +
             1e3 * match(job$tag, unique(all_tags)) + sim_index)
  .phase(reset = TRUE)
  
  # ---- Residential locations ------------------------------------------------
  if (exists("point_pool") && !is.null(point_pool)) {
    coords <- point_pool[sample.int(nrow(point_pool), total_cases), , drop = FALSE]
  } else {
    lon_min <- 103.70; lon_max <- 104.03
    lat_min <- 1.23;   lat_max <- 1.47
    generate_weighted_points <- function(n) {
      lon <- rtruncnorm(n, a = lon_min, b = lon_max, mean = (lon_min + lon_max) / 2,
                        sd = (lon_max - lon_min) / 6)
      lat <- rtruncnorm(n, a = lat_min, b = lat_max, mean = (lat_min + lat_max) / 2,
                        sd = (lat_max - lat_min) / 6)
      st_as_sf(data.frame(Longitude = lon, Latitude = lat),
               coords = c("Longitude", "Latitude"), crs = 4326)
    }
    valid_points <- NULL
    while (is.null(valid_points) || nrow(valid_points) < total_cases) {
      new_pts <- generate_weighted_points(2 * total_cases) %>%
        st_filter(singapore_sf, .predicate = st_within)
      valid_points <- if (is.null(valid_points)) new_pts else rbind(valid_points, new_pts)
    }
    coords <- st_coordinates(valid_points %>% slice_sample(n = total_cases))[, 1:2]
  }
  colnames(coords) <- c("Longitude", "Latitude")
  xy <- to_meters(coords[, 1], coords[, 2])
  tm["locations"] <- .phase()
  
  if (spec$mobility) {
    day <- draw_daytime(coords[, 1], coords[, 2])
    xy_day <- to_meters(day$coords[, 1], day$coords[, 2])
    tm["daytime"] <- .phase()
  }
  
  build_pairs <- function(rows, mobility_kernel = spec$mobility) {
    if (mobility_kernel) {
      build_mobility_pairs_cpp(xy[rows, 1], xy[rows, 2], xy_day[rows, 1], xy_day[rows, 2],
                               phi = phi, kernel_kind = spec$kind, amp = job$g_amp,
                               scale = G_SCALE, dmax = job$d_max)
    } else {
      p <- build_pairs_cpp(xy[rows, 1], xy[rows, 2], job$d_max)
      list(ptr = p$ptr, nbr = p$nbr, g = g_fun(p$dist))
    }
  }
  
  # ---- Simulation ------------------------------------------------------------
  pr <- build_pairs(seq_len(total_cases))
  tm["pairs_all"] <- .phase()
  sim <- simulate_epidemic_cpp(
    n = total_cases, sim_days = sim_days, ptr = pr$ptr, nbr = pr$nbr, g = pr$g,
    gt = sim_gt$tab, temp_col = sim_gt$col(1:sim_days),
    index_case = sample.int(total_cases, 1) - 1L,
    gt_min = sim_gt$min, gt_max = sim_gt$max,
    # Eq (5) weights used directly as per-pair probabilities. Stated explicitly
    # so that pointing CPP_PATH at an older file fails loudly rather than
    # quietly reverting to the per-infector normalisation.
    normalize_by_infector = FALSE)
  rm(pr)
  tm["simulate"] <- .phase()
  
  sim_data <- data.frame(coords) %>%
    mutate(ID = 1:total_cases, InfectionTime = sim$infection_time, R_obs = sim$R_obs) %>%
    dplyr::select(ID, everything())
  if (spec$mobility) {
    sim_data$Day_Longitude <- day$coords[, 1]; sim_data$Day_Latitude <- day$coords[, 2]
    sim_data$HomeArea <- day$home_area;        sim_data$DayArea <- day$day_area
  }
  
  # ---- Estimation + bootstrap ---------------------------------------------------
  case_rows <- which(!is.na(sim_data$InfectionTime))
  onset <- as.integer(sim_data$InfectionTime[case_rows])
  run_est <- function(pr) estimate_R_cpp(
    onset = onset, ptr = pr$ptr, nbr = pr$nbr, g = pr$g,
    gt = inf_gt$tab, temp_col = inf_gt$col(onset),
    gt_min = inf_gt$min, gt_max = inf_gt$max,
    n_boot = n_bootstraps, max_day = sim_days)
  
  est <- run_est(build_pairs(case_rows))
  tm["estimate"] <- .phase()
  est_home <- if (spec$mobility) run_est(build_pairs(case_rows, FALSE)) else NULL
  if (spec$mobility) tm["estimate_home"] <- .phase()
  
  sim_data$R_estim <- 0; sim_data$var_Rl <- 0
  sim_data$R_estim[case_rows] <- est$R_estim
  sim_data$var_Rl[case_rows]  <- est$var_Rl
  if (!is.null(est_home)) {
    sim_data$R_estim_home <- 0
    sim_data$R_estim_home[case_rows] <- est_home$R_estim
  }
  sim_data <- sim_data %>%
    mutate(Temperature = temps[InfectionTime], Kernel = kernel, Scenario = scen$label,
           Tag = job$tag)
  cases <- sim_data[case_rows, ]
  
  daily_theoretical_var <- cases %>%
    group_by(InfectionTime) %>%
    summarise(R_t_est = mean(R_estim), var_Rt_theoretical = sum(var_Rl) / n()^2,
              n_infectors = n(), .groups = "drop")
  
  # Percentiles straight from the bootstrap matrix: no long data frame needed
  boot_ci <- function(e, suffix) {
    q <- t(apply(e$boot_Rt, 1, function(r) {
      r <- r[!is.na(r)]
      if (!length(r)) c(NA_real_, NA_real_, 0) else
        c(quantile(r, 0.025), quantile(r, 0.975), length(r))
    }))
    d <- data.frame(InfectionTime = seq_len(nrow(q)), q[, 1], q[, 2], q[, 3])
    names(d) <- c("InfectionTime", paste0("R_t_lower", suffix),
                  paste0("R_t_upper", suffix), paste0("n_boot", suffix))
    d[d[[4]] > 0, , drop = FALSE]
  }
  boot_long <- function(e) {
    keep <- !is.na(e$boot_Rt)
    data.frame(InfectionTime = row(e$boot_Rt)[keep], R_t = e$boot_Rt[keep],
               N_t = e$boot_Nt[keep], Bootstrap = col(e$boot_Rt)[keep])
  }
  
  daily_Rt <- cases %>%
    group_by(InfectionTime) %>%
    summarise(R_t = mean(R_estim), N_t = n(), R_obs_t = mean(R_obs), .groups = "drop") %>%
    left_join(boot_ci(est, ""), by = "InfectionTime")
  
  out <- file.path(output_directory, kernel, job$tag)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  
  if (!is.null(est_home)) {
    daily_Rt <- daily_Rt %>%
      left_join(cases %>% group_by(InfectionTime) %>%
                  summarise(R_t_home = mean(R_estim_home), .groups = "drop"),
                by = "InfectionTime") %>%
      left_join(boot_ci(est_home, "_home"), by = "InfectionTime")
    if (WRITE_BOOTSTRAP_DRAWS)
      .write(boot_long(est_home),
             file.path(out, paste0("bootstrap_results_home_", sim_index, ".csv")))
  }
  daily_Rt <- daily_Rt %>%
    mutate(Kernel = kernel, Scenario = scen$label, Tag = job$tag, Sim = sim_index)
  tm["summarise"] <- .phase()
  
  # ---- Per-simulation metrics (computed here, so the 10,000-row file is
  # ---- not needed downstream) ----------------------------------------------
  mean_R_obs <- mean(cases$R_obs)
  metrics <- data.frame(
    Kernel = kernel, Tag = job$tag, Sim = sim_index, Scenario = scen$label,
    Simulation = scen$sim_gt, Inference = scen$inf_gt,
    DistanceCutoff_m = job$d_max, MaxGenTime_days = job$gt_max,
    Amplitude = job$g_amp,
    Temperature = ifelse(job$temp_src == "KH", "Kaohsiung", "Singapore"),
    phi = phi, n_cases = length(case_rows), mean_R_obs = mean_R_obs,
    mae_Rl = mean(abs(cases$R_obs - round(cases$R_estim))),
    auc    = auc_roc(cases$R_obs > 0, cases$R_estim),
    mae_Rt = mean(abs(daily_Rt$R_t - daily_Rt$R_obs_t)),
    stringsAsFactors = FALSE)
  metrics$pct_Rl <- 100 * metrics$mae_Rl / mean_R_obs
  metrics$pct_Rt <- 100 * metrics$mae_Rt / mean(daily_Rt$R_obs_t)
  if (!is.null(est_home)) {
    metrics$mae_Rl_home <- mean(abs(cases$R_obs - round(cases$R_estim_home)))
    metrics$pct_Rl_home <- 100 * metrics$mae_Rl_home / mean_R_obs
    metrics$auc_home    <- auc_roc(cases$R_obs > 0, cases$R_estim_home)
    metrics$mae_Rt_home <- mean(abs(daily_Rt$R_t_home - daily_Rt$R_obs_t))
    metrics$pct_Rt_home <- 100 * metrics$mae_Rt_home / mean(daily_Rt$R_obs_t)
  }
  
  if (WRITE_BOOTSTRAP_DRAWS)
    .write(boot_long(est), file.path(out, paste0("bootstrap_results_", sim_index, ".csv")))
  if (WRITE_DAILY_RT)
    .write(daily_Rt, file.path(out, paste0("daily_Rt_CI_", sim_index, ".csv")))
  if (WRITE_SIMULATION)
    .write(sim_data, file.path(out, paste0("simulation_", sim_index, ".csv")))
  if (WRITE_TREE)
    .write(sim$tree, file.path(out, paste0("transmission_tree_", sim_index, ".csv")))
  if (WRITE_METRICS)
    .write(metrics, file.path(out, paste0("metrics_", sim_index, ".csv")))
  tm["write"] <- .phase()
  
  if (TIME_PHASES)
    message(sprintf("%-9s %-18s sim %-4d  %5d cases | %s | total %.1fs",
                    kernel, job$tag, sim_index, length(case_rows),
                    paste(sprintf("%s %.2f", names(tm), tm), collapse = "  "), sum(tm)))
  
  # The parent accumulates one of these per job, so keep it small unless asked:
  # daily_Rt is already on disk in daily_Rt_CI_<i>.csv
  if (isTRUE(RETURN_FULL))
    list(metrics = metrics, timings = tm, daily_Rt = daily_Rt,
         daily_theoretical_var = daily_theoretical_var)
  else
    list(metrics = metrics, timings = tm)
}

# -----------------------------------------------------------------------------
# Runner
# -----------------------------------------------------------------------------
SMOKE_TEST  <- FALSE
RETURN_FULL <- FALSE   # TRUE also keeps daily_Rt in memory for every job
PROGRESS_EVERY <- 100

# Forked parallelism (mclapply) is unsafe in the RStudio *console*: the session
# is multithreaded, and a fork can inherit a lock held by a thread that does not
# exist in the child, which deadlocks silently. A socket cluster starts fresh
# processes instead, so it is safe there. "auto" picks psock in the RStudio
# console and fork everywhere else.
PARALLEL_BACKEND <- "auto"          # "auto" | "psock" | "fork"
# Shared Rcpp cache: the parent compiles once and the workers get a cache hit,
# instead of ten workers each running the compiler.
CPP_CACHE <- normalizePath("./.rcpp_cache", mustWork = FALSE)
PSOCK_LOG <- "psock_workers.log"    # worker output; PSOCK discards it otherwise
PSOCK_TIMEOUT <- 120                # seconds to wait for workers to connect

in_rstudio_console <- Sys.getenv("RSTUDIO") == "1" && !nzchar(Sys.getenv("RSTUDIO_TERM"))
backend <- if (PARALLEL_BACKEND == "auto") {
  if (in_rstudio_console) "psock" else "fork"
} else PARALLEL_BACKEND

fmt_hms <- function(sec) {
  if (!is.finite(sec)) return("--:--:--")
  sec <- round(sec)
  sprintf("%02d:%02d:%02d", sec %/% 3600, (sec %% 3600) %/% 60, sec %% 60)
}

jobs <- build_jobs()
all_tags <- sort(unique(jobs$tag))          # used by the per-job seed
if (SMOKE_TEST) {
  jobs <- jobs[jobs$sim_index %in% c(1, 101, 201, 301, 401, 501), , drop = FALSE]
  jobs <- jobs[jobs$tag == param_tag(BASELINE), , drop = FALSE]
}
cat(sprintf("output_dir: %s\n", normalizePath(output_dir, mustWork = FALSE)))
cat(sprintf("grid: %d jobs%s\n", nrow(jobs),
            if (SMOKE_TEST) "  (SMOKE_TEST is TRUE - only the baseline tag)" else ""))
if (SKIP_EXISTING) {
  done_already <- file.exists(file.path(output_dir, jobs$kernel, jobs$tag,
                                        paste0("metrics_", jobs$sim_index, ".csv")))
  if (any(done_already))
    cat(sprintf("skipping %d of %d jobs that already have a metrics file\n",
                sum(done_already), nrow(jobs)))
  jobs <- jobs[!done_already, , drop = FALSE]
  if (!nrow(jobs))
    cat("nothing left to run. Set SMOKE_TEST <- FALSE for the full grid, or\n",
        "SKIP_EXISTING <- FALSE to redo jobs that already have output.\n", sep = "")
}
cat(sprintf("%d jobs to run across %d parameter settings\n", nrow(jobs),
            length(unique(paste(jobs$kernel, jobs$tag)))))
flush.console()

# Failures come back as values, so they survive either backend
run_one <- function(j) {
  job <- as.list(jobs[j, ])
  tryCatch(sim_func(job, output_dir, n_bootstraps),
           error = function(e)
             list(failed = TRUE,
                  id = paste(job$kernel, job$tag, job$sim_index, sep = "/"),
                  msg = conditionMessage(e)))
}

n_jobs <- nrow(jobs)
all_results <- vector("list", n_jobs)

if (n_jobs) {
  cl <- NULL
  if (backend == "psock") {
    dir.create(CPP_CACHE, showWarnings = FALSE, recursive = TRUE)
    cat("  [1/4] compiling the C++ once in this session ...\n"); flush.console()
    Rcpp::sourceCpp(CPP_PATH, cacheDir = CPP_CACHE)
    
    cat(sprintf("  [2/4] starting %d workers (log: %s) ...\n", n_cores, PSOCK_LOG))
    flush.console()
    cl <- if (requireNamespace("parallelly", quietly = TRUE)) {
      # parallelly handles the host/port problems that make makePSOCKcluster
      # hang on macOS
      parallelly::makeClusterPSOCK(n_cores, outfile = PSOCK_LOG,
                                   connectTimeout = PSOCK_TIMEOUT)
    } else {
      parallel::makePSOCKcluster(n_cores, outfile = PSOCK_LOG,
                                 setup_timeout = PSOCK_TIMEOUT)
    }
    # Everything the parent has built, handed to the workers rather than rebuilt:
    # gt, point_pool, the mobility pools, every function and global. The cluster
    # object and any open connection must not be serialised to the workers.
    # all.names = TRUE matters: ls() hides dot-prefixed objects, so .phase and
    # .write would silently not be exported
    export_vars <- setdiff(ls(envir = globalenv(), all.names = TRUE),
                           c("cl", "all_results", ".Random.seed"))
    export_vars <- Filter(function(v) {
      o <- get(v, envir = globalenv())
      !inherits(o, "cluster") && !inherits(o, "connection")
    }, export_vars)
    cat(sprintf("  [3/4] exporting %d objects (%.0f MB) ...\n", length(export_vars),
                sum(vapply(export_vars, function(v)
                  as.numeric(object.size(get(v, envir = globalenv()))),
                  numeric(1))) / 1e6)); flush.console()
    parallel::clusterExport(cl, varlist = export_vars, envir = globalenv())
    
    cat("  [4/4] loading packages and cached C++ in the workers ...\n"); flush.console()
    chk <- parallel::clusterEvalQ(cl, {
      suppressPackageStartupMessages({
        library(Rcpp); library(sf); library(dplyr); library(truncnorm); library(R0)
      })
      Rcpp::sourceCpp(CPP_PATH, cacheDir = CPP_CACHE)
      exists("estimate_R_cpp")
    })
    if (!all(unlist(chk)))
      stop("the C++ functions are not available in every worker; see ", PSOCK_LOG)
    cat("  workers ready\n"); flush.console()
  }
  
  chunk <- max(n_cores, PROGRESS_EVERY)
  chunks <- split(seq_len(n_jobs), ceiling(seq_len(n_jobs) / chunk))
  t0 <- proc.time()[["elapsed"]]
  done <- 0L
  cat(sprintf("Running %d jobs on %d cores (%s), progress every %d\n",
              n_jobs, n_cores, backend, chunk)); flush.console()
  
  for (ci in seq_along(chunks)) {
    idx <- chunks[[ci]]
    all_results[idx] <- if (backend == "psock")
      parallel::parLapplyLB(cl, idx, run_one)
    else
      mclapply(idx, run_one, mc.cores = n_cores, mc.preschedule = FALSE)
    
    done <- done + length(idx)
    el <- proc.time()[["elapsed"]] - t0
    rate <- done / el
    bad <- vapply(all_results[seq_len(done)],
                  function(r) isTRUE(r$failed) || is.null(r), logical(1))
    cat(sprintf("[%s] %6d/%d (%5.1f%%)  %5.1f jobs/min  elapsed %s  eta %s  failed %d\n",
                format(Sys.time(), "%H:%M:%S"), done, n_jobs, 100 * done / n_jobs,
                60 * rate, fmt_hms(el), fmt_hms((n_jobs - done) / rate), sum(bad)))
    flush.console()
  }
  cat(sprintf("Done in %s\n", fmt_hms(proc.time()[["elapsed"]] - t0)))
  if (!is.null(cl)) parallel::stopCluster(cl)
}

