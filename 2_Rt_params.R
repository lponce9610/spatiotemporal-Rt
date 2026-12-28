# ---- Temperature series -----------------------------------------------------
Temperature_SG <- read.csv("~/Documents/NTU/Projects/sg_temp_2019.csv")$Mean.Temperature...C.

load_temperature <- function(source) {
  if (source == "SG") return(Temperature_SG)
  if (source == "KH") {
    Climate_df <- read.csv("~/Downloads/Kaohsiung_temp_2019.csv")
    return(as.numeric(Climate_df$temp[order(as.Date(Climate_df$datetime))]))
  }
  stop("unknown temperature source: ", source)
}

temperature_cache <- new.env(parent = emptyenv())
get_temperature <- function(source, sim_days) {
  key <- source
  if (is.null(temperature_cache[[key]])) {
    tv <- load_temperature(source)
    if (length(tv) < sim_days) {
      # A 365-day series with sim_days = 366 is normal (2019 was not a leap
      # year). Pad with NA: days with no temperature get no valid generation
      # time, so no transmission is simulated on them.
      warning(source, " temperature series has ", length(tv), " days but sim_days is ",
              sim_days, "; padding the last ", sim_days - length(tv),
              " day(s) with NA (no transmission on those days)", call. = FALSE)
      tv <- c(tv, rep(NA_real_, sim_days - length(tv)))
    }
    temperature_cache[[key]] <- tv
  }
  temperature_cache[[key]]
}

# ---- Mapping a temperature to a column of gt --------------------------------
# "step":    column = round((T - GT_TEMP_MIN) / GT_TEMP_STEP) + 1   <- gt columns
#            step by 0.1 C from GT_TEMP_MIN; temperatures outside the tabulated
#            range give NA, i.e. no valid generation time on that day
# "integer": column = as.integer(T)                                  <- original code
GT_TEMP_INDEXING <- "step"
GT_TEMP_MIN      <- 20.0
GT_TEMP_STEP     <- 0.1

# Temperatures outside the tabulated range use the nearest tabulated column:
# days at or below GT_TEMP_MIN take the 20.0 C generation time (the longest EIP
# in the table) and days above the top of the range take the last column.
# Set to FALSE to make out-of-range days give NA instead (no transmission).
GT_TEMP_CLAMP <- TRUE

# Warn early if the column count does not match the stated 20.0-36.8 C grid
local({
  expected <- as.integer(round((36.8 - GT_TEMP_MIN) / GT_TEMP_STEP) + 1)
  if (GT_TEMP_INDEXING == "step" && ncol(gt) != expected)
    warning("gt has ", ncol(gt), " columns but a ", GT_TEMP_STEP,
            " C grid from ", GT_TEMP_MIN, " C to 36.8 C implies ", expected,
            "; check GT_TEMP_MIN / GT_TEMP_STEP", call. = FALSE)
})

temp_col_index <- function(day, temps) {
  Temp <- temps[day]
  if (is.character(Temp) || is.factor(Temp)) {
    col <- match(as.character(Temp), colnames(gt))
  } else if (GT_TEMP_INDEXING == "step") {
    col <- as.integer(round((Temp - GT_TEMP_MIN) / GT_TEMP_STEP) + 1)
  } else {
    col <- as.integer(Temp)
  }
  if (GT_TEMP_CLAMP) {
    ok <- !is.na(col)
    col[ok] <- pmin(pmax(col[ok], 1L), ncol(gt))
  } else {
    col[!is.na(col) & (col < 1 | col > ncol(gt))] <- NA_integer_
  }
  as.integer(col)
}

# ---- Generation time models -------------------------------------------------
# gt1  temperature-dependent (the gt table loaded from Generation_times.RData)
# gt2  static gamma, mean 20.0 days, SD 9.0 days
# gt3  static gamma, mean 18.2 days, SD 6.1 days
# The two static distributions are the ones described in the manuscript. They are
# discretised in DAYS: R0::generation.time returns the pdf with index 1 at a
# generation time of 0 days, so a generation time of d days is element d + 1.
GT_STATIC <- list(gt2 = c(mean = 20.0, sd = 9.0),
                  gt3 = c(mean = 18.2, sd = 6.1))

GT_LABEL <- c(gt1 = "TD", gtM = "TI",
              gt2 = "GT2 (TI, mean 20 d)", gt3 = "GT3 (TI, mean 18.2 d)")

static_gt_tab <- function(par, gt_max) {
  g <- R0::generation.time("gamma", c(par[["mean"]], par[["sd"]]),
                           truncate = gt_max + 1L)$GT
  vals <- vapply(1:gt_max, function(d) if (d + 1L <= length(g)) g[d + 1L] else 0, numeric(1))
  matrix(vals, ncol = 1)
}

# gtM is the constant generation time of the four main scenario blocks: the
# original weekly form, mGT$GT[ceiling(time_diff / 7)] with mGT built from
# R0::generation.time("gamma", c(3, 1)).
GT_STATIC_WEEKLY <- list(gtM = c(3, 1))
weekly_gt_tab <- function(par, gt_max) {
  g <- R0::generation.time("gamma", par)$GT
  wk <- ceiling((1:gt_max) / 7)
  vals <- ifelse(wk >= 1 & wk <= length(g), g[pmin(pmax(wk, 1), length(g))], 0)
  vals[1:gt_max < 2] <- 0
  matrix(vals, ncol = 1)
}

# A model is: the lookup table, the column index per day, and the support
gt_model <- function(which_gt, gt_max, temps) {
  if (which_gt == "gt1")
    return(list(tab = gt, col = function(day) temp_col_index(day, temps),
                min = 8L, max = as.integer(gt_max), temp_dependent = TRUE))
  if (!is.null(GT_STATIC[[which_gt]]))
    return(list(tab = static_gt_tab(GT_STATIC[[which_gt]], gt_max),
                col = function(day) rep(1L, length(day)),
                min = 2L, max = as.integer(gt_max), temp_dependent = FALSE))
  if (!is.null(GT_STATIC_WEEKLY[[which_gt]]))
    return(list(tab = weekly_gt_tab(GT_STATIC_WEEKLY[[which_gt]], gt_max),
                col = function(day) rep(1L, length(day)),
                min = 2L, max = as.integer(gt_max), temp_dependent = FALSE))
  stop("unknown generation time model: ", which_gt)
}

GT_MODELS <- c("gt1", names(GT_STATIC_WEEKLY), names(GT_STATIC))

# ---- Spatial kernel ----------------------------------------------------------
G_SCALE   <- 106     # m
G_AMP_DEF <- 0.99    # default amplitude

# With Eq (5) used directly as the per-pair probability, the amplitude scales the
# expected number of secondary infections: R0 = rho * A * pi * M^2 (Gaussian) or
# rho * A * 2 * pi * M^2 (exponential). It no longer cancels.
h_fun <- function(kind, dmax, amp = G_AMP_DEF) switch(kind,
                                                      function(d) ifelse(d <= dmax, amp * exp(-(d / G_SCALE)^2), 0),
                                                      function(d) ifelse(d <= dmax, amp * exp(-(d / G_SCALE)), 0),
                                                      function(d) ifelse(d <= dmax, 1, 0))

# ---- Axes --------------------------------------------------------------------
KERNELS <- list(
  Gaussian = list(kind = 1L, mobility = FALSE, phi = NA_real_),
  Exp      = list(kind = 2L, mobility = FALSE, phi = NA_real_),
  Nospace  = list(kind = 3L, mobility = FALSE, phi = NA_real_),
  Mobility = list(kind = 1L, mobility = TRUE,  phi = 0.5)
)

# Reference setting, present for every kernel (used by the smoke test)
BASELINE <- list(d_max = 1000, gt_max = 35, temp_src = "SG", g_amp = G_AMP_DEF)

# The amplitude appears in the tag only when it differs from the default, so
# existing folder names are unchanged.
param_tag <- function(p) {
  a <- if (is.null(p$g_amp)) G_AMP_DEF else p$g_amp
  paste0(sprintf("d%d_gt%d_%s", p$d_max, p$gt_max, p$temp_src),
         if (isTRUE(all.equal(a, G_AMP_DEF))) "" else sprintf("_A%02d", round(100 * a)))
}

# Parameter settings to run, per kernel. Singapore unless stated.
SG_FULL <- expand.grid(d_max = c(500, 1000, 1500), gt_max = c(28, 35, 42),
                       temp_src = "SG", g_amp = G_AMP_DEF, stringsAsFactors = FALSE)

# Amplitude sensitivity: Gaussian kernel at the baseline distance and max GT
AMP_SET <- expand.grid(d_max = 1000, gt_max = 35, temp_src = "SG",
                       g_amp = c(0.3, 0.5, 0.8), stringsAsFactors = FALSE)

PARAM_SETS <- list(
  # 3 distance cutoffs x 3 max GT cutoffs, plus Kaohsiung at d = 1000, GT = 35
  Gaussian = rbind(SG_FULL,
                   data.frame(d_max = 1000, gt_max = 35, temp_src = "KH",
                              g_amp = G_AMP_DEF, stringsAsFactors = FALSE),
                   AMP_SET),
  Exp      = SG_FULL,
  Nospace  = SG_FULL,
  # Mobility: one setting only
  Mobility = data.frame(d_max = 1000, gt_max = 35, temp_src = "SG",
                        g_amp = G_AMP_DEF, stringsAsFactors = FALSE)
)

build_param_sets <- function(kernel) {
  sets <- PARAM_SETS[[kernel]]
  if (is.null(sets)) stop("no parameter settings defined for kernel ", kernel)
  sets <- sets[!duplicated(sets), , drop = FALSE]
  sets$tag <- vapply(seq_len(nrow(sets)), function(i) param_tag(as.list(sets[i, ])),
                     character(1))
  sets
}

build_jobs <- function(kernels = names(KERNELS)) {
  out <- lapply(kernels, function(k) {
    sets <- build_param_sets(k)
    do.call(rbind, lapply(seq_len(nrow(sets)), function(i) {
      tg <- sets$tag[i]
      blocks <- which(vapply(SCENARIOS$group, function(g) {
        allow <- GROUP_TAGS[[g]]
        is.null(allow) || identical(allow, "all") || tg %in% allow
      }, logical(1)))
      only <- if (exists("TAG_BLOCKS")) TAG_BLOCKS[[tg]] else NULL
      if (!is.null(only))
        blocks <- intersect(blocks, which(SCENARIOS$label %in% only))
      if (!length(blocks)) return(NULL)
      sims <- unlist(lapply(blocks, function(b)
        ((b - 1) * sims_per_scenario + 1):(b * sims_per_scenario)))
      s <- sets[rep(i, length(sims)), , drop = FALSE]
      s$kernel <- k
      s$sim_index <- sims
      s
    }))
  })
  do.call(rbind, out)
}

# ---- Scenario blocks ---------------------------------------------------------
# Every (simulation GT, inference GT) pair gets its own block of
# sims_per_scenario simulations, numbered in the order of the rows below.
# Trim SCENARIOS to run fewer: each row costs sims_per_scenario runs per
# kernel and parameter setting.
# Four main blocks: the temperature-dependent model (gt1) against the constant
# model of the main analysis (gtM), in every simulation/estimation combination.
# Two further blocks form a separate sensitivity analysis in which epidemics
# simulated under gt1 are estimated with the two misspecified static
# distributions of the manuscript (gt2, gt3).
SCENARIOS <- data.frame(
  sim_gt = c("gt1", "gtM", "gt1", "gtM",   "gt1", "gt1"),
  inf_gt = c("gt1", "gtM", "gtM", "gt1",   "gt2", "gt3"),
  group  = c(rep("main", 4),               rep("sensitivity", 2)),
  stringsAsFactors = FALSE)
SCENARIOS$label <- paste0(SCENARIOS$sim_gt, "_sim_", SCENARIOS$inf_gt, "_inf")

# Which parameter settings each group of blocks is run at: "all", or a vector of
# tags. The sensitivity blocks need not cover the whole grid.
GROUP_TAGS <- list(main = "all", sensitivity = "all")

# Tags that run only a subset of the scenario blocks. The amplitude settings are
# only needed for the correctly specified TD/TD block, so 100 simulations each
# rather than 600.
TAG_BLOCKS <- setNames(
  rep(list("gt1_sim_gt1_inf"), nrow(AMP_SET)),
  vapply(seq_len(nrow(AMP_SET)), function(i) param_tag(as.list(AMP_SET[i, ])),
         character(1)))

n_scenarios <- nrow(SCENARIOS)

scenario_for <- function(sim_index) {
  block <- (sim_index - 1) %/% sims_per_scenario + 1
  if (block < 1 || block > n_scenarios)
    stop("sim_index ", sim_index, " is outside the ", n_scenarios,
         " scenario blocks (1-", n_scenarios * sims_per_scenario, ")")
  as.list(SCENARIOS[block, ])
}

message(n_scenarios, " scenario blocks -> simulation indices 1-",
        n_scenarios * sims_per_scenario, ": ",
        paste(SCENARIOS$label, collapse = ", "))

