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

# ---- Generation time models, with a configurable maximum --------------------
mGT <- R0::generation.time("gamma", c(3, 1))   # constant generation time

gt_const_tab <- function(gt_max) {
  td <- 1:gt_max
  wk <- ceiling(td / 7)
  vals <- ifelse(wk >= 1 & wk <= length(mGT$GT), mGT$GT[pmin(pmax(wk, 1), length(mGT$GT))], 0)
  vals[td < 2] <- 0
  matrix(vals, ncol = 1)
}

gt_model <- function(temp_dependent, gt_max, temps) {
  if (temp_dependent) {
    list(tab = gt, col = function(day) temp_col_index(day, temps),
         min = 8L, max = as.integer(gt_max))
  } else {
    list(tab = gt_const_tab(gt_max), col = function(day) rep(1L, length(day)),
         min = 2L, max = as.integer(gt_max))
  }
}

# ---- Spatial kernel ----------------------------------------------------------
G_SCALE <- 106     # m
G_AMP   <- 0.99    # cancels in Eq (6); fixed

h_fun <- function(kind, dmax) switch(kind,
                                     function(d) ifelse(d <= dmax, G_AMP * exp(-(d / G_SCALE)^2), 0),
                                     function(d) ifelse(d <= dmax, G_AMP * exp(-(d / G_SCALE)), 0),
                                     function(d) ifelse(d <= dmax, 1, 0))

# ---- Axes --------------------------------------------------------------------
KERNELS <- list(
  Gaussian = list(kind = 1L, mobility = FALSE, phi = NA_real_),
  Exp      = list(kind = 2L, mobility = FALSE, phi = NA_real_),
  Nospace  = list(kind = 3L, mobility = FALSE, phi = NA_real_),
  Mobility = list(kind = 1L, mobility = TRUE,  phi = 0.5)
)

BASELINE <- list(d_max = 1500, gt_max = 35, temp_src = "SG")

AXES <- list(
  d_max    = c(500, 1000, 1500),
  gt_max   = c(28, 35, 42),
  temp_src = c("SG", "KH")
)

GRID_MODE <- "oat"   # "oat" = vary one axis at a time from BASELINE; "full" = factorial

param_tag <- function(p) sprintf("d%d_gt%d_%s", p$d_max, p$gt_max, p$temp_src)

build_param_sets <- function(kernel) {
  if (GRID_MODE == "full") {
    sets <- do.call(expand.grid, c(AXES, list(stringsAsFactors = FALSE)))
  } else {
    sets <- as.data.frame(BASELINE, stringsAsFactors = FALSE)
    for (a in names(AXES)) {
      for (v in setdiff(AXES[[a]], BASELINE[[a]])) {
        row <- as.data.frame(BASELINE, stringsAsFactors = FALSE); row[[a]] <- v
        sets <- rbind(sets, row)
      }
    }
  }
  sets <- sets[!duplicated(sets), , drop = FALSE]
  sets$tag <- vapply(seq_len(nrow(sets)), function(i) param_tag(as.list(sets[i, ])), character(1))
  sets
}

build_jobs <- function(kernels = names(KERNELS), sims = seq_len(4 * sims_per_scenario)) {
  do.call(rbind, lapply(kernels, function(k) {
    s <- build_param_sets(k)
    s <- s[rep(seq_len(nrow(s)), each = length(sims)), , drop = FALSE]
    s$kernel <- k
    s$sim_index <- rep(sims, times = nrow(s) / length(sims))
    s
  }))
}

# ---- Scenario by simulation index (within each kernel/parameter folder) ------
#     1-100: temperature-dependent simulation, temperature-dependent inference
#   101-200: constant simulation,              constant inference
#   201-300: temperature-dependent simulation, constant inference
#   301-400: constant simulation,              temperature-dependent inference
scenario_for <- function(sim_index) {
  block <- (sim_index - 1) %/% sims_per_scenario + 1
  switch(block,
         list(sim_temp = TRUE,  inf_temp = TRUE,  label = "TD_sim_TD_inf"),
         list(sim_temp = FALSE, inf_temp = FALSE, label = "TI_sim_TI_inf"),
         list(sim_temp = TRUE,  inf_temp = FALSE, label = "TD_sim_TI_inf"),
         list(sim_temp = FALSE, inf_temp = TRUE,  label = "TI_sim_TD_inf"),
         stop("sim_index out of range: ", sim_index))
}

