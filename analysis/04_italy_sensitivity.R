# ===============================================================
# ITALIAN COVID-19 CASE STUDY — NEIGHBOURHOOD / BASELINE SENSITIVITY
# Manuscript: Global and local indicators of spatial connectivity
#
# Self-contained: the ORIGINAL data processing for the two Italian
# epidemic waves is reproduced below from
# 01_italy_case_study.R.
# No change is made to the incidence definition or wave dates.
#
# Variants:
#  1. queen_mean          Original reference: queen + within-wave mean
#  2. rook_mean           Rook contiguity + within-wave mean
#  3. knn4_mean           Symmetric 4-nearest-centroid graph + mean
#  4. queen_median        Queen contiguity + within-wave median
#  5. largest_queen_mean  Largest queen-connected block only + mean
#  6. knn3_within_mean    Symmetric 3-NN, WITHIN queen-connected blocks + mean
#
# The 3-NN variant is added WITHOUT changing existing variants or their
# checkpoint settings. The script therefore reuses all completed analyses.
# It also exports centroid-distance diagnostics, but DOES NOT select or
# evaluate an arbitrary distance threshold.
#
# The last variant is a SUBSAMPLE sensitivity check: both the
# graph and the reference distribution change. It is NOT an
# estimate of the causal effect of removing island edges.
#
# Outputs are under italy_sensitivity_output/{cache,checkpoints,
# tables,figures}; completed wave/variant/filtration runs resume.
#
# Dependencies: sf, spdep, dplyr, haven, spatconnect, ggplot2.
# Run: source("analysis/04_italy_sensitivity.R")
# ===============================================================

required <- c("sf", "spdep", "dplyr", "haven", "spatconnect", "ggplot2")
for (p in required) if (!requireNamespace(p, quietly = TRUE)) {
  stop("Install the missing package before running: ", p)
}
library(sf)
library(spdep)
library(dplyr)
library(haven)
library(ggplot2)
library(spatconnect)

sf::sf_use_s2(FALSE)
cat("spatconnect version:", as.character(utils::packageVersion("spatconnect")), "\n")

# Settings follow the original case study exactly unless documented.
country_code <- "IT"
country_name <- "Italy"
target_nuts_level <- 3L
gisco_year <- 2016L
population_year <- 2021L
waves <- data.frame(
  wave_id = c("first_wave", "second_wave"),
  wave_label = c("First wave", "Second wave"),
  start_date = as.Date(c("2020-02-24", "2020-10-01")),
  end_date = as.Date(c("2020-05-03", "2020-12-31")),
  stringsAsFactors = FALSE
)

# Keep original inference settings, including the 80-point global grid.
n_grid <- 80L
n_perm_global <- 1999L
n_perm_local_conditional <- 1999L
n_perm_local_moran <- 1999L
local_alpha <- 0.05

# Graphs use Euclidean centroid distances in projected EPSG:3035.
knn_k <- 4L                  # existing unrestricted 4-NN comparator
knn_k_restricted <- 3L       # NEW, within original queen-connected blocks

# Set FALSE to run only the global and graph diagnostics first.
run_local <- TRUE
run_local_moran <- TRUE

root_dir <- "italy_sensitivity_output"
output_dir <- file.path(root_dir, "cache")  # used by the original download helpers
checkpoint_dir <- file.path(root_dir, "checkpoints")
table_dir <- file.path(root_dir, "tables")
figure_dir <- file.path(root_dir, "figures")
for (p in c(output_dir, checkpoint_dir, table_dir, figure_dir)) {
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
}

# Reuse the original downloaded source files if they are on this machine.
# Otherwise the unchanged helper functions below fetch the public files.
old_data_dir <- paste0("covid_italy_nuts", target_nuts_level,
                       "_two_waves_topological_outputs")
for (fname in c("italy_data.dta", "NUTS_POPULATION.dta")) {
  old_file <- file.path(old_data_dir, fname)
  new_file <- file.path(output_dir, fname)
  if (!file.exists(new_file) && file.exists(old_file)) {
    file.copy(old_file, new_file)
  }
}

# Reuse GISCO downloads from the previous run whenever available.
for (f in Sys.glob(file.path(old_data_dir, "NUTS_RG*.geojson"))) {
  to <- file.path(output_dir, basename(f))
  if (!file.exists(to)) file.copy(f, to)
}

# ===============================================================
# ORIGINAL data preparation (functions and joins retained)
# ===============================================================
############################################################
# 1. Basic utilities
############################################################

to_num <- function(x) {
  if (is.numeric(x)) return(x)
  suppressWarnings(as.numeric(gsub(",", ".", as.character(x))))
}

find_col <- function(dat, exact = character(0), patterns = character(0),
                     required = TRUE, label = "column") {
  nms <- names(dat)
  nms_lower <- tolower(nms)

  for (v in exact) {
    hit <- which(nms_lower == tolower(v))
    if (length(hit) > 0L) return(nms[hit[1]])
  }

  for (p in patterns) {
    hit <- grep(p, nms_lower, perl = TRUE)
    if (length(hit) > 0L) return(nms[hit[1]])
  }

  if (required) {
    stop("Could not identify ", label, ". Available names are:\n",
         paste(nms, collapse = ", "))
  }

  NA_character_
}

parse_date_flexible <- function(x) {
  if (inherits(x, "Date")) return(x)

  if (is.numeric(x)) {
    # Stata daily dates use 1960-01-01 as origin.
    y <- as.Date(x, origin = "1960-01-01")
    if (mean(!is.na(y)) > 0.8) return(y)
  }

  x <- as.character(x)

  formats <- c(
    "%Y-%m-%d",
    "%d/%m/%Y",
    "%m/%d/%Y",
    "%Y/%m/%d",
    "%d-%m-%Y",
    "%d%b%Y",
    "%d%b%y",
    "%d %b %Y",
    "%d %B %Y"
  )

  best <- rep(as.Date(NA), length(x))
  best_n <- -1

  for (f in formats) {
    y <- suppressWarnings(as.Date(x, format = f))
    n_ok <- sum(!is.na(y))
    if (n_ok > best_n) {
      best <- y
      best_n <- n_ok
    }
  }

  y0 <- suppressWarnings(as.Date(x))
  if (sum(!is.na(y0)) > best_n) {
    best <- y0
  }

  best
}

safe_slug <- function(x) {
  x <- tolower(x)
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("_+", "_", x)
  gsub("^_|_$", "", x)
}

############################################################
# 2. Download tracker data and population denominators
############################################################

download_tracker_dta <- function(filename, out_dir) {
  urls <- c(
    paste0(
      "https://raw.githubusercontent.com/asjadnaqvi/",
      "COVID19-European-Regional-Tracker/master/04_master/",
      filename
    ),
    paste0(
      "https://github.com/asjadnaqvi/",
      "COVID19-European-Regional-Tracker/raw/master/04_master/",
      filename
    )
  )

  local_file <- file.path(out_dir, filename)
  last_error <- NULL

  if (!file.exists(local_file)) {
    ok_download <- FALSE

    for (u in urls) {
      message("\nTrying tracker file:")
      message(u)

      ok <- tryCatch({
        utils::download.file(u, destfile = local_file, mode = "wb", quiet = TRUE)
        TRUE
      }, error = function(e) {
        last_error <<- conditionMessage(e)
        FALSE
      }, warning = function(w) {
        last_error <<- conditionMessage(w)
        FALSE
      })

      if (ok && file.exists(local_file) && file.info(local_file)$size > 0) {
        ok_download <- TRUE
        break
      }
    }

    if (!ok_download) {
      stop("Could not download ", filename, ". Last error: ", last_error)
    }
  }

  as.data.frame(haven::read_dta(local_file))
}

tracker <- download_tracker_dta("italy_data.dta", output_dir)

cat("\nItaly tracker variables:\n")
print(names(tracker))

pop_raw <- download_tracker_dta("NUTS_POPULATION.dta", output_dir)

cat("\nNUTS population variables:\n")
print(names(pop_raw))

############################################################
# 3. Harmonise COVID tracker data
############################################################

nuts_col <- find_col(
  tracker,
  exact = c("nuts_id", "NUTS_ID", "nuts", "NUTS", "id", "geo"),
  patterns = c("^nuts", "nuts.*id", "^geo$"),
  required = TRUE,
  label = "NUTS id column"
)

date_col <- find_col(
  tracker,
  exact = c("date", "Date", "time", "TIME"),
  patterns = c("^date$", "date", "time"),
  required = TRUE,
  label = "date column"
)

daily_cases_col <- find_col(
  tracker,
  exact = c("cases_daily", "daily_cases", "new_cases", "cases_new"),
  patterns = c("case.*daily", "daily.*case", "new.*case"),
  required = FALSE,
  label = "daily cases column"
)

cases_col <- find_col(
  tracker,
  exact = c("cases", "cum_cases", "cumulative_cases", "total_cases"),
  patterns = c("^cases$", "cum.*case", "total.*case"),
  required = FALSE,
  label = "cases column"
)

if (is.na(daily_cases_col) && is.na(cases_col)) {
  stop("Could not find either daily cases or cases column in italy_data.dta.")
}

tracker$NUTS_join <- as.character(tracker[[nuts_col]])
tracker$date_parsed <- parse_date_flexible(tracker[[date_col]])

if (all(is.na(tracker$date_parsed))) {
  stop("Could not parse dates from column: ", date_col)
}

dat_country <- tracker[
  substr(tracker$NUTS_join, 1, 2) == country_code,
]

if (target_nuts_level == 3) {
  dat_country <- dat_country[nchar(dat_country$NUTS_join) == 5, ]
}
if (target_nuts_level == 2) {
  dat_country <- dat_country[nchar(dat_country$NUTS_join) == 4, ]
}

if (nrow(dat_country) == 0L) {
  stop("No rows found for Italy at requested NUTS level.")
}

cat("\nCOVID data rows after country/NUTS filtering:", nrow(dat_country), "\n")
cat("Number of NUTS regions in COVID file:",
    length(unique(dat_country$NUTS_join)), "\n")
cat("Date range in COVID file:\n")
print(range(dat_country$date_parsed, na.rm = TRUE))

############################################################
# 4. Harmonise population denominators
############################################################

get_tracker_population_nuts <- function(
    pop_raw,
    country_code,
    nuts_level = 3,
    population_year = 2021
) {
  pop_nuts_col <- find_col(
    pop_raw,
    exact = c(
      "nuts_id", "NUTS_ID", "nuts", "NUTS", "id", "geo",
      "region", "Region", "code", "Code"
    ),
    patterns = c("^nuts", "nuts.*id", "^geo$", "region", "code"),
    required = TRUE,
    label = "NUTS id column in population file"
  )

  pop_year_col <- find_col(
    pop_raw,
    exact = c("year", "Year", "time", "TIME", "date", "Date"),
    patterns = c("year", "time", "date"),
    required = FALSE,
    label = "year column in population file"
  )

  pop_age_col <- find_col(
    pop_raw,
    exact = c("age", "Age", "AGE"),
    patterns = c("^age$"),
    required = FALSE,
    label = "age column in population file"
  )

  pop_sex_col <- find_col(
    pop_raw,
    exact = c("sex", "Sex", "SEX"),
    patterns = c("^sex$"),
    required = FALSE,
    label = "sex column in population file"
  )

  pop_value_col <- find_col(
    pop_raw,
    exact = c(
      "population", "Population", "POPULATION",
      "pop", "Pop", "POP",
      "value", "Value", "VALUE",
      "obs_value", "OBS_VALUE"
    ),
    patterns = c("population", "^pop$", "pop_", "_pop", "^value$", "obs.*value"),
    required = FALSE,
    label = "population value column in population file"
  )

  if (is.na(pop_value_col)) {
    candidate_cols <- names(pop_raw)
    exclude <- unique(c(
      pop_nuts_col, pop_year_col, pop_age_col, pop_sex_col,
      grep("name|label|level|id|code|nuts|geo|lon|lat|x_|y_",
           candidate_cols, ignore.case = TRUE, value = TRUE)
    ))
    candidate_cols <- setdiff(candidate_cols, exclude)

    numeric_score <- vapply(candidate_cols, function(v) {
      x <- suppressWarnings(as.numeric(pop_raw[[v]]))
      mean(is.finite(x))
    }, numeric(1))

    candidate_cols <- candidate_cols[numeric_score > 0.8]

    if (length(candidate_cols) == 0L) {
      stop("Could not identify a population value column.")
    }

    medians <- vapply(candidate_cols, function(v) {
      median(suppressWarnings(as.numeric(pop_raw[[v]])), na.rm = TRUE)
    }, numeric(1))

    pop_value_col <- candidate_cols[which.max(medians)]
  }

  pop <- pop_raw
  pop$NUTS_join <- as.character(pop[[pop_nuts_col]])
  pop$population_value_tmp <- to_num(pop[[pop_value_col]])

  pop <- pop[substr(pop$NUTS_join, 1, 2) == country_code, ]

  if (nuts_level == 3) pop <- pop[nchar(pop$NUTS_join) == 5, ]
  if (nuts_level == 2) pop <- pop[nchar(pop$NUTS_join) == 4, ]

  if (nrow(pop) == 0L) {
    stop("No population rows matched requested country/NUTS level.")
  }

  selected_year <- NA_integer_

  if (!is.na(pop_year_col)) {
    yy <- suppressWarnings(as.integer(pop[[pop_year_col]]))
    available_years <- sort(unique(yy[is.finite(yy)]))

    if (length(available_years) > 0L) {
      selected_year <- available_years[
        which.min(abs(available_years - population_year))
      ]
      pop <- pop[yy == selected_year, ]
    }
  }

  if (!is.na(pop_sex_col)) {
    sx <- toupper(as.character(pop[[pop_sex_col]]))
    total_codes <- c("T", "TOTAL", "TOTAL_SEX", "BOTH", "ALL")
    if (any(sx %in% total_codes)) {
      pop <- pop[sx %in% total_codes, ]
    }
  }

  age_total_filtered <- FALSE
  if (!is.na(pop_age_col)) {
    ag <- toupper(as.character(pop[[pop_age_col]]))
    total_codes <- c("TOTAL", "T", "ALL", "Y_TOTAL", "Y_GE0", "TOTAL_AGE")
    if (any(ag %in% total_codes)) {
      pop <- pop[ag %in% total_codes, ]
      age_total_filtered <- TRUE
    }
  }

  pop <- pop[
    is.finite(pop$population_value_tmp) &
      pop$population_value_tmp > 0,
  ]

  if (nrow(pop) == 0L) {
    stop("No positive population values after filtering.")
  }

  if (!is.na(pop_age_col) && !age_total_filtered) {
    out <- pop %>%
      group_by(NUTS_join) %>%
      summarise(
        population = sum(population_value_tmp, na.rm = TRUE),
        .groups = "drop"
      )
  } else {
    out <- pop %>%
      group_by(NUTS_join) %>%
      summarise(
        population = max(population_value_tmp, na.rm = TRUE),
        .groups = "drop"
      )
  }

  out$population_year <- selected_year

  out <- out[
    is.finite(out$population) &
      out$population > 0,
  ]

  if (nrow(out) == 0L) {
    stop("No usable population denominators after collapsing.")
  }

  out
}

pop_nuts <- get_tracker_population_nuts(
  pop_raw = pop_raw,
  country_code = country_code,
  nuts_level = target_nuts_level,
  population_year = population_year
)

cat("\nPopulation denominators loaded for", nrow(pop_nuts), "regions.\n")

dat_country <- dat_country %>%
  left_join(pop_nuts, by = "NUTS_join")

n_pop_matched <- length(unique(dat_country$NUTS_join[
  is.finite(dat_country$population) & dat_country$population > 0
]))

cat("Population matched for", n_pop_matched,
    "of", length(unique(dat_country$NUTS_join)), "COVID regions.\n")

if (n_pop_matched == 0L) {
  stop("Population did not match COVID NUTS codes.")
}

############################################################
# 5. Construct wave-level cumulative incidence
############################################################

looks_cumulative_by_region <- function(dat, nuts_col, date_col, value_col) {
  tmp <- dat[!is.na(dat[[nuts_col]]) & !is.na(dat[[date_col]]), ]
  tmp$value_num <- to_num(tmp[[value_col]])
  tmp <- tmp[is.finite(tmp$value_num), ]

  if (nrow(tmp) == 0L) return(FALSE)

  diffs <- tmp %>%
    arrange(.data[[nuts_col]], .data[[date_col]]) %>%
    group_by(.data[[nuts_col]]) %>%
    summarise(
      prop_non_decreasing = {
        d <- diff(value_num)
        if (length(d) == 0L) NA_real_ else mean(d >= -1e-8, na.rm = TRUE)
      },
      .groups = "drop"
    )

  median(diffs$prop_non_decreasing, na.rm = TRUE) > 0.95
}

make_wave_incidence <- function(dat, start_date, end_date,
                                nuts_col = "NUTS_join",
                                date_col = "date_parsed",
                                daily_cases_col = NA_character_,
                                cases_col = NA_character_,
                                population_col = "population") {
  dat <- dat[
    !is.na(dat[[date_col]]) &
      dat[[date_col]] <= end_date,
  ]

  if (nrow(dat) == 0L) {
    stop("No data available up to wave end date.")
  }

  if (!is.na(daily_cases_col)) {
    dat$case_value <- pmax(to_num(dat[[daily_cases_col]]), 0)

    win <- dat[
      dat[[date_col]] >= start_date &
        dat[[date_col]] <= end_date,
    ]

    out <- win %>%
      group_by(.data[[nuts_col]]) %>%
      summarise(
        cases_wave = sum(case_value, na.rm = TRUE),
        population = max(.data[[population_col]], na.rm = TRUE),
        n_days = n_distinct(.data[[date_col]]),
        .groups = "drop"
      )

    names(out)[1] <- "NUTS_join"
    out$incidence_per_100k <- 100000 * out$cases_wave / out$population
    out$metric_source <- "sum_daily_cases_over_wave_div_population"
    return(out)
  }

  if (!is.na(cases_col)) {
    dat$case_value <- to_num(dat[[cases_col]])

    is_cumulative <- looks_cumulative_by_region(
      dat = dat,
      nuts_col = nuts_col,
      date_col = date_col,
      value_col = cases_col
    )

    if (is_cumulative) {
      end_dat <- dat %>%
        filter(.data[[date_col]] <= end_date) %>%
        arrange(.data[[nuts_col]], .data[[date_col]]) %>%
        group_by(.data[[nuts_col]]) %>%
        summarise(
          cases_end = dplyr::last(case_value),
          population = dplyr::last(.data[[population_col]]),
          .groups = "drop"
        )
      names(end_dat)[1] <- "NUTS_join"

      before_dat <- dat %>%
        filter(.data[[date_col]] < start_date) %>%
        arrange(.data[[nuts_col]], .data[[date_col]]) %>%
        group_by(.data[[nuts_col]]) %>%
        summarise(
          cases_before = dplyr::last(case_value),
          .groups = "drop"
        )
      names(before_dat)[1] <- "NUTS_join"

      out <- end_dat %>%
        left_join(before_dat, by = "NUTS_join")

      out$cases_before[is.na(out$cases_before)] <- 0
      out$cases_wave <- pmax(out$cases_end - out$cases_before, 0)
      out$n_days <- as.integer(end_date - start_date + 1)
      out$incidence_per_100k <- 100000 * out$cases_wave / out$population
      out$metric_source <- "cumulative_cases_difference_over_wave_div_population"
      return(out)
    }

    win <- dat[
      dat[[date_col]] >= start_date &
        dat[[date_col]] <= end_date,
    ]

    out <- win %>%
      group_by(.data[[nuts_col]]) %>%
      summarise(
        cases_wave = sum(pmax(case_value, 0), na.rm = TRUE),
        population = max(.data[[population_col]], na.rm = TRUE),
        n_days = n_distinct(.data[[date_col]]),
        .groups = "drop"
      )
    names(out)[1] <- "NUTS_join"
    out$incidence_per_100k <- 100000 * out$cases_wave / out$population
    out$metric_source <- "detected_daily_cases_over_wave_div_population"
    return(out)
  }

  stop("Could not construct wave incidence.")
}

wave_incidence_list <- list()

for (k in seq_len(nrow(waves))) {
  inc_k <- make_wave_incidence(
    dat = dat_country,
    start_date = waves$start_date[k],
    end_date = waves$end_date[k],
    daily_cases_col = daily_cases_col,
    cases_col = cases_col,
    population_col = "population"
  )

  inc_k$wave_id <- waves$wave_id[k]
  inc_k$wave_label <- waves$wave_label[k]
  inc_k$wave_start <- waves$start_date[k]
  inc_k$wave_end <- waves$end_date[k]

  inc_k <- inc_k[
    is.finite(inc_k$incidence_per_100k) &
      inc_k$incidence_per_100k >= 0 &
      is.finite(inc_k$population) &
      inc_k$population > 0,
  ]

  wave_incidence_list[[waves$wave_id[k]]] <- as.data.frame(inc_k)

  cat("\n", waves$wave_label[k], " incidence summary:\n", sep = "")
  print(summary(inc_k$incidence_per_100k))
  cat("Metric source:\n")
  print(table(inc_k$metric_source))
}

wave_incidence <- bind_rows(wave_incidence_list)

############################################################
# 6. Download GISCO NUTS geometries without giscoR
############################################################

download_gisco_nuts_geojson <- function(
    country_code,
    nuts_level = 3,
    gisco_year = 2016,
    out_dir = tempdir()
) {
  level_tag <- paste0("LEVL_", nuts_level)

  urls <- c(
    paste0(
      "https://gisco-services.ec.europa.eu/distribution/v2/nuts/geojson/",
      "NUTS_RG_20M_", gisco_year, "_4326_", level_tag, ".geojson"
    ),
    paste0(
      "https://gisco-services.ec.europa.eu/distribution/v2/nuts/geojson/",
      "NUTS_RG_20M_", gisco_year, "_4326.geojson"
    ),
    paste0(
      "https://gisco-services.ec.europa.eu/distribution/v2/nuts/geojson/",
      "NUTS_RG_10M_", gisco_year, "_4326_", level_tag, ".geojson"
    ),
    paste0(
      "https://gisco-services.ec.europa.eu/distribution/v2/nuts/geojson/",
      "NUTS_RG_10M_", gisco_year, "_4326.geojson"
    )
  )

  last_error <- NULL

  for (u in urls) {
    local_file <- file.path(out_dir, basename(u))

    message("\nTrying GISCO NUTS GeoJSON:")
    message(u)

    ok_download <- file.exists(local_file) &&
      isTRUE(file.info(local_file)$size > 0)
    if (!ok_download) {
      ok_download <- tryCatch({
        utils::download.file(u, destfile = local_file, mode = "wb", quiet = TRUE)
        TRUE
      }, error = function(e) {
        last_error <<- conditionMessage(e)
        FALSE
      }, warning = function(w) {
        last_error <<- conditionMessage(w)
        FALSE
      })
    }

    if (!ok_download) next
    if (!file.exists(local_file) || file.info(local_file)$size == 0) next

    geom <- tryCatch({
      sf::st_read(local_file, quiet = TRUE)
    }, error = function(e) {
      last_error <<- conditionMessage(e)
      NULL
    })

    if (is.null(geom) || nrow(geom) == 0L) next

    geom <- sf::st_as_sf(geom)

    if (!("NUTS_ID" %in% names(geom))) {
      id_candidates <- c("nuts_id", "NUTSID", "id", "geo")
      hit <- id_candidates[tolower(id_candidates) %in% tolower(names(geom))]
      if (length(hit) > 0L) {
        names(geom)[tolower(names(geom)) == tolower(hit[1])] <- "NUTS_ID"
      }
    }

    if (!("NUTS_ID" %in% names(geom))) {
      last_error <- "Downloaded geometry has no NUTS_ID-like column."
      next
    }

    if ("CNTR_CODE" %in% names(geom)) {
      geom <- geom[geom$CNTR_CODE == toupper(country_code), ]
    } else {
      geom <- geom[substr(as.character(geom$NUTS_ID), 1, 2) == toupper(country_code), ]
    }

    if ("LEVL_CODE" %in% names(geom)) {
      geom <- geom[as.integer(geom$LEVL_CODE) == as.integer(nuts_level), ]
    } else {
      if (nuts_level == 3) geom <- geom[nchar(as.character(geom$NUTS_ID)) == 5, ]
      if (nuts_level == 2) geom <- geom[nchar(as.character(geom$NUTS_ID)) == 4, ]
    }

    geom <- geom[!sf::st_is_empty(geom), ]

    if (nrow(geom) > 0L) {
      message("Loaded ", nrow(geom), " NUTS geometries.")
      return(geom)
    }

    last_error <- "Geometry downloaded but no rows matched country/level."
  }

  stop(
    "Could not download usable GISCO NUTS geometries. Last error: ",
    last_error
  )
}

nuts_geom <- download_gisco_nuts_geojson(
  country_code = country_code,
  nuts_level = target_nuts_level,
  gisco_year = gisco_year,
  out_dir = output_dir
)

nuts_geom <- sf::st_as_sf(nuts_geom)
nuts_geom <- nuts_geom[!sf::st_is_empty(nuts_geom), ]
nuts_geom <- sf::st_make_valid(nuts_geom)

if (!("NUTS_ID" %in% names(nuts_geom))) {
  stop("GISCO geometry does not contain a NUTS_ID column.")
}

# Base geometry for all waves: keep only regions available in at least one wave.
nuts_ids_needed <- unique(wave_incidence$NUTS_join)

areal_base <- nuts_geom %>%
  inner_join(
    data.frame(NUTS_join = nuts_ids_needed),
    by = c("NUTS_ID" = "NUTS_join")
  )

if (nrow(areal_base) == 0L) {
  stop("No joined geometry rows. Check NUTS version/code compatibility.")
}

areal_base <- sf::st_transform(areal_base, 3035)
areal_base <- sf::st_make_valid(areal_base)
rownames(areal_base) <- NULL


# ===============================================================
# Sensitivity analysis: graphs, inference, contrasts and diagnostics
# ===============================================================

# 1. Graph construction --------------------------------------------------
# The original analysis used the same snap tolerance below.
nb_to_edges <- function(nb) {
  pairs <- lapply(seq_along(nb), function(i) {
    js <- nb[[i]]
    js <- js[js > i]
    if (!length(js)) return(NULL)
    data.frame(i = rep.int(i, length(js)), j = as.integer(js))
  })
  pairs <- Filter(Negate(is.null), pairs)
  if (!length(pairs)) stop("Neighbour graph contains no edges")
  out <- do.call(rbind, pairs)
  rownames(out) <- NULL
  out
}

make_graph <- function(areal, kind) {
  if (kind %in% c("queen", "rook")) {
    return(spdep::poly2nb(areal, queen = (kind == "queen"),
                          snap = sqrt(.Machine$double.eps)))
  }
  if (kind == "knn4") {
    # This is a DISTANCE-BASED sensitivity graph, not a claim about
    # epidemiological connectivity. It can link areas across the sea.
    centroids <- suppressWarnings(sf::st_centroid(sf::st_geometry(areal)))
    coords <- sf::st_coordinates(centroids)
    stopifnot(nrow(coords) == nrow(areal), nrow(areal) > knn_k)
    return(spdep::knn2nb(spdep::knearneigh(coords, k = knn_k),
                         sym = TRUE))
  }
  if (kind == "knn3_within") {
    # A symmetric three-nearest-neighbour graph, separately constructed
    # in each connected component of the ORIGINAL queen contiguity graph.
    # This preserves the mainland/Sicily/Sardinia separation, with no
    # arbitrary centroid distance threshold and no sea-crossing edges.
    queen_nb <- spdep::poly2nb(areal, queen = TRUE,
                               snap = sqrt(.Machine$double.eps))
    components <- spdep::n.comp.nb(queen_nb)$comp.id
    coords <- sf::st_coordinates(suppressWarnings(
      sf::st_centroid(sf::st_geometry(areal))))
    stopifnot(nrow(coords) == nrow(areal))
    adj <- matrix(0L, nrow = nrow(areal), ncol = nrow(areal))
    groups <- split(seq_len(nrow(areal)), components)
    for (ids in groups) {
      if (length(ids) <= knn_k_restricted) {
        stop("A queen component is too small for 3-NN: size ", length(ids),
             ". Do not connect it to another geographic component silently.")
      }
      distance <- as.matrix(stats::dist(coords[ids, 1:2, drop = FALSE]))
      diag(distance) <- Inf
      for (a in seq_along(ids)) {
        # Stable index-based tie-breaking; do not connect outside the block.
        nearest <- order(distance[a, ], seq_along(ids))[
          seq_len(knn_k_restricted)]
        adj[ids[a], ids[nearest]] <- 1L
      }
    }
    adj <- 1L * (adj + t(adj) > 0L)  # union symmetrisation
    stopifnot(all(diag(adj) == 0), identical(adj, t(adj)))
    nb <- spdep::mat2listw(adj, style = "B")$neighbours
    # No new bridge between queen components is permitted; the 3-NN graph
    # MAY split a queen component further, which is a genuine sensitivity
    # result and must not be treated as a computational error.
    if (spdep::n.comp.nb(nb)$nc < length(groups)) {
      stop("knn3_within unexpectedly joins distinct queen components")
    }
    if (any(vapply(seq_along(nb), function(i) {
      any(components[nb[[i]]] != components[i])
    }, logical(1)))) {
      stop("knn3_within unexpectedly connects different geographic blocks")
    }
    return(nb)
  }
  stop("Unknown graph: ", kind)
}

component_info <- function(nb) {
  comps <- spdep::n.comp.nb(nb)
  sizes <- tabulate(comps$comp.id, nbins = comps$nc)
  list(ids = comps$comp.id, n_components = comps$nc,
       sizes = sort(sizes, decreasing = TRUE),
       largest_label = which.max(sizes))
}

# Centroid-distance diagnostics to inform whether a fixed-distance graph
# deserves study later. Thresholds are GEOMETRIC diagnostics, not chosen
# model parameters. Distances are computed only within queen components.
get_within_component_distances <- function(areal, nb_queen, wave_id) {
  components <- spdep::n.comp.nb(nb_queen)$comp.id
  coords <- sf::st_coordinates(suppressWarnings(
    sf::st_centroid(sf::st_geometry(areal))))
  output <- vector("list", nrow(areal))
  for (ids in split(seq_len(nrow(areal)), components)) {
    if (length(ids) <= knn_k_restricted) {
      stop("Not enough provinces in a component for 3rd-neighbour distances")
    }
    distance <- as.matrix(stats::dist(coords[ids, 1:2, drop = FALSE])) / 1000
    diag(distance) <- Inf
    for (a in seq_along(ids)) {
      ds <- sort(distance[a, ], partial = seq_len(knn_k_restricted))
      output[[ids[a]]] <- data.frame(
        wave = wave_id, NUTS_ID = areal$NUTS_ID[ids[a]],
        queen_component_id = components[ids[a]],
        component_size = length(ids),
        nearest_km = ds[1L], third_nearest_km = ds[knn_k_restricted])
    }
  }
  do.call(rbind, output)
}

# Build each analysis on the IDENTICAL observed wave values, except for
# the deliberately restricted largest-component analysis.
get_wave_areal <- function(wave_id) {
  inc <- wave_incidence %>% dplyr::filter(.data$wave_id == !!wave_id)
  dat <- areal_base %>% dplyr::left_join(inc,
                                        by = c("NUTS_ID" = "NUTS_join"))
  dat <- dat[is.finite(dat$incidence_per_100k) &
             dat$incidence_per_100k >= 0 &
             is.finite(dat$population) & dat$population > 0, ]
  rownames(dat) <- NULL
  if (anyDuplicated(dat$NUTS_ID)) stop("Duplicated NUTS_ID in ", wave_id)
  if (nrow(dat) < 20L) stop("Unexpectedly few areas in ", wave_id)
  dat
}

variants <- data.frame(
  variant = c("queen_mean", "rook_mean", "knn4_mean",
              "queen_median", "largest_queen_mean", "knn3_within_mean"),
  graph = c("queen", "rook", "knn4", "queen", "queen", "knn3_within"),
  reference = c("mean", "mean", "mean", "median", "mean", "mean"),
  subset_largest = c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE),
  stringsAsFactors = FALSE
)

# 2. Per-variant analysis ------------------------------------------------
seed_for <- function(k, tail, kind) {
  shift <- if (tail == "superlevel") 0L else 1L
  if (kind == "global") return(1001L + 10000L * k + shift)
  if (kind == "local") return(3001L + 10000L * k + shift)
  if (kind == "moran") return(6001L + 10000L * k + shift)
  stop("Unknown seed kind")
}

run_variant_tail <- function(x, nb, reference, wave_id, variant, tail, k) {
  checkpoint <- file.path(checkpoint_dir,
                          paste(wave_id, variant, tail, sep = "__"))
  checkpoint <- paste0(checkpoint, ".rds")
  # Preserve the old checkpoint signatures for the five existing variants.
  # Record k=3 separately only for the new variant, so changes to its k
  # will not inadvertently reuse an incompatible checkpoint.
  config_numeric <- c(n_grid, n_perm_global, n_perm_local_conditional,
                      n_perm_local_moran, knn_k)
  if (variant == "knn3_within_mean") {
    config_numeric <- c(config_numeric, knn_k_restricted)
  }
  if (file.exists(checkpoint)) {
    saved <- readRDS(checkpoint)
    if (!identical(saved$config, config_numeric)) {
      stop("The saved checkpoint uses different settings. Delete: ", checkpoint)
    }
    if ((!run_local || !is.null(saved$loc)) &&
        (!run_local || !run_local_moran || !is.null(saved$lisa))) {
      cat("Reusing:", basename(checkpoint), "\n")
      return(saved)
    }
    cat("Completing local calculations for:", basename(checkpoint), "\n")
  }

  edges <- nb_to_edges(nb)
  cat("Calculating:", wave_id, variant, tail, "n =", length(x),
      "edges =", nrow(edges), "\n")
  glob <- spatconnect::global_connectivity(
    x = x, graph = edges, reference = reference, scale = "sd",
    side = tail, n_perm = n_perm_global, n_grid = n_grid,
    seed = seed_for(k, tail, "global"))

  loc <- NULL
  if (run_local) {
    loc <- spatconnect::local_connectivity(
      x = x, graph = edges, reference = reference, scale = "sd",
      side = tail, n_perm = n_perm_local_conditional,
      seed = seed_for(k, tail, "local"), adjust = "BH",
      alpha = local_alpha, 
      significance = "unadjusted", classify = TRUE,
      progress = FALSE)$results
    if (nrow(loc) != length(x)) stop("Unexpected local result length")
  }

  lisa <- NULL
  if (run_local && run_local_moran) {
    weights <- spdep::nb2listw(nb, style = "W", zero.policy = TRUE)
    # IMPORTANT: use the TWO-SIDED simulated p-value, never Pr(folded) Sim.
    set.seed(seed_for(k, tail, "moran"))
    z <- as.numeric(scale(x))
    lisa <- spdep::localmoran_perm(
      z, weights, nsim = n_perm_local_moran,
      alternative = "two.sided", zero.policy = TRUE,
      no_repeat_in_row = TRUE)
    if (!"Pr(z != E(Ii)) Sim" %in% colnames(lisa)) {
      stop("Expected two-sided Local Moran permutation p-value not found")
    }
  }
  saved <- list(config = config_numeric,
                p_global = glob$p_value, loc = loc, lisa = lisa)
  saveRDS(saved, checkpoint)
  saved
}

one_wave <- function(wave_row, k) {
  wave_id <- wave_row$wave_id[[1L]]
  dat <- get_wave_areal(wave_id)
  nb_queen <- make_graph(dat, "queen")
  distance_audit <- get_within_component_distances(dat, nb_queen, wave_id)
  queen_comps <- component_info(nb_queen)
  largest <- which(queen_comps$ids == queen_comps$largest_label)
  cat("Wave:", wave_id, "full n =", nrow(dat),
      "queen components =", queen_comps$n_components,
      "largest n =", length(largest), "\n")
  # Published case study: 106 NUTS-3 provinces, 237 queen edges.
  # Alert the user if source files or geography have changed.
  n_edges_queen <- nrow(nb_to_edges(nb_queen))
  if (nrow(dat) != 106L || n_edges_queen != 237L) {
    warning("Original case-study support expected n=106, queen edges=237; ",
            "found n=", nrow(dat), ", edges=", n_edges_queen,
            ". Check source/geometry before interpreting differences.")
  }

  graph_rows <- list()
  local_rows <- list()
  global_rows <- list()
  comp_rows <- list()

  for (h in seq_len(nrow(variants))) {
    v <- variants[h, ]
    sub <- if (v$subset_largest) dat[largest, ] else dat
    rownames(sub) <- NULL
    nb <- make_graph(sub, v$graph)
    edges <- nb_to_edges(nb)
    ci <- component_info(nb)
    degree <- spdep::card(nb)
    # Centroid distances are for diagnostics only (metres, EPSG:3035).
    coords <- sf::st_coordinates(suppressWarnings(
      sf::st_centroid(sf::st_geometry(sub))))
    lengths_km <- sqrt((coords[edges$i, 1] - coords[edges$j, 1])^2 +
                       (coords[edges$i, 2] - coords[edges$j, 2])^2) / 1000
    graph_rows[[length(graph_rows) + 1L]] <- data.frame(
      wave = wave_id, variant = v$variant, n_areas = nrow(sub),
      n_edges = nrow(edges), mean_degree = mean(degree),
      max_degree = max(degree), isolated = sum(degree == 0),
      n_components = ci$n_components,
      component_sizes = paste(ci$sizes, collapse = ";"),
      max_centroid_edge_km = max(lengths_km),
      median_centroid_edge_km = median(lengths_km))

    for (cid in seq_len(ci$n_components)) {
      ids <- which(ci$ids == cid)
      comp_rows[[length(comp_rows) + 1L]] <- data.frame(
        wave = wave_id, variant = v$variant,
        component_id = cid, component_size = length(ids),
        member_NUTS_IDs = paste(sub$NUTS_ID[ids], collapse = ";"))
    }

    for (side in c("superlevel", "sublevel")) {
      x <- as.numeric(sub$incidence_per_100k)
      res <- run_variant_tail(x, nb, v$reference, wave_id, v$variant, side, k)
      global_rows[[length(global_rows) + 1L]] <- data.frame(
        wave = wave_id, variant = v$variant, side = side,
        reference = v$reference, n_areas = nrow(sub),
        p_global = res$p_global,
        reject_global = res$p_global < local_alpha)

      if (is.null(res$loc)) next
      loc <- res$loc
      b <- if (v$reference == "mean") mean(x) else median(x)
      z <- (x - b) / stats::sd(x)
      active <- if (side == "superlevel") z > 0 else z < 0
      p <- loc$p_value
      padj <- loc$p_adjusted
      if (anyNA(p) || anyNA(padj)) stop("NA LISC p-values in ", v$variant)

      moran_stat <- rep(NA_real_, length(x))
      moran_p <- rep(NA_real_, length(x))
      moran_q <- rep(NA_real_, length(x))
      if (!is.null(res$lisa)) {
        moran_stat <- as.numeric(res$lisa[, "Ii"])
        moran_p <- as.numeric(res$lisa[, "Pr(z != E(Ii)) Sim"])
        # Spdep may return NA for isolated units. Report, do not count them.
        moran_q <- stats::p.adjust(replace(moran_p, is.na(moran_p), 1), "BH")
      }
      local_rows[[length(local_rows) + 1L]] <- data.frame(
        wave = wave_id, variant = v$variant, side = side,
        NUTS_ID = sub$NUTS_ID, degree = degree,
        component_id = ci$ids, incidence_per_100k = x,
        reference_value = b, z_reference = z, active = active,
        A = loc$A, M = loc$M, L = loc$L, q_entry = loc$q_entry,
        M_null_mean = loc$M_null_mean, M_excess = loc$M_excess,
        p_LISC = p, bh_LISC = padj,
        significant_nominal = p < local_alpha,
        significant_BH = padj < local_alpha,
        profile = ifelse(active & p < local_alpha,
                         ifelse(loc$L <= 0, "Merging-dominant", "Activation-dominant"),
                         "Other areas"),
        local_moran_I = moran_stat, p_moran = moran_p,
        bh_moran = moran_q,
        stringsAsFactors = FALSE)
    }
  }
  list(graph = do.call(rbind, graph_rows),
       global = do.call(rbind, global_rows),
       local = if (length(local_rows)) do.call(rbind, local_rows) else NULL,
       components = do.call(rbind, comp_rows),
       distance = distance_audit)
}

# 3. Execute and save consolidated tables -------------------------------
wave_out <- lapply(seq_len(nrow(waves)), function(k) one_wave(waves[k, ], k))
graph_table <- do.call(rbind, lapply(wave_out, `[[`, "graph"))
global_table <- do.call(rbind, lapply(wave_out, `[[`, "global"))
component_table <- do.call(rbind, lapply(wave_out, `[[`, "components"))
distance_table <- do.call(rbind, lapply(wave_out, `[[`, "distance"))
utils::write.csv(distance_table,
                 file.path(table_dir, "centroid_distance_by_province.csv"),
                 row.names = FALSE)
# A fixed threshold with maximum nearest-neighbour distance ensures no
# isolated province within the three blocks. The analogous maximum 3rd-NN
# distance ensures at least three neighbours; it may be geographically large.
distance_thresholds <- dplyr::summarise(
  dplyr::group_by(distance_table, .data$wave),
  n_provinces = dplyr::n(),
  min_threshold_no_isolates_km = max(.data$nearest_km),
  min_threshold_three_neighbors_km = max(.data$third_nearest_km),
  median_nearest_km = stats::median(.data$nearest_km),
  median_third_neighbor_km = stats::median(.data$third_nearest_km),
  q90_third_neighbor_km = as.numeric(stats::quantile(
    .data$third_nearest_km, probs = 0.90)),
  .groups = "drop")
utils::write.csv(distance_thresholds,
                 file.path(table_dir, "centroid_distance_thresholds.csv"),
                 row.names = FALSE)
utils::write.csv(graph_table, file.path(table_dir, "graph_diagnostics.csv"),
                 row.names = FALSE)
utils::write.csv(global_table, file.path(table_dir, "global_sensitivity.csv"),
                 row.names = FALSE)
utils::write.csv(component_table, file.path(table_dir, "graph_components.csv"),
                 row.names = FALSE)

if (run_local) {
  local_table <- do.call(rbind, lapply(wave_out, `[[`, "local"))
  utils::write.csv(local_table, file.path(table_dir, "local_sensitivity.csv"),
                   row.names = FALSE)
  local_summary <- dplyr::summarise(
    dplyr::group_by(local_table, .data$wave, .data$variant, .data$side),
    n_areas = dplyr::n(), n_active = sum(.data$active),
    mean_M = mean(.data$M),
    n_nominal = sum(.data$significant_nominal),
    n_BH = sum(.data$significant_BH), .groups = "drop")
  utils::write.csv(local_summary, file.path(table_dir, "local_summary.csv"),
                   row.names = FALSE)

  # Raw M is degree-sensitive. Report BOTH its association with degree and
  # conditional significance, which holds the location/graph fixed.
  degree_summary <- dplyr::summarise(
    dplyr::group_by(local_table, .data$wave, .data$variant,
                    .data$side, .data$degree),
    n_areas = dplyr::n(), mean_M = mean(.data$M),
    mean_M_null = mean(.data$M_null_mean, na.rm = TRUE),
    fraction_nominal = mean(.data$significant_nominal),
    fraction_BH = mean(.data$significant_BH), .groups = "drop")
  utils::write.csv(degree_summary, file.path(table_dir, "degree_summary.csv"),
                   row.names = FALSE)

  active_data <- local_table[local_table$active, , drop = FALSE]
  corr_groups <- split(active_data, interaction(active_data$wave,
    active_data$variant, active_data$side, drop = TRUE))
  degree_cor <- do.call(rbind, lapply(corr_groups, function(g) {
    data.frame(wave = g$wave[1L], variant = g$variant[1L],
               side = g$side[1L], n_active = nrow(g),
               spearman_degree_M = if (length(unique(g$degree)) > 1L &&
                  length(unique(g$M)) > 1L)
                    suppressWarnings(cor(g$degree, g$M, method = "spearman"))
                  else NA_real_,
               spearman_degree_M_excess = if (length(unique(g$degree)) > 1L &&
                  length(unique(g$M_excess)) > 1L)
                    suppressWarnings(cor(g$degree, g$M_excess,
                                         method = "spearman", use = "complete.obs"))
                  else NA_real_)
  }))
  utils::write.csv(degree_cor, file.path(table_dir, "degree_correlations.csv"),
                   row.names = FALSE)

  # Compare every variant against queen+mean within a wave and filtration;
  # largest-component comparison is restricted to shared NUTS IDs.
  bas <- subset(local_table, variant == "queen_mean")
  comparisons <- lapply(setdiff(variants$variant, "queen_mean"), function(v) {
    alt <- subset(local_table, variant == v)
    m <- merge(bas, alt, by = c("wave", "side", "NUTS_ID"),
               suffixes = c("_base", "_alt"))
    grp <- split(m, interaction(m$wave, m$side, drop = TRUE))
    do.call(rbind, lapply(grp, function(g) {
      A <- g$significant_nominal_base
      B <- g$significant_nominal_alt
      A_bh <- g$significant_BH_base
      B_bh <- g$significant_BH_alt
      jaccard <- function(a, b) if (!any(a | b)) NA_real_ else
        sum(a & b) / sum(a | b)
      data.frame(variant = v, wave = g$wave[1L], side = g$side[1L],
        n_common = nrow(g),
        spearman_M = if (sd(g$M_base) > 0 && sd(g$M_alt) > 0)
          suppressWarnings(cor(g$M_base, g$M_alt, method = "spearman"))
          else NA_real_,
        jaccard_nominal = jaccard(A, B),
        jaccard_BH = jaccard(A_bh, B_bh),
        common_significant_nominal = sum(A & B),
        significant_base = sum(A), significant_alt = sum(B),
        n_BH_base = sum(A_bh), n_BH_alt = sum(B_bh),
        n_active_base = sum(g$active_base), n_active_alt = sum(g$active_alt),
        n_profile_changed = sum(g$profile_base != g$profile_alt, na.rm = TRUE),
        n_profile_switch_retained = sum(A & B & g$profile_base != g$profile_alt, na.rm = TRUE))
    }))
  })
  stability <- do.call(rbind, comparisons)
  utils::write.csv(stability,
       file.path(table_dir, "stability_vs_queen_mean.csv"), row.names = FALSE)

  # 4. Figures (ggplot2, vector PDF) ------------------------------------
  p_graph <- ggplot2::ggplot(graph_table, ggplot2::aes(x = .data$variant,
                             y = .data$mean_degree, fill = .data$wave)) +
    ggplot2::geom_col(position = "dodge", color = "grey30") +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::labs(x = NULL, y = "Average vertex degree", fill = NULL) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
  ggplot2::ggsave(file.path(figure_dir, "graph_mean_degree.pdf"), p_graph,
                  width = 7, height = 4)

  p_scores <- ggplot2::ggplot(active_data,
                    ggplot2::aes(x = .data$degree, y = .data$M)) +
    ggplot2::geom_point(alpha = 0.45, size = 1.0) +
    ggplot2::geom_smooth(method = "lm", se = FALSE, linewidth = 0.5) +
    ggplot2::facet_grid(wave + side ~ variant, scales = "free_y") +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::labs(x = "Number of neighbors (degree)",
                  y = "Local merging contribution (M)")
  ggplot2::ggsave(file.path(figure_dir, "degree_vs_M.pdf"), p_scores,
                  width = 13, height = 9)

  p_stability <- ggplot2::ggplot(stability,
     ggplot2::aes(x = .data$variant, y = .data$spearman_M,
                  shape = .data$side)) +
    ggplot2::geom_point(size = 2.2) +
    ggplot2::facet_wrap(~ wave) +
    ggplot2::coord_cartesian(ylim = c(-1, 1)) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::labs(x = NULL, y = "Spearman correlation vs queen + mean",
                  shape = "Filtration") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
  ggplot2::ggsave(file.path(figure_dir, "score_stability.pdf"), p_stability,
                  width = 8, height = 4.5)
}

cat("\nSensitivity results saved to:", normalizePath(root_dir), "\n")
cat("Read tables/global_sensitivity.csv, tables/local_summary.csv,\n")
cat("tables/stability_vs_queen_mean.csv, tables/graph_diagnostics.csv,\n")
cat("tables/centroid_distance_thresholds.csv (distance diagnostics only)\n")
