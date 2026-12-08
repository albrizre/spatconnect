# 02_simulation.R - Reproducible simulation study for the EES manuscript.
# The ONLY script needed (besides installed spatconnect and spdep).
# Run in RStudio: source("02_simulation.R", echo = FALSE)
# Or in a terminal: Rscript 02_simulation.R
# Output root: sim_EES/ relative to the current R working directory.
#
# Studies: 01_general/global, 01_general/local, 02_paired, 03_robust.
# Distinct random seeds and original design settings are retained.
# No previous CSV files are read. Resume is via the section checkpoint.rds.
#
# WARNING: The complete local study (64 focal areas per map) is MUCH
# slower than the pre-selected focal experiments. Plan for a long run.

for (pkg in c("spatconnect", "spdep")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Package '", pkg, "' is missing. Install it before running 02_simulation.R")
  }
}

# -------- USER SETTINGS: modify only these -------------------------------
# Select the experiments to run. The defaults reproduce the full study.
# Published per-replicate CSVs are in analysis/data/simulation/.
cfg <- list(
  output_root = file.path(getwd(), "sim_EES"),
  do_global = TRUE,
  do_local = TRUE,
  do_paired = TRUE,
  do_robust = TRUE,
  do_fdr = TRUE,
  reps_global = 150L,
  reps_local = 50L,
  reps_paired = 500L,
  reps_robust = 300L,
  reps_fdr = 500L,
  robust_sd = c(0.10, 0.30, 0.50),
  n_perm = 1999L,
  n_grid = 80L,
  alpha = 0.05
)
# Changing an experiment's simulation settings after a partial run requires
# deleting ONLY that experiment's checkpoint/output directory or choosing a
# different output_root. Leave the other subdirectories intact.
stopifnot(all(vapply(cfg[c("reps_global", "reps_local", "reps_paired",
                           "reps_robust", "reps_fdr")], function(x) x >= 1L, logical(1))),
          cfg$n_perm >= 19L, length(cfg$robust_sd) == 3L,
          all(is.finite(cfg$robust_sd)), all(cfg$robust_sd > 0),
          cfg$alpha > 0, cfg$alpha < 1)
dir.create(cfg$output_root, recursive = TRUE, showWarnings = FALSE)

# Simple text guide at the output root, available even during execution.
writeLines(c(
  "Simulation study for: Global and local indicators of spatial connectivity for areal data",
  "",
  "01_general/global: global connectivity and global Moran, 150 replicates,",
  "  null + 4 patterns x 6 strengths, 1999 permutations (default settings).",
  "  individual.csv, summary.csv, checkpoint.rds",
  "01_general/local: ALL 64 areas, 50 replicates, null + 3 patterns x 2 strengths,",
  "  1999 permutations/area; LISC, Local Moran, BH over all 64 areas.",
  "  Corrected Local Moran p column: Pr(z != E(Ii)) Sim (never folded).",
  "  areas.csv, maps.csv, summary.csv, categories.csv, checkpoint.rds",
  "01_general/fdr_null: extra 500 independent complete-null maps,",
  "  all 64 local LISC and Local Moran tests + BH; FDR = P(any BH rejection).",
  "  areas.csv, maps.csv, summary.csv, degree_summary.csv, diagnostics.pdf",
  "02_paired: 500 replicates, null + 8 paired configurations,",
  "  full global tests + only pre-specified focal area for local tests.",
  "  individual.csv, summary.csv, paired_summary.csv, example_maps.csv,",
  "  example_maps.pdf, results.pdf, checkpoint.rds",
  "03_robust: 300 replicates per SD, SD=0.10/0.30/0.50,",
  "  only small-hotspot / weak-association pairs, focal tests only.",
  "  individual.csv, pairs.csv, summary.csv, topology.csv,",
  "  example_maps.pdf, results.pdf, checkpoint.rds",
  "",
  "All tests use an 8 x 8 rook grid, mean centering, SD scaling,",
  "superlevel filtration, alpha=0.05. No BH for the single focal location.",
  "Original data-generation seeds retained for compatibility with earlier runs.",
  "Subdirectories are independent and checkpoint-resumable.",
  "The full local section is computationally intensive.",
  "All percentages in summary.csv files are stored as proportions (0 to 1)."
), file.path(cfg$output_root, "README.txt"))

# Keep a machine-readable record of the user-selected run settings.
write.csv(data.frame(parameter = names(cfg),
                     value = vapply(cfg, function(x) paste(x, collapse = ","),
                                    character(1))),
          file.path(cfg$output_root, "settings.csv"), row.names = FALSE)


# =================== run_general_global ===================
run_general_global <- function() {
  # General-study global simulation: connectivity versus Moran's I.
  # Run from the directory containing this file: Rscript sim_screen.R
  # Requires spatconnect (version 0.1.0) and spdep.
  # Outputs one row per simulated map and a summary of rejection rates.

  for (package in c("spatconnect", "spdep")) {
    if (!requireNamespace(package, quietly = TRUE)) {
      stop("Install the ", package, " package before running this simulation.")
    }
  }

  # Change these settings for a longer study after examining the screen.
  n_rep <- cfg$reps_global
  strengths <- c(0.4, 0.6, 0.8, 1.0, 1.3, 1.6)
  noise_sd <- 0.5
  moderate_fraction <- 0.7
  n_perm <- cfg$n_perm
  n_grid <- cfg$n_grid
  alpha <- cfg$alpha
  seed_noise <- 20261120L
  seed_permutations <- 510000L
  output_dir <- file.path(cfg$output_root, "01_general", "global")

  grid_size <- 8L
  n <- grid_size^2
  cell <- function(row, column) (row - 1L) * grid_size + column
  cells <- function(rows, columns) {
    as.vector(outer(rows, columns, Vectorize(cell)))
  }

  edges <- do.call(rbind, lapply(seq_len(grid_size), function(row) {
    do.call(rbind, lapply(seq_len(grid_size), function(column) {
      from <- cell(row, column)
      neighbors <- integer(0)
      if (column < grid_size) neighbors <- c(neighbors, cell(row, column + 1L))
      if (row < grid_size) neighbors <- c(neighbors, cell(row + 1L, column))
      if (!length(neighbors)) return(NULL)
      data.frame(i = rep(from, length(neighbors)), j = neighbors)
    }))
  }))

  adjacency <- matrix(0, n, n)
  adjacency[cbind(edges$i, edges$j)] <- 1
  adjacency[cbind(edges$j, edges$i)] <- 1
  weights <- spdep::mat2listw(adjacency, style = "W")

  # Each alternative has eight high and four moderately elevated areas.
  # The two joined patterns differ only in corridor width: two rows versus one.
  templates <- list(
    compact = list(
      high = cells(3:4, 3:6),
      moderate = cells(2, 3:6)
    ),
    separated = list(
      high = c(cells(3:4, 2:3), cells(3:4, 6:7)),
      moderate = c(cells(3:4, 1), cells(3:4, 8))
    ),
    joined = list(
      high = c(cells(3:4, 2:3), cells(3:4, 6:7)),
      moderate = cells(3:4, 4:5)
    ),
    thin_joined = list(
      high = c(cells(3:4, 2:3), cells(3:4, 6:7)),
      moderate = c(cell(3, 4), cell(3, 5), cell(2, 2), cell(2, 7))
    )
  )

  stopifnot(all(vapply(templates, function(template) {
    length(template$high) == 8L && length(template$moderate) == 4L &&
      !anyDuplicated(c(template$high, template$moderate))
  }, logical(1))))

  # In a given repetition and signal strength, all four patterns contain EXACTLY
  # the same 64 values. Their placement is the only difference. Repetitions use
  # independent Gaussian noise, shared across patterns and signal strengths.
  make_map <- function(template, noise, strength) {
    x <- numeric(n)
    other <- setdiff(seq_len(n), c(template$high, template$moderate))
    x[sort(template$high)] <- strength + noise[1:8]
    x[sort(template$moderate)] <- moderate_fraction * strength + noise[9:12]
    x[sort(other)] <- noise[13:n]
    x
  }

  set.seed(seed_noise)
  noise_by_rep <- matrix(rnorm(n * n_rep, sd = noise_sd), nrow = n)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  individual_path <- file.path(output_dir, "individual.csv")
  summary_path <- file.path(output_dir, "summary.csv")

  evaluate_map <- function(x, rep, scenario, strength) {
    # Common permutation seeds within a repetition reduce Monte Carlo variation
    # in the paired comparisons of scenarios and intensities.
    permutation_seed <- seed_permutations + rep
    global_time <- system.time({
      global <- spatconnect::global_connectivity(
        x, edges, reference = "mean", scale = "sd",
        side = "superlevel", n_perm = n_perm, n_grid = n_grid,
        seed = permutation_seed
      )
    })["elapsed"]
    moran_time <- system.time({
      set.seed(permutation_seed)
      moran <- spdep::moran.mc(
        as.numeric(scale(x)), weights, nsim = n_perm,
        alternative = "greater"
      )
    })["elapsed"]
    data.frame(
      rep = rep, scenario = scenario, strength = strength,
      p_connectivity = global$p_value, p_moran = moran$p.value,
      connectivity_reject = global$p_value < alpha,
      moran_reject = moran$p.value < alpha,
      connectivity_seconds = unname(global_time),
      moran_seconds = unname(moran_time)
    )
  }

  # Resume from the last fully completed replicate, including all 25 maps.
  checkpoint_path <- file.path(output_dir, "checkpoint.rds")
  settings <- list(version = 1L, n_rep = n_rep, strengths = strengths,
                   noise_sd = noise_sd, moderate_fraction = moderate_fraction,
                   n_perm = n_perm, n_grid = n_grid, alpha = alpha,
                   seed_noise = seed_noise, seed_permutations = seed_permutations)
  if (file.exists(checkpoint_path)) {
    checkpoint <- readRDS(checkpoint_path)
    if (!identical(checkpoint$settings, settings))
      stop("Global checkpoint incompatible; use another output_root.")
    rows_by_rep <- checkpoint$rows_by_rep
    last_rep <- checkpoint$last_rep
    cat("[Global] Resuming from replicate", last_rep, "\n")
  } else {
    rows_by_rep <- list()
    last_rep <- 0L
  }
  if (last_rep < n_rep) {
    for (rep in seq.int(last_rep + 1L, n_rep)) {
      noise <- noise_by_rep[, rep]
      current <- list(evaluate_map(noise, rep, "null", 0))
      for (strength in strengths) {
        for (scenario in names(templates)) {
          x <- make_map(templates[[scenario]], noise, strength)
          current[[length(current) + 1L]] <-
            evaluate_map(x, rep, scenario, strength)
        }
      }
      rows_by_rep[[rep]] <- do.call(rbind, current)
      saveRDS(list(settings = settings, rows_by_rep = rows_by_rep,
                   last_rep = rep), checkpoint_path)
      if (rep %% 5L == 0L || rep == n_rep) {
        write.csv(do.call(rbind, rows_by_rep), individual_path,
                  row.names = FALSE)
        cat("[Global] Completed", rep, "of", n_rep, "replicates\n")
      }
    }
  }
  individual <- do.call(rbind, rows_by_rep)
  stopifnot(nrow(individual) == n_rep * (1L + length(templates) * length(strengths)))
  write.csv(individual, individual_path, row.names = FALSE)

  groups <- split(individual, interaction(individual$scenario,
                                          individual$strength, drop = TRUE))
  summary_rows <- lapply(groups, function(group) {
    difference <- as.numeric(group$connectivity_reject) -
      as.numeric(group$moran_reject)
    data.frame(
      scenario = group$scenario[1], strength = group$strength[1],
      n_rep = nrow(group),
      connectivity_rate = mean(group$connectivity_reject),
      moran_rate = mean(group$moran_reject),
      rate_difference = mean(difference),
      difference_mc_se = sd(difference) / sqrt(nrow(group)),
      connectivity_only = sum(difference == 1),
      moran_only = sum(difference == -1),
      connectivity_seconds_mean = mean(group$connectivity_seconds),
      moran_seconds_mean = mean(group$moran_seconds)
    )
  })
  summary <- do.call(rbind, summary_rows)
  summary <- summary[order(summary$strength, summary$scenario), ]
  rownames(summary) <- NULL
  write.csv(summary, summary_path, row.names = FALSE)
  print(summary[, c("scenario", "strength", "n_rep", "connectivity_rate",
                    "moran_rate", "rate_difference", "difference_mc_se")],
        row.names = FALSE)
  cat("Results saved in", output_dir, "\n")

}


# =================== run_general_local ===================
run_general_local <- function() {
  # Local simulation screen: LISC and Local Moran on the paired maps used by
  # sim_screen.R. Run from the directory containing this file:
  # Rscript sim_local.R
  #
  # This runs the complete 64-area local analysis, with BH over all 64 areas.
  # It is substantially slower than the focal-area experiments.

  for (package in c("spatconnect", "spdep")) {
    if (!requireNamespace(package, quietly = TRUE)) {
      stop("Install the ", package, " package before running this simulation.")
    }
  }

  n_rep <- cfg$reps_local
  strengths <- c(0.8, 1.0)
  noise_sd <- 0.5
  moderate_fraction <- 0.7
  n_perm <- cfg$n_perm
  alpha <- cfg$alpha
  seed_noise <- 20261120L
  seed_local <- 610000L
  output_dir <- file.path(cfg$output_root, "01_general", "local")

  grid_size <- 8L
  n <- grid_size^2
  cell <- function(row, column) (row - 1L) * grid_size + column
  cells <- function(rows, columns) {
    as.vector(outer(rows, columns, Vectorize(cell)))
  }

  edges <- do.call(rbind, lapply(seq_len(grid_size), function(row) {
    do.call(rbind, lapply(seq_len(grid_size), function(column) {
      from <- cell(row, column)
      neighbors <- integer(0)
      if (column < grid_size) neighbors <- c(neighbors, cell(row, column + 1L))
      if (row < grid_size) neighbors <- c(neighbors, cell(row + 1L, column))
      if (!length(neighbors)) return(NULL)
      data.frame(i = rep(from, length(neighbors)), j = neighbors)
    }))
  }))
  adjacency <- matrix(0, n, n)
  adjacency[cbind(edges$i, edges$j)] <- 1
  adjacency[cbind(edges$j, edges$i)] <- 1
  weights <- spdep::mat2listw(adjacency, style = "W")

  # Match the three configurations in sim_screen.R exactly.
  high_blocks <- c(cells(3:4, 2:3), cells(3:4, 6:7))
  templates <- list(
    separated = list(
      high = high_blocks,
      moderate = c(cells(3:4, 1), cells(3:4, 8)),
      bridge = integer(0), shoulder = integer(0)
    ),
    joined = list(
      high = high_blocks, moderate = cells(3:4, 4:5),
      bridge = cells(3:4, 4:5), shoulder = integer(0)
    ),
    thin_joined = list(
      high = high_blocks,
      moderate = c(cell(3, 4), cell(3, 5), cell(2, 2), cell(2, 7)),
      bridge = c(cell(3, 4), cell(3, 5)),
      shoulder = c(cell(2, 2), cell(2, 7))
    )
  )
  stopifnot(all(vapply(templates, function(t) {
    length(t$high) == 8L && length(t$moderate) == 4L &&
      !anyDuplicated(c(t$high, t$moderate)) &&
      all(t$bridge %in% t$moderate) && all(t$shoulder %in% t$moderate)
  }, logical(1))))

  # For the first n_rep repetitions, these are the same maps as in sim_screen.R.
  # Every paired alternative has the same 64 values in different positions.
  make_map <- function(template, noise, strength) {
    x <- numeric(n)
    other <- setdiff(seq_len(n), c(template$high, template$moderate))
    x[sort(template$high)] <- strength + noise[1:8]
    x[sort(template$moderate)] <- moderate_fraction * strength + noise[9:12]
    x[sort(other)] <- noise[13:n]
    x
  }

  area_category <- function(template) {
    category <- rep("other", n)
    category[template$high] <- "high"
    category[template$moderate] <- "flank"
    category[template$bridge] <- "bridge"
    category[template$shoulder] <- "shoulder"
    category
  }

  set.seed(seed_noise)
  noise_by_rep <- matrix(rnorm(n * n_rep, sd = noise_sd), nrow = n)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  checkpoint_path <- file.path(output_dir, "checkpoint.rds")
  area_path <- file.path(output_dir, "areas.csv")
  map_path <- file.path(output_dir, "maps.csv")

  settings <- list(version = 2L, p_method = "Pr(z != E(Ii)) Sim",
                   moran_no_repeat_in_row = TRUE,
                   n_rep = n_rep, strengths = strengths, noise_sd = noise_sd,
                   moderate_fraction = moderate_fraction, n_perm = n_perm,
                   alpha = alpha, seed_noise = seed_noise, seed_local = seed_local,
                   templates = templates)
  if (file.exists(checkpoint_path)) {
    checkpoint <- readRDS(checkpoint_path)
    if (!identical(checkpoint$settings, settings)) {
      stop("Existing checkpoint has different settings. Use a new output_dir.")
    }
    area_parts <- checkpoint$area_parts
    map_parts <- checkpoint$map_parts
    last_rep <- checkpoint$last_rep
    cat("Resuming after repetition", last_rep, "\n")
  } else {
    area_parts <- list()
    map_parts <- list()
    last_rep <- 0L
  }

  evaluate_map <- function(x, rep, scenario, strength, template) {
    z <- as.numeric(scale(x))
    # The same permutation seed is used for paired patterns within a replicate.
    seed <- seed_local + rep
    connectivity_time <- system.time({
      local <- spatconnect::local_connectivity(
        x, edges, reference = "mean", scale = "sd",
        side = "superlevel", n_perm = n_perm,
        adjust = "BH", alpha = alpha,         significance = "unadjusted", progress = FALSE, seed = seed
      )
    })["elapsed"]
    moran_time <- system.time({
      set.seed(seed)
      moran <- spdep::localmoran_perm(
        z, weights, nsim = n_perm, alternative = "two.sided",
        no_repeat_in_row = TRUE
      )
    })["elapsed"]
    # Two-sided conditional simulated p-value, NOT the folded [0, 0.5] rank.
    p_column <- "Pr(z != E(Ii)) Sim"
    if (!(p_column %in% colnames(moran)))
      stop("Missing two-sided Local Moran simulation p-value in spdep output.")

    p_c <- local$results$p_value
    bh_c <- local$results$p_adjusted
    p_m <- moran[, p_column]
    bh_m <- p.adjust(p_m, "BH")
    stopifnot(length(p_c) == n, length(bh_c) == n, length(p_m) == n,
              !anyNA(c(p_c, bh_c, p_m, bh_m)))
    c_nom <- p_c < alpha
    m_nom <- p_m < alpha
    c_bh <- bh_c < alpha
    m_bh <- bh_m < alpha
    bridge <- template$bridge
    categories <- area_category(template)

    areas <- data.frame(
      rep = rep, scenario = scenario, strength = strength,
      area = seq_len(n), row = base::rep(seq_len(grid_size), each = grid_size),
      column = base::rep(seq_len(grid_size), times = grid_size),
      category = categories, x = x, z = z,
      M = local$results$M, q_entry = local$results$q_entry,
      p_connectivity = p_c, bh_connectivity = bh_c,
      local_moran = moran[, "Ii"], p_moran = p_m, bh_moran = bh_m,
      connectivity_nominal = c_nom, moran_nominal = m_nom,
      connectivity_bh = c_bh, moran_bh = m_bh,
      moran_HH_nominal = m_nom & (z > 0) & (moran[, "Ii"] > 0),
      moran_HH_bh = m_bh & (z > 0) & (moran[, "Ii"] > 0)
    )
    maps <- data.frame(
      rep = rep, scenario = scenario, strength = strength,
      n_connectivity_nominal = sum(c_nom), n_moran_nominal = sum(m_nom),
      n_connectivity_bh = sum(c_bh), n_moran_bh = sum(m_bh),
      overlap_nominal = sum(c_nom & m_nom),
      overlap_bh = sum(c_bh & m_bh),
      bridge_any_connectivity_nominal =
        if (length(bridge)) any(c_nom[bridge]) else NA,
      bridge_any_moran_nominal =
        if (length(bridge)) any(m_nom[bridge]) else NA,
      bridge_any_connectivity_bh =
        if (length(bridge)) any(c_bh[bridge]) else NA,
      bridge_any_moran_bh =
        if (length(bridge)) any(m_bh[bridge]) else NA,
      bridge_any_q2 =
        if (length(bridge)) any(local$results$q_entry[bridge] >= 2) else NA,
      background_connectivity_bh = sum(c_bh[categories == "other"]),
      background_moran_bh = sum(m_bh[categories == "other"]),
      connectivity_seconds = unname(connectivity_time),
      moran_seconds = unname(moran_time)
    )
    list(areas = areas, maps = maps)
  }

  if (last_rep < n_rep) {
    for (rep_index in seq.int(last_rep + 1L, n_rep)) {
      noise <- noise_by_rep[, rep_index]
      cases <- list(list(scenario = "null", strength = 0,
                         template = list(high = integer(0),
                                         moderate = integer(0),
                                         bridge = integer(0),
                                         shoulder = integer(0)),
                         x = noise))
      for (strength in strengths) {
        for (scenario in names(templates)) {
          template <- templates[[scenario]]
          cases[[length(cases) + 1L]] <- list(
            scenario = scenario, strength = strength, template = template,
            x = make_map(template, noise, strength)
          )
        }
      }
      for (case in cases) {
        result <- evaluate_map(case$x, rep_index, case$scenario,
                               case$strength, case$template)
        area_parts[[length(area_parts) + 1L]] <- result$areas
        map_parts[[length(map_parts) + 1L]] <- result$maps
      }
      # Complete-repetition checkpoint; an interrupted run can be restarted.
      saveRDS(list(settings = settings, area_parts = area_parts,
                   map_parts = map_parts, last_rep = rep_index),
              checkpoint_path)
      cat("Completed", rep_index, "of", n_rep, "repetitions\n")
      if (rep_index %% 5L == 0L || rep_index == n_rep) {
        write.csv(do.call(rbind, area_parts), area_path, row.names = FALSE)
        write.csv(do.call(rbind, map_parts), map_path, row.names = FALSE)
      }
    }
  }

  areas <- do.call(rbind, area_parts)
  maps <- do.call(rbind, map_parts)
  write.csv(areas, area_path, row.names = FALSE)
  write.csv(maps, map_path, row.names = FALSE)

  # "Other" areas are shown descriptively; they are not automatically
  # true null hypotheses for LISC under an alternative map.
  mean_or_na <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  map_groups <- split(maps, interaction(maps$scenario, maps$strength, drop = TRUE))
  summary_rows <- lapply(map_groups, function(g) data.frame(
    scenario = g$scenario[1], strength = g$strength[1], n_rep = nrow(g),
    mean_connectivity_nominal = mean(g$n_connectivity_nominal),
    mean_moran_nominal = mean(g$n_moran_nominal),
    mean_connectivity_bh = mean(g$n_connectivity_bh),
    mean_moran_bh = mean(g$n_moran_bh),
    any_connectivity_bh = mean(g$n_connectivity_bh > 0),
    any_moran_bh = mean(g$n_moran_bh > 0),
    mean_overlap_nominal = mean(g$overlap_nominal),
    mean_overlap_bh = mean(g$overlap_bh),
    bridge_any_connectivity_nominal = mean_or_na(g$bridge_any_connectivity_nominal),
    bridge_any_moran_nominal = mean_or_na(g$bridge_any_moran_nominal),
    bridge_any_connectivity_bh = mean_or_na(g$bridge_any_connectivity_bh),
    bridge_any_moran_bh = mean_or_na(g$bridge_any_moran_bh),
    bridge_any_q2 = mean_or_na(g$bridge_any_q2),
    mean_background_connectivity_bh = mean(g$background_connectivity_bh),
    mean_background_moran_bh = mean(g$background_moran_bh),
    mean_connectivity_seconds = mean(g$connectivity_seconds),
    mean_moran_seconds = mean(g$moran_seconds)
  ))
  summary <- do.call(rbind, summary_rows)
  summary <- summary[order(summary$strength, summary$scenario), ]
  rownames(summary) <- NULL
  write.csv(summary, file.path(output_dir, "summary.csv"), row.names = FALSE)

  area_groups <- split(areas, interaction(areas$scenario, areas$strength,
                                          areas$category, drop = TRUE))
  category_rows <- lapply(area_groups, function(g) data.frame(
    scenario = g$scenario[1], strength = g$strength[1],
    category = g$category[1], n_rep = length(unique(g$rep)),
    areas_per_map = nrow(g) / length(unique(g$rep)),
    connectivity_nominal_rate = mean(g$connectivity_nominal),
    moran_nominal_rate = mean(g$moran_nominal),
    connectivity_bh_rate = mean(g$connectivity_bh),
    moran_bh_rate = mean(g$moran_bh),
    q2_rate = mean(g$q_entry >= 2),
    mean_M = mean(g$M)
  ))
  categories <- do.call(rbind, category_rows)
  categories <- categories[order(categories$strength, categories$scenario,
                                 categories$category), ]
  rownames(categories) <- NULL
  write.csv(categories, file.path(output_dir, "categories.csv"),
            row.names = FALSE)

  print(summary[, c("scenario", "strength", "n_rep",
                    "mean_connectivity_bh", "mean_moran_bh",
                    "bridge_any_connectivity_nominal",
                    "bridge_any_moran_nominal")], row.names = FALSE)
  cat("Results saved in", output_dir, "\n")

}


# =================== run_paired ===================
run_paired <- function() {
  # Paired global and focal-local simulation for spatial connectivity.
  # Module 2 in 02_simulation.R: full global test + focal local test.
  # Requires the packages spatconnect and spdep.

  for (pkg in c("spatconnect", "spdep")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install ", pkg, " first.")
  }

  # 1. Settings --------------------------------------------------------------
  n_rep <- cfg$reps_paired            # 500 original paired replicates
  n_perm <- cfg$n_perm
  n_grid <- cfg$n_grid                    # same global integration grid as sim_screen.R
  alpha <- cfg$alpha
  seed_data <- 20261121L
  seed_perm <- 720000L
  output_dir <- file.path(cfg$output_root, "02_paired")

  grid_size <- 8L
  n <- grid_size^2
  cell <- function(row, col) (row - 1L) * grid_size + col
  xy <- expand.grid(col = seq_len(grid_size), row = seq_len(grid_size))
  adjacency <- 1L * (as.matrix(dist(xy, method = "manhattan")) == 1)
  neighbors <- lapply(seq_len(n), function(i) which(adjacency[i, ] == 1L))
  edges <- as.data.frame(which(adjacency == 1L & upper.tri(adjacency), arr.ind = TRUE))
  names(edges) <- c("i", "j")
  weights <- spdep::mat2listw(adjacency, style = "W")

  focal <- cell(4, 4)
  north <- cell(3, 4)
  east <- cell(4, 5)
  west <- cell(4, 3)
  south <- cell(5, 4)
  diagonal <- cell(3, 5)           # connects north and east without focal
  distant <- cell(7, 7)            # swap partner, outside focal neighborhood
  stopifnot(setequal(neighbors[[focal]], c(north, east, west, south)))

  # The general/local experiment above recomputes Local Moran on all areas.
  # Do not run the earlier redundant "moran_recomputed" step here.

  # 2. Controlled pairs -----------------------------------------------------
  # The two high-valued blocks have 2 or 4 areas each. All high values exceed
  # the focal value; all other cells are below it. The west and south neighbors
  # are inactive (below the sample mean). Thus no later entry can credit focal.
  # In the 'merging' map the diagonal is low: q_entry = 2. In 'attachment' it
  # is high: q_entry = 1. The identical high value is moved from a distant cell.
  # Within a pair the focal value, its four neighbors, graph, AND marginal
  # distribution are identical. Only one exchange outside its neighborhood
  # changes the configuration. Background values have bounded random jitter.
  make_pair <- function(draw, size, contrast) {
    if (size == "small") {
      high <- c(north, cell(2, 4), east, cell(4, 6), distant)
    } else {
      high <- c(north, cell(2, 4), cell(3, 3), cell(2, 3),
                east, cell(4, 6), cell(5, 5), cell(5, 6), distant)
    }

    x <- 0.12 * draw                     # background in (-0.12, 0.12)
    x[high] <- 1.10 + 0.10 * draw[high]  # high values in (1, 1.2)
    x[focal] <- 0.60 + 0.08 * draw[focal]
    if (contrast == "ordinary") {
      x[c(west, south)] <- -0.20 + 0.05 * draw[c(west, south)]
    } else {
      # Negative neighbors approximately cancel the positive neighbors' values.
      # Centering by the sample mean means the lag is near, not exactly, zero.
      x[west] <- -x[north] + 0.05 * draw[west]
      x[south] <- -x[east] + 0.05 * draw[south]
    }
    y <- x
    y[c(diagonal, distant)] <- x[c(distant, diagonal)]
    stopifnot(identical(sort(x), sort(y)),
              identical(x[c(focal, neighbors[[focal]])],
                        y[c(focal, neighbors[[focal]])]))
    list(merging = x, attachment = y)
  }

  # 3. Focal LISC: exact score from the manuscript's allocation rule ----------
  # We test only the pre-specified focal area, not all 64 areas. This avoids
  # running local_connectivity for every vertex in every permutation. The score
  # has precisely the same definition; it is checked against the package below.
  # Return the component containing 'start' among vertices in 'active'.
  component <- function(start, active) {
    visited <- rep(FALSE, n)
    visited[start] <- TRUE
    queue <- start
    while (length(queue)) {
      v <- queue[1L]
      queue <- queue[-1L]
      next_v <- neighbors[[v]]
      next_v <- next_v[active[next_v] & !visited[next_v]]
      visited[next_v] <- TRUE
      queue <- c(queue, next_v)
    }
    visited
  }

  focal_score <- function(z) {
    if (z[focal] <= 0) return(c(M = 0, q = 0))
    nb <- neighbors[[focal]]

    # At entry, identify distinct components among higher-valued neighbors.
    active <- z > z[focal]
    remaining <- nb[active[nb]]
    q <- 0L
    while (length(remaining)) {
      seen <- component(remaining[1L], active)
      remaining <- remaining[!seen[remaining]]
      q <- q + 1L
    }
    M <- q * z[focal] / 2

    # The focal vertex also receives credit when a lower, positive neighbor j
    # later enters: z[j] / (2*k), where k is the number of j's neighbors in
    # the previously active component containing focal.
    later <- nb[z[nb] > 0 & z[nb] < z[focal]]
    for (j in later) {
      seen <- component(focal, z > z[j])
      k <- sum(seen[neighbors[[j]]])
      M <- M + z[j] / (2 * k)
    }
    c(M = M, q = q)
  }

  # Moran's Ii with row-standardized weights, as in the earlier simulation.
  # Here mean(z^2) is the denominator used by spdep::localmoran(mlvar=TRUE).
  focal_moran <- function(z) {
    z[focal] * mean(z[neighbors[[focal]]]) / mean(z^2)
  }

  # Same conditional permutations for BOTH statistics and both paired maps.
  # Sampling without replacement from the sorted pool guarantees the same null
  # distribution for both maps, even with a finite number of permutations.
  local_null <- function(z, seed) {
    set.seed(seed)
    pool <- sort(z[-focal])
    other <- setdiff(seq_len(n), focal)
    zp <- z
    res <- matrix(NA_real_, nrow = n_perm, ncol = 2L,
                  dimnames = list(NULL, c("M", "I")))
    for (r in seq_len(n_perm)) {
      zp[other] <- sample(pool, length(pool), replace = FALSE)
      res[r, ] <- c(focal_score(zp)["M"], focal_moran(zp))
    }
    res
  }

  # 4. Evaluation -----------------------------------------------------------
  evaluate_map <- function(x, rep, size, contrast, role, null_scores, seed,
                           check_package = FALSE) {
    z <- as.numeric(scale(x))
    local <- focal_score(z)
    Ii <- focal_moran(z)
    stopifnot(!anyDuplicated(z[z > 0]))

    # A two-sided rank p-value for Moran: twice the smaller tail probability,
    # capped at 1. This is NOT the folded [0,0.5] p-value from the old script.
    # Both procedures include the observed realization; ties count in the tail.
    tol <- 1e-12
    p_lisc <- (1 + sum(null_scores[, "M"] >= local["M"] - tol)) / (n_perm + 1)
    p_upper <- (1 + sum(null_scores[, "I"] >= Ii - tol)) / (n_perm + 1)
    p_lower <- (1 + sum(null_scores[, "I"] <= Ii + tol)) / (n_perm + 1)
    p_moran <- min(1, 2 * min(p_upper, p_lower))
    lag_z <- mean(z[neighbors[[focal]]])

    # Check observed quantities against the existing package; only 19 random
    # permutations are needed for this validation (we compare scores, not p).
    if (check_package) {
      validation <- spatconnect::local_connectivity(
        x, edges, reference = "mean", scale = "sd", side = "superlevel",
        n_perm = 19L, progress = FALSE, seed = seed
      )$results
      moran_check <- spdep::localmoran(z, weights)[focal, "Ii"]
      stopifnot(abs(validation$M[focal] - local["M"]) < 1e-8,
                validation$q_entry[focal] == local["q"],
                abs(moran_check - Ii) < 1e-8)
    }

    # Global test uses the package implementation used in the earlier study.
    global_time <- system.time({
      global <- spatconnect::global_connectivity(
        x, edges, reference = "mean", scale = "sd", side = "superlevel",
        n_perm = n_perm, n_grid = n_grid, seed = seed
      )
    })["elapsed"]
    set.seed(seed)
    global_moran <- spdep::moran.mc(z, weights, nsim = n_perm,
                                   alternative = "greater")
    # Use the simulated statistics returned by moran.mc to obtain both tails.
    # The last element is the observed statistic; including it avoids p = 0.
    I_obs <- unname(global_moran$statistic)
    I_ref <- global_moran$res
    stopifnot(length(I_ref) == n_perm + 1L, abs(tail(I_ref, 1L) - I_obs) < tol)
    p_global_upper <- mean(I_ref >= I_obs - tol)
    p_global_lower <- mean(I_ref <= I_obs + tol)
    p_global_two <- min(1, 2 * min(p_global_upper, p_global_lower))

    # No BH for the single *a priori* focal location; previous full-map study
    # remains the appropriate setting to assess BH over the whole map.
    data.frame(rep = rep, size = size, contrast = contrast, role = role,
      focal_value = z[focal], spatial_lag = lag_z,
      q_entry = unname(local["q"]), M = unname(local["M"]),
      M_null_mean = mean(null_scores[, "M"]),
      local_moran = Ii, p_lisc = unname(p_lisc), p_moran = p_moran,
      p_moran_upper = p_upper,
      lisc_reject = p_lisc < alpha, moran_reject = p_moran < alpha,
      moran_HH = p_moran < alpha && z[focal] > 0 && lag_z > 0,
      moran_HH_upper = p_upper < alpha && z[focal] > 0 && lag_z > 0,
      p_global_connectivity = global$p_value,
      p_global_moran = p_global_upper,
      p_global_moran_two = p_global_two,
      global_connectivity_reject = global$p_value < alpha,
      global_moran_reject = p_global_upper < alpha,
      global_moran_two_reject = p_global_two < alpha,
      global_moran_I = I_obs,
      global_connectivity_seconds = unname(global_time),
      row.names = NULL)
  }

  # 5. Illustrate the design before the simulation -------------------------
  # One page per block size; same colour scale across all eight maps.
  # The black square is the focal area, gold the immediate neighbors, and
  # dashed purple the two cells exchanged to alter only the remote topology.
  plot_examples <- function(draw, path) {
    example_pairs <- list()
    for (size in c("small", "large")) {
      for (contrast in c("ordinary", "balanced")) {
        example_pairs[[paste(size, contrast, sep = "_")]] <- make_pair(draw, size, contrast)
      }
    }
    all_z <- unlist(lapply(example_pairs, function(pair) {
      lapply(pair, function(x) as.numeric(scale(x)))
    }))
    lim <- ceiling(max(abs(all_z)) * 2) / 2
    colors <- grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101)
    cuts <- seq(-lim, lim, length.out = length(colors) + 1L)

    grDevices::pdf(path, width = 10, height = 9)
    on.exit(grDevices::dev.off(), add = TRUE)
    for (size in c("small", "large")) {
      layout(matrix(c(1, 2, 5, 3, 4, 5), nrow = 2, byrow = TRUE),
             widths = c(1, 1, 0.20))
      par(oma = c(3.5, 0.5, 3, 0.5))
      for (contrast in c("ordinary", "balanced")) {
        pair <- example_pairs[[paste(size, contrast, sep = "_")]]
        for (role in c("merging", "attachment")) {
          z <- as.numeric(scale(pair[[role]]))
          score <- focal_score(z)
          par(mar = c(0.5, 0.5, 3.5, 0.5))
          plot.new()
          plot.window(xlim = c(0.5, grid_size + 0.5),
                      ylim = c(0.5, grid_size + 0.5), asp = 1,
                      xaxs = "i", yaxs = "i")
          yy <- grid_size + 1L - xy$row    # row 1 at the top
          rect(xy$col - 0.5, yy - 0.5, xy$col + 0.5, yy + 0.5,
               col = colors[findInterval(z, cuts, all.inside = TRUE)],
               border = "#D0D0D0", lwd = 0.6)
          # Borders sit slightly inside each cell, so all shared edges remain legible.
          outline <- function(ids, color, line_type = 1, line_width = 2) {
            rect(xy$col[ids] - 0.44, yy[ids] - 0.44,
                 xy$col[ids] + 0.44, yy[ids] + 0.44,
                 border = color, lwd = line_width, lty = line_type)
          }
          outline(neighbors[[focal]], "#C28A00", line_width = 2.2)
          outline(c(diagonal, distant), "#54278F", line_type = 2, line_width = 2.6)
          outline(focal, "black", line_width = 3)
          text(xy$col[focal], yy[focal], "i", font = 2, cex = 1.25,
               col = if (abs(z[focal]) > lim * 0.55) "white" else "black")
          title(main = paste(if (contrast == "ordinary") "Positive association" else "Weak association",
                             if (role == "merging") "Merging" else "Attachment", sep = " | "),
                cex.main = 0.98, line = 1.8)
          mtext(sprintf("q = %d   |   M = %.2f   |   Local Moran = %.2f",
                        score["q"], score["M"], focal_moran(z)), side = 3,
                line = 0.35, cex = 0.87)
        }
      }
      # One common colour scale for the four panels.
      par(mar = c(4, 0.5, 4, 3.5))
      plot.new()
      plot.window(xlim = c(0, 1), ylim = c(-lim, lim), xaxs = "i", yaxs = "i")
      rect(0.2, head(cuts, -1), 0.75, tail(cuts, -1), col = colors, border = NA)
      axis(4, at = pretty(c(-lim, lim), n = 5), las = 1, cex.axis = 0.85)
      mtext("z", side = 4, line = 2.3, cex = 0.9)
      mtext(paste(if (size == "small") "Small hotspots (2 cells each)" else "Large hotspots (4 cells each)",
                  "- paired maps"), side = 3, outer = TRUE, line = 1, font = 2, cex = 1.2)
      mtext("Black: focal area   |   Gold: immediate neighbors   |   Purple dashed: exchanged cells",
            side = 1, outer = TRUE, line = 1.5, cex = 0.9)
      mtext("Within each pair the focal observation and its neighbors are identical.",
            side = 1, outer = TRUE, line = 0.3, cex = 0.83)
    }
  }

  # 6. Run and checkpoint ---------------------------------------------------
  set.seed(seed_data)
  draws <- matrix(runif(n * n_rep, -1, 1), nrow = n)
  set.seed(seed_data + 1L)
  null_draws <- matrix(rnorm(n * n_rep), nrow = n)
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  plot_examples(draws[, 1L], file.path(output_dir, "example_maps.pdf"))
  checkpoint_path <- file.path(output_dir, "checkpoint.rds")
  settings <- list(version = 3L, n_rep = n_rep, n_perm = n_perm,
                   n_grid = n_grid, alpha = alpha, seed_data = seed_data,
                   seed_perm = seed_perm)
  if (file.exists(checkpoint_path)) {
    checkpoint <- readRDS(checkpoint_path)
    if (!identical(checkpoint$settings, settings)) stop("Use a new output directory.")
    results <- checkpoint$results
    examples <- checkpoint$examples
    last_rep <- checkpoint$last_rep
  } else {
    results <- list()
    examples <- list()
    last_rep <- 0L
  }

  if (last_rep < n_rep) {
    for (r in seq.int(last_rep + 1L, n_rep)) {
      # Global homogeneous null: pre-specified focal area receives random value.
      x0 <- null_draws[, r]
      seed <- seed_perm + 100L * r
      ns <- local_null(as.numeric(scale(x0)), seed)
      results[[length(results) + 1L]] <- evaluate_map(
        x0, r, "null", "null", "null", ns, seed, r == 1L)

      pair_id <- 0L
      for (size in c("small", "large")) {
        for (contrast in c("ordinary", "balanced")) {
          pair_id <- pair_id + 1L
          seed <- seed_perm + 100L * r + pair_id
          pair <- make_pair(draws[, r], size, contrast)
          z1 <- as.numeric(scale(pair$merging))
          z2 <- as.numeric(scale(pair$attachment))
          stopifnot(abs(z1[focal] - z2[focal]) < 1e-12,
                    z1[focal] > 0, z2[focal] > 0,
                    all(z1[c(west, south)] < 0),
                    focal_score(z1)["q"] == 2, focal_score(z2)["q"] == 1,
                    abs(focal_score(z1)["M"] - z1[focal]) < 1e-10,
                    abs(focal_score(z2)["M"] - z2[focal] / 2) < 1e-10,
                    abs(focal_moran(z1) - focal_moran(z2)) < 1e-12)

          # Only one shared conditional null distribution per pair.
          ns <- local_null(z1, seed)
          for (role in names(pair)) {
            x <- pair[[role]]
            results[[length(results) + 1L]] <- evaluate_map(
              x, r, size, contrast, role, ns, seed, r == 1L)
            if (r == 1L) {
              examples[[length(examples) + 1L]] <- data.frame(
                size = size, contrast = contrast, role = role,
                area = seq_len(n), row = xy$row, column = xy$col,
                x = x, z = as.numeric(scale(x)), is_focal = seq_len(n) == focal)
            }
          }
        }
      }
      cat("[Paired] Completed", r, "of", n_rep, "replicates\n")
      # Save after every completed replicate; interrupting loses at most one.
      saveRDS(list(settings = settings, last_rep = r, results = results,
                   examples = examples), checkpoint_path)
      write.csv(do.call(rbind, results), file.path(output_dir, "individual.csv"),
                row.names = FALSE)
    }
  }

  # 7. Summary tables -------------------------------------------------------
  individual <- do.call(rbind, results)
  write.csv(individual, file.path(output_dir, "individual.csv"), row.names = FALSE)
  write.csv(do.call(rbind, examples), file.path(output_dir, "example_maps.csv"),
            row.names = FALSE)
  groups <- split(individual, interaction(individual$size, individual$contrast,
                         individual$role, drop = TRUE))
  summary <- do.call(rbind, lapply(groups, function(g) {
    data.frame(size = g$size[1], contrast = g$contrast[1], role = g$role[1],
      n_rep = nrow(g), mean_q = mean(g$q_entry), mean_M = mean(g$M),
      mean_local_moran = mean(g$local_moran), mean_spatial_lag = mean(g$spatial_lag),
      local_lisc_rate = mean(g$lisc_reject), local_moran_rate = mean(g$moran_reject),
      local_moran_HH_rate = mean(g$moran_HH),
      local_moran_HH_upper_rate = mean(g$moran_HH_upper),
      local_lisc_only = mean(g$lisc_reject & !g$moran_reject),
      local_moran_only = mean(g$moran_reject & !g$lisc_reject),
      global_connectivity_rate = mean(g$global_connectivity_reject),
      global_moran_rate = mean(g$global_moran_reject),
      global_moran_two_rate = mean(g$global_moran_two_reject),
      global_connectivity_only = mean(g$global_connectivity_reject & !g$global_moran_reject),
      global_moran_only = mean(g$global_moran_reject & !g$global_connectivity_reject))
  }))
  rownames(summary) <- NULL
  write.csv(summary, file.path(output_dir, "summary.csv"), row.names = FALSE)

  # Paired differences, rather than just comparing marginal rejection rates.
  a <- subset(individual, role == "merging")
  b <- subset(individual, role == "attachment")
  pairs <- merge(a, b, by = c("rep", "size", "contrast"), suffixes = c("_merge", "_attach"))
  stopifnot(all(abs(pairs$local_moran_merge - pairs$local_moran_attach) < 1e-10),
            all(abs(pairs$p_moran_merge - pairs$p_moran_attach) < 1e-10),
            all(pairs$p_lisc_merge <= pairs$p_lisc_attach))
  pair_groups <- split(pairs, interaction(pairs$size, pairs$contrast, drop = TRUE))
  paired_summary <- do.call(rbind, lapply(pair_groups, function(g) {
    local_diff <- as.integer(g$lisc_reject_merge) - as.integer(g$lisc_reject_attach)
    global_diff <- as.integer(g$global_connectivity_reject_merge) -
      as.integer(g$global_connectivity_reject_attach)
    data.frame(size = g$size[1], contrast = g$contrast[1], n_rep = nrow(g),
      mean_M_difference = mean(g$M_merge - g$M_attach),
      mean_p_lisc_difference = mean(g$p_lisc_merge - g$p_lisc_attach),
      max_abs_p_moran_difference = max(abs(g$p_moran_merge - g$p_moran_attach)),
      local_LISC_rate_difference = mean(local_diff),
      local_LISC_MCSE = sd(local_diff) / sqrt(nrow(g)),
      merge_only_LISC = mean(local_diff > 0),
      global_connectivity_rate_difference = mean(global_diff),
      global_connectivity_MCSE = sd(global_diff) / sqrt(nrow(g)),
      global_moran_rate_difference = mean(as.integer(g$global_moran_reject_merge) -
                                         as.integer(g$global_moran_reject_attach)))
  }))
  rownames(paired_summary) <- NULL
  write.csv(paired_summary, file.path(output_dir, "paired_summary.csv"), row.names = FALSE)

  # 8. Result figures -------------------------------------------------------
  # Rates are plotted separately for global and focal-local tests. Also show
  # the continuous p-values: in the large-hotspot cases, a meaningful reduction
  # in the LISC p-value may not cross alpha = 0.05.
  plot_results <- function(individual, summary, path) {
    grDevices::pdf(path, width = 10, height = 8)
    on.exit(grDevices::dev.off(), add = TRUE)

    # Explicit ordering: null, small ordinary/weak, large ordinary/weak.
    design <- data.frame(
      size = c("null", rep(c("small", "large"), each = 4)),
      contrast = c("null", rep(rep(c("ordinary", "balanced"), each = 2), 2)),
      role = c("null", rep(c("merging", "attachment"), 4)))
    key <- function(d) paste(d$size, d$contrast, d$role)
    s <- summary[match(key(design), key(summary)), ]
    stopifnot(!anyNA(s$n_rep))
    labels <- c("Null", paste(ifelse(s$size[-1L] == "small", "Small", "Large"),
      ifelse(s$contrast[-1L] == "ordinary", "positive", "weak"),
      ifelse(s$role[-1L] == "merging", "merge", "attach"), sep = " / "))
    cols <- c("#136F63", "#BB6B38", "#70849B")

    plot_rates <- function(values, legend_names, heading) {
      # Reverse order because horizontal barplots begin at the bottom.
      par(mar = c(4.5, 10.2, 5.5, 1.2), oma = rep(0, 4))
      barplot(100 * values[, ncol(values):1L, drop = FALSE],
        beside = TRUE, horiz = TRUE, names.arg = rev(labels), las = 1,
        col = cols[seq_len(nrow(values))], border = NA, xlim = c(0, 100),
        space = c(0.06, 0.65), cex.names = 0.89, xlab = "Rejection rate (%)")
      title(main = heading, line = 3.5, cex.main = 1.2)
      legend("top", inset = c(0, -0.105), xpd = NA, horiz = TRUE,
             legend = legend_names, fill = cols[seq_along(legend_names)],
             border = NA, bty = "n", cex = 0.85)
    }
    plot_rates(rbind(s$global_connectivity_rate, s$global_moran_rate,
                     s$global_moran_two_rate),
               c("Global connectivity", "Moran (upper)", "Moran (two-sided)"),
               "Global tests")
    plot_rates(rbind(s$local_lisc_rate, s$local_moran_rate, s$local_moran_HH_upper_rate),
               c("LISC (upper)", "Moran (two-sided)", "Moran (upper, HH)"),
               "Local tests at the pre-specified focal area")

    # Compare p-values in the two paired maps. Moran's p-value is identical
    # for both, so it is displayed only once in each panel.
    par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 0.8), oma = c(0, 0, 3, 0))
    alternatives <- individual[individual$role != "null", ]
    ymin <- min(0.01, alternatives$p_lisc, alternatives$p_moran)
    for (size in c("small", "large")) {
      for (contrast in c("ordinary", "balanced")) {
        g <- individual[individual$size == size & individual$contrast == contrast, ]
        merge_map <- g[g$role == "merging", ]
        attach_map <- g[g$role == "attachment", ]
        boxplot(list("LISC\nmerge" = merge_map$p_lisc,
                     "LISC\nattach" = attach_map$p_lisc,
                     "Moran\n(both maps)" = merge_map$p_moran),
                log = "y", ylim = c(ymin, 1), col = c("#136F63", "#94C7BC", "#BB6B38"),
                ylab = "p-value (log scale)", outline = FALSE,
                main = paste(if (size == "small") "Small" else "Large",
                             if (contrast == "ordinary") "positive" else "weak", sep = " / "))
        abline(h = alpha, lty = 2, col = "grey35")
      }
    }
    mtext("Focal conditional p-values: merging versus attachment",
          outer = TRUE, side = 3, line = 1, font = 2, cex = 1.1)
  }
  plot_results(individual, summary, file.path(output_dir, "results.pdf"))

  print(summary, row.names = FALSE)
  print(paired_summary, row.names = FALSE)
  cat("Results saved in", output_dir, "\n")

}


# =================== run_robust ===================
run_robust <- function() {
  # Robustness extension of the paired LISC vs Local Moran experiment.
  # Module 3 in 02_simulation.R: robustness to Gaussian noise.
  # Requirements: spatconnect (for a limited numerical check) and spdep.
  #
  # This script does NOT rerun the 500-replicate study or recompute older Moran
  # results. It studies only SMALL hotspots with WEAK local association, under
  # three levels of additive Gaussian noise. Results go into a new directory.

  for (pkg in c("spatconnect", "spdep")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Install ", pkg, " first.")
  }

  # 1. Settings -------------------------------------------------------------
  n_rep <- cfg$reps_robust
  noise_sd <- cfg$robust_sd     # SD on the original x scale
  n_perm <- cfg$n_perm
  alpha <- cfg$alpha
  seed_base <- 20261124L
  seed_permutations <- 830000L
  output_dir <- file.path(cfg$output_root, "03_robust")
  check_package <- TRUE              # validate the focal formula on first pair

  # 2. Spatial graph and focal location -------------------------------------
  grid_size <- 8L
  n <- grid_size^2
  cell <- function(row, col) (row - 1L) * grid_size + col
  xy <- expand.grid(col = seq_len(grid_size), row = seq_len(grid_size))
  adjacency <- 1L * (as.matrix(dist(xy, method = "manhattan")) == 1)
  neighbors <- lapply(seq_len(n), function(i) which(adjacency[i, ] == 1L))
  edges <- as.data.frame(which(adjacency == 1L & upper.tri(adjacency), arr.ind = TRUE))
  names(edges) <- c("i", "j")
  weights <- spdep::mat2listw(adjacency, style = "W")

  focal <- cell(4, 4)
  north <- cell(3, 4)
  east <- cell(4, 5)
  west <- cell(4, 3)
  south <- cell(5, 4)
  diagonal <- cell(3, 5)       # joining the two high-valued branches remotely
  distant <- cell(7, 7)        # exchanged with diagonal, outside focal's neighborhood
  stopifnot(setequal(neighbors[[focal]], c(north, east, west, south)))

  # 3. Build paired maps ----------------------------------------------------
  # Reproduce the 'small / balanced' template from sim_paired.R.
  # With zero additional noise, north and east belong to separate higher-valued
  # components in 'merging', but are connected via diagonal in 'attachment'.
  # Adding noise BEFORE the swap preserves the marginal distribution and the
  # focal observation with its four neighbors within every pair.
  make_base_map <- function(draw) {
    high <- c(north, cell(2, 4), east, cell(4, 6), distant)
    x <- 0.12 * draw
    x[high] <- 1.10 + 0.10 * draw[high]
    x[focal] <- 0.60 + 0.08 * draw[focal]
    x[west] <- -x[north] + 0.05 * draw[west]
    x[south] <- -x[east] + 0.05 * draw[south]
    x
  }

  make_noisy_pair <- function(draw, standard_noise, sd) {
    merging <- make_base_map(draw) + sd * standard_noise
    attachment <- merging
    attachment[c(diagonal, distant)] <- merging[c(distant, diagonal)]
    stopifnot(identical(sort(merging), sort(attachment)),
              identical(merging[c(focal, neighbors[[focal]])],
                        attachment[c(focal, neighbors[[focal]])]))
    list(merging = merging, attachment = attachment)
  }

  # 4. Focal statistics -----------------------------------------------------
  # Same focal merging allocation as the original script. The focal area earns
  # q*z_i/2 upon entry and can also receive credit from later neighboring entries.
  component <- function(start, active) {
    visited <- rep(FALSE, n)
    visited[start] <- TRUE
    queue <- start
    while (length(queue)) {
      v <- queue[1L]
      queue <- queue[-1L]
      next_v <- neighbors[[v]]
      next_v <- next_v[active[next_v] & !visited[next_v]]
      visited[next_v] <- TRUE
      queue <- c(queue, next_v)
    }
    visited
  }

  focal_score <- function(z) {
    if (z[focal] <= 0) return(c(M = 0, q = 0))
    nb <- neighbors[[focal]]
    active <- z > z[focal]
    remaining <- nb[active[nb]]
    q <- 0L
    while (length(remaining)) {
      seen <- component(remaining[1L], active)
      remaining <- remaining[!seen[remaining]]
      q <- q + 1L
    }
    M <- q * z[focal] / 2

    later <- nb[z[nb] > 0 & z[nb] < z[focal]]
    for (j in later) {
      seen <- component(focal, z > z[j])
      k <- sum(seen[neighbors[[j]]])
      M <- M + z[j] / (2 * k)
    }
    c(M = M, q = q)
  }

  # Row-standardized local Moran's I; matches spdep::localmoran(mlvar=TRUE).
  focal_moran <- function(z) {
    z[focal] * mean(z[neighbors[[focal]]]) / mean(z^2)
  }

  # Conditional random relabeling of the OTHER 63 values; the focal value stays
  # fixed. Sorting the pool and using one seed ensures the two paired maps have
  # precisely the same null draws and p-value for Local Moran.
  local_null <- function(z, seed) {
    set.seed(seed)
    pool <- sort(z[-focal])
    other <- setdiff(seq_len(n), focal)
    zp <- z
    res <- matrix(NA_real_, nrow = n_perm, ncol = 2L,
                  dimnames = list(NULL, c("M", "I")))
    for (b in seq_len(n_perm)) {
      zp[other] <- sample(pool, length(pool), replace = FALSE)
      res[b, ] <- c(focal_score(zp)["M"], focal_moran(zp))
    }
    res
  }

  # Compare focal scores with spatconnect and spdep for a few noisy examples.
  validate_scores <- function(x, seed) {
    z <- as.numeric(scale(x))
    validation <- spatconnect::local_connectivity(
      x, edges, reference = "mean", scale = "sd", side = "superlevel",
      n_perm = 19L, progress = FALSE, seed = seed)$results
    moran_check <- spdep::localmoran(z, weights)[focal, "Ii"]
    stopifnot(abs(validation$M[focal] - focal_score(z)["M"]) < 1e-8,
              validation$q_entry[focal] == focal_score(z)["q"],
              abs(moran_check - focal_moran(z)) < 1e-8)
    invisible(TRUE)
  }

  # 5. Evaluate both maps of each pair --------------------------------------
  evaluate_map <- function(x, r, sd, role, null_scores) {
    z <- as.numeric(scale(x))
    score <- focal_score(z)
    Ii <- focal_moran(z)
    stopifnot(!anyDuplicated(z[z > 0]))

    # Observed-inclusive Monte Carlo p-values. Local Moran uses a conventional
    # two-sided p-value = 2*min(tail probabilities), capped at 1.
    tol <- 1e-12
    p_lisc <- (1 + sum(null_scores[, "M"] >= score["M"] - tol)) / (n_perm + 1)
    p_upper <- (1 + sum(null_scores[, "I"] >= Ii - tol)) / (n_perm + 1)
    p_lower <- (1 + sum(null_scores[, "I"] <= Ii + tol)) / (n_perm + 1)
    p_two <- min(1, 2 * min(p_upper, p_lower))
    lag_z <- mean(z[neighbors[[focal]]])
    HH <- z[focal] > 0 && lag_z > 0

    data.frame(
      rep = r, noise_sd = sd, role = role,
      focal_z = z[focal], focal_active = z[focal] > 0,
      spatial_lag = lag_z, q_entry = unname(score["q"]), M = unname(score["M"]),
      M_null_mean = mean(null_scores[, "M"]),
      local_moran = Ii, p_lisc = unname(p_lisc),
      p_moran = p_two, p_moran_upper = p_upper,
      lisc_reject = p_lisc < alpha,
      moran_reject = p_two < alpha,
      moran_HH_upper = (p_upper < alpha) && HH,
      row.names = NULL
    )
  }

  # 6. Simulation with checkpointing ----------------------------------------
  # Reuse the same base draws and the same N(0,1) perturbations across SDs:
  # changes across levels arise from scaling the *same* noise realization.
  set.seed(seed_base)
  base_draws <- matrix(runif(n * n_rep, -1, 1), nrow = n)
  set.seed(seed_base + 1L)
  noise_draws <- matrix(rnorm(n * n_rep), nrow = n)

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  checkpoint_path <- file.path(output_dir, "checkpoint.rds")
  settings <- list(version = 2L, n_rep = n_rep, noise_sd = noise_sd,
                   n_perm = n_perm, alpha = alpha, seed_base = seed_base,
                   seed_permutations = seed_permutations)
  if (file.exists(checkpoint_path)) {
    checkpoint <- readRDS(checkpoint_path)
    if (!identical(checkpoint$settings, settings)) {
      stop("Checkpoint settings do not match. Choose a new output_dir.")
    }
    individual_parts <- checkpoint$individual_parts
    last_rep <- checkpoint$last_rep
    cat("Resuming after replicate", last_rep, "\n")
  } else {
    individual_parts <- list()
    last_rep <- 0L
  }

  if (last_rep < n_rep) {
    for (r in seq.int(last_rep + 1L, n_rep)) {
      for (j in seq_along(noise_sd)) {
        sd <- noise_sd[j]
        pair <- make_noisy_pair(base_draws[, r], noise_draws[, r], sd)
        z_merge <- as.numeric(scale(pair$merging))
        z_attach <- as.numeric(scale(pair$attachment))
        stopifnot(max(abs(z_merge[c(focal, neighbors[[focal]])] -
                          z_attach[c(focal, neighbors[[focal]])])) < 1e-12,
                  abs(focal_moran(z_merge) - focal_moran(z_attach)) < 1e-12)

        # Only once per noise level, on both maps. Does not rerun full-map LISC.
        if (check_package && r == 1L) {
          validate_scores(pair$merging, seed_permutations + j)
          validate_scores(pair$attachment, seed_permutations + j)
        }

        # One conditional null distribution shared by both maps.
        # The same seed also aligns Monte Carlo allocations across noise levels.
        null_scores <- local_null(z_merge, seed_permutations + r)
        individual_parts[[length(individual_parts) + 1L]] <- evaluate_map(
          pair$merging, r, sd, "merging", null_scores)
        individual_parts[[length(individual_parts) + 1L]] <- evaluate_map(
          pair$attachment, r, sd, "attachment", null_scores)
      }

      # Save after each complete replicate; CSV every 10 replicates.
      saveRDS(list(settings = settings, last_rep = r,
                   individual_parts = individual_parts), checkpoint_path)
      if (r %% 10L == 0L || r == n_rep) {
        write.csv(do.call(rbind, individual_parts),
                  file.path(output_dir, "individual.csv"), row.names = FALSE)
        cat("[Robust] Completed", r, "of", n_rep, "replicates\n")
      }
    }
  }

  # 7. Paired summary --------------------------------------------------------
  individual <- do.call(rbind, individual_parts)
  write.csv(individual, file.path(output_dir, "individual.csv"), row.names = FALSE)
  a <- subset(individual, role == "merging")
  b <- subset(individual, role == "attachment")
  pairs <- merge(a, b, by = c("rep", "noise_sd"), suffixes = c("_merge", "_attach"))
  stopifnot(nrow(pairs) == n_rep * length(noise_sd),
            all(abs(pairs$local_moran_merge - pairs$local_moran_attach) < 1e-12),
            all(abs(pairs$p_moran_merge - pairs$p_moran_attach) < 1e-12))

  pairs$design_preserved <- pairs$q_entry_merge == 2 & pairs$q_entry_attach == 1
  pairs$higher_q_merge <- pairs$q_entry_merge > pairs$q_entry_attach
  pairs$higher_M_merge <- pairs$M_merge > pairs$M_attach
  pairs$delta_M <- pairs$M_merge - pairs$M_attach
  pairs$delta_p_lisc <- pairs$p_lisc_merge - pairs$p_lisc_attach
  pairs$delta_reject <- as.integer(pairs$lisc_reject_merge) -
                        as.integer(pairs$lisc_reject_attach)
  write.csv(pairs, file.path(output_dir, "pairs.csv"), row.names = FALSE)

  mean_or_na <- function(x) if (!length(x)) NA_real_ else mean(x)
  mc_se <- function(x) if (length(x) < 2L) NA_real_ else sd(x) / sqrt(length(x))
  summary_rows <- lapply(split(pairs, pairs$noise_sd), function(g) {
    preserved <- g[g$design_preserved, , drop = FALSE]
    data.frame(
      noise_sd = g$noise_sd[1L], n_rep = nrow(g),
      focal_active = mean(g$focal_active_merge),
      design_preserved_rate = mean(g$design_preserved),
      higher_q_merge_rate = mean(g$higher_q_merge),
      higher_M_merge_rate = mean(g$higher_M_merge),
      mean_q_merge = mean(g$q_entry_merge),
      mean_q_attach = mean(g$q_entry_attach),
      mean_delta_M = mean(g$delta_M),
      lisc_merge_rate = mean(g$lisc_reject_merge),
      lisc_attach_rate = mean(g$lisc_reject_attach),
      lisc_rate_difference = mean(g$delta_reject),
      lisc_difference_MCSE = mc_se(g$delta_reject),
      local_moran_two_sided_rate = mean(g$moran_reject_merge),
      local_moran_HH_rate = mean(g$moran_HH_upper_merge),
      mean_p_lisc_merge = mean(g$p_lisc_merge),
      mean_p_lisc_attach = mean(g$p_lisc_attach),
      mean_p_moran = mean(g$p_moran_merge),
      # Conditional summaries are descriptive only: topology is outcome of noise.
      preserved_n = nrow(preserved),
      preserved_lisc_merge_rate = mean_or_na(preserved$lisc_reject_merge),
      preserved_lisc_attach_rate = mean_or_na(preserved$lisc_reject_attach),
      preserved_mean_delta_M = mean_or_na(preserved$delta_M)
    )
  })
  summary <- do.call(rbind, summary_rows)
  summary <- summary[order(summary$noise_sd), , drop = FALSE]
  rownames(summary) <- NULL
  write.csv(summary, file.path(output_dir, "summary.csv"), row.names = FALSE)

  # An additional table details what the noisy connectivity actually was.
  topology <- aggregate(rep ~ noise_sd + q_entry_merge + q_entry_attach,
                        data = pairs, FUN = length)
  names(topology)[names(topology) == "rep"] <- "n_pairs"
  topology$proportion <- topology$n_pairs / n_rep
  topology <- topology[order(topology$noise_sd, -topology$n_pairs), ]
  write.csv(topology, file.path(output_dir, "topology.csv"), row.names = FALSE)

  # 8. Figures --------------------------------------------------------------
  # Three pages: observed local detection, actual topology, and continuous p.
  plot_results <- function(pairs, summary, path) {
    grDevices::pdf(path, width = 9, height = 6)
    on.exit(grDevices::dev.off(), add = TRUE)
    x <- summary$noise_sd
    at <- seq(0, 1, by = 0.2)
    legend_cols <- c("#006C64", "#75B5AA", "#B45D37", "#546D8E")
    ltys <- c(1, 2, 3, 4)
    par(mar = c(4.5, 4.7, 3, 1.5))
    matplot(x, 100 * cbind(summary$lisc_merge_rate,
                           summary$lisc_attach_rate,
                           summary$local_moran_HH_rate,
                           summary$local_moran_two_sided_rate),
            type = "b", pch = 16:19, lty = ltys, col = legend_cols,
            xlab = "SD of additional Gaussian noise", ylab = "Rejection rate (%)",
            ylim = c(0, 100), xaxt = "n", main = "Focal detection as noise increases")
    axis(1, at = x, labels = sprintf("%.2f", x))
    abline(h = 5, col = "grey75", lty = 3)
    legend("topright", legend = c("LISC: merging map", "LISC: attachment map",
                                  "Local Moran: upper (HH)", "Local Moran: two-sided"),
           col = legend_cols, pch = 16:19, lty = ltys, bty = "n", cex = 0.86)

    par(mar = c(4.5, 4.7, 3, 1.5))
    matplot(x, 100 * cbind(summary$design_preserved_rate,
                           summary$higher_q_merge_rate,
                           summary$higher_M_merge_rate,
                           summary$focal_active),
            type = "b", pch = 16:19, lty = ltys, col = legend_cols,
            xlab = "SD of additional Gaussian noise", ylab = "Proportion of pairs (%)",
            ylim = c(0, 100), xaxt = "n", main = "Topological persistence of the paired design")
    axis(1, at = x, labels = sprintf("%.2f", x))
    legend("bottomleft", legend = c("Exactly q = 2 versus q = 1",
                                    "q is larger in merging map",
                                    "M is larger in merging map",
                                    "Focal area remains active"),
           col = legend_cols, pch = 16:19, lty = ltys, bty = "n", cex = 0.86)

    par(mfrow = c(1, length(x)), mar = c(4.5, 4.2, 3.0, 0.6),
        oma = c(0, 0, 1.0, 0))
    for (sd in x) {
      g <- pairs[abs(pairs$noise_sd - sd) < 1e-8, ]
      boxplot(list("LISC\nmerge" = g$p_lisc_merge,
                   "LISC\nattach" = g$p_lisc_attach,
                   "Moran\n(both)" = g$p_moran_merge),
              log = "y", ylim = c(1 / (n_perm + 1), 1),
              col = c("#006C64", "#75B5AA", "#B45D37"),
              outline = FALSE, ylab = "Conditional p-value", cex.axis = 0.8,
              main = paste0("Noise SD = ", sprintf("%.2f", sd)))
      abline(h = alpha, lty = 2, col = "grey35")
    }
    mtext("Paired conditional p-values", outer = TRUE,
          side = 3, line = 0, font = 2)
  }
  plot_results(pairs, summary, file.path(output_dir, "results.pdf"))

  # Illustrate the same underlying realization at all three noise SDs.
  plot_example_maps <- function(draw, err, path) {
    maps <- lapply(noise_sd, function(sd) make_noisy_pair(draw, err, sd))
    zlist <- unlist(lapply(maps, function(pair) lapply(pair, function(x) as.numeric(scale(x)))))
    limit <- ceiling(max(abs(zlist)) * 2) / 2
    pal <- grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101)
    cuts <- seq(-limit, limit, length.out = 102)
    grDevices::pdf(path, width = 9, height = 10.5)
    on.exit(grDevices::dev.off(), add = TRUE)
    par(mfrow = c(length(noise_sd), 2), mar = c(0.4, 0.4, 3.1, 0.4),
        oma = c(1.6, 0.5, 2, 0.5))
    for (j in seq_along(noise_sd)) {
      sd <- noise_sd[j]
      for (role in c("merging", "attachment")) {
        z <- as.numeric(scale(maps[[j]][[role]]))
        s <- focal_score(z)
        plot.new()
        plot.window(xlim = c(0.5, 8.5), ylim = c(0.5, 8.5), asp = 1,
                    xaxs = "i", yaxs = "i")
        yy <- 9L - xy$row
        rect(xy$col - 0.5, yy - 0.5, xy$col + 0.5, yy + 0.5,
             col = pal[findInterval(z, cuts, all.inside = TRUE)],
             border = "grey80", lwd = 0.7)
        for (idx in neighbors[[focal]])
          rect(xy$col[idx] - 0.44, yy[idx] - 0.44,
               xy$col[idx] + 0.44, yy[idx] + 0.44,
               border = "#D4A017", lwd = 2)
        for (idx in c(diagonal, distant))
          rect(xy$col[idx] - 0.44, yy[idx] - 0.44,
               xy$col[idx] + 0.44, yy[idx] + 0.44,
               border = "#6F42A2", lwd = 2, lty = 2)
        rect(xy$col[focal] - 0.44, yy[focal] - 0.44,
             xy$col[focal] + 0.44, yy[focal] + 0.44,
             border = "black", lwd = 3)
        text(xy$col[focal], yy[focal], "i", font = 2)
        title(main = sprintf("SD %.2f | %s | q = %d | M = %.2f",
                             sd, role, s["q"], s["M"]), cex.main = 0.9)
      }
    }
    mtext("Same replicate under increasing noise", side = 3, outer = TRUE,
          line = 0.5, font = 2)
    mtext("Black: focal | gold: neighbors | dashed purple: exchanged cells | blue: low, red: high",
          side = 1, outer = TRUE, line = 0.5, cex = 0.72)
  }
  plot_example_maps(base_draws[, 1], noise_draws[, 1],
                    file.path(output_dir, "example_maps.pdf"))

  print(summary, row.names = FALSE)
  cat("Results saved in", output_dir, "\n")

}


# =================== run_general_fdr ===================
run_general_fdr <- function() {
  for (pkg in c("spatconnect", "spdep")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Missing package: ", pkg)
    }
  }

  # ---- Settings ---------------------------------------------------------
  n_rep <- cfg$reps_fdr       # additional independent null maps
  n_perm <- cfg$n_perm          # conditional permutations per focal area
  alpha <- cfg$alpha
  noise_sd <- 0.5               # matches the null of the general/local study
  seed_data <- 20261124L        # deliberately different from 02_simulation.R
  seed_permutations <- 820000L
  save_every <- 10L

  output_dir <- file.path(cfg$output_root, "01_general", "fdr_null")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # ---- The SAME 8 x 8 rook graph used in 02_simulation.R ---------------------
  grid_size <- 8L
  n <- grid_size^2
  cell <- function(row, column) (row - 1L) * grid_size + column
  edges <- do.call(rbind, lapply(seq_len(grid_size), function(row) {
    do.call(rbind, lapply(seq_len(grid_size), function(column) {
      from <- cell(row, column)
      nb <- integer(0)
      if (column < grid_size) nb <- c(nb, cell(row, column + 1L))
      if (row < grid_size) nb <- c(nb, cell(row + 1L, column))
      if (!length(nb)) return(NULL)
      data.frame(i = rep(from, length(nb)), j = nb)
    }))
  }))
  adjacency <- matrix(0, n, n)
  adjacency[cbind(edges$i, edges$j)] <- 1
  adjacency[cbind(edges$j, edges$i)] <- 1
  weights <- spdep::mat2listw(adjacency, style = "W")
  degree <- rowSums(adjacency)

  # ---- Generate ALL null samples in advance for reproducible resuming --
  # Under the complete null, all 64 observations are iid N(0, noise_sd^2).
  # Hence ALL local exchangeability hypotheses are true in this design.
  set.seed(seed_data)
  noise_by_rep <- matrix(rnorm(n * n_rep, sd = noise_sd), nrow = n)

  settings <- list(version = 1L, n_rep = n_rep, n_perm = n_perm,
                   alpha = alpha, noise_sd = noise_sd,
                   seed_data = seed_data,
                   seed_permutations = seed_permutations,
                   grid_size = grid_size,
                   p_moran_column = "Pr(z != E(Ii)) Sim",
                   no_repeat_in_row = TRUE)
  checkpoint_path <- file.path(output_dir, "checkpoint.rds")
  areas_path <- file.path(output_dir, "areas.csv")
  maps_path <- file.path(output_dir, "maps.csv")

  if (file.exists(checkpoint_path)) {
    cp <- readRDS(checkpoint_path)
    if (!identical(cp$settings, settings)) {
      stop("Incompatible checkpoint in ", output_dir,
           ". Choose another output_dir or delete this module's checkpoint.")
    }
    area_parts <- cp$area_parts
    map_parts <- cp$map_parts
    last_rep <- cp$last_rep
    cat("[FDR] Resuming after replicate ", last_rep, "\n", sep = "")
  } else {
    area_parts <- list()
    map_parts <- list()
    last_rep <- 0L
  }

  # ---- Local tests (full map, all 64 areas) ------------------------------
  evaluate_null_map <- function(x, r) {
    z <- as.numeric(scale(x))
    seed <- seed_permutations + r

    t_lisc <- system.time({
      lc <- spatconnect::local_connectivity(
        x, edges,
        reference = "mean", scale = "sd", side = "superlevel",
        n_perm = n_perm, adjust = "BH", alpha = alpha,
        significance = "unadjusted",
        progress = FALSE, seed = seed
      )
    })["elapsed"]

    t_moran <- system.time({
      set.seed(seed)
      lm <- spdep::localmoran_perm(
        z, weights, nsim = n_perm, alternative = "two.sided",
        no_repeat_in_row = TRUE
      )
    })["elapsed"]

    p_column <- "Pr(z != E(Ii)) Sim"
    if (!(p_column %in% colnames(lm))) {
      stop("The required two-sided permutation column is absent from spdep output")
    }
    p_lisc <- as.numeric(lc$results$p_value)
    bh_lisc <- as.numeric(lc$results$p_adjusted)
    p_moran <- as.numeric(lm[, p_column])
    bh_moran <- p.adjust(p_moran, method = "BH")
    active <- z > 0

    stopifnot(length(p_lisc) == n, length(bh_lisc) == n,
              length(p_moran) == n, length(bh_moran) == n,
              !anyNA(c(p_lisc, bh_lisc, p_moran, bh_moran)),
              all(p_lisc >= 0 & p_lisc <= 1),
              all(p_moran >= 0 & p_moran <= 1),
              isTRUE(all.equal(bh_lisc, p.adjust(p_lisc, "BH"),
                               tolerance = 1e-10)))

    lisc_nom <- p_lisc < alpha
    moran_nom <- p_moran < alpha
    lisc_bh <- bh_lisc < alpha
    moran_bh <- bh_moran < alpha

    areas <- data.frame(
      rep = r, area = seq_len(n),
      row = rep(seq_len(grid_size), each = grid_size),
      column = rep(seq_len(grid_size), times = grid_size),
      degree = degree, z = z, active = active,
      M = as.numeric(lc$results$M),
      p_lisc = p_lisc, bh_lisc = bh_lisc,
      p_moran = p_moran, bh_moran = bh_moran,
      lisc_nominal = lisc_nom, moran_nominal = moran_nom,
      lisc_bh = lisc_bh, moran_bh = moran_bh
    )

    R_lisc <- sum(lisc_bh)
    R_moran <- sum(moran_bh)
    # All null hypotheses are true here. Consequently V = R,
    # FDP = 1(R > 0), and FDR = P(R > 0) for each method.
    maps <- data.frame(
      rep = r, n_active = sum(active),
      R_lisc_nominal = sum(lisc_nom), R_moran_nominal = sum(moran_nom),
      R_lisc_BH = R_lisc, R_moran_BH = R_moran,
      FDP_lisc_BH = as.integer(R_lisc > 0L),
      FDP_moran_BH = as.integer(R_moran > 0L),
      lisc_seconds = unname(t_lisc), moran_seconds = unname(t_moran)
    )
    list(areas = areas, maps = maps)
  }

  # ---- Execute / checkpoint ---------------------------------------------
  if (last_rep < n_rep) {
    for (r in seq.int(last_rep + 1L, n_rep)) {
      res <- evaluate_null_map(noise_by_rep[, r], r)
      area_parts[[r]] <- res$areas
      map_parts[[r]] <- res$maps
      # Save each complete replicate, so at most one map is lost on interruption.
      saveRDS(list(settings = settings, last_rep = r,
                   area_parts = area_parts, map_parts = map_parts),
              checkpoint_path)
      if (r %% save_every == 0L || r == n_rep) {
        write.csv(do.call(rbind, area_parts), areas_path, row.names = FALSE)
        write.csv(do.call(rbind, map_parts), maps_path, row.names = FALSE)
        cat(sprintf("[FDR] Completed %d/%d maps\n", r, n_rep))
        flush.console()
      }
    }
  }

  areas <- do.call(rbind, area_parts)
  maps <- do.call(rbind, map_parts)
  stopifnot(nrow(maps) == n_rep, nrow(areas) == n_rep * n)
  write.csv(areas, areas_path, row.names = FALSE)
  write.csv(maps, maps_path, row.names = FALSE)

  # ---- Summary ----------------------------------------------------------
  # Exact 95% binomial intervals for the probability of >= 1 BH discovery.
  # This probability equals the FDR ONLY under the complete null used here.
  summary_rows <- lapply(c("lisc", "moran"), function(method) {
    R <- maps[[paste0("R_", method, "_BH")]]
    R_nom <- maps[[paste0("R_", method, "_nominal")]]
    pvals <- areas[[paste0("p_", method)]]
    nominal <- areas[[paste0(method, "_nominal")]]
    k <- sum(R > 0)
    fdr_hat <- k / n_rep
    ci <- stats::binom.test(k, n_rep, conf.level = 0.95)$conf.int
    data.frame(
      method = method,
      n_maps = n_rep, n_areas = n,
      n_maps_with_BH_discovery = k,
      FDR_global_null = fdr_hat,
      FDR_MCSE = sqrt(fdr_hat * (1 - fdr_hat) / n_rep),
      FDR_CI95_low = ci[1], FDR_CI95_high = ci[2],
      mean_BH_discoveries_per_map = mean(R),
      mean_nominal_discoveries_per_map = mean(R_nom),
      nominal_rejection_rate_all_areas = mean(nominal),
      nominal_rejection_rate_active_areas = mean(nominal[areas$active]),
      mean_p_value_all_areas = mean(pvals),
      mean_p_value_active_areas = mean(pvals[areas$active]),
      mean_active_areas_per_map = mean(maps$n_active)
    )
  })
  summary <- do.call(rbind, summary_rows)
  write.csv(summary, file.path(output_dir, "summary.csv"), row.names = FALSE)

  # Optional diagnostic by graph vertex degree (2 corners, 3 edges, 4 interior).
  degree_groups <- split(areas, areas$degree)
  degree_summary <- do.call(rbind, lapply(degree_groups, function(g) {
    data.frame(
      degree = g$degree[1], n_observations = nrow(g),
      active_fraction = mean(g$active),
      lisc_nominal_rate = mean(g$lisc_nominal),
      moran_nominal_rate = mean(g$moran_nominal),
      lisc_BH_rate = mean(g$lisc_bh),
      moran_BH_rate = mean(g$moran_bh)
    )
  }))
  rownames(degree_summary) <- NULL
  write.csv(degree_summary, file.path(output_dir, "degree_summary.csv"),
            row.names = FALSE)

  # ---- Simple supplementary diagnostic figure ---------------------------
  grDevices::pdf(file.path(output_dir, "diagnostics.pdf"), width = 10, height = 7)
  par(mfrow = c(2, 2), mar = c(4.2, 4.5, 3, 1))
  for (method in c("lisc", "moran")) {
    R <- maps[[paste0("R_", method, "_BH")]]
    tab <- table(factor(R, levels = 0:max(1L, R)))
    barplot(tab, col = "grey70", border = "grey30",
            main = paste("BH discoveries:", toupper(method)),
            xlab = "Number of discoveries in a null map", ylab = "Maps")
  }
  for (method in c("lisc", "moran")) {
    p <- areas[[paste0("p_", method)]][areas$active]
    plot(stats::ecdf(p), xlim = c(0, 1), ylim = c(0, 1),
         main = paste("Active-area p-values:", toupper(method)),
         xlab = "p-value", ylab = "Empirical CDF", verticals = TRUE,
         do.points = FALSE)
    abline(0, 1, lty = 2, col = "grey40")
  }
  grDevices::dev.off()

  writeLines(c(
    "Empirical FDR assessment under the COMPLETE null (all 64 local hypotheses true).",
    "The underlying observations are iid N(0, 0.5^2) on a fixed 8x8 rook graph.",
    "Analysis: mean reference, SD scale, superlevel, 1999 conditional permutations.",
    "BH applied separately to the 64 local LISC and 64 Local Moran two-sided p-values.",
    "Inactive LISC areas remain in the family of 64 tests, with p=1.",
    "For complete-null maps, FDP = 1(any BH rejection), so FDR = P(any BH rejection).",
    "This experiment does NOT establish FDR control for arbitrary partial-null",
    "configurations, spatial alternatives, or dependence structures.",
    "Results: areas.csv, maps.csv, summary.csv, degree_summary.csv,",
    "         diagnostics.pdf and checkpoint.rds.",
    "All reported rates are fractions between 0 and 1."
  ), file.path(output_dir, "README.txt"))

  cat("\n[FDR] Complete. Results in: ", output_dir, "\n", sep = "")
  print(summary, row.names = FALSE, digits = 4)
}

# -------- ORCHESTRATOR ----------------------------------------------------
run_part <- function(flag, label, fun) {
  if (!isTRUE(flag)) {
    cat("SKIP:", label, "(disabled in cfg)\n")
    return(invisible(NULL))
  }
  cat("\n=== START:", label, "===\n")
  flush.console()
  started <- Sys.time()
  fun()
  elapsed <- as.numeric(difftime(Sys.time(), started, units = "mins"))
  cat("=== FINISHED:", label, sprintf("(%.1f minutes)", elapsed), "===\n")
  invisible(NULL)
}

run_part(cfg$do_global, "01_general/global", run_general_global)
run_part(cfg$do_local, "01_general/local", run_general_local)
run_part(cfg$do_fdr, "01_general/fdr_null", run_general_fdr)
run_part(cfg$do_paired, "02_paired", run_paired)
run_part(cfg$do_robust, "03_robust", run_robust)
cat("\nDone. Root output directory:", cfg$output_root, "\n")
