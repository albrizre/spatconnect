# 05 - Sensitivity to small perturbations (Supplement S1)
# Run from the repository root. The default summarizes the saved, final
# 20 perturbation configurations without rerunning the conditional tests.
# Set recompute_conditional to TRUE to repeat the matched tests (1,999 draws).
recompute_conditional <- FALSE
input_dir <- file.path("analysis", "data", "perturbations")
out_dir <- "perturbation_results_v2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 1. Read the original results, or recompute the conditional analysis
if (recompute_conditional) {
if (!requireNamespace("spatconnect", quietly = TRUE)) {
  stop("Install spatconnect before running this script.")
}
# Run with the working directory set to the extracted folder.
input <- read.csv(file.path(input_dir, "italy_original_scores.csv"), stringsAsFactors = FALSE)
edges <- read.csv(file.path(input_dir, "queen_edges.csv"))
checkpoint_dir <- file.path(out_dir, "checkpoints")
dir.create(checkpoint_dir, showWarnings = FALSE)
n_perm <- 1999L
alpha <- 0.05
noise_seed <- 20261207L
perm_seed <- 712026L
stopifnot(nrow(input) == 424L, nrow(edges) == 237L)

# 2. Helpers ---------------------------------------------------------------
profile <- function(A, L, p) {
  x <- rep("Other areas", length(A))
  sig <- A > 0 & p < alpha
  x[sig & L <= 0] <- "Merging-dominant"
  x[sig & L > 0] <- "Activation-dominant"
  x
}

fit_one <- function(y, ids, seed, key) {
  path <- file.path(checkpoint_dir, paste0(key, ".rds"))
  settings <- list(y = y, ids = ids, edges = edges, seed = seed,
                   n_perm = n_perm, alpha = alpha,
                   version = as.character(utils::packageVersion("spatconnect")))
  if (file.exists(path)) {
    old <- readRDS(path)
    if (identical(old$settings, settings)) {
      message("Reusing ", key)
      return(old$results)
    }
  }
  message("Calculating ", key)
  r <- spatconnect::local_connectivity(
    x = setNames(y, ids), graph = edges, reference = 0, scale = "none",
    side = "superlevel", n_perm = n_perm, seed = seed,
    adjust = "BH", alpha = alpha, classify = FALSE, progress = TRUE
  )$results
  stopifnot(nrow(r) == length(ids), identical(as.character(r$area_id), ids))
  r$profile <- profile(r$A, r$L, r$p_value)
  saveRDS(list(settings = settings, results = r), path)
  r
}

# 3. Perturbations and matched tests ----------------------------------------
# y is already signed (z for superlevel, -z for sublevel), standardized
# relative to the ORIGINAL within-wave mean and SD. Do not standardize again.
# The same permutation seed is used for all six fits of each wave/side;
# spatconnect samples the remaining indices for each focal area in fixed order.
settings <- data.frame(
  wave = rep(c("first_wave", "second_wave"), each = 2L),
  side = rep(c("superlevel", "sublevel"), 2L),
  swap1 = c("ITC46", "ITI19", "ITH37", "ITI35"),
  swap2 = c("ITC47", "ITI22", "ITC4B", "ITI33"),
  stringsAsFactors = FALSE
)
all_rows <- list()
for (k in seq_len(nrow(settings))) {
  w <- settings$wave[k]
  s <- settings$side[k]
  d <- input[input$wave == w & input$side == s, ]
  ids <- as.character(d$NUTS_ID)
  y <- d$y
  stopifnot(length(y) == 106L, !anyDuplicated(ids),
            identical(ids, as.character(input$NUTS_ID[1:106])))
  seed <- perm_seed + k
  prefix <- paste(w, s, sep = "__")

  # Recompute the original map once per wave and filtration, with the
  # same permutation draws as its perturbed versions.
  base <- fit_one(y, ids, seed, paste0(prefix, "__original"))
  stopifnot(max(abs(base$A - d$A_reference)) < 1e-9,
            max(abs(base$M - d$M_reference)) < 1e-9,
            max(abs(base$L - d$L_reference)) < 1e-9)

  # New Gaussian draws, generated independently of the permutation RNG.
  set.seed(noise_seed + k)
  configs <- list()
  for (sigma in c(0.001, 0.01)) {
    for (replicate in 1:2) {
      label <- paste0("Gaussian_", sigma)
      configs[[paste0(label, "_", replicate)]] <- list(
        type = label, y = y + rnorm(length(y), sd = sigma))
    }
  }
  swap <- match(c(settings$swap1[k], settings$swap2[k]), ids)
  stopifnot(!anyNA(swap))
  y_swap <- y
  y_swap[swap] <- y[rev(swap)]
  configs[["exchange"]] <- list(type = "exchange", y = y_swap)

  for (nm in names(configs)) {
    cfg <- configs[[nm]]
    alt <- fit_one(cfg$y, ids, seed, paste0(prefix, "__", nm))
    all_rows[[length(all_rows) + 1L]] <- data.frame(
      wave = w, side = s, configuration = nm, perturbation = cfg$type,
      NUTS_ID = ids, y_base = y, y_perturbed = cfg$y,
      A_base = base$A, M_base = base$M, L_base = base$L,
      p_base = base$p_value, bh_base = base$p_adjusted,
      A_perturbed = alt$A, M_perturbed = alt$M, L_perturbed = alt$L,
      p_perturbed = alt$p_value, bh_perturbed = alt$p_adjusted,
      profile_base = base$profile, profile_perturbed = alt$profile,
      stringsAsFactors = FALSE)
  }
}

d <- do.call(rbind, all_rows)
} else {
  d <- read.csv(file.path(input_dir, "perturbation_comparisons.csv"), stringsAsFactors = FALSE)
}

# 4. Summary ---------------------------------------------------------------
stopifnot(nrow(d) == 2120L,
          !anyDuplicated(d[c("wave", "side", "configuration", "NUTS_ID")]))
alpha <- 0.05
classify <- function(A, L, p) {
  ifelse(A > 0 & p < 0.05, ifelse(L <= 0, "Merging-dominant", "Activation-dominant"), "Other areas")
}
d$profile_base <- classify(d$A_base, d$L_base, d$p_base)
d$profile_perturbed <- classify(d$A_perturbed, d$L_perturbed, d$p_perturbed)
sig_base <- d$profile_base != "Other areas"
sig_alt <- d$profile_perturbed != "Other areas"
d$gained <- !sig_base & sig_alt
d$lost <- sig_base & !sig_alt
d$retained <- sig_base & sig_alt
d$changed_profile <- d$retained & d$profile_base != d$profile_perturbed
d$same_profile <- d$retained & !d$changed_profile
summary <- aggregate(cbind(gained, lost, retained, changed_profile, same_profile) ~
                       perturbation, data = d, FUN = sum)
# BH set changes are assessed separately from the nominal profiles.
d$bh_changed <- (d$bh_base < alpha) != (d$bh_perturbed < alpha)
bh_summary <- aggregate(bh_changed ~ wave + side + configuration + perturbation,
                        data = d, FUN = sum)
write.csv(d, file.path(out_dir, "perturbation_comparisons.csv"), row.names = FALSE)
write.csv(summary, file.path(out_dir, "profile_stability.csv"), row.names = FALSE)
write.csv(d[d$changed_profile, ], file.path(out_dir, "profile_switches.csv"), row.names = FALSE)
write.csv(bh_summary, file.path(out_dir, "BH_stability_by_configuration.csv"), row.names = FALSE)
if (recompute_conditional) {
writeLines(c(paste("Gaussian seed base:", 20261207L),
             paste("Permutation seed base:", 712026L),
             paste("Permutations:", 1999L),
             paste("spatconnect version:", utils::packageVersion("spatconnect")),
             capture.output(sessionInfo())), file.path(out_dir, "settings.txt"))
} else {
  file.copy(file.path(input_dir, "settings.txt"), file.path(out_dir, "settings.txt"), overwrite = TRUE)
}
print(summary)
print(bh_summary)
