# 03 - Figures for the methodology and simulation study
# Run from the repository root. Use the archived simulation CSVs by default;
# change use_paper_results to FALSE to plot a new run of 02_simulation.R.
use_paper_results <- TRUE
include_method_figures <- TRUE
library(ggplot2)
results_dir <- if (use_paper_results) "analysis/data/simulation" else "sim_EES"
fig_dir <- file.path("Figures", "Simulation")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
read_sim <- function(relative_path) {
  path <- file.path(results_dir, relative_path)
  if (!file.exists(path)) stop("Missing simulation results: ", path)
  read.csv(path, stringsAsFactors = FALSE)
}

# 1. Schematic simulation designs (main)
local({
# Figure: spatial configurations in Simulation Study, Section 4.1
# The cell locations below reproduce the templates in sim_all.R.
# This figure is schematic: it depicts the high/moderate/background
# locations, not a particular noisy simulation replicate.

library(ggplot2)

# 1. Coordinates of the 8 high and 4 moderately elevated cells
cells <- function(rows, cols) {
  expand.grid(row = rows, col = cols)
}

templates <- list(
  "(a) Compact cluster" = list(
    high = cells(3:4, 3:6),
    moderate = cells(2, 3:6)
  ),
  "(b) Separated hotspots" = list(
    high = rbind(cells(3:4, 2:3), cells(3:4, 6:7)),
    moderate = rbind(cells(3:4, 1), cells(3:4, 8))
  ),
  "(c) Two-row connection" = list(
    high = rbind(cells(3:4, 2:3), cells(3:4, 6:7)),
    moderate = cells(3:4, 4:5)
  ),
  "(d) Narrow connection" = list(
    high = rbind(cells(3:4, 2:3), cells(3:4, 6:7)),
    moderate = data.frame(row = c(3, 3, 2, 2), col = c(4, 5, 2, 7))
  )
)

# 2. Build a single data frame for ggplot2
make_panel <- function(name, template) {
  stopifnot(nrow(template$high) == 8L,
            nrow(template$moderate) == 4L)

  grid <- expand.grid(row = 1:8, col = 1:8)
  key <- function(df) paste(df$row, df$col, sep = ":")
  high_ids <- key(template$high)
  moderate_ids <- key(template$moderate)
  stopifnot(!anyDuplicated(c(high_ids, moderate_ids)))

  grid$category <- "Background"
  grid$category[key(grid) %in% high_ids] <- "High"
  grid$category[key(grid) %in% moderate_ids] <- "Moderately elevated"
  grid$category <- factor(
    grid$category,
    levels = c("Background", "Moderately elevated", "High")
  )
  grid$panel <- name
  grid
}

grid_data <- do.call(rbind, lapply(names(templates), function(name) {
  make_panel(name, templates[[name]])
}))
grid_data$panel <- factor(grid_data$panel, levels = names(templates))

# 3. Four-panel figure; rook-adjacent cells share a side
p <- ggplot(grid_data, aes(x = col, y = row, fill = category)) +
  geom_tile(color = "white", linewidth = 0.55) +
  facet_wrap(~panel, ncol = 2) +
  scale_fill_manual(
    values = c(
      "Background" = "#F7F7F7",
      "Moderately elevated" = "#F4A582",
      "High" = "#D73027"
    ),
    drop = FALSE,
    name = NULL
  ) +
  scale_x_continuous(limits = c(0.5, 8.5), expand = c(0, 0)) +
  scale_y_reverse(limits = c(8.5, 0.5), expand = c(0, 0)) +
  coord_equal(expand = FALSE) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE,
                             override.aes = list(color = NA))) +
  theme_void(base_size = 11) +
  theme(
    strip.text = element_text(size = 11, face = "bold", margin = margin(b = 7)),
    strip.background = element_blank(),
    panel.spacing.x = grid::unit(1.0, "cm"),
    panel.spacing.y = grid::unit(0.65, "cm"),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 10),
    legend.key.width = grid::unit(0.65, "cm"),
    legend.key.height = grid::unit(0.42, "cm"),
    legend.margin = margin(t = 8),
    plot.margin = margin(8, 8, 8, 8)
  )

# 4. Save to the filename used in the manuscript
output_dir <- file.path("Figures", "Simulation")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

ggsave(file.path(output_dir, "sim_patterns_overview.pdf"), p,
       width = 7.2, height = 6.3, units = "in", bg = "white")
ggsave(file.path(output_dir, "sim_patterns_overview.png"), p,
       width = 7.2, height = 6.3, units = "in", dpi = 300, bg = "white")

print(p)
})

# 2. Global rejection frequencies (main)
local({
global <- read_sim("01_general/global/summary.csv")
scenario_names <- c(
  compact = "(a) Compact cluster",
  separated = "(b) Separated hotspots",
  joined = "(c) Two-row connection",
  thin_joined = "(d) Narrow connection"
)
global <- global[!is.na(global$scenario) &
                   global$scenario %in% names(scenario_names), , drop = FALSE]
stopifnot(nrow(global) == 24L, all(global$n_rep == 150L),
          all(is.finite(global$connectivity_rate)),
          all(is.finite(global$moran_rate)))

global$configuration <- factor(scenario_names[global$scenario],
                                levels = unname(scenario_names))
plot_data <- rbind(
  data.frame(configuration = global$configuration,
             delta = global$strength,
             method = "Connectivity",
             rate = 100 * global$connectivity_rate),
  data.frame(configuration = global$configuration,
             delta = global$strength,
             method = "Moran's I",
             rate = 100 * global$moran_rate)
)
plot_data$method <- factor(plot_data$method,
                           levels = c("Connectivity", "Moran's I"))
plot_data <- plot_data[order(plot_data$configuration,
                             plot_data$method, plot_data$delta), ]

# Use green and violet to distinguish these series from the blue/red
# palette employed in the illustrative spatial maps.
method_colors <- c("Connectivity" = "#178A56", "Moran's I" = "#8753B7")

paper_theme <- function() {
  theme_minimal(base_size = 11, base_family = "sans") +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "#E5E5E5", linewidth = 0.35),
      strip.text = element_text(face = "bold", size = 11, colour = "#222222"),
      strip.background = element_blank(),
      panel.spacing = grid::unit(1.0, "lines"),
      axis.title = element_text(size = 11, colour = "#222222"),
      axis.text = element_text(size = 10, colour = "#333333"),
      axis.ticks = element_line(colour = "#666666", linewidth = 0.3),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.title = element_blank(),
      legend.text = element_text(size = 10.5),
      legend.key.width = grid::unit(1.6, "lines"),
      plot.margin = margin(8, 10, 8, 10)
    )
}

p_global <- ggplot(plot_data,
                   aes(x = delta, y = rate, colour = method,
                       linetype = method, shape = method, group = method)) +
  geom_hline(yintercept = 5, colour = "#777777", linewidth = 0.45,
             linetype = "dotted") +
  geom_line(linewidth = 0.82) +
  geom_point(size = 2.25, stroke = 0.25) +
  facet_wrap(~configuration, ncol = 2) +
  scale_colour_manual(values = method_colors) +
  scale_linetype_manual(values = c("Connectivity" = "solid",
                                   "Moran's I" = "dashed")) +
  scale_shape_manual(values = c("Connectivity" = 16,
                                "Moran's I" = 17)) +
  scale_x_continuous(breaks = c(0.4, 0.8, 1.2, 1.6),
                     limits = c(0.4, 1.6)) +
  scale_y_continuous(breaks = seq(0, 100, 20), limits = c(0, 100),
                     expand = expansion(mult = c(0.015, 0.025))) +
  labs(x = expression(paste("Signal strength ", delta)),
       y = "Rejection frequency (%)") +
  paper_theme()

out_dir <- file.path("Figures", "Simulation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(out_dir, "global_power.pdf"), p_global,
       width = 8.0, height = 5.6, units = "in",
       device = "pdf", useDingbats = FALSE, bg = "white")
saveRDS(p_global, file.path(out_dir, "global_power.rds"))
message("Created Figures/Simulation/global_power.pdf")
})

# 3. Paired example (main)
local({
paired <- read_sim("02_paired/example_maps.csv")
paired <- paired[paired$size == "small" & paired$contrast == "balanced" &
                   paired$role %in% c("merging", "attachment"), , drop = FALSE]
stopifnot(nrow(paired) == 128L,
          all(table(paired$role) == 64L),
          all(is.finite(paired$z)))

panel_levels <- c("(a) Joins two components (q = 2)",
                  "(b) Joins one component (q = 1)")
paired$panel <- factor(ifelse(paired$role == "merging",
                              panel_levels[1], panel_levels[2]),
                        levels = panel_levels)

# Verify that only the two designated non-neighboring cells are
# exchanged; the focal area and all rook neighbors are unchanged.
first <- paired[paired$role == "merging", ]
second <- paired[paired$role == "attachment", ]
first <- first[order(first$area), ]
second <- second[order(second$area), ]
stopifnot(identical(first$area, second$area),
          isTRUE(all.equal(sort(first$z), sort(second$z),
                           tolerance = 1e-10)))
changed <- first$area[abs(first$z - second$z) > 1e-9]
stopifnot(identical(as.integer(changed), c(21L, 55L)))

area_id <- function(row, column) (row - 1L) * 8L + column
focal_id <- area_id(4L, 4L)
neighbor_ids <- c(area_id(3L, 4L), area_id(4L, 3L),
                  area_id(4L, 5L), area_id(5L, 4L))
stopifnot(all(abs(first$z[c(focal_id, neighbor_ids)] -
                  second$z[c(focal_id, neighbor_ids)]) < 1e-9))

# Outline positions for the focal area, its rook neighbors and swaps.
outline_cells <- function(ids) {
  d <- paired[paired$area %in% ids, c("panel", "row", "column"), drop = FALSE]
  d$xmin <- d$column - 0.46
  d$xmax <- d$column + 0.46
  d$ymin <- -d$row - 0.46
  d$ymax <- -d$row + 0.46
  d
}
focal <- outline_cells(focal_id)
neighbors <- outline_cells(neighbor_ids)
swapped <- outline_cells(c(21L, 55L))

# Match the diverging color scale and clean grid style of Figures 1--2.
max_abs <- max(abs(paired$z))
p_paired <- ggplot(paired, aes(x = column, y = -row, fill = z)) +
  geom_tile(width = 1, height = 1,
            colour = "#707070", linewidth = 0.30) +
  geom_rect(data = neighbors,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            inherit.aes = FALSE, fill = NA,
            colour = "#BB8B20", linewidth = 1.00) +
  geom_rect(data = swapped,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            inherit.aes = FALSE, fill = NA,
            colour = "#754BA0", linetype = "dashed", linewidth = 1.0) +
  geom_rect(data = focal,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            inherit.aes = FALSE, fill = NA,
            colour = "black", linewidth = 1.25) +
  geom_text(data = focal, aes(x = column, y = -row),
            inherit.aes = FALSE, label = "i", fontface = "bold.italic",
            colour = "#111111", size = 4.7) +
  facet_wrap(~panel, ncol = 2) +
  scale_fill_gradient2(
    low = "#4575B4", mid = "#F7F7F7", high = "#D73027",
    midpoint = 0, limits = c(-max_abs, max_abs),
    name = "Standardized\nvalue",
    guide = guide_colorbar(barheight = grid::unit(3.0, "cm"),
                           barwidth = grid::unit(0.40, "cm"))
  ) +
  scale_x_continuous(limits = c(0.5, 8.5), breaks = NULL,
                     expand = expansion(mult = 0)) +
  scale_y_continuous(limits = c(-8.5, -0.5), breaks = NULL,
                     expand = expansion(mult = 0)) +
  coord_equal(expand = FALSE) +
  theme_minimal(base_size = 11, base_family = "sans") +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold", size = 11.5,
                              colour = "#222222"),
    strip.background = element_blank(),
    panel.spacing = grid::unit(1.0, "lines"),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9.5),
    plot.margin = margin(8, 8, 8, 8)
  )

out_dir <- file.path("Figures", "Simulation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(out_dir, "paired_illustration.pdf"), p_paired,
       width = 8.6, height = 4.15, units = "in",
       device = "pdf", useDingbats = FALSE, bg = "white")
saveRDS(p_paired, file.path(out_dir, "paired_illustration.rds"))
message("Created Figures/Simulation/paired_illustration.pdf")
})

# 4. Simulated maps and robustness (supplement)
local({
save_figure <- function(plot, name, width, height) {
  ggplot2::ggsave(
    filename = file.path(fig_dir, paste0(name, ".pdf")),
    plot = plot, width = width, height = height, units = "in",
    device = "pdf", useDingbats = FALSE, bg = "white"
  )
  saveRDS(plot, file.path(fig_dir, paste0(name, ".rds")))
  message("Created: Figures/Simulation/", name, ".pdf and .rds")
}

# Consistent, restrained journal style; all figures remain editable.
col_connectivity <- "#176B75"
col_moran        <- "#C47745"
col_low          <- "#315C88"
col_mid          <- "#F7F7F5"
col_high         <- "#B44F55"
col_outline      <- "#B58A30"
col_swap         <- "#6C4C91"

publication_theme <- function(font_size = 10) {
  theme_classic(base_size = font_size) +
    theme(
      axis.text = element_text(colour = "#333333"),
      axis.title = element_text(colour = "#222222"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = font_size),
      legend.title = element_blank(),
      legend.text = element_text(size = font_size - 0.5),
      legend.position = "bottom",
      plot.title = element_text(face = "bold", size = font_size + 1),
      plot.subtitle = element_text(size = font_size - 0.5),
      plot.caption = element_text(size = font_size - 1, hjust = 0),
      panel.spacing = grid::unit(1.1, "lines")
    )
}

map_theme <- function() {
  theme_void(base_size = 10) +
    theme(
      strip.text = element_text(face = "bold", size = 10, margin = margin(b = 7)),
      strip.background = element_blank(),
      panel.spacing = grid::unit(1.0, "lines"),
      legend.position = "right",
      legend.title = element_text(size = 9),
      legend.text = element_text(size = 9),
      plot.caption = element_text(size = 9, hjust = 0, margin = margin(t = 10)),
      plot.margin = margin(7, 8, 6, 8)
    )
}

map_scale <- function(lim) {
  scale_fill_gradient2(
    low = col_low, mid = col_mid, high = col_high, midpoint = 0,
    limits = c(-lim, lim), name = "Standardized\nvalue",
    guide = guide_colorbar(barheight = grid::unit(2.8, "cm"),
                           barwidth = grid::unit(0.4, "cm"))
  )
}

map_coordinates <- function() {
  list(
    scale_x_continuous(limits = c(0.5, 8.5), breaks = NULL,
                       expand = expansion(mult = 0)),
    scale_y_continuous(limits = c(-8.5, -0.5), breaks = NULL,
                       expand = expansion(mult = 0)),
    coord_equal(expand = FALSE)
  )
}


cell <- function(row, column) (row - 1L) * 8L + column
cells <- function(rows, columns) {
  as.vector(outer(rows, columns, Vectorize(cell)))
}

high_blocks <- c(cells(3:4, 2:3), cells(3:4, 6:7))
patterns <- list(
  compact = list(high = cells(3:4, 3:6), moderate = cells(2, 3:6)),
  separated = list(
    high = high_blocks,
    moderate = c(cells(3:4, 1), cells(3:4, 8))
  ),
  joined = list(high = high_blocks, moderate = cells(3:4, 4:5)),
  thin_joined = list(
    high = high_blocks,
    moderate = c(cell(3, 4), cell(3, 5), cell(2, 2), cell(2, 7))
  )
)

set.seed(20261120L)
epsilon <- rnorm(64L, sd = 0.5)  # first complete replicate
make_general_map <- function(pattern, delta = 1) {
  if (pattern == "null") return(epsilon)
  template <- patterns[[pattern]]
  x <- numeric(64L)
  other <- setdiff(seq_len(64L), c(template$high, template$moderate))
  x[sort(template$high)] <- delta + epsilon[1:8]
  x[sort(template$moderate)] <- 0.7 * delta + epsilon[9:12]
  x[sort(other)] <- epsilon[13:64]
  x
}

pattern_names <- c(
  null = "Null",
  compact = "Compact cluster",
  separated = "Separated hotspots",
  joined = "Two-row connection",
  thin_joined = "Narrow connection"
)
map_grid <- data.frame(
  area = seq_len(64L),
  row = rep(seq_len(8L), each = 8L),
  column = rep(seq_len(8L), times = 8L)
)
all_patterns <- do.call(rbind, lapply(names(pattern_names), function(k) {
  d <- map_grid
  d$z <- as.numeric(scale(make_general_map(k, delta = 1)))
  d$pattern <- unname(pattern_names[[k]])
  d
}))
all_patterns$pattern <- factor(all_patterns$pattern,
                              levels = unname(pattern_names))
lim_patterns <- max(abs(all_patterns$z))

p_patterns <- ggplot(all_patterns, aes(x = column, y = -row, fill = z)) +
  geom_tile(width = 1, height = 1, colour = "#D8DCE0", linewidth = 0.27) +
  facet_wrap(~pattern, ncol = 3) +
  map_scale(lim_patterns) +
  map_coordinates() +
  labs(caption = "One realization with signal strength 1; a common color scale is used across panels.") +
  map_theme()
save_figure(p_patterns, "general_patterns", width = 8.7, height = 5.5)


robust <- read_sim("03_robust/summary.csv")
stopifnot(nrow(robust) == 3L,
          isTRUE(all.equal(sort(robust$noise_sd), c(0.10, 0.30, 0.50))))

robust_long <- rbind(
  data.frame(sd = robust$noise_sd, percentage = 100 * robust$lisc_merge_rate,
             panel = "Local rejection frequency", method = "LISC: two components"),
  data.frame(sd = robust$noise_sd, percentage = 100 * robust$lisc_attach_rate,
             panel = "Local rejection frequency", method = "LISC: one component"),
  data.frame(sd = robust$noise_sd,
             percentage = 100 * robust$local_moran_two_sided_rate,
             panel = "Local rejection frequency", method = "Local Moran (two-sided)"),
  data.frame(sd = robust$noise_sd,
             percentage = 100 * robust$design_preserved_rate,
             panel = "Persistence of topology", method = "Intended q = 2 vs q = 1"),
  data.frame(sd = robust$noise_sd,
             percentage = 100 * robust$higher_M_merge_rate,
             panel = "Persistence of topology", method = "Higher M in first map")
)
robust_long$panel <- factor(robust_long$panel,
                           levels = c("Local rejection frequency",
                                      "Persistence of topology"))
robust_long$method <- factor(robust_long$method,
                            levels = c("LISC: two components",
                                       "LISC: one component",
                                       "Local Moran (two-sided)",
                                       "Intended q = 2 vs q = 1",
                                       "Higher M in first map"))

robust_colors <- c(
  "LISC: two components" = col_connectivity,
  "LISC: one component" = "#71A5A4",
  "Local Moran (two-sided)" = col_moran,
  "Intended q = 2 vs q = 1" = "#375F8A",
  "Higher M in first map" = "#8C729A"
)
robust_lines <- c(
  "LISC: two components" = "solid",
  "LISC: one component" = "dashed",
  "Local Moran (two-sided)" = "dotted",
  "Intended q = 2 vs q = 1" = "solid",
  "Higher M in first map" = "dashed"
)
robust_shapes <- c(
  "LISC: two components" = 16,
  "LISC: one component" = 17,
  "Local Moran (two-sided)" = 15,
  "Intended q = 2 vs q = 1" = 18,
  "Higher M in first map" = 8
)

p_robust <- ggplot(robust_long,
                   aes(x = sd, y = percentage, colour = method,
                       linetype = method, shape = method, group = method)) +
  geom_hline(
    data = data.frame(panel = factor("Local rejection frequency",
                                      levels = levels(robust_long$panel))),
    aes(yintercept = 5), inherit.aes = FALSE,
    colour = "grey77", linewidth = 0.35, linetype = "dotted"
  ) +
  geom_line(linewidth = 0.87) +
  geom_point(size = 2.2) +
  facet_wrap(~panel, nrow = 1) +
  scale_color_manual(values = robust_colors, drop = TRUE) +
  scale_linetype_manual(values = robust_lines, drop = TRUE) +
  scale_shape_manual(values = robust_shapes, drop = TRUE) +
  scale_x_continuous(breaks = c(0.10, 0.30, 0.50),
                     labels = c("0.10", "0.30", "0.50"),
                     limits = c(0.08, 0.52)) +
  scale_y_continuous(breaks = seq(0, 100, 20), limits = c(0, 100),
                     expand = expansion(mult = c(0.01, 0.025))) +
  labs(x = expression(paste("Additional noise SD ", sigma)),
       y = "Percentage of simulated maps / pairs (%)") +
  publication_theme(9.5) +
  theme(legend.position = "bottom",
        legend.key.width = grid::unit(1.8, "lines")) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE),
         linetype = guide_legend(nrow = 2, byrow = TRUE),
         shape = guide_legend(nrow = 2, byrow = TRUE))
save_figure(p_robust, "robustness", width = 9.3, height = 4.4)
})

# 5. Illustrations of the filtrations and Betti-0 curve (main)
if (include_method_figures) local({
# ============================================================
# Figure 1: superlevel and sublevel spatial graphs on a grid
# Both filtrations use nonnegative lambda:
# superlevel z_i >= lambda, sublevel z_i <= -lambda.
# ============================================================

library(ggplot2)
library(dplyr)
library(patchwork)
library(igraph)

paper_base_size <- 17
panel_title_size <- 14
figure_width <- 13.5
figure_height <- 7.65
cell_label_size <- 5.6
active_point_size <- 3.0

paper_grid_theme <- function(base_size = paper_base_size) {
  theme_minimal(base_size = base_size) +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      legend.position = "none",
      plot.title = element_text(face = "bold", hjust = 0.5, size = panel_title_size),
      plot.subtitle = element_blank(),
      plot.margin = margin(7, 7, 7, 7)
    )
}

nrow_grid <- 7
ncol_grid <- 7

# Common toy data for Figures 1 and 2. Positive cells preserve the
# original superlevel example; the negative cells now make the sublevel
# component counts change from one to two to three at lambda=1,3,5.
Z <- matrix(
  c(
     0,  0,  0,  0,  0,  0,  0,
     0,  8,  7,  5,  5,  8,  0,
     0,  0,  0,  3,  0,  7,  0,
     0,  0,  0,  3,  0,  0,  0,
    -5,  0,  0,  3,  0,  0, -1,
    -3, -3,  0,  8,  7, -1, -3,
    -3, -5, -1, -1, -1, -3, -5
  ),
  nrow = nrow_grid,
  ncol = ncol_grid,
  byrow = TRUE
)

grid_df <- expand.grid(row = seq_len(nrow_grid), col = seq_len(ncol_grid)) %>%
  arrange(row, col) %>%
  mutate(
    id = seq_len(n()),
    z = as.vector(t(Z)),
    x_plot = col,
    y_plot = nrow_grid - row + 1
  )

build_queen_edges <- function(df) {
  expand.grid(from = df$id, to = df$id) %>%
    filter(from < to) %>%
    left_join(df %>% select(from = id, row_from = row, col_from = col), by = "from") %>%
    left_join(df %>% select(to = id, row_to = row, col_to = col), by = "to") %>%
    mutate(queen_neigh = pmax(abs(row_from - row_to), abs(col_from - col_to)) == 1) %>%
    filter(queen_neigh) %>%
    transmute(from, to)
}

edges_df <- build_queen_edges(grid_df)

get_threshold_graph <- function(df, edges_df, lambda,
                                mode = c("superlevel", "sublevel")) {
  mode <- match.arg(mode)

  df2 <- df %>%
    mutate(active = if (mode == "superlevel") z >= lambda else z <= -lambda)

  edges_out <- edges_df %>%
    left_join(df2 %>% select(from = id, x_from = x_plot, y_from = y_plot, active_from = active), by = "from") %>%
    left_join(df2 %>% select(to = id, x_to = x_plot, y_to = y_plot, active_to = active), by = "to") %>%
    filter(active_from, active_to) %>%
    select(x_from, y_from, x_to, y_to)

  list(nodes = df2, edges = edges_out)
}

common_theme <- paper_grid_theme()

plot_scalar_field <- function(df) {
  df_plot <- df %>%
    mutate(label_col = if_else(z >= 7, "white", "grey10"))

  ggplot(df_plot, aes(x = x_plot, y = y_plot)) +
    geom_tile(aes(fill = z), colour = "grey30", linewidth = 0.45) +
    geom_text(aes(label = z, colour = label_col), size = cell_label_size, show.legend = FALSE) +
    scale_colour_identity() +
    scale_fill_gradient2(low = "#4575B4", mid = "#F7F7F7", high = "#D73027", midpoint = 0, limits = c(-8, 8)) +
    coord_equal(xlim = c(0.5, ncol_grid + 0.5), ylim = c(0.5, nrow_grid + 0.5), expand = FALSE) +
    common_theme +
    labs(title = "(a) Observed data")
}

plot_graph_panel <- function(df, edges_df, lambda,
                             mode = c("superlevel", "sublevel"),
                             panel_tag = "") {
  mode <- match.arg(mode)
  res <- get_threshold_graph(df, edges_df, lambda, mode = mode)

  nodes_df <- res$nodes
  graph_edges <- res$edges
  active_fill <- if (mode == "superlevel") "#F4A582" else "#92C5DE"

  nodes_df <- nodes_df %>%
    mutate(fill_group = factor(if_else(active, "Active", "Inactive"), levels = c("Inactive", "Active")))

  p <- ggplot() +
    geom_tile(data = nodes_df,
              aes(x = x_plot, y = y_plot, fill = fill_group),
              colour = "grey30", linewidth = 0.45) +
    geom_segment(data = graph_edges,
                 aes(x = x_from, y = y_from, xend = x_to, yend = y_to),
                 linewidth = 1.25, colour = "black", alpha = 0.9) +
    geom_point(data = subset(nodes_df, active),
               aes(x = x_plot, y = y_plot),
               shape = 21, fill = "white", colour = "black",
               size = active_point_size, stroke = 0.5) +
    scale_fill_manual(values = c("Inactive" = "grey95", "Active" = active_fill), drop = FALSE) +
    coord_equal(xlim = c(0.5, ncol_grid + 0.5), ylim = c(0.5, nrow_grid + 0.5), expand = FALSE) +
    common_theme

  title_text <- paste0(panel_tag, " ",
                       if (mode == "superlevel") "Superlevel" else "Sublevel",
                       ", \u03bb = ", lambda)

  p + labs(title = title_text)
}

blank_panel <- ggplot() +
  geom_blank(aes(x = c(0.5, ncol_grid + 0.5), y = c(0.5, nrow_grid + 0.5))) +
  coord_equal(xlim = c(0.5, ncol_grid + 0.5), ylim = c(0.5, nrow_grid + 0.5), expand = FALSE) +
  common_theme +
  theme(panel.background = element_blank(), plot.background = element_blank()) +
  labs(title = "")

lambda_super <- c(3, 5, 7)
lambda_sub   <- c(1, 3, 5)

# Verify that the connected-component counts evolve as intended:
# superlevel: 1, 2, 3; sublevel: 1, 2, 3, as lambda increases.
graph_all <- igraph::graph_from_data_frame(
  data.frame(from = as.character(edges_df$from),
             to = as.character(edges_df$to)),
  vertices = data.frame(name = as.character(grid_df$id)),
  directed = FALSE
)
count_components <- function(lambda, mode) {
  active <- if (mode == "superlevel") grid_df$z >= lambda else grid_df$z <= -lambda
  if (!any(active)) return(0L)
  subg <- igraph::induced_subgraph(graph_all, vids = as.character(grid_df$id[active]))
  as.integer(igraph::components(subg)$no)
}
stopifnot(
  identical(vapply(lambda_super, count_components, integer(1), mode = "superlevel"), 1:3),
  identical(vapply(lambda_sub, count_components, integer(1), mode = "sublevel"), 1:3)
)

p0 <- plot_scalar_field(grid_df)
p1 <- plot_graph_panel(grid_df, edges_df, lambda_super[1], mode = "superlevel", panel_tag = "(b)")
p2 <- plot_graph_panel(grid_df, edges_df, lambda_super[2], mode = "superlevel", panel_tag = "(c)")
p3 <- plot_graph_panel(grid_df, edges_df, lambda_super[3], mode = "superlevel", panel_tag = "(d)")
p4 <- plot_graph_panel(grid_df, edges_df, lambda_sub[1], mode = "sublevel", panel_tag = "(e)")
p5 <- plot_graph_panel(grid_df, edges_df, lambda_sub[2], mode = "sublevel", panel_tag = "(f)")
p6 <- plot_graph_panel(grid_df, edges_df, lambda_sub[3], mode = "sublevel", panel_tag = "(g)")

top_row <- wrap_plots(p0, p1, p2, p3, ncol = 4)
bottom_row <- wrap_plots(blank_panel, p4, p5, p6, ncol = 4)

final_plot <- top_row / bottom_row +
  plot_layout(heights = c(1, 1))

final_plot

ggsave("Figures/superlevel_sublevel_graphs_illustration.pdf", plot = final_plot, width = figure_width, height = figure_height)
ggsave("Figures/superlevel_sublevel_graphs_illustration.png", plot = final_plot, width = figure_width, height = figure_height, dpi = 300)
ggsave("Figures/superlevel_sublevel_graphs_illustration.eps", plot = final_plot, width = figure_width, height = figure_height, device = cairo_ps, fallback_resolution = 600)
})

if (include_method_figures) local({
# ============================================================
# Figure 2: superlevel spatial graphs and the Betti-0 curve
# Same toy field and palette as Figure 1.
# Only the superlevel filtration is shown in this figure.
# ============================================================

library(ggplot2)
library(dplyr)
library(igraph)
library(patchwork)
library(RColorBrewer)

paper_base_size <- 17
panel_title_size <- 14
figure_width <- 13.5
figure_height <- 7.5
cell_label_size <- 5.5

paper_grid_theme <- function(base_size = paper_base_size) {
  theme_minimal(base_size = base_size) +
    theme(
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      panel.grid = element_blank(),
      legend.position = "none",
      plot.title = element_text(face = "bold", hjust = 0.5, size = panel_title_size),
      plot.subtitle = element_blank(),
      plot.margin = margin(7, 7, 7, 7)
    )
}

paper_curve_theme <- function(base_size = paper_base_size) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0.5, size = panel_title_size),
      plot.subtitle = element_blank(),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 2),
      plot.margin = margin(9, 14, 9, 14)
    )
}

nrow_grid <- 7
ncol_grid <- 7

Z <- matrix(
  c(
     0,  0,  0,  0,  0,  0,  0,
     0,  8,  7,  5,  5,  8,  0,
     0,  0,  0,  3,  0,  7,  0,
     0,  0,  0,  3,  0,  0,  0,
    -5,  0,  0,  3,  0,  0, -1,
    -3, -3,  0,  8,  7, -1, -3,
    -3, -5, -1, -1, -1, -3, -5
  ),
  nrow = nrow_grid,
  ncol = ncol_grid,
  byrow = TRUE
)

grid_df <- expand.grid(row = seq_len(nrow_grid), col = seq_len(ncol_grid)) %>%
  arrange(row, col) %>%
  mutate(
    id = seq_len(n()),
    z = as.vector(t(Z)),
    x_plot = col,
    y_plot = nrow_grid - row + 1
  )

build_queen_edges <- function(df) {
  expand.grid(from = df$id, to = df$id) %>%
    filter(from < to) %>%
    left_join(df %>% select(from = id, row_from = row, col_from = col), by = "from") %>%
    left_join(df %>% select(to = id, row_to = row, col_to = col), by = "to") %>%
    mutate(queen_neigh = pmax(abs(row_from - row_to), abs(col_from - col_to)) == 1) %>%
    filter(queen_neigh) %>%
    transmute(from = as.character(from), to = as.character(to))
}

edges_df <- build_queen_edges(grid_df)

g_full <- graph_from_data_frame(
  d = edges_df,
  vertices = grid_df %>% mutate(id = as.character(id)) %>% transmute(name = id),
  directed = FALSE
)

excursion_components <- function(df, g, lambda) {
  df2 <- df %>% mutate(id_chr = as.character(id), active = z >= lambda)
  active_ids <- df2$id_chr[df2$active]

  if (length(active_ids) == 0) {
    out <- df2 %>% mutate(component = NA_integer_)
    return(list(data = out, beta0 = 0))
  }

  g_sub <- induced_subgraph(g, vids = active_ids)
  comp <- components(g_sub)$membership
  comp_df <- data.frame(id_chr = names(comp), component = as.integer(comp), stringsAsFactors = FALSE)

  out <- df2 %>% left_join(comp_df, by = "id_chr") %>% mutate(component = if_else(active, component, NA_integer_))
  beta0_val <- length(unique(na.omit(out$component)))
  list(data = out, beta0 = beta0_val)
}

plot_scalar_field <- function(df) {
  df_plot <- df %>% mutate(label_col = if_else(z >= 7, "white", "grey10"))

  ggplot(df_plot, aes(x = x_plot, y = y_plot)) +
    geom_tile(aes(fill = z), colour = "grey35", linewidth = 0.45) +
    geom_text(aes(label = z, colour = label_col), size = cell_label_size, show.legend = FALSE) +
    scale_colour_identity() +
    scale_fill_gradient2(low = "#4575B4", mid = "#F7F7F7", high = "#D73027", midpoint = 0, limits = c(-8, 8), name = "Value") +
    coord_equal(clip = "off") +
    paper_grid_theme() +
    labs(title = "(a) Observed data")
}

plot_excursion_panel <- function(df, g, lambda, panel_tag = "", show_values = TRUE) {
  res <- excursion_components(df, g, lambda)
  plot_df <- res$data
  n_comp <- length(unique(na.omit(plot_df$component)))

  if (n_comp > 0) {
    base_cols <- brewer.pal(8, "Pastel2")
    comp_cols <- base_cols[seq_len(n_comp)]
    fill_values <- c("Inactive" = "grey94", setNames(comp_cols, paste0("Component ", seq_len(n_comp))))
  } else {
    fill_values <- c("Inactive" = "grey94")
  }

  plot_df <- plot_df %>%
    mutate(fill_group = if_else(active, paste0("Component ", component), "Inactive"),
           fill_group = factor(fill_group, levels = names(fill_values)))

  p <- ggplot(plot_df, aes(x = x_plot, y = y_plot)) +
    geom_tile(aes(fill = fill_group), colour = "grey35", linewidth = 0.45) +
    scale_fill_manual(values = fill_values, drop = FALSE) +
    coord_equal(clip = "off") +
    paper_grid_theme() +
    labs(title = paste0(panel_tag, " ", "\u03BB = ", lambda))

  if (show_values) {
    p <- p + geom_text(aes(label = z), size = cell_label_size, colour = "grey10")
  }

  p
}

lambda_show <- c(3, 5, 7)
lambda_values <- sort(unique(grid_df$z[grid_df$z > 0]))

beta_at <- function(lam) excursion_components(grid_df, g_full, lam)$beta0

beta_curve_df <- data.frame(lambda = lambda_values, beta0 = vapply(lambda_values, beta_at, numeric(1))) %>%
  arrange(lambda) %>%
  mutate(highlighted = lambda %in% lambda_show)

curve_highlights <- beta_curve_df %>% filter(highlighted)

x_max <- max(lambda_values) + 0.7
segment_df <- data.frame(
  x = c(0, lambda_values[-length(lambda_values)], max(lambda_values)),
  xend = c(lambda_values, x_max),
  y = c(beta_curve_df$beta0, 0)
) %>% mutate(yend = y)

right_value <- c(beta_curve_df$beta0[-1], 0)
jump_df <- beta_curve_df %>% mutate(beta0_right = right_value) %>% filter(beta0 != beta0_right)

stopifnot(identical(as.integer(curve_highlights$beta0), c(1L, 2L, 3L)))

p_curve <- ggplot() +
  geom_segment(data = segment_df, aes(x = x, xend = xend, y = y, yend = yend), linewidth = 1.15, colour = "#4D4D4D", lineend = "butt") +
  geom_point(data = jump_df, aes(x = lambda, y = beta0), shape = 16, size = 3.0, colour = "#4D4D4D") +
  geom_point(data = jump_df, aes(x = lambda, y = beta0_right), shape = 1, size = 3.5, stroke = 1.0, colour = "#4D4D4D") +
  geom_point(data = curve_highlights, aes(x = lambda, y = beta0), shape = 16, size = 4.0, colour = "#8C510A") +
  scale_x_continuous(breaks = lambda_values, limits = c(0, x_max), expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(breaks = seq(0, max(beta_curve_df$beta0), by = 1), limits = c(0, max(beta_curve_df$beta0) + 0.5), expand = expansion(mult = c(0.02, 0.04))) +
  coord_cartesian(clip = "off") +
  paper_curve_theme() +
  labs(title = "(e) Betti-0 curve", x = expression(lambda), y = expression(beta[0] * "(" * lambda * ")"))

p0 <- plot_scalar_field(grid_df)
p1 <- plot_excursion_panel(grid_df, g_full, lambda = 3, panel_tag = "(b)")
p2 <- plot_excursion_panel(grid_df, g_full, lambda = 5, panel_tag = "(c)")
p3 <- plot_excursion_panel(grid_df, g_full, lambda = 7, panel_tag = "(d)")

top_row <- p0 | p1 | p2 | p3
final_plot <- top_row / p_curve +
  plot_layout(heights = c(1, 0.95))

final_plot

ggsave("Figures/betti0_superlevel_illustration_queen_horizontal_steps.pdf", plot = final_plot, width = figure_width, height = figure_height)
ggsave("Figures/betti0_superlevel_illustration_queen_horizontal_steps.png", plot = final_plot, width = figure_width, height = figure_height, dpi = 300)
ggsave("Figures/betti0_superlevel_illustration_queen_horizontal_steps.eps", plot = final_plot, width = figure_width, height = figure_height, device = cairo_ps, fallback_resolution = 600)
})
