library(tidyverse)
library(furrr)
library(cowplot)
library(rnaturalearth)

theme_set(
  theme_minimal() +
    theme(
      legend.position = "bottom",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.box = "vertical",
      legend.box.just = "left"
    )
)

######### bin col fn ################################################

bin_col <- function(
    dat, col, n_bins, binning_method = "equal_frequency"
) {
  if (binning_method == "equal_width") {
    min <- min(dat[[col]], na.rm = TRUE)
    max <- max(dat[[col]], na.rm = TRUE)
    breaks <- seq(min, max, length.out = n_bins + 1)
  } else if (binning_method == "equal_frequency") {
    probs <- seq(0, 1, length.out = n_bins + 1)
    breaks <- unique(quantile(dat[[col]], probs = probs, na.rm = TRUE))
  } else {
    stop("Invalid binning method!")
  }
  
  dat <- dat |>
    mutate(bin = cut(.data[[col]], breaks = breaks, include.lowest = TRUE))
  
  if (binning_method == "equal_width") {
    midpoints <- head(breaks, -1) + (diff(breaks) / 2)
    names(midpoints) <- levels(dat$bin)
    dat <- dat |>
      mutate(bin_midpoint = unname(midpoints[as.character(bin)]))
  } else if (binning_method == "equal_frequency") {
    dat <- dat |>
      group_by(bin, .add = TRUE) |>
      mutate(bin_midpoint = median(.data[[col]], na.rm = TRUE)) |>
      ungroup(bin)
  }
  
  return(dat)
}

#################### get_data fn ###########################################

weighted_avg <- function(x, weigh_by) {
  sum(weigh_by * x, na.rm = TRUE) / sum(weigh_by, na.rm = TRUE)
}

get_line_plot_dat <- function(cr, crop_countries) {
  dat <- qs2::qs_read(here::here(
    "data", "processed", "figure_ready_data", paste0("full_data_", cr, ".RDS")
  )) |>
    inner_join(
      crop_countries |> filter(str_detect(cr, fixed(crop))),
      by = "ctr"
    )
  
  dat_long <- dat |>
    distinct(
      lat, lon, year, ctr, total_area, divtrend_obs, prod_cat,
      SPI_min, SPI_max, FHD_p95, FCD_p05
    ) |>
    mutate(model = "benchmark") |>
    rename("divtrend" = divtrend_obs) |>
    bind_rows(
      dat |>
        distinct(
          lat, lon, year, ctr, total_area, model, divtrend_sim, prod_cat,
          SPI_min, SPI_max, FHD_p95, FCD_p05
        ) |>
        rename("divtrend" = divtrend_sim)
    ) |>
    pivot_longer(c(SPI_min, SPI_max, FHD_p95, FCD_p05), names_to = "indicator") |>
    mutate(indicator = factor(
      indicator,
      levels = c("SPI_min", "SPI_max", "FHD_p95", "FCD_p05"),
      labels = c("SPI_min", "SPI_max", "FHD", "FCD")
    ))
  
  bins <- dat_long |>
    filter(model == "benchmark") |>
    group_by(ctr, indicator) |>
    group_modify(
      ~ {.x |> bin_col("value", 10, "equal_frequency")}
    ) |>
    ungroup() |>
    select(lat, lon, year, indicator, bin_midpoint)
  
  quantiles <- dat |>
    distinct(lat, lon, ctr, total_area) |>
    rename(
      "cell_lat" = lat, "cell_lon" = lon, "cell_ctr" = ctr, "cell_area" = total_area
    ) |>
    future_pmap_dfr(function(cell_lat, cell_lon, cell_ctr, cell_area) {
      q10 <- dat |>
        filter(
          abs(lat - cell_lat) <= 2,
          abs(lon - cell_lon) <= 2,
          ctr == cell_ctr
        ) |>
        summarize(q10 = quantile(divtrend_obs, 0.1, na.rm = TRUE)) |>
        as.numeric()
      return(tibble(lat = cell_lat, lon = cell_lon, q10 = q10))
    })
  
  out <- dat_long |>
    left_join(quantiles, by = c("lat", "lon")) |>
    left_join(bins, by = c("lat", "lon", "year", "indicator")) |>
    summarize(
      loss_freq = weighted_avg(divtrend <= q10, weigh_by = total_area),
      .by = c(ctr, prod_cat, model, indicator, bin_midpoint)
    )
  
  return(out)
}

################### crop countries ######################################

large_prod <- tibble(
  crop = c("mai", "ri1", "ri2", "soy", "swh", "wwh"),
  ctr = list(
    "mai" = c("USA", "CHN", "BRA", "ARG", "IND", "UKR", "MEX", "IDN", "FRA", "ZAF", "CAN"),
    "ri1" = c("CHN", "BGD", "IDN", "THA", "IND", "VNM", "MMR", "PHL", "PAK", "BRA", "KHM"),
    "ri2" = c("CHN", "BGD", "IDN", "THA", "IND", "VNM", "MMR", "PHL", "PAK", "BRA", "KHM"),
    "soy" = c("ARG", "BRA", "USA", "IND", "CHN", "PRY", "CAN", "UKR", "BOL", "ZAF", "URY"),
    "swh" = c("CAN", "IND", "USA", "PAK", "CHN", "FRA", "UKR", "GER", "AUS", "TUR", "KAZ"),
    "wwh" = c("CAN", "IND", "USA", "PAK", "CHN", "FRA", "UKR", "GER", "AUS", "TUR", "KAZ")
  )
) |>
  unnest(ctr) |>
  mutate(prod_cat = "large-prod") |>
  arrange(crop, ctr)

small_prod <- tibble(
  crop = c("mai", "ri1", "ri2", "soy", "swh", "wwh"),
  ctr = list(
    "mai" = c("KEN", "ETH", "MWI", "ZAF", "ZWE", "ZMB", "MOZ", "LSO", "SWZ"),
    "ri1" = c("NGA", "MLI", "MDG", "TZA"),
    "ri2" = c("NGA", "MLI", "MDG", "TZA"),
    "soy" = c("ZAF", "MWI", "NGA", "ZMB"),
    "swh" = c("ETH", "ZAF", "SDN", "KEN"),
    "wwh" = c("ETH", "ZAF", "SDN", "KEN")
  )
) |>
  unnest(ctr) |>
  mutate(prod_cat = "small-prod") |>
  arrange(crop, ctr)

crop_countries <- bind_rows(large_prod, small_prod)

################### summary (4-crop) plot ####################################

top4_producers <- tibble(
  crop = c("mai", "ri1", "soy", "wwh"),
  ctr = list(
    "mai" = c("USA", "CHN", "BRA", "ARG"),
    "ri1" = c("CHN", "BGD", "IND", "IDN"),
    "soy" = c("ARG", "BRA", "USA", "CHN"),
    "wwh" = c("CHN", "IND", "FRA", "USA")
  )
) |> unnest(ctr)

summary_crop_labels <- c(
  mai = "Maize",
  ri1 = "Rice",
  soy = "Soybean",
  wwh = "Wheat"
)

summary_crops <- c("mai", "ri1", "soy", "wwh")

plan(multisession, workers = 10)

summary_dat_list <- future_map(summary_crops, function(cr) {
  top4 <- top4_producers |> filter(crop == cr) |> pull(ctr)
  
  get_line_plot_dat(cr, crop_countries) |>
    filter(
      ctr       %in% top4,
      indicator %in% c("SPI_min", "FHD"),
      prod_cat  == "large-prod"
    ) |>
    mutate(ctr = factor(ctr, levels = top4))
})

plan(sequential)

names(summary_dat_list) <- summary_crops

all_summary_models <- summary_dat_list |>
  map(\(d) setdiff(unique(d$model), c("benchmark", "ensemble"))) |>
  unlist() |>
  unique() |>
  sort()

global_colors <- c(
  benchmark = "black",
  ensemble  = "blue",
  setNames(scales::hue_pal()(length(all_summary_models)), all_summary_models)
)

# No axis labels (added once as shared labels below) and smaller title
make_crop_panel <- function(plot_dat, crop_label) {
  plot_dat |>
    ggplot(aes(x = bin_midpoint, y = loss_freq, color = model)) +
    geom_line(
      data = ~ filter(.x, !(model %in% c("benchmark", "ensemble"))),
      linewidth = 0.75, alpha = 0.5
    ) +
    geom_line(
      data = ~ filter(.x, model == "ensemble"),
      linewidth = 1.25
    ) +
    geom_line(
      data = ~ filter(.x, model == "benchmark"),
      linewidth = 1.25
    ) +
    scale_color_manual(values = global_colors) +
    facet_grid(rows = vars(ctr), cols = vars(indicator), scales = "free_x") +
    labs(x = NULL, y = NULL, color = "Model", title = crop_label) +
    scale_y_continuous(labels = scales::label_percent(scale = 100), limits = c(0,0.8)) +
    # scale_y_sqrt(labels = scales::label_percent(scale = 100), limits = c(0,0.8)) +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 10, hjust = 0.5, face = "bold")
    )
}

crop_panels <- imap(
  summary_dat_list,
  \(dat, cr) make_crop_panel(dat, summary_crop_labels[cr])
)

# Legend from a synthetic dataset covering every model
legend_grob <- get_legend(
  ggplot(
    tibble(
      model = factor(names(global_colors), levels = names(global_colors)),
      x     = seq_along(global_colors),
      y     = 1
    ),
    aes(x = x, y = y, color = model)
  ) +
    geom_line(linewidth = 0.75) +
    scale_color_manual(values = global_colors, name = "Model") +
    theme_minimal() +
    theme(
      legend.position   = "bottom",
      legend.direction  = "horizontal",
      plot.background   = element_rect(fill = "white", color = NA)
    )
)

# 2x2 grid of crop panels
grid_2x2 <- plot_grid(
  crop_panels[["mai"]], crop_panels[["ri1"]],
  crop_panels[["soy"]], crop_panels[["wwh"]],
  ncol = 2
)

# Shared axis labels as thin strips; rel_widths/heights keep them narrow
x_label <- ggdraw() + draw_label("Indicator (binned)", size = 11)
y_label <- ggdraw() + draw_label("Loss frequency", size = 11, angle = 90)

grid_with_x <- plot_grid(
  grid_2x2,
  x_label,
  ncol        = 1,
  rel_heights = c(20, 1)
)

grid_with_xy <- plot_grid(
  y_label,
  grid_with_x,
  ncol       = 2,
  rel_widths = c(1, 20)
)

# Legend at the bottom
summary_p <- plot_grid(
  grid_with_xy,
  legend_grob,
  ncol        = 1,
  rel_heights = c(10, 1)
)

ggsave(
  plot     = summary_p,
  filename = here::here("code", "analysis_bonus", "results", "combined_line_plots_per_country.png"),
  # filename = here::here("code", "analysis_bonus", "results", "combined_line_plots_per_country_sqrt.png"),
  height   = 14, width = 14, dpi = 300, unit = "in",
  bg       = "white"   # prevents transparent areas rendering as black
)

#################### get_subregion_plot_dat fn #############################

# Like get_line_plot_dat, but:
# - filters by subregion (via a country->subregion map) instead of by country
# - bins and aggregates by subregion instead of by country
# - q10 threshold is still computed at the country level, since it
#   reflects local yield variability rather than regional structure
get_subregion_plot_dat <- function(cr, subregion_ctr_map) {
  dat <- qs2::qs_read(here::here(
    "data", "processed", "figure_ready_data", paste0("full_data_", cr, ".RDS")
  )) |>
    inner_join(subregion_ctr_map, by = "ctr")
  
  dat_long <- dat |>
    distinct(
      lat, lon, year, ctr, subregion, total_area, divtrend_obs,
      SPI_min, SPI_max, FHD_p95, FCD_p05
    ) |>
    mutate(model = "benchmark") |>
    rename("divtrend" = divtrend_obs) |>
    bind_rows(
      dat |>
        distinct(
          lat, lon, year, ctr, subregion, total_area, model, divtrend_sim,
          SPI_min, SPI_max, FHD_p95, FCD_p05
        ) |>
        rename("divtrend" = divtrend_sim)
    ) |>
    pivot_longer(c(SPI_min, SPI_max, FHD_p95, FCD_p05), names_to = "indicator") |>
    mutate(indicator = factor(
      indicator,
      levels = c("SPI_min", "SPI_max", "FHD_p95", "FCD_p05"),
      labels = c("SPI_min", "SPI_max", "FHD", "FCD")
    ))
  
  bins <- dat_long |>
    filter(model == "benchmark") |>
    group_by(subregion, indicator) |>
    group_modify(
      ~ {.x |> bin_col("value", 10, "equal_frequency")}
    ) |>
    ungroup() |>
    select(lat, lon, year, indicator, bin_midpoint)
  
  quantiles <- dat |>
    distinct(lat, lon, ctr, total_area) |>
    rename(
      "cell_lat" = lat, "cell_lon" = lon, "cell_ctr" = ctr, "cell_area" = total_area
    ) |>
    future_pmap_dfr(function(cell_lat, cell_lon, cell_ctr, cell_area) {
      q10 <- dat |>
        filter(
          abs(lat - cell_lat) <= 2,
          abs(lon - cell_lon) <= 2,
          ctr == cell_ctr
        ) |>
        summarize(q10 = quantile(divtrend_obs, 0.1, na.rm = TRUE)) |>
        as.numeric()
      return(tibble(lat = cell_lat, lon = cell_lon, q10 = q10))
    })
  
  out <- dat_long |>
    left_join(quantiles, by = c("lat", "lon")) |>
    left_join(bins, by = c("lat", "lon", "year", "indicator")) |>
    summarize(
      loss_freq = weighted_avg(divtrend <= q10, weigh_by = total_area),
      .by = c(subregion, model, indicator, bin_midpoint)
    )
  
  return(out)
}

################### subregion definitions ######################################

# Country-to-subregion mapping from rnaturalearth.
# Note: a small number of countries use non-standard ISO A3 codes in
# rnaturalearth (e.g. "-99" for disputed territories). These are dropped.
# If you find a country in your data is missing, check its code against
# ne_countries() and add a manual recode if needed.
ctr_subregion <- ne_countries(scale = "medium", returnclass = "sf") |>
  as_tibble() |>
  select(ctr = iso_a3, subregion) |>
  filter(ctr != "-99")

# 4 subregions per crop, ordered large → small production.
# Selection rationale:
#   mai: N. America (USA/MEX/CAN), S. America (BRA/ARG), E. Asia (CHN) are
#        the 3 dominant regions; E. Africa for food-security relevance.
#   ri1: E. Asia (CHN), SE. Asia (IDN/THA/VNM/MMR/PHL/KHM), S. Asia
#        (BGD/IND/PAK) cover ~80% of world production; W. Africa (NGA/MLI)
#        for smaller-producer context.
#   soy: S. America (BRA/ARG/PRY/BOL/URY), N. America (USA/CAN), E. Asia
#        (CHN/IND) are the 3 dominant regions; E. Africa (MWI/ZMB/TZA) for
#        smaller-producer context (ZAF is in Southern Africa, not Eastern).
#   wwh: N. America (CAN/USA), E. Asia (CHN), S. Asia (IND/PAK) are 3 large
#        regions; E. Africa (ETH/KEN/SDN) for smaller-producer context.
top4_subregions <- tibble(
  crop = c("mai", "ri1", "soy", "wwh"),
  subregion = list(
    mai = c("Northern America", "South America", "Eastern Asia", "Eastern Africa"),
    ri1 = c("Eastern Asia", "South-Eastern Asia","Southern Asia", "Western Africa"),
    soy = c("South America", "Northern America", "Western Africa", "Southern Asia"),
    wwh = c("Northern America", "Eastern Asia", "Southern Asia", "Western Europe")
  )
) |> unnest(subregion)

summary_crop_labels <- c(
  mai = "Maize",
  ri1 = "Rice",
  soy = "Soybean",
  wwh = "Wheat"
)

summary_crops <- c("mai", "ri1", "soy", "wwh")

########### load and process data #########################################

plan(multisession, workers = 10)

subregion_dat_list <- future_map(summary_crops, function(cr) {
  subregion_order  <- top4_subregions |> filter(crop == cr) |> pull(subregion)
  subregion_ctr_map <- ctr_subregion  |> filter(subregion %in% subregion_order)
  
  get_subregion_plot_dat(cr, subregion_ctr_map) |>
    filter(indicator %in% c("SPI_min", "FHD")) |>
    mutate(subregion = factor(subregion, levels = subregion_order))
})

plan(sequential)

names(subregion_dat_list) <- summary_crops

all_summary_models <- subregion_dat_list |>
  map(\(d) setdiff(unique(d$model), c("benchmark", "ensemble"))) |>
  unlist() |>
  unique() |>
  sort()

global_colors <- c(
  benchmark = "black",
  ensemble  = "blue",
  setNames(scales::hue_pal()(length(all_summary_models)), all_summary_models)
)

################### plot assembly #########################################

make_subregion_panel <- function(plot_dat, crop_label) {
  plot_dat |>
    ggplot(aes(x = bin_midpoint, y = loss_freq, color = model)) +
    geom_line(
      data = ~ filter(.x, !(model %in% c("benchmark", "ensemble"))),
      linewidth = 0.75, alpha = 0.5
    ) +
    geom_line(
      data = ~ filter(.x, model == "ensemble"),
      linewidth = 1.25
    ) +
    geom_line(
      data = ~ filter(.x, model == "benchmark"),
      linewidth = 1.25
    ) +
    scale_color_manual(values = global_colors) +
    facet_grid(rows = vars(subregion), cols = vars(indicator), scales = "free_x") +
    labs(x = NULL, y = NULL, color = "Model", title = crop_label) +
    scale_y_continuous(labels = scales::label_percent(scale = 100), limits = c(0,0.8)) +
    # scale_y_sqrt(labels = scales::label_percent(scale = 100), limits = c(0,0.8)) +
    theme(
      legend.position = "none",
      plot.title = element_text(size = 10, hjust = 0.5, face = "bold")
    )
}

subregion_panels <- imap(
  subregion_dat_list,
  \(dat, cr) make_subregion_panel(dat, summary_crop_labels[cr])
)

legend_grob <- get_legend(
  ggplot(
    tibble(
      model = factor(names(global_colors), levels = names(global_colors)),
      x     = seq_along(global_colors),
      y     = 1
    ),
    aes(x = x, y = y, color = model)
  ) +
    geom_line(linewidth = 0.75) +
    scale_color_manual(values = global_colors, name = "Model") +
    theme_minimal() +
    theme(
      legend.position  = "bottom",
      legend.direction = "horizontal",
      plot.background  = element_rect(fill = "white", color = NA)
    )
)

grid_2x2 <- plot_grid(
  subregion_panels[["mai"]], subregion_panels[["ri1"]],
  subregion_panels[["soy"]], subregion_panels[["wwh"]],
  ncol = 2
)

x_label    <- ggdraw() + draw_label("Indicator (binned)", size = 11)
y_label    <- ggdraw() + draw_label("Loss frequency",     size = 11, angle = 90)

grid_with_x  <- plot_grid(grid_2x2, x_label, ncol = 1, rel_heights = c(20, 1))
grid_with_xy <- plot_grid(y_label, grid_with_x, ncol = 2, rel_widths = c(1, 20))

summary_p <- plot_grid(
  grid_with_xy,
  legend_grob,
  ncol        = 1,
  rel_heights = c(10, 1)
)

ggsave(
  plot     = summary_p,
  filename = here::here("code", "analysis_bonus", "results", "combined_line_plots_per_subregion.png"),
  # filename = here::here("code", "analysis_bonus", "results", "combined_line_plots_per_subregion_sqrt.png"),
  height   = 14, width = 14, dpi = 300, unit = "in",
  bg       = "white"
)