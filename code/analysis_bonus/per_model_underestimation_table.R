library(tidyverse)
library(rnaturalearth)
library(furrr)
theme_set(
  theme_minimal() +
    theme(
      legend.position = "bottom",
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.box = "vertical",
      legend.box.just = "left"
    )
)

pal_div <- c(
  "#88c4de",  # light blue
  "#4898b8",  #
  "#1c6882",  #
  "#0e2a3e",  # dark blue  ─┐
  "#1e1a1a",  # charcoal    ├── center
  "#38101e",  # dark plum  ─┘
  "#8c2448",  #
  "#c85878",  #
  "#e098aa"   # light rose
)

########### get local quantiles ###########################################

get_quantiles <- function(cr, regions, min_cells = 50) {
  dat <- qs2::qs_read(here::here(
    "data", "processed", "figure_ready_data", paste0("full_data_", cr, ".RDS")
  )) |>
    left_join(regions, by = "ctr")
  
  cell_counts <- dat |> 
    distinct(lat, lon, subregion) |> 
    count(subregion) |> 
    filter(n >= min_cells)
  
  quantiles <- dat |>
    inner_join(cell_counts, by = "subregion") |> 
    distinct(lat, lon, subregion) |>
    rename(
      "cell_lat" = lat, "cell_lon" = lon, "cell_reg" = subregion
    ) |>
    future_pmap_dfr(function(cell_lat, cell_lon, cell_reg) {
      q10 <- dat |>
        filter(
          abs(lat - cell_lat) <= 1,
          abs(lon - cell_lon) <= 1,
          subregion == cell_reg
        ) |>
        distinct(lat, lon, year, divtrend_obs) |> 
        summarize(q10 = quantile(divtrend_obs, 0.1, na.rm = TRUE)) |>
        as.numeric()
      return(tibble(lat = cell_lat, lon = cell_lon, q10 = q10))
    }) |> 
    mutate(crop = cr)
  
  return(quantiles)
}

plan(multisession, workers = 10)

crops <- c("mai", "ri1", "soy", "wwh")
regions <- ne_countries(scale = "medium", returnclass = "sf") |>
  as_tibble() |>
  select(ctr = iso_a3, subregion)

local_quantiles <- map_dfr(
  crops, 
  function(crop) get_quantiles(crop, regions = regions, min_cells = 50)
)

plan(sequential)

qs2::qs_save(local_quantiles, file = here::here(
  "code", "analysis_bonus", "data", "local_quantiles.RDS"
))

########## get crop data ################################

# qs2::qs_read(here::here(
#   "code", "analysis_bonus", "data", "local_quantiles.RDS"
# ))

crops <- c("mai", "ri1", "soy", "wwh")
regions <- ne_countries(scale = "medium", returnclass = "sf") |>
  as_tibble() |>
  select(ctr = iso_a3, subregion)

dat <- map_dfr(crops, function(cr){
  dat <- qs2::qs_read(here::here(
    "data", "processed", "figure_ready_data", paste0("full_data_", cr, ".RDS")
  )) |>
    left_join(regions, by = "ctr") |> 
    mutate(crop = cr)
}) |>
  distinct(
    lat, lon, year, crop, subregion, total_area, divtrend_obs,
    model, divtrend_sim, dry, hot
  ) |> 
  inner_join(local_quantiles, by = c("lat", "lon", "crop")) |>
  pivot_longer(c(dry, hot), names_to = "extreme", values_to = "occurrence") |>
  mutate(extreme = factor(
    extreme,
    levels = c("dry", "hot"),
    labels = c("Dry", "Hot")
  ))

###### per-model underestimation #################################

weighted_avg <- function(x, weigh_by){
  id       <- !is.na(x) & !is.na(weigh_by)
  x        <- x[id]
  weigh_by <- weigh_by[id]

  sum(weigh_by * x) / sum(weigh_by)
}

underestimation_data <- dat |>
  filter(occurrence == TRUE) |>
  summarize(
    loss_freq_obs = weighted_avg(divtrend_obs <= q10, weigh_by = total_area),
    loss_freq_sim = weighted_avg(divtrend_sim <= q10, weigh_by = total_area),
    perc_ue       = loss_freq_obs - loss_freq_sim,
    .by = c(subregion, model, extreme, crop)
  )

per_model_underestimation_table <- underestimation_data |> 
  drop_na() |> 
  ggplot(aes(x = model, y = subregion, fill = perc_ue)) +
  geom_tile(color = "white", linewidth = 1) + 
  geom_text(aes(label = paste0(round(100 * perc_ue), "%")), color = "white", size = 3) +
  labs(
    x = "", y= "", fill = "",
    title = "Per-model underestimation of loss frequency (percentage points)"
  ) + 
  scale_fill_gradientn(
    colors = pal_div,
    values = scales::rescale(
      c(seq(-0.3, 0, length.out = 5),
        seq(0, 0.3, length.out = 5)[-1]),
      from = c(-0.3, 0.3)
    ),
    limits = c(-0.3, 0.3),
    oob = scales::squish,
    breaks = c(-0.3, 0, 0.3),
    labels = c("Overestimation", "Calibrated", "Underestimation")
  ) + 
  facet_grid(
    rows = vars(crop), cols = vars(extreme), scales = "free_y", space = "free_y"
  ) + 
  guides(fill = guide_colorbar(barwidth = unit(6, "cm"))) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(
  plot = per_model_underestimation_table,
  filename = here::here("code", "analysis_bonus", "results", "underestimation_per_model.png"),
  width = 12,
  height = 12,
  unit = "in",
  dpi = 500
)

####### per-model hitrate ##################################################

hitrate_data <- dat |>
  filter(occurrence == TRUE) |>
  mutate(
    obs_hit = (divtrend_obs <= q10),
    sim_hit = (divtrend_sim <= q10)
  ) |> 
  summarize(
    hitrate = sum(obs_hit & sim_hit, na.rm = TRUE) / sum(obs_hit, na.rm = TRUE),
    .by = c(subregion, model, extreme, crop)
  )

per_model_hitrate_table <- hitrate_data |> 
  drop_na() |> 
  ggplot(aes(x = model, y = subregion, fill = hitrate)) +
  geom_tile(color = "white", linewidth = 1) + 
  geom_text(aes(label = paste0(round(100 * hitrate), "%")), color = "white", size = 3) +
  labs(
    x = "", y= "", fill = "",
    title = "Per-model hitrate of loss events in extremes"
  ) + 
  scale_fill_viridis_c(
    option = "viridis", direction = 1, name = "", 
    breaks = c(0, max(hitrate_data$hitrate, na.rm = TRUE)),
    labels = c("Low Performance", "High Performance")
  ) + 
  facet_grid(
    rows = vars(crop), cols = vars(extreme), scales = "free_y", space = "free_y"
  ) + 
  guides(fill = guide_colorbar(barwidth = unit(6, "cm"))) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(
  plot = per_model_hitrate_table,
  filename = here::here("code", "analysis_bonus", "results", "hitrate_per_model.png"),
  width = 12,
  height = 12,
  unit = "in",
  dpi = 500
)

####### per-model F1 score ##################################################

# F1 = harmonic mean of hitrate and precision, (precision = TP/(TP + FP))
# F1 is a compound measure of a model's ability to actually capture occurring losses,
# and to only predict losses that actually occur.

f1_data <- dat |>
  filter(occurrence == TRUE) |>
  mutate(
    obs_hit = (divtrend_obs <= q10),
    sim_hit = (divtrend_sim <= q10)
  ) |> 
  summarize(
    f1 = 2 * sum(obs_hit & sim_hit, na.rm = TRUE) / (
      2 * sum(obs_hit & sim_hit, na.rm = TRUE) 
      + sum(!obs_hit & sim_hit, na.rm = TRUE) 
      + sum(obs_hit & !sim_hit, na.rm = TRUE)
    ),
    .by = c(subregion, model, extreme, crop)
  )

per_model_f1_table <- f1_data |> 
  drop_na() |> 
  ggplot(aes(x = model, y = subregion, fill = f1)) +
  geom_tile(color = "white", linewidth = 1) + 
  geom_text(aes(label = paste0(round(f1, digits = 2))), color = "white", size = 3) +
  labs(
    x = "", y= "", fill = "",
    title = "Per-model F1 score"
  ) + 
  scale_fill_viridis_c(
    option = "viridis", direction = 1, name = "", 
    breaks = c(0, max(f1_data$f1, na.rm = TRUE)),
    labels = c("Low Performance", "High Performance")
  ) + 
  facet_grid(
    rows = vars(crop), cols = vars(extreme), scales = "free_y", space = "free_y"
  ) + 
  guides(fill = guide_colorbar(barwidth = unit(6, "cm"))) + 
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(
  plot = per_model_f1_table,
  filename = here::here("code", "analysis_bonus", "results", "F1_per_model.png"),
  width = 12,
  height = 12,
  unit = "in",
  dpi = 500
)
