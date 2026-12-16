## script for point-pattern analysis, characteristics of latrine locations


# setup -------------------------------------------------------------------

library(sf)
library(ggplot2)
library(patchwork)
library(terra)
library(tidyverse)
library(tmap)
library(spatstat)
library(spatstat.geom)

# theme for plots
theme <- theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"),
               axis.title.y = element_text(face="bold", size = 18, margin = margin(r = 10)), 
               axis.text.x = element_text(size = 16),
               axis.text.y = element_text(size = 16),
               axis.title.x = element_text(size = 18, face = "bold",color = "black"),
               plot.margin = unit(c(0.1,0.1,0,0.1),"cm") ,
               strip.text = element_text(face = "bold", size = 16))

# set tmap mode to interactive
tmap_mode("view")


# read in latrine points 
lat_pts <- st_read(
  "latrinepoints_nodup_102925.shp"
) %>%
  st_transform(crs = 32719)

# read in topographic info and add original aspect
lat_topo <- read_csv(
  "latrine_topo_means_15m.csv"
) %>%
  mutate(
    aspect_deg = (atan2(sn_aspect, cos_aspect) * 180 / pi) %% 360
  )

# to view 
lat_pts %>%
  tm_shape() + 
  tm_dots()


# latrine-latrine relative distribution -----------------------------------

# identify distance to nearest neighbor 
lat_distances <-
  lat_pts %>%
  mutate(
    nearest =
      st_nearest_feature(geometry),
    nearest_distance =
      st_distance(
        geometry,
        geometry[nearest],
        by_element = TRUE
      ) %>%
      as.numeric()
  ) %>%
  st_drop_geometry() %>%
  select(
    Name, 
    nearest, 
    nearest_distance
  )

# summary
lat_distances %>%
  summarize(
    mean_distance = mean(nearest_distance),
    median_distance = median(nearest_distance)
  )

# latrine topographic context ---------------------------------------------

# functions to calculate confidence intervals 

# Lower 95% confidence limit
ci_lower <- function(x) {
  n <- sum(!is.na(x))
  mean(x, na.rm = TRUE) -
    qt(0.975, df = n - 1) * sd(x, na.rm = TRUE) / sqrt(n)
}

# Upper 95% confidence limit
ci_upper <- function(x) {
  n <- sum(!is.na(x))
  mean(x, na.rm = TRUE) +
    qt(0.975, df = n - 1) * sd(x, na.rm = TRUE) / sqrt(n)
}

# for flow
flow_test <- binom.test(
  sum(!is.na(lat_topo$flow_id)),
  nrow(lat_topo),
  conf.level = 0.95
)

# summarize topo variables, with binomial confidence interval for flow  

lat_topo_summary <- lat_topo %>%
  summarize(
    across(
      c(slope, sn_aspect, cos_aspect, solar_insolance, dsm_in_buffers_tpi20),
      list(
        mean = ~mean(.x, na.rm = TRUE),
        se = ~sd(.x, na.rm = TRUE) / sqrt(sum(!is.na(.x))),
        lower = ci_lower,
        upper = ci_upper
      )
    ),
    n_latrines = n(),
    n_flow = sum(!is.na(flow_id)),
    prop_flow = n_flow / n_latrines,
    flow_lower = flow_test$conf.int[1],
    flow_upper = flow_test$conf.int[2]
  )

write.csv(lat_topo_summary, "latrine_topo_summary.csv")

# compound summary plot: 

# function for histograms 
topo_hist <- function(data, variable, xlab, fill_color, bins = 20) {
  
  ggplot(data, aes(x = {{ variable }})) +
    geom_histogram(
      bins = bins,
      fill = fill_color,
      color = "white"
    ) +
    geom_vline(
      xintercept = mean(pull(data, {{ variable }}), 
                        na.rm = TRUE),
      color = "black",
      linewidth = 1
    ) +
    labs(
      x = xlab,
      y = "# latrines"
    ) +
    theme_bw() + 
    theme
}

# to plot
p_slope <- topo_hist(lat_topo, slope, "Slope (°)", "#B58B61")

p_solar <- topo_hist(lat_topo, solar_insolance, "Solar insolation (kWh/m²)", "#E9B949")

p_tpi <- topo_hist(lat_topo, dsm_in_buffers_tpi20, "Topographic position index", "#659D89") +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.8)


# special color pallete for aspect 
aspect_colors <- c(
  "N"  = "#FF0000",
  "NE" = "#FF9900",
  "E"  = "#FFFF00",
  "SE" = "#00CC00",
  "S"  = "#00FFFF",
  "SW" = "#0099FF",
  "W"  = "#0000FF",
  "NW" = "#CC00FF"
)

# bin aspect by 45 degree categories for each latrine: 
aspect_summary <- lat_topo %>%
  filter(!is.na(aspect_deg)) %>%
  mutate(
    direction = floor((aspect_deg + 22.5) / 45) %% 8,
    direction = factor(
      direction,
      levels = 0:7,
      labels = c("N", "NE", "E", "SE",
                 "S", "SW", "W", "NW")
    )
  ) %>%
  count(direction, .drop = FALSE)

# aspect plot 
p_aspect <- ggplot(
  aspect_summary,
  aes(x = direction, y = n, fill = direction)
) +
  geom_col(
    color = "white",
    width = 1
  ) +
  scale_fill_manual(values = aspect_colors) +
  coord_polar(
    start = -pi / 8,
    direction = 1
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.1))
  ) +
  labs(
    x = "Aspect",
    y = NULL
  ) +
  ggplot2::theme(
    panel.grid.major.y = element_line(color = "black"),
    panel.border = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_text(face = "bold"),
    legend.position = "none"
  ) + 
  theme_bw() + 
  theme(legend.position = "none") + 
  theme

# Flow connectivity 

# summary df 
flow_summary <- lat_topo %>%
  mutate(
    connectivity = if_else(
      !is.na(flow_id),
      "Connected",
      "Unconnected"
    )
  ) %>%
  count(connectivity) %>%
  mutate(
    proportion = n / sum(n),
    connectivity = factor(
      connectivity,
      levels = c("Connected", "Unconnected")
    )
  )

p_flow <- ggplot(
  flow_summary,
  aes(x = connectivity, y = proportion,
      fill = connectivity)
) +
  geom_col(width = 0.65) +
  geom_text(
    aes(label = paste0(
      scales::percent(proportion, accuracy = 0.1),
      "\n(n = ", n, ")"
    )),
    vjust = -0.5,
    size = 4
  ) +
  scale_fill_manual(
    values = c(
      "Connected" = "#4682B4",
      "Unconnected" = "gray70"
    )
  ) +
  scale_y_continuous(
    labels = scales::label_percent(),
    breaks = seq(0, 1, 0.25),
    limits = c(0, 1),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x = NULL,
    y = "Proportion of latrines"
  ) +
  theme +
  ggplot2::theme(legend.position = "none")

# combine all together 

lat_topo_plot <-
  p_slope + p_solar + p_tpi +
  p_aspect + 
  plot_layout(
    design = "
    AABB
    CCDD
    ",
    heights = c(1, 1.3)
  ) +
  plot_annotation(
    tag_levels = "a",
    tag_prefix = "(",
    tag_suffix = ")"
  )

lat_topo_plot

# for SICB presentation: 

p_slope + p_solar + p_tpi +
  p_aspect + 
  plot_layout(
    design = "
    AABBCCDD
    ",
    heights = c(1, 1.3)
  )

# point pattern analysis --------------------------------------------------

#extract coordinates
latrine_coords <- st_coordinates(lat_pts)
class(latrine_coords) 
head(latrine_coords) #should be lat & long

#projected ppp object 
window <- owin(xrange = range(latrine_coords[,1]),
               yrange = range(latrine_coords[,2]))

latrine_ppp <- ppp(x = latrine_coords[,1],
                   y = latrine_coords[,2],
                   window = window)
summary(latrine_ppp)
class(latrine_ppp) #should be planar point pattern (ppp) object

###K-function: evaluation of clustering or dispersion at different spatial scales

#monte-carlo envelopes w/ 99 simulations
set.seed(4)
envelope_latrine <- envelope(latrine_ppp, Kest, nsim = 999)
plot(envelope_latrine)
#-> simulated K differs sig from observed & is greater, so points are clustered
#-> because k increases linearly with distance (r) points are clustered at multiple scales



# distance to glacier -----------------------------------------------------

# read in Tang glacial lines 
glaciers <- rast("Glacier_Melting_1985_2024.tif") %>%
  project(
    "EPSG:32719"
  )
plot(glaciers)

# most recent extent: 
glacier_2023 <- ifel(glaciers == 2023, 1, NA)
plot(glacier_2023)

#convert to polygon
glacier_2023_poly <- 
  st_as_sf(
    as.polygons(
  glacier_2023,
  aggregate = TRUE,
  na.rm = TRUE
)
)

glacier_2023_poly %>%
  tm_shape() + 
  tm_polygons()

