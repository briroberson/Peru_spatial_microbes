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
library(ggspatial)
library(mapedit)
library(basemaps)
library(stars)
library(raster)
library(grid)
library(gridExtra)
library(metR)
library(rnaturalearth)
library(cowplot)
library(ggspatial)
library(geodata)
library(prettymapr)
library(maptiles)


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

# read in dsm coverage
dsm <- rast("dsm_1m_export.tif")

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
# 850 x 750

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
envelope_latrine <- envelope(latrine_ppp, Kest, nsim = 9999)
plot(envelope_latrine)
#-> simulated K differs sig from observed & is greater, so points are clustered
#-> because k increases linearly with distance (r) points are clustered at multiple scales


# with 95% simulation 
envelope_latrine_95 <- envelope(
  latrine_ppp,
  Kest,
  nsim = 9999,
  nrank = 250
  #global = TRUE
)

plot(envelope_latrine_95)


# coverage map -----------------------------------------------------

# get latrines used in topo analysis 

topo_15m <- 
  read_csv("latrine_topo_means_15m.csv")


# because names are messed up 
clean_id <- function(x) {
  x %>%
    str_squish() %>%
    str_remove("\\.$") %>%
    str_replace("^L23\\s+", "L") %>%
    str_to_upper()
}

clean_id <- function(x) {
  x %>%
    str_to_upper() %>%
    str_squish() %>%
    str_remove("\\.$")
}

lat_pts <- lat_pts %>%
  mutate(
    latrine_clean = clean_id(Name),
    latrine_clean = case_when(
      latrine_clean == "L23 52?" ~ "L23 52",
      latrine_clean == "L24 52B" ~ "L52B",
      latrine_clean == "L23 20 ALPACA" ~ "L20",
      latrine_clean == "L24 A" ~ "L24A",
      latrine_clean == "L24 B" ~ "L24B",
      latrine_clean == "L24 C" ~ "L24C",
      latrine_clean == "L24 D" ~ "L24D",
      latrine_clean == "L24 E" ~ "L24E",
      latrine_clean == "L24 H" ~ "L24H",
      TRUE ~ latrine_clean
    )
  ) %>%
  mutate(
    latrine_clean = case_when(
      Name == "L111." ~ "L23 111",
      Name == "L112." ~ "L23 112",
      Name == "L113." ~ "L23 113",
      Name == "L23 19 ALPACA" ~ "L19",
      TRUE ~ latrine_clean
    )
  )

latrine_pts_dig <- read_csv("latrine_points_digitized_dec25.csv") %>%
  st_as_sf(
    coords = c("POINT_X", "POINT_Y"),
    crs = 32719,
    remove = FALSE
  ) %>%
  mutate(latrine_clean = clean_id(LATRINEID))

#points within dsm boundaries used for topo summary
dsm_names <- lat_pts %>%
  filter(latrine_clean %in% latrine_pts_dig$latrine_clean) %>%
  pull(Name)

dsm_points <- lat_pts_original %>%
  filter(Name %in% dsm_names)


# latrines with microbe and topo data: 
topo_15m <- topo_15m %>%
  mutate(latrine_clean = clean_id(LATRINEID))

soil_ids <- topo_15m %>%
  filter(str_starts(LATRINEID, "L23")) %>%
  mutate(
    latrine = str_replace(LATRINEID, "^L23\\s*", "L")
  ) %>%
  filter(latrine %in% metadata_wet_16s$latrine) %>%
  distinct(LATRINEID, latrine)


soil_points <- lat_pts %>%
  mutate(
    latrine = str_remove(Name, "\\.$"),
    latrine = str_replace(latrine, "^L23\\s*", "L")
  ) %>%
  filter(latrine %in% soil_ids$latrine)
  
# convert dsm to coverage polygons 

dsm_coverage <- ifel(!is.na(dsm), 1, NA)

# Convert coverage to polygons
dsm_poly <- terra::as.polygons(
  dsm_coverage,
  aggregate = TRUE,
  na.rm = TRUE
) %>%
  st_as_sf() %>%
  st_transform(crs = st_crs(lat_pts))


#define bounding box for basemap 
ext_prj <- readRDS("latrine_extent.rds")
bbox <- st_bbox(ext_prj)

#pull basemap (ESRI World Imagery)
set_defaults(map_service = "osm", map_type = "topographic")
basemap <- basemap_magick(ext_prj)

#convert magick basemap raster
basemap_raster <- as.raster(basemap)

# plot with all points (pp analysis), dsm coverage points (topo summary)
# and soil points (microbes analysis)

ggplot() +
  annotation_raster(
    basemap_raster,
    xmin = bbox["xmin"],
    xmax = bbox["xmax"],
    ymin = bbox["ymin"],
    ymax = bbox["ymax"]
  ) +
  geom_sf(
    data = dsm_poly,
    fill = "#D8C49A",
    color = "tan4",
    alpha = 0.5,
    linewidth = 0.2
  ) +
  geom_sf(data = lat_pts,color = "#009E73", fill = "#009E73", size = 2) +
  geom_sf(data = dsm_points, shape = 21, color = "#0072B2", fill = "#0072B2",
          size = 2, stroke = 0.8) + 
  geom_sf(data = soil_points, shape = 21, color = "#CC79A7", fill = "#CC79A7",
          size = 2, stroke = 0.8) +
  coord_sf(
    xlim = c(bbox["xmin"], bbox["xmax"]),
    ylim = c(bbox["ymin"], bbox["ymax"]),
    expand = FALSE, label_graticule = "SW") +
  annotation_scale(
    location = "bl",      # bottom left
    width_hint = 0.25, text_col = "white",
    line_col = "black" , text_face = "bold") +
  annotation_north_arrow(
    location = "br",      # top right
    which_north = "true",
    style = north_arrow_orienteering(text_col = "white", line_col = "black", text_face = "bold")) +
  labs(x = "Longitude", y = "Latitude") + 
  theme_bw() +
  theme(legend.position = "none", 
        axis.title.y = element_text(face="bold", size = 14,  margin = margin(r = 15)), 
        axis.title.x = element_text(face="bold", size = 14,  margin = margin(r = 15)),
        axis.text.x = element_text(face = "bold", size = 10),
        axis.text.y = element_text(face = "bold", size = 10),
        plot.margin = unit(c(0.1,0.1,0,0.1),"cm")) +
  theme(plot.tag = element_text(face = "bold", size = 18),
        plot.tag.position = c(0.0001, 0.98),
        legend.position = "none")
