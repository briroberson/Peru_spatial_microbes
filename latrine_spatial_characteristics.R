## script for point-pattern analysis, characteristics of latrine locations


# setup -------------------------------------------------------------------

library(sf)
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

# read in topographic info 
lat_topo <- read_csv(
  "latrine_topo_means_15m.csv"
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

