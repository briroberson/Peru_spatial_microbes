######Camera trap vicuna movement
library(tidyverse)
library(gganimate)
library(ggplot2)
library(readr)
library(sf)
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
library(ggsflabel)
library(rnaturalearth)
library(cowplot)
library(ggspatial)
library(geodata)
library(terra)
library(prettymapr)
library(camtrapdp)
library(pals)


# cute theme for map ------------------------------------------------------

theme_map <- function(...) {  
  theme_minimal() +
    theme(
      axis.text.x=element_text(size=12),
      axis.text.y = element_text(size = 12, margin = ),
      axis.title.x = element_text(size = 18, face = "bold",color = "black", margin = margin(t = 10)),
      axis.title.y = element_text(face="bold", size = 18, color = "black",  margin = margin(r = 10)), 
      legend.text = element_text(face = "bold", size = 18),  
      legend.title = NULL,
      legend.key.width = unit(4, "cm"),   # longer horizontal legend
      legend.key.height = unit(2, "cm"),
      legend.position = "top",
      # panel.grid.minor = element_line(color = "#ebebe5", size = 0.2),
      panel.grid.major = element_line(color = "#ebebe5", size = 0.2),
      panel.grid.minor = element_blank(),
      plot.background = element_rect(fill = "#f5f5f2", color = NA), 
      panel.background = element_rect(fill = "#f5f5f2", color = NA), 
      legend.background = element_rect(fill = "#f5f5f2", color = NA),
      panel.border = element_blank(),
      plot.title = element_text(size = 22, face = "bold", color = "black", hjust = 0.5),
      plot.subtitle = element_text(size = 18, face = "bold", color = "black", hjust = 0.5),
      ...
    )
}

#or reg theme 
theme<-theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"),
             axis.title.y = element_text(face="bold", size = 18, margin = margin(r = 10)), 
             axis.text.x = element_text(size = 16),
             axis.text.y = element_text(size = 16),
             axis.title.x = element_text(size = 18, face = "bold",color = "black"),
             plot.margin = unit(c(0.1,0.1,0,0.1),"cm") ,
             strip.text = element_text(face = "bold", size = 16), 
             legend.position = "none")


# MORGAN'S TUTORIAL CODE --------------------------------------------------

##CamtrapDP
#https://inbo.github.io/camtrapdp/
install.packages("camtrapdp")

library(camtrapdp)


#import data from agouti
full_agouti_data <- read_camtrapdp("vicuna_cam_zip/datapackage.json")

##CamtrapR
#https://jniedballa.github.io/camtrapR/index.html
#install package
install.packages("camtrapR")

library(camtrapR)

#convert camtrapDP format into camtrapR format
camtrapR <- read_camtrapdp(deployments_file = "vicuna_cam_zip/deployments.csv",
              media_file = "vicuna_cam_zip/media.csv",
              observations_file = "vicuna_cam_zip/observations.csv",
              datapackage_file = "vicuna_cam_zip/datapackage.json")

##Camtraptor
#https://inbo.github.io/camtraptor/index.html
#install package
# install.packages("devtools")
devtools::install_github("inbo/camtraptor")

library(camtraptor)

#############convert the data to an older version of the camtrapDP format
legacyagouti_3.4 <- read_camtrapdp(file = "vicuna_cam_zip/datapackage.json",
                                    media = TRUE, path = lifecycle::deprecated())

#extract data components 
deployments <- deployments(legacyagouti_3.4)
media <- media(legacyagouti_3.4)
observations <- observations(legacyagouti_3.4)

#create a record table 
recordtable_3.4 <- media(legacyagouti_3.4)
recordtable_3.4$Station <- recordtable_3.4$deploymentID #assign camera station (which is our deployment name)
recordtable_3.4$DateTimeOriginal <- as.POSIXct(recordtable_3.4$timestamp, tz = "UTC") #convert the timestamp
recordtable_3.4 <- recordtable_3.4 %>%
  distinct(Station, DateTimeOriginal, .keep_all = TRUE) #remove duplicate records (equal to prior removeDuplicateRecords = TRUE in Morgan's code)

#filter for independent observations - >30mins 
recordtable_indp <- recordtable_3.4 %>%
  arrange(Station, DateTimeOriginal) %>%
  group_by(Station) %>%
  mutate(
    time_diff = as.numeric(
      difftime(DateTimeOriginal,
               lag(DateTimeOriginal),
               units = "mins"))) %>%
  filter(is.na(time_diff) | time_diff >= 30) %>%
  ungroup() %>%
  select(-time_diff)


###create a record table for all observations
get_record_table(
  legacyagouti_3.4,
  stationCol = "locationName",
  removeDuplicateRecords = TRUE)

###generate record table of independent observations only
recordtable_30min3.4 <- get_record_table(
  legacyagouti_3.4,
  stationCol = "locationName",
  removeDuplicateRecords = TRUE,
  minDeltaTime = 30,
  deltaTimeComparedTo = "lastRecord")

#filter out the last 6 columns so it can be exported
exportobs3.4 <- recordtable_30min3.4[, 1:10]

#export to .csv file
write.csv(as.data.frame(exportobs3.4),
          "C:/Users/natsw/Documents/Trash/Data/RStudioExports.csv", row.names = FALSE)

###generate list of species
get_species(legacyagouti_3.4)

###get effort in days by month and location
get_custom_effort(legacyagouti_3.4, unit = "day", group_by = "month")

###set up predicate to filter for specific times
start_date <- as.Date("2023-07-03 00:00:00", format = "%Y-%m-%d %H:%M:%S")
end_date <- as.Date("2024-05-24 00:00:00", format = "%Y-%m-%d %H:%M:%S")
pred_or(pred_gte("start", start_date), pred_lte("end", end_date))

####Vegan stuff
library(vegan)
library(tibble)

#filter species
species_filtered <- c(
  "Lagidium viscacia", "Phyllotis osilae", "Lycalopex culpaeus",
  "Leopardus pajeros", "Vicugna vicugna", "Hippocamelus antisensis",
  "Leopardus jacobitus", "Chinchillula sahamae", "Puma concolor",
  "Lepus europaeus", "Calomys lepidus", "Punomys kofordi",
  "Idiopsar speculifer", "Geospizopsis unicolor", "Muscisaxicola griseus",
  "Muscisaxicola cinereus", "Asthenes humilis", "Attagis gayi",
  "Cinclodes albiventris", "Buteo polyosoma",
  "Phalcoboenus megalopterus", "Muscisaxicola juninensis",
  "Muscisaxicola flavinucha", "Chloephaga melanoptera",
  "Thinocorus orbignyianus", "Tinamotis pentlandii", "Spinus atratus",
  "Geospizopsis plebejus", "Muscisaxicola maculirostris",
  "Falco femoralis", "Muscisaxicola frontalis",
  "Muscisaxicola albilora", "Bubo magellanicus", "Gallinago andina", "Auliscomys spp"
)

#join locationName into observations
obs_loc <- observations %>%
  filter(scientificName %in% species_filtered) %>%
  left_join(
    deployments %>% select(deploymentID, locationName),
    by = "deploymentID"
  ) %>%
  mutate(date = as.Date(eventStart))

#build daily species matrices per location
daily_by_loc <- obs_loc %>%
  group_by(locationName, date, scientificName) %>%
  summarise(n = n(), .groups = "drop") %>%
  pivot_wider(
    names_from = scientificName,
    values_from = n,
    values_fill = 0
  )

#species x location matrix
shannon_matrix <- daily_by_loc %>%
  group_by(locationName) %>%
  summarise(across(where(is.numeric), sum)) %>%
  column_to_rownames("locationName")


###accumulation curve example
#extract tables from data
deployments <- agouti_3.4$data$deployments
observations <- agouti_3.4$data$observations

#create deployment-day grid
deploy_days2 <- deployments %>%
  mutate(
    start = as.Date(deploymentStart),
    end   = as.Date(deploymentEnd)
  ) %>%
  rowwise() %>%
  mutate(date = list(seq(start, end, by = "day"))) %>%
  unnest(date) %>%
  select(deploymentID, date)

#join observations
obs_full2 <- deploy_days2 %>%
  left_join(
    observations %>%
      filter(scientificName %in% species_filtered) %>%
      mutate(date = as.Date(eventStart)) %>%
      select(deploymentID, date, scientificName),
    by = c("deploymentID", "date")
  )

#build community matrix with trap days
comm_trapdays <- obs_full2 %>%
  filter(!is.na(scientificName)) %>%           
  distinct(deploymentID, date, scientificName) %>%  
  mutate(present = 1) %>%
  pivot_wider(
    names_from = scientificName,
    values_from = present,
    values_fill = 0
  ) %>%
  right_join(deploy_days2, by = c("deploymentID", "date")) %>%  
  replace(is.na(.), 0) %>%
  select(-deploymentID, -date) %>%
  as.matrix()



# VICUNA MAP CODE ---------------------------------------------------------

camtrap <- read_camtrapdp("vicuna_cam_zip/datapackage.json") #read in data
camtrap_vicuna <- filter_observations(camtrap, scientificName == "Vicugna vicugna") #filter dp obj for vicuna only
#extract filtered tables 
obs_vicuna <- observations(camtrap_vicuna)
deploy_vicuna <- deployments(camtrap_vicuna)
names(deploy_vicuna) #check for lat-long coords

#create a DF to use in the map 
vicuna_mov <- obs_vicuna %>%
  left_join(deploy_vicuna %>%
      dplyr::select(deploymentID, latitude, longitude, locationName),
    by = "deploymentID") %>%
  mutate(date = as.Date(eventStart))

#define extent for basemap
ext <- draw_ext() #draw desired rectangle around latrine points 
ext_prj <- st_transform(ext, 32719) #fix prj to UTM zone 19S

# Save extent to an RDS file
saveRDS(ext_prj, "vicmov_extent.rds")
ext_prj <- readRDS("vicmov_extent.rds")

#pull basemap (ESRI World Imagery)
set_defaults(map_service = "esri", map_type = "world_imagery")
basemap <- basemap_magick(ext_prj)

#convert magick basemap raster
basemap_raster <- as.raster(basemap)
#define bounding box for basemap 
bbox <- st_bbox(ext_prj)

#convert deployment coords to sf object 
vicuna__mov_sf <- st_as_sf(
  vicuna_mov,
  coords = c("longitude", "latitude"),
  crs = 4326) %>% 
  st_transform(32719)  #UTM Z 19S

coords <- st_coordinates(vicuna__mov_sf)
vicuna_sf <- vicuna__mov_sf %>%
  mutate(
    X = coords[, 1],
    Y = coords[, 2]) #X Y coords for ggplot 


#Additional map elements
vicuna_sf <- vicuna_sf %>%
  mutate(datetime = as.POSIXct(eventStart, tz = "UTC")) #create formatted date/time column for gganimate
vicuna_sf <- vicuna_sf %>%
  mutate(hour = hour(datetime)) #create hour variable for color scheme
range(vicuna_sf$datetime) #check
vicuna_track <- vicuna_sf %>%
  arrange(datetime) %>%
  mutate(
    X_prev = lag(X),
    Y_prev = lag(Y)) %>%
  filter(!is.na(X_prev)) #df for 'tracks'
camera_locations <- deployments(camtrap_vicuna) %>%
  dplyr::select(deploymentID, locationName, latitude, longitude) %>%
  st_as_sf(
    coords = c("longitude", "latitude"),
    crs = 4326) %>%
  st_transform(3857) #df for static camera loc points
coords <- st_coordinates(camera_locations)
camera_locations <- camera_locations %>%
  mutate(
    X = coords[,1],
    Y = coords[,2]) #x y coords for ggplot


vic_mov_anim <- ggplot() +
  annotation_raster(
    basemap_raster,
    xmin = bbox["xmin"],
    xmax = bbox["xmax"],
    ymin = bbox["ymin"],
    ymax = bbox["ymax"]) +
  geom_point(
    data = camera_locations,
    aes(X, Y),
    colour = "black",
    size = 2,
    shape = 21,
    fill = "white",
    stroke = 1) + 
  geom_text(
    data = camera_locations,
    aes(X, Y, label = locationName),
    nudge_y = 100,
    size = 4) + 
  geom_segment(
    data = vicuna_track,
    aes(
      x = X_prev,
      y = Y_prev,
      xend = X,
      yend = Y
    ),
    colour = "white",
    linewidth = 0.8,
    alpha = 0.5
  ) + 
  geom_point(
    data = vicuna_sf,
    aes(X, Y, colour = hour),
    size = 4) +
  scale_colour_gradientn(
    colours = pals::kovesi.cyclic_mygbm_30_95_c78_s25(256),
    limits = c(0, 24),
    breaks = c(0, 6, 12, 18, 24),
    labels = c("00:00", "06:00", "12:00", "18:00", "24:00"), name = NULL) +
  coord_sf(
    xlim = c(bbox["xmin"], bbox["xmax"]),
    ylim = c(bbox["ymin"], bbox["ymax"]),
    expand = FALSE) +
  theme_map() + 
  guides(colour = guide_colourbar(
      direction = "horizontal",
      barwidth = 20,
      barheight = 0.5)) + 
  labs(
    title = "Vicuña observations",
    subtitle = "{frame_time}", 
    x = "decimal Longitude (°)",
    y = "decimal Latitude (°)")  + 
  transition_time(datetime) + #animate by date/time
  shadow_wake(
    wake_length = 0.1,
    alpha = TRUE)
vic_mov_anim

  
#Generate animation
gganimate::animate(vic_mov_anim, width = 900, height = 700, fps = 5)

#to save  
anim_save("vic_mov_anim.gif")



# Movement analysis -------------------------------------------------------

# Filter for independent observations, using same criteria as Morgan 

obs_vicuna_ind <- obs_vicuna %>%
  arrange(deploymentID, eventStart) %>%
  group_by(deploymentID) %>%
  mutate(
    delta_time = as.numeric(
      difftime(eventStart, lag(eventStart), units = "mins"))) %>%
  filter(
    is.na(delta_time) | delta_time >= 30) %>%
  ungroup() %>%
  dplyr::select(
    -mediaID,
    -observationLevel,
    -observationType,
    -cameraSetupType,
    -sex,
    -taxon.taxonID,
    -taxon.taxonRank,
    -taxon.vernacularNames.nld, 
    -(individualID:bboxHeight)
  )

# Create a df containing all pairwise camera movement connections

candidate_movements <- obs_vicuna_ind %>%
  dplyr::select(
    from_camera = deploymentID,
    from_time = eventStart,
    from_group = count) %>%
  inner_join(
    obs_vicuna_ind %>%
      dplyr::select(
        to_camera = deploymentID,
        to_time = eventStart,
        to_group = count),
    by = character()) %>%
  filter(
    from_camera != to_camera,
    to_time > from_time) %>%
  mutate(
    time_diff_hours = as.numeric(
      difftime(to_time, from_time, units = "hours"))
  )

# Filter to a set difference in time between pairwise camera observations (6 hours?)
# and select only observations where group size is the same, and not = 1

candidate_movements <- candidate_movements %>%
  filter(time_diff_hours <= 3) %>%
  filter(from_group >= 2) %>%
  filter(to_group >= 2) %>%
  filter(from_group == to_group)

# Join camera names 
candidate_mov_all <- candidate_movements %>%
  left_join(
    deploy_vicuna %>% 
      dplyr::select(deploymentID, locationName, latitude, longitude) %>%
      rename(locationName_from = locationName, lat_from = latitude, lon_from = longitude),
    by = c("from_camera" = "deploymentID")
  ) %>%
  left_join(
    deploy_vicuna %>% 
      dplyr::select(deploymentID, locationName, latitude, longitude) %>%
      rename(locationName_to = locationName, lat_to = latitude, lon_to = longitude),
    by = c("to_camera" = "deploymentID")
  )

# write to csv to look at agouti images 
write_csv(candidate_mov_all, "candidiate_mov_all_3hrs.csv")

library(ggrepel)

# unique points for labeling (combine from + to into one set of unique locations)
unique_points <- bind_rows(
  candidate_mov_all %>% dplyr::select(lon = lon_from, lat = lat_from, locationName = locationName_from),
  candidate_mov_all %>% dplyr::select(lon = lon_to, lat = lat_to, locationName = locationName_to)
) %>% distinct()

ggplot() +
  geom_segment(
    data = candidate_mov_all,
    aes(x = lon_from, y = lat_from, xend = lon_to, yend = lat_to, color = from_group),
    arrow = arrow(length = unit(0.2, "cm")), alpha = 0.6) +
  scale_color_viridis_c(name = "Group size") +
  geom_point(data = unique_points, aes(x = lon, y = lat), color = "black", size = 2) +
  geom_text_repel(data = unique_points, aes(x = lon, y = lat, label = locationName),
                  size = 3, max.overlaps = Inf) +
  coord_fixed() +
  theme_minimal() +
  labs(title = "1 hour",
       x = "Longitude", y = "Latitude")


# including singular vicuna -----------------------------------------------


candidate_movements_sing <- obs_vicuna_ind %>%
  dplyr::select(
    from_camera = deploymentID,
    from_time = eventStart,
    from_group = count) %>%
  inner_join(
    obs_vicuna_ind %>%
      dplyr::select(
        to_camera = deploymentID,
        to_time = eventStart,
        to_group = count),
    by = character()) %>%
  filter(
    from_camera != to_camera,
    to_time > from_time) %>%
  mutate(
    time_diff_hours = as.numeric(
      difftime(to_time, from_time, units = "hours"))
  )

# Filter to a set difference in time between pairwise camera observations (6 hours?)
# and select only observations where group size is the same, and not = 1

candidate_movements_sing <- candidate_movements_sing %>%
  filter(time_diff_hours <= 3) %>%
  filter(from_group == to_group)

# Join camera names 
candidate_mov_all_sing <- candidate_movements_sing %>%
  left_join(
    deploy_vicuna %>% 
      dplyr::select(deploymentID, locationName, latitude, longitude) %>%
      rename(locationName_from = locationName, lat_from = latitude, lon_from = longitude),
    by = c("from_camera" = "deploymentID")
  ) %>%
  left_join(
    deploy_vicuna %>% 
      dplyr::select(deploymentID, locationName, latitude, longitude) %>%
      rename(locationName_to = locationName, lat_to = latitude, lon_to = longitude),
    by = c("to_camera" = "deploymentID")
  )

# write to csv to look at agouti images 
write_csv(candidate_mov_all, "candidiate_mov_all_3hrs.csv")

library(ggrepel)

# unique points for labeling (combine from + to into one set of unique locations)
unique_points_sing <- bind_rows(
  candidate_mov_all_sing %>% dplyr::select(lon = lon_from, lat = lat_from, locationName = locationName_from),
  candidate_mov_all_sing %>% dplyr::select(lon = lon_to, lat = lat_to, locationName = locationName_to)
) %>% distinct()

ggplot() +
  geom_segment(
    data = candidate_mov_all_sing,
    aes(x = lon_from, y = lat_from, xend = lon_to, yend = lat_to, color = from_group),
    arrow = arrow(length = unit(0.2, "cm")), alpha = 0.6) +
  scale_color_viridis_c(name = "Group size") +
  geom_point(data = unique_points, aes(x = lon, y = lat), color = "black", size = 2) +
  geom_text_repel(data = unique_points, aes(x = lon, y = lat, label = locationName),
                  size = 3, max.overlaps = Inf) +
  coord_fixed() +
  theme_minimal() +
  labs(title = "3 hour (with singles)",
       x = "Longitude", y = "Latitude")




