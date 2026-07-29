#AIM 2a: Nearest-neighbor and cluster microbial communities


#Run diversity-calculations first to get diversity for each latrine

library(geoR)
library(sf)
library(tidyverse)
library(dplyr)

#Read in latrine locations 
soil_points <- readRDS("soil_points.rds")
soil_points$Name <- gsub("^([A-Za-z0-9]+)\\.$", "\\1", soil_points$Name)
soil_points$Name <- gsub("^L23\\s+", "L", soil_points$Name)

### Identifying nearest neighbors + distances ###

#Calculate a matrix with pairwise distances between each latrine 
dist_matrix <- st_distance(soil_points)
diag(dist_matrix) <- Inf #Replace self-self distances with Inf

nearest_index <- apply(dist_matrix, 1, which.min) #Identify closest point for each latrine
nearest_name <- soil_points$Name[nearest_index] #Grab name of nearest latrine
nearest_distance <- apply(dist_matrix, 1, min) #Grab distance of nearest latrine

nearest_neighbors <- soil_points %>%
  dplyr::select(Name, geometry)
nearest_neighbors$neighbor <- nearest_name
nearest_neighbors$nn_dist <- as.numeric(nearest_distance)

#See what it looks like 
ggplot() +
  geom_sf(data = nearest_neighbors) +
  geom_segment(data = data.frame(
      x1 = st_coordinates(nearest_neighbors)[,1],
      y1 = st_coordinates(nearest_neighbors)[,2],
      x2 = st_coordinates(nearest_neighbors)[nearest_index,1],
      y2 = st_coordinates(nearest_neighbors)[nearest_index,2]),
  aes(x=x1, y=y1, xend=x2, yend=y2), color="red") +
  theme_bw()

