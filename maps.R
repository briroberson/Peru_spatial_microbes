# Script for all maps for aim 2 ! 

theme<-theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"),
             axis.title.y = element_text(face="bold", size = 18, margin = margin(r = 10)), 
             axis.text.x = element_text(size = 16),
             axis.text.y = element_text(size = 16),
             axis.title.x = element_text(size = 18, face = "bold",color = "black"),
             plot.margin = unit(c(0.1,0.1,0,0.1),"cm") ,
             strip.text = element_text(face = "bold", size = 16), 
             legend.position = "none")

library(sf)
library(tidyverse)


# Read in latrine locations 

soil_points <- readRDS("soil_points.rds") %>%
  mutate(latrine = Name)
soil_points$latrine <- gsub("^([A-Za-z0-9]+)\\.$", "\\1", soil_points$latrine)
soil_points$latrine <- gsub("^L23\\s+", "L", soil_points$latrine)

soil_points_utm <- soil_points %>%
  st_transform(crs = 32719) #project to UTM to work in meters 



# WUF matrix & spatial dissimilarity  -------------------------------------

# Read in RDS WUF matrix files
wuf_mat_16s <- readRDS("rgm_wet_weighted_unifrac16s.rds")
wuf_mat_18s <- readRDS("rgm_wet_weighted_unifrac18s.rds")

# Process the WUF data - convert to df, remove self comparisons, and duplicate comparisons

wuf_mat_16s_df <- as.data.frame(as.table(wuf_mat_16s))
wuf_mat_18s_df <- as.data.frame(as.table(wuf_mat_18s))

colnames(wuf_mat_16s_df) <- c("Samp1", "Samp2", "Weighted_UniFrac")
colnames(wuf_mat_18s_df) <- c("Samp1", "Samp2", "Weighted_UniFrac")

wuf_mat_16s_df <- subset(wuf_mat_16s_df, Samp1 != Samp2)
wuf_mat_18s_df <- subset(wuf_mat_18s_df, Samp1 != Samp2)

wuf_mat_16s_df <- wuf_mat_16s_df[
  as.character(wuf_mat_16s_df$Samp1) < as.character(wuf_mat_16s_df$Samp2),
]
wuf_mat_18s_df <- wuf_mat_18s_df[
  as.character(wuf_mat_18s_df$Samp1) < as.character(wuf_mat_18s_df$Samp2),
]

# Join metadata to match sample names, including lat/ref info and removing lat/ref comparisons from same latrine

wuf_mat_16s_df <- wuf_mat_16s_df %>%
  mutate(
    Samp1 = as.character(Samp1),
    Samp2 = as.character(Samp2)
  ) %>%
  left_join(
    metadata_wet_16s %>%
      dplyr::select(SampleID, latrine, treatment) %>%
      distinct(),
    by = c("Samp1" = "SampleID")
  ) %>%
  rename(
    latrine1 = latrine,
    treatment1 = treatment
  ) %>%
  left_join(
    metadata_wet_16s %>%
      dplyr::select(SampleID, latrine, treatment) %>%
      distinct(),
    by = c("Samp2" = "SampleID")
  ) %>%
  rename(
    latrine2 = latrine,
    treatment2 = treatment
  ) %>%
  filter(latrine1 != latrine2)

wuf_mat_18s_df <- wuf_mat_18s_df %>%
  mutate(
    Samp1 = as.character(Samp1),
    Samp2 = as.character(Samp2)
  ) %>%
  left_join(
    metadata_wet_18s %>%
      dplyr::select(SampleID, latrine, treatment) %>%
      distinct(),
    by = c("Samp1" = "SampleID")
  ) %>%
  rename(
    latrine1 = latrine,
    treatment1 = treatment
  ) %>%
  left_join(
    metadata_wet_18s %>%
      dplyr::select(SampleID, latrine, treatment) %>%
      distinct(),
    by = c("Samp2" = "SampleID")
  ) %>%
  rename(
    latrine2 = latrine,
    treatment2 = treatment
  ) %>%
  filter(latrine1 != latrine2)

# Join latrine GPS coordinates (for both sites in each comparison)

wuf_mat_16s_df <- wuf_mat_16s_df %>%
  left_join(
    soil_points %>%
      dplyr::select(latrine, geometry) %>%
      rename(geometry1 = geometry),
    by = c("latrine1" = "latrine")
  ) %>%
  left_join(
    soil_points %>%
      dplyr::select(latrine, geometry) %>%
      rename(geometry2 = geometry),
    by = c("latrine2" = "latrine")
  )

wuf_mat_18s_df <- wuf_mat_18s_df %>%
  left_join(
    soil_points %>%
      dplyr::select(latrine, geometry) %>%
      rename(geometry1 = geometry),
    by = c("latrine1" = "latrine")
  ) %>%
  left_join(
    soil_points %>%
      dplyr::select(latrine, geometry) %>%
      rename(geometry2 = geometry),
    by = c("latrine2" = "latrine")
  )

#Or for latrines with cameras only
wuf_mat_16s_df <- wuf_mat_16s_df %>%
  left_join(
    soil_points %>%
      filter(cameras == "yes") %>%
      dplyr::select(latrine, geometry) %>%
      rename(geometry1 = geometry),
    by = c("latrine1" = "latrine")
  ) %>%
  left_join(
    soil_points %>%
      filter(cameras == "yes") %>%
      dplyr::select(latrine, geometry) %>%
      rename(geometry2 = geometry),
    by = c("latrine2" = "latrine")
  ) %>%
  filter(!is.na(geometry1), !is.na(geometry2))

wuf_mat_18s_df <- wuf_mat_18s_df %>%
  left_join(
    soil_points %>%
      filter(cameras == "yes") %>%
      dplyr::select(latrine, geometry) %>%
      rename(geometry1 = geometry),
    by = c("latrine1" = "latrine")
  ) %>%
  left_join(
    soil_points %>%
      filter(cameras == "yes") %>%
      dplyr::select(latrine, geometry) %>%
      rename(geometry2 = geometry),
    by = c("latrine2" = "latrine")
  ) %>%
  filter(!is.na(geometry1), !is.na(geometry2))




# Extract coordinates for plotting 
coords1 <- st_coordinates(wuf_mat_16s_df$geometry1)
coords2 <- st_coordinates(wuf_mat_16s_df$geometry2)

wuf_mat_16s_df <- wuf_mat_16s_df %>%
  mutate(
    x1 = coords1[,1],
    y1 = coords1[,2],
    x2 = coords2[,1],
    y2 = coords2[,2]
  )

coords1 <- st_coordinates(wuf_mat_18s_df$geometry1)
coords2 <- st_coordinates(wuf_mat_18s_df$geometry2)

wuf_mat_18s_df <- wuf_mat_18s_df %>%
  mutate(
    x1 = coords1[,1],
    y1 = coords1[,2],
    x2 = coords2[,1],
    y2 = coords2[,2]
  )

# Plot - latrines only 

ggplot() +
  geom_segment(
    data = wuf_mat_16s_df %>%
      filter(
        treatment1 == "latrine",
        treatment2 == "latrine"
      ),
    aes(
      x = x1, y = y1,
      xend = x2, yend = y2,
      color = Weighted_UniFrac
    ),
    alpha = 0.8,
    linewidth = 0.7
  ) +
  geom_point(
    data = wuf_mat_16s_df %>%
      filter(
        treatment1 == "latrine",
        treatment2 == "latrine"
      ) %>%
      dplyr::select(latrine1, x1, y1) %>%
      distinct(),
    aes(x = x1, y = y1),
    color = "black",
    size = 3
  ) +
  geom_text(
    data = wuf_mat_16s_df %>%
      filter(
        treatment1 == "latrine",
        treatment2 == "latrine"
      ) %>%
      dplyr::select(latrine1, x1, y1) %>%
      distinct(),
    aes(x = x1, y = y1, label = latrine1),
    nudge_y = 20,
    size = 3
  ) +
  scale_color_viridis_c(
    option = "turbo",
    name = "Weighted UniFrac dissimilarity"
  ) +
  coord_equal() +
  labs(title = "16s wet latrines", 
       x = "easting", 
       y = "northing") + 
  theme_bw()


ggplot() +
  geom_segment(
    data = wuf_mat_18s_df %>%
      filter(
        treatment1 == "latrine",
        treatment2 == "latrine"
      ),
    aes(
      x = x1, y = y1,
      xend = x2, yend = y2,
      color = Weighted_UniFrac
    ),
    alpha = 0.8,
    linewidth = 0.7
  ) +
  geom_point(
    data = wuf_mat_18s_df %>%
      filter(
        treatment1 == "latrine",
        treatment2 == "latrine"
      ) %>%
      dplyr::select(latrine1, x1, y1) %>%
      distinct(),
    aes(x = x1, y = y1),
    color = "black",
    size = 3
  ) +
  geom_text(
    data = wuf_mat_18s_df %>%
      filter(
        treatment1 == "latrine",
        treatment2 == "latrine"
      ) %>%
      dplyr::select(latrine1, x1, y1) %>%
      distinct(),
    aes(x = x1, y = y1, label = latrine1),
    nudge_y = 20,
    size = 3
  ) +
  scale_color_viridis_c(
    option = "turbo",
    name = "Weighted UniFrac dissimilarity"
  ) +
  coord_equal() +
  labs(title = "18s wet latrines", 
       x = "easting", 
       y = "northing") + 
  theme_bw()



# Plot - references only 

ggplot() +
  geom_segment(
    data = wuf_mat_16s_df %>%
      filter(
        treatment1 == "control",
        treatment2 == "control"
      ),
    aes(
      x = x1, y = y1,
      xend = x2, yend = y2,
      color = Weighted_UniFrac
    ),
    alpha = 0.8,
    linewidth = 0.7
  ) +
  geom_point(
    data = wuf_mat_16s_df %>%
      filter(
        treatment1 == "control",
        treatment2 == "control"
      ) %>%
      dplyr::select(latrine1, x1, y1) %>%
      distinct(),
    aes(x = x1, y = y1),
    color = "black",
    size = 3
  ) +
  geom_text(
    data = wuf_mat_16s_df %>%
      filter(
        treatment1 == "control",
        treatment2 == "control"
      ) %>%
      dplyr::select(latrine1, x1, y1) %>%
      distinct(),
    aes(x = x1, y = y1, label = latrine1),
    nudge_y = 20,
    size = 3
  ) +
  scale_color_viridis_c(
    option = "turbo",
    name = "Weighted UniFrac dissimilarity"
  ) +
  coord_equal() +
  labs(title = "16s wet controls", 
       x = "easting", 
       y = "northing") + 
  theme_bw()


ggplot() +
  geom_segment(
    data = wuf_mat_18s_df %>%
      filter(
        treatment1 == "control",
        treatment2 == "control"
      ),
    aes(
      x = x1, y = y1,
      xend = x2, yend = y2,
      color = Weighted_UniFrac
    ),
    alpha = 0.8,
    linewidth = 0.7
  ) +
  geom_point(
    data = wuf_mat_18s_df %>%
      filter(
        treatment1 == "control",
        treatment2 == "control"
      ) %>%
      dplyr::select(latrine1, x1, y1) %>%
      distinct(),
    aes(x = x1, y = y1),
    color = "black",
    size = 3
  ) +
  geom_text(
    data = wuf_mat_18s_df %>%
      filter(
        treatment1 == "control",
        treatment2 == "control"
      ) %>%
      dplyr::select(latrine1, x1, y1) %>%
      distinct(),
    aes(x = x1, y = y1, label = latrine1),
    nudge_y = 20,
    size = 3
  ) +
  scale_color_viridis_c(
    option = "turbo",
    name = "Weighted UniFrac dissimilarity"
  ) +
  coord_equal() +
  labs(title = "18s wet controls", 
       x = "easting", 
       y = "northing") + 
  theme_bw()

