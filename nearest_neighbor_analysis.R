#AIM 2a: Nearest-neighbor and cluster microbial communities

#Run diversity-calculations first to get diversity for each latrine

library(geoR)
library(sf)
library(tidyverse)
library(dplyr)
library(sp)
library(geoR)

#theme for plots
theme<-theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"),
             axis.title.y = element_text(face="bold", size = 18, margin = margin(r = 10)), 
             axis.text.x = element_text(size = 16),
             axis.text.y = element_text(size = 16),
             axis.title.x = element_text(size = 18, face = "bold",color = "black"),
             plot.margin = unit(c(0.1,0.1,0,0.1),"cm") ,
             strip.text = element_text(face = "bold", size = 16), 
             legend.position = "none")




#Read in latrine locations 
soil_points <- readRDS("soil_points.rds") %>%
  mutate(latrine = Name)
soil_points$latrine <- gsub("^([A-Za-z0-9]+)\\.$", "\\1", soil_points$latrine)
soil_points$latrine <- gsub("^L23\\s+", "L", soil_points$latrine)

soil_points_utm <- soil_points %>%
  st_transform(crs = 32719) #project to UTM to work in meters 

#Create location metadata df with sample info - separate for seasons because of different sample IDs

#Wet season
loc_metaW_16s <- metadata_wet2_16s %>%
  dplyr::select(-X) %>% #remove X index column
  left_join(soil_points_utm %>%
      mutate( X = st_coordinates(.)[, 1], 
               Y = st_coordinates(.)[, 2]  
      ) %>%
      st_drop_geometry() %>%
      dplyr::select(latrine, X, Y), by = "latrine")

loc_metaW_18s <- metadata_wet2_18s %>%
  dplyr::select(-X) %>% #remove X index column
  left_join(soil_points %>%
              mutate( X = st_coordinates(.)[, 1], 
                      Y = st_coordinates(.)[, 2]  
              ) %>%
              st_drop_geometry() %>%
              dplyr::select(latrine, X, Y), by = "latrine")

#RGM Dry 
loc_metaRGMD_16s <- metaDryRGM2_16s %>%
  dplyr::select(-X) %>% #remove X index column
  left_join(soil_points %>%
              mutate( X = st_coordinates(.)[, 1], 
                      Y = st_coordinates(.)[, 2]  
              ) %>%
              st_drop_geometry() %>%
              dplyr::select(latrine, X, Y), by = "latrine")

loc_metaRGMD_18s <- metaDryRGM2_18s %>%
  dplyr::select(-X) %>% #remove X index column
  left_join(soil_points %>%
              mutate( X = st_coordinates(.)[, 1], 
                      Y = st_coordinates(.)[, 2]  
              ) %>%
              st_drop_geometry() %>%
              dplyr::select(latrine, X, Y), by = "latrine")



### Calculating weighted UniFrac distances ###

#Subset phyloseqs to latrine and control

#Wet
filt_rare_wet2_16s_lats <- subset_samples(filt_rare_wet2_16s, treatment == "latrine")
filt_rare_wet2_16s_cont <- subset_samples(filt_rare_wet2_16s, treatment == "control")
filt_rare_wet2_18s_lats <- subset_samples(filt_rare_wet2_18s, treatment == "latrine")
filt_rare_wet2_18s_cont <- subset_samples(filt_rare_wet2_18s, treatment == "control")
#RGM Dry
filt_rare_RGMD_16s_lats <- subset_samples(filt_rare_RGMD_16s, treatment == "latrine")
filt_rare_RGMD_16s_cont <- subset_samples(filt_rare_RGMD_16s, treatment == "control")
filt_rare_RGMD_18s_lats <- subset_samples(filt_rare_RGMD_18s, treatment == "latrine")
filt_rare_RGMD_18s_cont <- subset_samples(filt_rare_RGMD_18s, treatment == "control")

#Calculate wunifrac dists

#Wet
wuf_wet_16s_lats <- distance(filt_rare_wet2_16s_lats, method = "wunifrac")
wuf_wet_16s_cont <- distance(filt_rare_wet2_16s_cont, method = "wunifrac")
wuf_wet_18s_lats <- distance(filt_rare_wet2_18s_lats, method = "wunifrac")
wuf_wet_18s_cont <- distance(filt_rare_wet2_18s_cont, method = "wunifrac")
#RGM Dry 
wuf_RGMD_16s_lats <- distance(filt_rare_RGMD_16s_lats, method = "wunifrac")
wuf_RGMD_16s_cont <- distance(filt_rare_RGMD_16s_cont, method = "wunifrac")
wuf_RGMD_18s_lats <- distance(filt_rare_RGMD_18s_lats, method = "wunifrac")
wuf_RGMD_18s_cont <- distance(filt_rare_RGMD_18s_cont, method = "wunifrac")

#Create a matrix with pairwise wuf dists

#Wet
uw_mat_wet_16s_lats <- as.matrix(wuf_wet_16s_lats)
uw_mat_wet_16s_cont <- as.matrix(wuf_wet_16s_cont)
uw_mat_wet_18s_lats <- as.matrix(wuf_wet_18s_lats)
uw_mat_wet_18s_cont <- as.matrix(wuf_wet_18s_cont)
#RGM Dry 
uw_mat_RGMD_16s_lats <- as.matrix(wuf_RGMD_16s_lats)
uw_mat_RGMD_16s_cont <- as.matrix(wuf_RGMD_16s_cont)
uw_mat_RGMD_18s_lats <- as.matrix(wuf_RGMD_18s_lats)
uw_mat_RGMD_18s_cont <- as.matrix(wuf_RGMD_18s_cont)


### Calculating geographic distances ###

#Make new df with unique sample ID and coordinates 
coordsW_16s_lats <- loc_metaW_16s %>%
  filter(treatment == 'latrine') %>%
  dplyr::select(SampleID, X, Y)
rownames(coordsW_16s_lats) <- coordsW_16s_lats$SampleID #move ID to rownames to match UW matrix 
coordsW_16s_lats <- coordsW_16s_lats %>%
  dplyr::select(X, Y)

coordsW_16s_cont <- loc_metaW_16s %>%
  filter(treatment == 'control') %>%
  dplyr::select(SampleID, X, Y)
rownames(coordsW_16s_cont) <- coordsW_16s_cont$SampleID #move ID to rownames to match UW matrix 
coordsW_16s_cont <- coordsW_16s_cont %>%
  dplyr::select(X, Y)




#Create a matrix with pairwise geographic distances 
geosW_16s_lats <- spDists(
  as.matrix(coordsW_16s_lats),
  longlat = FALSE) #keep meters as units
rownames(geosW_16s_lats) <- rownames(coordsW_16s_lats) #retain the sample IDs as rownames
colnames(geosW_16s_lats) <- rownames(coordsW_16s_lats)

geosW_16s_cont <- spDists(
  as.matrix(coordsW_16s_cont),
  longlat = FALSE) #keep meters as units
rownames(geosW_16s_cont) <- rownames(coordsW_16s_cont) #retain the sample IDs as rownames
colnames(geosW_16s_cont) <- rownames(coordsW_16s_cont)



#Format data for geoR package with the geographic distance and corresponding unifrac distance for each pair (sample 1 & sample 2)
idx <- lower.tri(geosW_16s_lats) #because this is a symmetrical matrix (i.e. includes A-B pair distances & B-A), keep lower triangle only 
vario_dataW_16s_lats <- data.frame(
  sample1 = rownames(geosW_16s_lats)[row(geosW_16s_lats)[idx]],
  sample2 = colnames(geosW_16s_lats)[col(geosW_16s_lats)[idx]],
  geographic_distance = geosW_16s_lats[idx],
  unifrac = uw_mat_wet_16s_lats[idx])

idx <- lower.tri(geosW_16s_cont) #because this is a symmetrical matrix (i.e. includes A-B pair distances & B-A), keep lower triangle only 
vario_dataW_16s_cont <- data.frame(
  sample1 = rownames(geosW_16s_cont)[row(geosW_16s_cont)[idx]],
  sample2 = colnames(geosW_16s_cont)[col(geosW_16s_cont)[idx]],
  geographic_distance = geosW_16s_cont[idx],
  unifrac = uw_mat_wet_16s_cont[idx])

#plot to vizualize
ggplot(vario_dataW_16s_cont, aes(x = geographic_distance, y = unifrac)) +
  geom_point(alpha = 0.4, size = 1) +
  labs(
    x = "Distance between samples (m)",
    y = "Weighted UniFrac dissimilarity", 
    title = "16s controls") +
  theme_classic()


### Modelling with a spherical variogram model ###

#Create a function of the spherical variogram model equation - this needs to be rerun each time
spherical_model <- function(h, nugget, sill, range) {
  gamma <- ifelse(
    h <= range,
    nugget + sill * (1.5 * (h / range) - 0.5 * (h / range)^3),
    nugget + sill)
   return(gamma)
}

# Nelder-Mead nonlinear algorithm to fit the semivariogram model (sensu King et al 2010)
#Based on visualizations, input a priori nugget, sill, and range values (these differ for each dataset)

#16s Wet Controls: 0.1, 0.25, 1000
#16s Wet Latrines: 0.1, 0.14, 250



fit_spherical <- optim(
  par = c(
    nugget = 0.1,
    sill = 0.14,
    range = 250),
  fn = function(par) {
    predicted <- spherical_model(
      vario_dataW_16s_lats$geographic_distance, 
      nugget = par[1],
      sill = par[2],
      range = par[3])
    sum((vario_dataW_16s_lats$unifrac - predicted)^2)
  },
  method = "Nelder-Mead")

#View estmated parameters
fit_spherical$par
range_m <- fit_spherical$par["range"]

#DF with evenly spaced distances for plotting predicted model
curve_data <- data.frame(
  geographic_distance = seq(
    min(vario_dataW_16s_lats$geographic_distance),
    max(vario_dataW_16s_lats$geographic_distance),
    length.out = 200 ))

#Predict wufs at each distance from the model
curve_data$unifrac <- spherical_model(
  curve_data$geographic_distance,
  nugget = fit_spherical$par["nugget"],
  sill = fit_spherical$par["sill"],
  range = fit_spherical$par["range"])


nugget <- fit_spherical$par["nugget"]
sill <- fit_spherical$par["sill"]
range <- fit_spherical$par["range"]

ggplot(vario_dataW_16s_lats,
       aes(x = geographic_distance, y = unifrac)) +
  geom_point(alpha = 0.3, size = 1) +
  
  # fitted spherical curve
  geom_line(
    data = curve_data,
    aes(x = geographic_distance, y = unifrac),
    color = "blue",
    linewidth = 1
  ) +
  
  # nugget line
  geom_hline(
    yintercept = nugget,
    linetype = "dashed",
    color = "red"
  ) +
  
  # sill line (nugget + sill)
  geom_hline(
    yintercept = nugget + sill,
    linetype = "dashed",
    color = "darkgreen"
  ) +
  
  # range line
  geom_vline(
    xintercept = range,
    linetype = "dashed",
    color = "purple"
  ) +
  
  annotate(
    "text",
    x = range,
    y = max(vario_dataW_16s_cont$unifrac),
    label = paste0("Range = ", round(range, 1), " m"),
    angle = 90,
    vjust = -0.5
  ) +
  
  annotate(
    "text",
    x = max(vario_dataW_16s_cont$geographic_distance) * 0.7,
    y = nugget,
    label = paste0("Nugget = ", round(nugget, 3)),
    color = "red"
  ) +
  
  annotate(
    "text",
    x = max(vario_dataW_16s_cont$geographic_distance) * 0.7,
    y = nugget + sill,
    label = paste0("Sill = ", round(nugget + sill, 3)),
    color = "darkgreen"
  ) +
  
  labs(
    x = "Distance between samples (m)",
    y = "Weighted UniFrac dissimilarity",
    title = "16s latrines"
  ) +
  theme_bw() + 
  theme

