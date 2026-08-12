#AIM 2a: Nearest-neighbor and cluster microbial communities

#Run diversity-calculations first to get diversity for each latrine

library(geoR)
library(sf)
library(tidyverse)
library(dplyr)
library(sp)
library(patchwork)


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

#Identify nearest neighbor latrines 
near_mat <- st_distance(soil_points_utm)
diag(near_mat) <- Inf #ignore diagonal self distances 
nearest <- apply(near_mat, 1, which.min) #find point with min dist 

nearest_latrines <- soil_points_utm %>%
  st_drop_geometry() %>%
  mutate(nearest_latrine = latrine[nearest],
    nearest_distance_m = as.numeric(near_mat[cbind(seq_len(nrow(.)), nearest)])) %>%
  dplyr::select(latrine, nearest_latrine, nearest_distance_m)


#Create location metadata df with sample info - separate for seasons because of different sample IDs

#Wet season
loc_metaW_16s <- metadata_wet2_16s %>%
  dplyr::select(-X) %>% #remove X index column
  left_join(soil_points_utm %>%
      mutate( X = st_coordinates(.)[, 1], 
               Y = st_coordinates(.)[, 2]  
      ) %>%
      st_drop_geometry() %>%
      dplyr::select(latrine, X, Y), by = "latrine") %>%
  left_join(nearest_latrines %>% dplyr::select(latrine, nearest_latrine, nearest_distance_m), by = "latrine")

loc_metaW_18s <- metadata_wet2_18s %>%
  dplyr::select(-X) %>% 
  left_join(soil_points %>%
              mutate( X = st_coordinates(.)[, 1], 
                      Y = st_coordinates(.)[, 2]  
              ) %>%
              st_drop_geometry() %>%
              dplyr::select(latrine, X, Y), by = "latrine") %>%
  left_join(nearest_latrines %>% dplyr::select(latrine, nearest_latrine, nearest_distance_m), by = "latrine")

#RGM Dry 
loc_metaRGMD_16s <- metaDryRGM2_16s %>%
  dplyr::select(-X) %>% 
  left_join(soil_points %>%
              mutate( X = st_coordinates(.)[, 1], 
                      Y = st_coordinates(.)[, 2]  
              ) %>%
              st_drop_geometry() %>%
              dplyr::select(latrine, X, Y), by = "latrine") %>%
  left_join(nearest_latrines %>% dplyr::select(latrine, nearest_latrine, nearest_distance_m), by = "latrine")

loc_metaRGMD_18s <- metaDryRGM2_18s %>%
  dplyr::select(-X) %>% 
  left_join(soil_points %>%
              mutate( X = st_coordinates(.)[, 1], 
                      Y = st_coordinates(.)[, 2]  
              ) %>%
              st_drop_geometry() %>%
              dplyr::select(latrine, X, Y), by = "latrine") %>%
  left_join(nearest_latrines %>% dplyr::select(latrine, nearest_latrine, nearest_distance_m), by = "latrine")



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

#Calculate wunifrac dists (there is a distance conflict if sf loaded, call phyloseq)

#Wet
wuf_wet_16s_lats <- phyloseq::distance(filt_rare_wet2_16s_lats, method = "wunifrac")
wuf_wet_16s_cont <- phyloseq::distance(filt_rare_wet2_16s_cont, method = "wunifrac")
wuf_wet_18s_lats <- phyloseq::distance(filt_rare_wet2_18s_lats, method = "wunifrac")
wuf_wet_18s_cont <- phyloseq::distance(filt_rare_wet2_18s_cont, method = "wunifrac")
#RGM Dry 
wuf_RGMD_16s_lats <- phyloseq::distance(filt_rare_RGMD_16s_lats, method = "wunifrac")
wuf_RGMD_16s_cont <- phyloseq::distance(filt_rare_RGMD_16s_cont, method = "wunifrac")
wuf_RGMD_18s_lats <- phyloseq::distance(filt_rare_RGMD_18s_lats, method = "wunifrac")
wuf_RGMD_18s_cont <- phyloseq::distance(filt_rare_RGMD_18s_cont, method = "wunifrac")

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

#Wet 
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

coordsW_18s_lats <- loc_metaW_18s %>%
  filter(treatment == 'latrine') %>%
  dplyr::select(SampleID, X, Y)
rownames(coordsW_18s_lats) <- coordsW_18s_lats$SampleID #move ID to rownames to match UW matrix 
coordsW_18s_lats <- coordsW_18s_lats %>%
  dplyr::select(X, Y)

coordsW_18s_cont <- loc_metaW_18s %>%
  filter(treatment == 'control') %>%
  dplyr::select(SampleID, X, Y)
rownames(coordsW_18s_cont) <- coordsW_18s_cont$SampleID #move ID to rownames to match UW matrix 
coordsW_18s_cont <- coordsW_18s_cont %>%
  dplyr::select(X, Y)

#RGM Dry 
coordsRGMD_16s_lats <- loc_metaRGMD_16s %>%
  filter(treatment == 'latrine') %>%
  dplyr::select(SampleID, X, Y)
rownames(coordsRGMD_16s_lats) <- coordsRGMD_16s_lats$SampleID #move ID to rownames to match UW matrix 
coordsRGMD_16s_lats <- coordsRGMD_16s_lats %>%
  dplyr::select(X, Y)

coordsRGMD_16s_cont <- loc_metaRGMD_16s %>%
  filter(treatment == 'control') %>%
  dplyr::select(SampleID, X, Y)
rownames(coordsRGMD_16s_cont) <- coordsRGMD_16s_cont$SampleID #move ID to rownames to match UW matrix 
coordsRGMD_16s_cont <- coordsRGMD_16s_cont %>%
  dplyr::select(X, Y)

coordsRGMD_18s_lats <- loc_metaRGMD_18s %>%
  filter(treatment == 'latrine') %>%
  dplyr::select(SampleID, X, Y)
rownames(coordsRGMD_18s_lats) <- coordsRGMD_18s_lats$SampleID #move ID to rownames to match UW matrix 
coordsRGMD_18s_lats <- coordsRGMD_18s_lats %>%
  dplyr::select(X, Y)

coordsRGMD_18s_cont <- loc_metaRGMD_18s %>%
  filter(treatment == 'control') %>%
  dplyr::select(SampleID, X, Y)
rownames(coordsRGMD_18s_cont) <- coordsRGMD_18s_cont$SampleID #move ID to rownames to match UW matrix 
coordsRGMD_18s_cont <- coordsRGMD_18s_cont %>%
  dplyr::select(X, Y)



#Create a matrix with pairwise geographic distances 

#Wet
geosW_16s_lats <- spDists(as.matrix(coordsW_16s_lats), longlat = FALSE) #keep meters as units
rownames(geosW_16s_lats) <- rownames(coordsW_16s_lats) #retain the sample IDs as rownames
colnames(geosW_16s_lats) <- rownames(coordsW_16s_lats) 

geosW_16s_cont <- spDists(as.matrix(coordsW_16s_cont), longlat = FALSE) 
rownames(geosW_16s_cont) <- rownames(coordsW_16s_cont) 
colnames(geosW_16s_cont) <- rownames(coordsW_16s_cont)

geosW_18s_lats <- spDists(as.matrix(coordsW_18s_lats), longlat = FALSE) 
rownames(geosW_18s_lats) <- rownames(coordsW_18s_lats) 
colnames(geosW_18s_lats) <- rownames(coordsW_18s_lats)

geosW_18s_cont <- spDists(as.matrix(coordsW_18s_cont), longlat = FALSE) 
rownames(geosW_18s_cont) <- rownames(coordsW_18s_cont) 
colnames(geosW_18s_cont) <- rownames(coordsW_18s_cont)

#RGM Dry 
geosRGMD_16s_lats <- spDists(as.matrix(coordsRGMD_16s_lats), longlat = FALSE) 
rownames(geosRGMD_16s_lats) <- rownames(coordsRGMD_16s_lats) 
colnames(geosRGMD_16s_lats) <- rownames(coordsRGMD_16s_lats)

geosRGMD_16s_cont <- spDists(as.matrix(coordsRGMD_16s_cont), longlat = FALSE) 
rownames(geosRGMD_16s_cont) <- rownames(coordsRGMD_16s_cont) 
colnames(geosRGMD_16s_cont) <- rownames(coordsRGMD_16s_cont)

geosRGMD_18s_lats <- spDists(as.matrix(coordsRGMD_18s_lats), longlat = FALSE) 
rownames(geosRGMD_18s_lats) <- rownames(coordsRGMD_18s_lats) 
colnames(geosRGMD_18s_lats) <- rownames(coordsRGMD_18s_lats)

geosRGMD_18s_cont <- spDists(as.matrix(coordsRGMD_18s_cont), longlat = FALSE) 
rownames(geosRGMD_18s_cont) <- rownames(coordsRGMD_18s_cont) 
colnames(geosRGMD_18s_cont) <- rownames(coordsRGMD_18s_cont)



#Format data for geoR package with the geographic distance and corresponding unifrac distance for each pair (sample 1 & sample 2)

#Wet 
idx <- lower.tri(geosW_16s_lats) #because this is a symmetrical matrix (i.e. includes A-B pair distances & B-A), keep lower triangle only with this index
vario_dataW_16s_lats <- data.frame( #create df with index 
  sample1 = rownames(geosW_16s_lats)[row(geosW_16s_lats)[idx]],
  sample2 = colnames(geosW_16s_lats)[col(geosW_16s_lats)[idx]],
  geographic_distance = geosW_16s_lats[idx],
  unifrac = uw_mat_wet_16s_lats[idx])

idx <- lower.tri(geosW_16s_cont) 
vario_dataW_16s_cont <- data.frame(
  sample1 = rownames(geosW_16s_cont)[row(geosW_16s_cont)[idx]],
  sample2 = colnames(geosW_16s_cont)[col(geosW_16s_cont)[idx]],
  geographic_distance = geosW_16s_cont[idx],
  unifrac = uw_mat_wet_16s_cont[idx])

idx <- lower.tri(geosW_18s_lats) 
vario_dataW_18s_lats <- data.frame(
  sample1 = rownames(geosW_18s_lats)[row(geosW_18s_lats)[idx]],
  sample2 = colnames(geosW_18s_lats)[col(geosW_18s_lats)[idx]],
  geographic_distance = geosW_18s_lats[idx],
  unifrac = uw_mat_wet_18s_lats[idx])

idx <- lower.tri(geosW_18s_cont) 
vario_dataW_18s_cont <- data.frame(
  sample1 = rownames(geosW_18s_cont)[row(geosW_18s_cont)[idx]],
  sample2 = colnames(geosW_18s_cont)[col(geosW_18s_cont)[idx]],
  geographic_distance = geosW_18s_cont[idx],
  unifrac = uw_mat_wet_18s_cont[idx])


# RGM Dry
idx <- lower.tri(geosRGMD_16s_lats)
vario_dataRGMD_16s_lats <- data.frame(
  sample1 = rownames(geosRGMD_16s_lats)[row(geosRGMD_16s_lats)[idx]],
  sample2 = colnames(geosRGMD_16s_lats)[col(geosRGMD_16s_lats)[idx]],
  geographic_distance = geosRGMD_16s_lats[idx],
  unifrac = uw_mat_RGMD_16s_lats[idx])

idx <- lower.tri(geosRGMD_16s_cont) 
vario_dataRGMD_16s_cont <- data.frame(
  sample1 = rownames(geosRGMD_16s_cont)[row(geosRGMD_16s_cont)[idx]],
  sample2 = colnames(geosRGMD_16s_cont)[col(geosRGMD_16s_cont)[idx]],
  geographic_distance = geosRGMD_16s_cont[idx],
  unifrac = uw_mat_RGMD_16s_cont[idx])

idx <- lower.tri(geosRGMD_18s_lats) 
vario_dataRGMD_18s_lats <- data.frame(
  sample1 = rownames(geosRGMD_18s_lats)[row(geosRGMD_18s_lats)[idx]],
  sample2 = colnames(geosRGMD_18s_lats)[col(geosRGMD_18s_lats)[idx]],
  geographic_distance = geosRGMD_18s_lats[idx],
  unifrac = uw_mat_RGMD_18s_lats[idx])

idx <- lower.tri(geosRGMD_18s_cont) 
vario_dataRGMD_18s_cont <- data.frame(
  sample1 = rownames(geosRGMD_18s_cont)[row(geosRGMD_18s_cont)[idx]],
  sample2 = colnames(geosRGMD_18s_cont)[col(geosRGMD_18s_cont)[idx]],
  geographic_distance = geosRGMD_18s_cont[idx],
  unifrac = uw_mat_RGMD_18s_cont[idx])





#plot to vizualize
ggplot(vario_dataRGMD_18s_lats, aes(x = geographic_distance, y = unifrac)) +
  geom_point(alpha = 0.4, size = 1) +
  labs(
    x = "Distance between samples (m)",
    y = "Weighted UniFrac dissimilarity") +
  theme_bw() +
  scale_x_continuous(
    breaks = seq(0, max(vario_dataRGMD_18s_lats$geographic_distance), by = 500) ) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.01) ) 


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

#Estimate starting parameters: 
nugget0_W16sL <- mean(vario_dataW_16s_lats$unifrac[
  vario_dataW_16s_lats$geographic_distance < quantile(
    vario_dataW_16s_lats$geographic_distance, 0.05)]) #mean of 5th percentile wufs 
sill0_W16sL <- max(vario_dataW_16s_lats$unifrac) - nugget0_W16sL #this is actually the partial sill 
#set range emperically by looking at graph 

#16s wet + RMGD lats: 100
#16s w cont: 2000
#18s W lats: 250 
#16s RGM cont: 1000
#18s RGM lats: 250
#18s w cont: 750
#18s RGM cont: 200

fit_spherical_W16sL <- optim(
  par = c(
    nugget = nugget0_W16sL,
    sill = sill0_W16sL,
    range = 100),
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
fit_spherical_W16sL$par

#DF with evenly spaced distances for plotting predicted model
curve_data_W16sL <- data.frame(
  geographic_distance = seq(
    min(vario_dataW_16s_lats$geographic_distance),
    max(vario_dataW_16s_lats$geographic_distance),
    length.out = 200 ))

#Predict wufs at each distance from the model
curve_data_W16sL$unifrac <- spherical_model(
  curve_data_W16sL$geographic_distance,
  nugget = fit_spherical_W16sL$par["nugget"],
  sill = fit_spherical_W16sL$par["sill"],
  range = fit_spherical_W16sL$par["range"])


nugget <- fit_spherical_W16sL$par["nugget"]
sill <- fit_spherical_W16sL$par["sill"]
range <- fit_spherical_W16sL$par["range"]

semivario_W16sL <- ggplot(vario_dataW_16s_lats, aes(x = geographic_distance, y = unifrac)) +
  geom_point(alpha = 0.3, size = 1) +
  geom_line(data = curve_data_W16sL, aes(x = geographic_distance, y = unifrac), color = "blue", linewidth = 1) +
  geom_hline(yintercept = nugget, linetype = "dashed", color = "red") +
  geom_hline(yintercept = nugget + sill, linetype = "dashed", color = "darkgreen") +
  geom_vline(xintercept = range, linetype = "dashed", color = "purple") +
  annotate("text", x = range, y = max(vario_dataW_16s_lats$unifrac),
    label = paste0("Range = ", round(range, 1), " m"), angle = 90, vjust = -0.5) + 
  annotate("text", x = max(vario_dataW_16s_lats$geographic_distance) * 0.7, y = nugget,
    label = paste0("Nugget = ", round(nugget, 3)), color = "red") + 
  annotate("text", x = max(vario_dataW_16s_lats$geographic_distance) * 0.7, y = nugget + sill,
    label = paste0("Sill = ", round(nugget + sill, 3)), color = "darkgreen") +
  labs(
    x = "Distance between samples (m)",
    y = "Weighted UniFrac dissimilarity",
    title = "16s wet latrines") +
  theme_bw() + 
  theme



# Nelder-Mead nonlinear algorithm to fit the semivariogram model (sensu King et al 2010)

#Estimate starting parameters: 
nugget0_W16sC <- mean(vario_dataW_16s_cont$unifrac[
  vario_dataW_16s_cont$geographic_distance < quantile(
    vario_dataW_16s_cont$geographic_distance, 0.05)]) #mean of 5th percentile wufs 
sill0_W16sC <- max(vario_dataW_16s_cont$unifrac) - nugget0_W16sC #this is actually the partial sill 
#set range emperically by looking at graph 

#16s wet + RMGD lats: 100
#16s w cont: 2000
#18s W lats: 250 
#16s RGM cont: 1000
#18s RGM lats: 250
#18s w cont: 750
#18s RGM cont: 200

fit_spherical_W16sC <- optim(
  par = c(
    nugget = nugget0_W16sC,
    sill = sill0_W16sC,
    range = 2000),
  fn = function(par) {
    predicted <- spherical_model(
      vario_dataW_16s_cont$geographic_distance, 
      nugget = par[1],
      sill = par[2],
      range = par[3])
    sum((vario_dataW_16s_cont$unifrac - predicted)^2)
  },
  method = "Nelder-Mead")

#View estmated parameters
fit_spherical_W16sC$par

#DF with evenly spaced distances for plotting predicted model
curve_data_W16sC <- data.frame(
  geographic_distance = seq(
    min(vario_dataW_16s_cont$geographic_distance),
    max(vario_dataW_16s_cont$geographic_distance),
    length.out = 200 ))

#Predict wufs at each distance from the model
curve_data_W16sC$unifrac <- spherical_model(
  curve_data_W16sC$geographic_distance,
  nugget = fit_spherical_W16sC$par["nugget"],
  sill = fit_spherical_W16sC$par["sill"],
  range = fit_spherical_W16sC$par["range"])


nugget <- fit_spherical_W16sC$par["nugget"]
sill <- fit_spherical_W16sC$par["sill"]
range <- fit_spherical_W16sC$par["range"]

semivario_W16sC <- ggplot(vario_dataW_16s_cont, aes(x = geographic_distance, y = unifrac)) +
  geom_point(alpha = 0.3, size = 1) +
  geom_line(data = curve_data_W16sC, aes(x = geographic_distance, y = unifrac), color = "blue", linewidth = 1) +
  geom_hline(yintercept = nugget, linetype = "dashed", color = "red") +
  geom_hline(yintercept = nugget + sill, linetype = "dashed", color = "darkgreen") +
  geom_vline(xintercept = range, linetype = "dashed", color = "purple") +
  annotate("text", x = range, y = max(vario_dataW_16s_cont$unifrac),
           label = paste0("Range = ", round(range, 1), " m"), angle = 90, vjust = -0.5) + 
  annotate("text", x = max(vario_dataW_16s_cont$geographic_distance) * 0.7, y = nugget,
           label = paste0("Nugget = ", round(nugget, 3)), color = "red") + 
  annotate("text", x = max(vario_dataW_16s_cont$geographic_distance) * 0.7, y = nugget + sill,
           label = paste0("Sill = ", round(nugget + sill, 3)), color = "darkgreen") +
  labs(
    x = "Distance between samples (m)",
    y = "Weighted UniFrac dissimilarity",
    title = "16s wet controls") +
  theme_bw() + 
  theme




y_min <- min(
  c(
    vario_dataW_16s_cont$unifrac,
    vario_dataW_16s_lats$unifrac,
    curve_data_W16sC$unifrac,
    curve_data_W16sL$unifrac
  ),
  na.rm = TRUE
)

y_max <- max(
  c(
    vario_dataW_16s_cont$unifrac,
    vario_dataW_16s_lats$unifrac,
    curve_data_W16sC$unifrac,
    curve_data_W16sL$unifrac
  ),
  na.rm = TRUE
)

y_limits <- c(
  y_min - 0.05 * (y_max - y_min),
  y_max + 0.05 * (y_max - y_min)
)


semivario_W16sC <- semivario_W16sC +
  coord_cartesian(ylim = y_limits)

semivario_W16sL <- semivario_W16sL +
  coord_cartesian(ylim = y_limits)



semivario_W16sC + semivario_W16sL





# Nelder-Mead nonlinear algorithm to fit the semivariogram model (sensu King et al 2010)
#Estimate starting parameters:
nugget0_W18sL <- mean(vario_dataW_18s_lats$unifrac[
  vario_dataW_18s_lats$geographic_distance < quantile(
    vario_dataW_18s_lats$geographic_distance, 0.05)]) #mean of 5th percentile wufs
sill0_W18sL <- max(vario_dataW_18s_lats$unifrac) - nugget0_W18sL #this is actually the partial sill
#set range emperically by looking at graph
#16s wet + RMGD lats: 100
#16s w cont: 2000
#18s W lats: 250
#16s RGM cont: 1000
#18s RGM lats: 250
#18s w cont: 750
#18s RGM cont: 200
fit_spherical_W18sL <- optim(
  par = c(
    nugget = nugget0_W18sL,
    sill = sill0_W18sL,
    range = 250),
  fn = function(par) {
    predicted <- spherical_model(
      vario_dataW_18s_lats$geographic_distance,
      nugget = par[1],
      sill = par[2],
      range = par[3])
    sum((vario_dataW_18s_lats$unifrac - predicted)^2)
  },
  method = "Nelder-Mead")
#View estmated parameters
fit_spherical_W18sL$par
#DF with evenly spaced distances for plotting predicted model
curve_data_W18sL <- data.frame(
  geographic_distance = seq(
    min(vario_dataW_18s_lats$geographic_distance),
    max(vario_dataW_18s_lats$geographic_distance),
    length.out = 200 ))
#Predict wufs at each distance from the model
curve_data_W18sL$unifrac <- spherical_model(
  curve_data_W18sL$geographic_distance,
  nugget = fit_spherical_W18sL$par["nugget"],
  sill = fit_spherical_W18sL$par["sill"],
  range = fit_spherical_W18sL$par["range"])
nugget <- fit_spherical_W18sL$par["nugget"]
sill <- fit_spherical_W18sL$par["sill"]
range <- fit_spherical_W18sL$par["range"]
semivario_W18sL <- ggplot(vario_dataW_18s_lats, aes(x = geographic_distance, y = unifrac)) +
  geom_point(alpha = 0.3, size = 1) +
  geom_line(data = curve_data_W18sL, aes(x = geographic_distance, y = unifrac), color = "blue", linewidth = 1) +
  geom_hline(yintercept = nugget, linetype = "dashed", color = "red") +
  geom_hline(yintercept = nugget + sill, linetype = "dashed", color = "darkgreen") +
  geom_vline(xintercept = range, linetype = "dashed", color = "purple") +
  annotate("text", x = range, y = max(vario_dataW_18s_lats$unifrac),
           label = paste0("Range = ", round(range, 1), " m"), angle = 90, vjust = -0.5) +
  annotate("text", x = max(vario_dataW_18s_lats$geographic_distance) * 0.7, y = nugget,
           label = paste0("Nugget = ", round(nugget, 3)), color = "red") +
  annotate("text", x = max(vario_dataW_18s_lats$geographic_distance) * 0.7, y = nugget + sill,
           label = paste0("Sill = ", round(nugget + sill, 3)), color = "darkgreen") +
  labs(
    x = "Distance between samples (m)",
    y = "Weighted UniFrac dissimilarity",
    title = "18s wet latrines") +
  theme_bw() +
  theme
# Nelder-Mead nonlinear algorithm to fit the semivariogram model (sensu King et al 2010)
#Estimate starting parameters:
nugget0_W18sC <- mean(vario_dataW_18s_cont$unifrac[
  vario_dataW_18s_cont$geographic_distance < quantile(
    vario_dataW_18s_cont$geographic_distance, 0.05)]) #mean of 5th percentile wufs
sill0_W18sC <- max(vario_dataW_18s_cont$unifrac) - nugget0_W18sC #this is actually the partial sill
#set range emperically by looking at graph
#16s wet + RMGD lats: 100
#16s w cont: 2000
#18s W lats: 250
#16s RGM cont: 1000
#18s RGM lats: 250
#18s w cont: 750
#18s RGM cont: 200
fit_spherical_W18sC <- optim(
  par = c(
    nugget = nugget0_W18sC,
    sill = sill0_W18sC,
    range = 750),
  fn = function(par) {
    predicted <- spherical_model(
      vario_dataW_18s_cont$geographic_distance,
      nugget = par[1],
      sill = par[2],
      range = par[3])
    sum((vario_dataW_18s_cont$unifrac - predicted)^2)
  },
  method = "Nelder-Mead")
#View estmated parameters
fit_spherical_W18sC$par
#DF with evenly spaced distances for plotting predicted model
curve_data_W18sC <- data.frame(
  geographic_distance = seq(
    min(vario_dataW_18s_cont$geographic_distance),
    max(vario_dataW_18s_cont$geographic_distance),
    length.out = 200 ))
#Predict wufs at each distance from the model
curve_data_W18sC$unifrac <- spherical_model(
  curve_data_W18sC$geographic_distance,
  nugget = fit_spherical_W18sC$par["nugget"],
  sill = fit_spherical_W18sC$par["sill"],
  range = fit_spherical_W18sC$par["range"])
nugget <- fit_spherical_W18sC$par["nugget"]
sill <- fit_spherical_W18sC$par["sill"]
range <- fit_spherical_W18sC$par["range"]
semivario_W18sC <- ggplot(vario_dataW_18s_cont, aes(x = geographic_distance, y = unifrac)) +
  geom_point(alpha = 0.3, size = 1) +
  geom_line(data = curve_data_W18sC, aes(x = geographic_distance, y = unifrac), color = "blue", linewidth = 1) +
  geom_hline(yintercept = nugget, linetype = "dashed", color = "red") +
  geom_hline(yintercept = nugget + sill, linetype = "dashed", color = "darkgreen") +
  geom_vline(xintercept = range, linetype = "dashed", color = "purple") +
  annotate("text", x = range, y = max(vario_dataW_18s_cont$unifrac),
           label = paste0("Range = ", round(range, 1), " m"), angle = 90, vjust = -0.5) +
  annotate("text", x = max(vario_dataW_18s_cont$geographic_distance) * 0.7, y = nugget,
           label = paste0("Nugget = ", round(nugget, 3)), color = "red") +
  annotate("text", x = max(vario_dataW_18s_cont$geographic_distance) * 0.7, y = nugget + sill,
           label = paste0("Sill = ", round(nugget + sill, 3)), color = "darkgreen") +
  labs(
    x = "Distance between samples (m)",
    y = "Weighted UniFrac dissimilarity",
    title = "18s wet controls") +
  theme_bw() +
  theme
y_min <- min(
  c(
    vario_dataW_18s_cont$unifrac,
    vario_dataW_18s_lats$unifrac,
    curve_data_W18sC$unifrac,
    curve_data_W18sL$unifrac
  ),
  na.rm = TRUE
)
y_max <- max(
  c(
    vario_dataW_18s_cont$unifrac,
    vario_dataW_18s_lats$unifrac,
    curve_data_W18sC$unifrac,
    curve_data_W18sL$unifrac
  ),
  na.rm = TRUE
)
y_limits <- c(
  y_min - 0.05 * (y_max - y_min),
  y_max + 0.05 * (y_max - y_min)
)
semivario_W18sC <- semivario_W18sC +
  coord_cartesian(ylim = y_limits)
semivario_W18sL <- semivario_W18sL +
  coord_cartesian(ylim = y_limits)
semivario_W18sC + semivario_W18sL















#Linear models between nearest neighbors 


#Richness
NN_rich_W_16s <- lmer(Observed ~ nearest_distance_m * treatment + (1|latrine), data = loc_metaW_16s)
summary(NN_rich_W_16s)
Anova(NN_rich_W_16s, type='III')
qqnorm(residuals(NN_rich_W_16s))



NN_rich_W_18s <- lmer(Observed ~ nearest_distance_m * treatment + (1|latrine), data = loc_metaW_18s)
summary(NN_rich_W_18s)
Anova(NN_rich_W_18s, type='III')
qqnorm(residuals(NN_rich_W_18s))


#Mantel test for correlation between pairwise distance and wuf distance matrices 

library(ade4)

#Convert to dist object for ade4
geodist_W_16s_cont <- as.dist(geosW_16s_cont)
wufdist_W_16s_cont <- as.dist(uw_mat_wet_16s_cont)
#Wet season 
mantel_W_16s_cont <- mantel.randtest(geodist_W_16s_cont, wufdist_W_16s_cont, nrepet = 1000)
mantel_W_16s_lats
plot(mantel_W_16s_lats)

#Would need to extract range from spherical model estimate, then extract unique pairwise distances from matrices: 
stopifnot(
  identical(
    rownames(geodist_RGMD_16s_cont),
    rownames(wufdist_RGMD_16s_cont)
  )
)


geo_vec <- geodist_RGMD_16s_cont[upper.tri(geodist_RGMD_16s_cont)]

wuf_vec <- wufdist_RGMD_16s_cont[upper.tri(wufdist_RGMD_16s_cont)]


#then to test at different distance thresholds 
mantel_results <- lapply(thresholds, function(threshold) {
  
  keep <- geo_vec <= threshold
  
  r <- cor(
    geo_vec[keep],
    wuf_vec[keep],
    method = "pearson"
  )
  
  data.frame(
    threshold = threshold,
    n_pairs = sum(keep),
    mantel_r = r
  )
})

mantel_results <- do.call(rbind, mantel_results)

mantel_results


#for a permutation based approach 
cumulative_mantel <- function(
    geo_mat,
    community_mat,
    thresholds,
    nrepet = 1000,
    seed = 123
) {
  
  # Check dimensions and sample names
  stopifnot(
    identical(rownames(geo_mat), rownames(community_mat))
  )
  
  set.seed(seed)
  
  n <- nrow(geo_mat)
  
  # Geographic distances from upper triangle
  geo_vec <- geo_mat[upper.tri(geo_mat)]
  
  # Indices corresponding to upper triangle
  upper_idx <- which(upper.tri(geo_mat), arr.ind = TRUE)
  
  results <- vector("list", length(thresholds))
  
  for (k in seq_along(thresholds)) {
    
    threshold <- thresholds[k]
    
    # Which sample pairs fall within this cumulative distance?
    keep <- geo_vec <= threshold
    
    observed <- cor(
      geo_vec[keep],
      community_mat[upper.tri(community_mat)][keep],
      method = "pearson"
    )
    
    # Permutation distribution
    perm_r <- numeric(nrepet)
    
    for (i in seq_len(nrepet)) {
      
      # Permute sample labels
      perm <- sample(seq_len(n))
      
      # Permuted community distance matrix
      perm_mat <- community_mat[perm, perm]
      
      # Extract corresponding pairwise distances
      perm_vec <- perm_mat[upper.tri(perm_mat)]
      
      # Mantel correlation for this threshold
      perm_r[i] <- cor(
        geo_vec[keep],
        perm_vec[keep],
        method = "pearson"
      )
    }
    
    # One-sided "greater" test
    p_value <- (sum(perm_r >= observed) + 1) /
      (nrepet + 1)
    
    results[[k]] <- data.frame(
      threshold = threshold,
      n_pairs = sum(keep),
      observed_r = observed,
      p_value = p_value
    )
  }
  
  do.call(rbind, results)
}
  
  mantel_cumulative <- cumulative_mantel(
    geo_mat = geodist_RGMD_16s_cont,
    community_mat = wufdist_RGMD_16s_cont,
    thresholds = thresholds,
    nrepet = 1000,
    seed = 123
  )
  
  mantel_cumulative







