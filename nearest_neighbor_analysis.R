#AIM 2a: Nearest-neighbor and cluster microbial communities

#Run diversity-calculations first to get diversity for each latrine

library(geoR)
library(sf)
library(tidyverse)
library(dplyr)
library(sp)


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
nugget0 <- mean(vario_dataRGMD_16s_cont$unifrac[
  vario_dataRGMD_16s_cont$geographic_distance < quantile(
    vario_dataRGMD_16s_cont$geographic_distance, 0.05)]) #mean of 5th percentile wufs 
sill0 <- max(vario_dataRGMD_16s_cont$unifrac) - nugget0 #this is actually the partial sill 
#set range emperically by looking at graph 

#16s wet + RMGD lats: 100
#16s w cont: 2000
#18s W lats: 250 
#16s RGM cont: 1000
#18s RGM lats: 250
#18s w cont: 750
#18s RGM cont: 200

fit_spherical <- optim(
  par = c(
    nugget = nugget0,
    sill = sill0,
    range = 1000),
  fn = function(par) {
    predicted <- spherical_model(
      vario_dataRGMD_16s_cont$geographic_distance, 
      nugget = par[1],
      sill = par[2],
      range = par[3])
    sum((vario_dataRGMD_16s_cont$unifrac - predicted)^2)
  },
  method = "Nelder-Mead")

#View estmated parameters
fit_spherical$par

#DF with evenly spaced distances for plotting predicted model
curve_data <- data.frame(
  geographic_distance = seq(
    min(vario_dataRGMD_16s_cont$geographic_distance),
    max(vario_dataRGMD_16s_cont$geographic_distance),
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

ggplot(vario_dataRGMD_16s_cont, aes(x = geographic_distance, y = unifrac)) +
  geom_point(alpha = 0.3, size = 1) +
  geom_line(data = curve_data, aes(x = geographic_distance, y = unifrac), color = "blue", linewidth = 1) +
  geom_hline(yintercept = nugget, linetype = "dashed", color = "red") +
  geom_hline(yintercept = nugget + sill, linetype = "dashed", color = "darkgreen") +
  geom_vline(xintercept = range, linetype = "dashed", color = "purple") +
  annotate("text", x = range, y = max(vario_dataRGMD_16s_cont$unifrac),
    label = paste0("Range = ", round(range, 1), " m"), angle = 90, vjust = -0.5) + 
  annotate("text", x = max(vario_dataRGMD_16s_cont$geographic_distance) * 0.7, y = nugget,
    label = paste0("Nugget = ", round(nugget, 3)), color = "red") + 
  annotate("text", x = max(vario_dataRGMD_16s_cont$geographic_distance) * 0.7, y = nugget + sill,
    label = paste0("Sill = ", round(nugget + sill, 3)), color = "darkgreen") +
  labs(
    x = "Distance between samples (m)",
    y = "Weighted UniFrac dissimilarity",
    title = "16s RGM Dry controls") +
  theme_bw() + 
  theme

