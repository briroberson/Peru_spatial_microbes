
# Flow connection beta diversity ------------------------------------------

# Setup -------------------------------------------------------------------

library(geoR)
library(sf)
library(tidyverse)
library(dplyr)
library(sp)
library(patchwork)
library(ade4)

# Run diversity_calculations script first to get working microbe diversity objects:
source("diversity_calculations.R")

# theme for plots
theme <- theme(plot.title = element_text(size = 18, hjust = 0.5, face = "bold"),
               axis.title.y = element_text(face="bold", size = 18, margin = margin(r = 10)), 
               axis.text.x = element_text(size = 16),
               axis.text.y = element_text(size = 16),
               axis.title.x = element_text(size = 18, face = "bold",color = "black"),
               plot.margin = unit(c(0.1,0.1,0,0.1),"cm") ,
               strip.text = element_text(face = "bold", size = 16))


# read in topographic info 
lat_topo <- read_csv(
  "latrine_topo_means_15m.csv"
)

lat_topo %>%
  group_by(flow_id)

























































