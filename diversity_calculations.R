#This script loads in filtered and processed phyloseqs for initial diversity calculations 


# Load Packages ----
library(tidyverse)
library(vegan)
library(phyloseq)
library(qiime2R)
library(mirlyn)
library(lme4)
library(car)
library(bbmle)
library(lmtest)
library(ape)
library(indicspecies)
library(MASS)
library(ecole)
library(ANCOMBC)
library(emmeans)


# Load Metadata ----

#16S:
metadata_16S <- readr::read_tsv("peru-16s-sample-metadata2.tsv")

#18S:
metadata_18S <-readr::read_tsv("18sformatted_metadata.tsv")

#this is the elevation file
waypoints<- read.csv("waypoints.csv")
#chronosequence exposure classes 
chrono<- read.csv('soil_chronosequence_points.csv') 
#Vicuna RAI and vertebrate diversity 
critter<- read.csv("critter_diversity_richness_043026.csv")

# Load phyloseqs ----
filt_rare_phy_16s<-readRDS("filt_rare_phy_16s.rds")
filt_rare_phy_18s<-readRDS("filt_rare_phy_18s.rds")