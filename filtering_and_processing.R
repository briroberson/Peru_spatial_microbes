#This script loads in qiime files to create a filtered and rarefied phyloseq, loads in metadata, and calculates initial alpha and beta diversity metrics  


# Load Packages ----
library(tidyverse)
library(vegan)
library(phyloseq)
library(qiime2R)
library(mirlyn)



# Install Packages [as needed] ----

# # phyloseq: 
# source("https://raw.githubusercontent.com/joey711/phyloseq/master/inst/scripts/installer.R",
#        local = TRUE)
# 
# # qiime2R:
# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# 
# BiocManager::install("TreeSummarizedExperiment")
# 
# install.packages("remotes")
# remotes::install_github("jbisanz/qiime2R")
#
# # mirlyn:
#BiocManager::install("escamero/mirlyn")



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

# Load Phyloseqs ----

#16S: 
phy_16S <- qza_to_phyloseq("F:\\Research\\16S_Soil\\Jan25_table.qza", 
                       "F:\\Research\\16S_Soil\\Jan25_rooted-tree.qza", 
                       "F:\\Research\\16S_Soil\\Jan25_taxonomy.qza",
                       "F:\\Research\\16S_Soil\\formatted_metadata.tsv")
#18S: 
phy_18S <- qza_to_phyloseq("18S_0326_qiime/Peru_18S_0326_table.qza", 
                       "18S_0326_qiime/Peru_18S_0326_rooted-tree.qza", 
                       "18S_0326_qiime/Peru_18S_0326_taxonomy.qza",
                       "18sformatted_metadata.tsv")
#check: header names 
sample_variables(phy_16S)
sample_variables(phy_18S)



# Initial Processing ----

##16S: 

#look at the total number of ASVs each sample had
asv_all_16S<- data.frame(otu_table(phy_16S))
asv_tot_16S<-data.frame(colSums(asv_all_16S))

#filter only for the samples that had duplicates to compare number of ASVs
asv_tot_16S<- asv_tot_16S %>% 
  filter(row.names(asv_tot_16S) %in% c('X47', 'X49','X48','X50','X19','X19B','X20','X20B','X4','X4B','X23','X23B','X24','X24B','X16','X16B','X11','X11B','X12','X12B','X8','X8B','X7','X7B', 'X15', 'X15B','X3','X3B'))
#47 and 49 are paired and 48 and 50 are paired

#drop the samples that had the lower number of ASVs out of that duplicate pair
dup_phy_16S<- subset_samples(phy_16S, !row.names(phy_16S@sam_data) %in% c('47', '50','19B','20B','4B','23B','24','16','11B','12B','8','7','15','3'))

### format the heading names
taxa_data_16S<- as.data.frame(tax_table(dup_phy_16S)) #pull out taxa table
taxa_data_16S$Kingdom<- gsub("^.{0,3}", "", taxa_data$Kingdom) #remove the first three characters from Kingdom column
tax_table(dup_phy_16S)<- as.matrix(taxa_data_16S) #put it back into the phyloseq

#see how many mitochondria and chloroplasts there are
table(taxa_data_16S$Family)
table(taxa_data_16S$Order)
table(taxa_data_16S$Kingdom)
#78 Chloroplast and 898 mitochondria

### Filter out mitochondria, chloroplasts, and non bacteria from phyloseq object
filtered_phy_16S <- dup_phy_16S %>%
  subset_taxa(   
    Kingdom == "Bacteria" &  
      (Family  != "Mitochondria" | is.na(Family)) &  
      (Order   != "Chloroplast"| is.na(Order)))
#check: correct number removed 
dup_phy_16S
filtered_phy_16S


### Filter out singletons 
pruned_filtered_phy_16S<-prune_taxa(taxa_sums(filtered_phy_16S)>1, filtered_phy_16S) 
#check: print to compare 
pruned_filtered_phy_16S
filtered_phy_16S


### Filter out latrines that were switched AND the pos and neg controls
final_filtered_phy_16S<-subset_samples(pruned_filtered_phy_16S, 
                                   !latrine_trt_month %in% c("L83_latrine_wet", 'L83_control_wet', "L94_latrine_wet", 'L94_control_wet', "L62_control_wet", 'L62_latrine_wet') 
                                   & !is.na(latrine)) 
#check: correct number removed 
final_filtered_phy 
pruned_filtered_phy


###Save it as an RDS file so it can be easily loaded. at this point I recommend continuing
#through the rarefying step and save the rarefied file instead
saveRDS(final_filtered_phy_16S, file="F:\\Research\\16S_Soil\\RDS Files\\final_filtered_phy_silva") #use whatever file path for where you want to save it
final_filtered_phy_16S<-readRDS("F:\\Research\\16S_Soil\\RDS Files\\final_filtered_phy_silva")

######## Rarefying

### Plot histogram of number of reads per sample
reads_per_sample<- data.frame(sum=sample_sums(final_filtered_phy_16S))
ggplot(reads_per_sample, aes(x=sum))+
  geom_histogram(binwidth=2500)


### Plot rarefaction curves to determine sampling depth

otu.matrix = otu_table(final_filtered_phy_16S) 
otu.matrix = as.data.frame(t(otu.matrix))
sample_names = rownames(otu.matrix) 

otu.rarecurve = rarecurve(otu.matrix, step = 50, label = F)
abline(v=1559)
abline(v=2141)
abline(v=8993)
abline(v=3515)


### Rarefy 
mirl_object_500<- mirl(final_filtered_phy_16S, libsize=3705, set.seed=200, trimOTUs=T, replace=F, rep=500)

#make an empty object to put the ASV tables in
mirl_otu_500 <- vector("list", length(mirl_object_500))

#extract otu tables from each rarefied phyloseq and add to the empty object above
for (i in 1:length(mirl_object_500)){
  colnames(mirl_object_500[[i]]@otu_table) <- paste0(colnames(mirl_object_500[[i]]@otu_table))
  (mirl_otu_500[[i]] <- mirl_object_500[[i]]@otu_table)
}

#make metadata file with the correct samples (remove ones dropped during filtering)
sample_id<- data.frame(final_filtered_phy_16S@sam_data) 
sample_id$Samples<- row.names(sample_id)
sample_id<- sample_id %>% 
  filter(!Samples %in% c(5, 21, 127))

sample_id <- sample_id$Samples

#make empty list for each sample
average_counts_500 <- vector("list", length(sample_id))
#specify 500 reps 
rep_500<-1:500
#make empty list to hold 500 dataframes
iter_list_500<- vector('list', length(rep_500))

#loop to select columns from each rep, then average them and put them in new otu table
for (i in 1:length(sample_id) ){
  for (j in rep_500){
    iter_list_500[[j]]<-dplyr::select(as.data.frame(mirl_otu_500[[j]]),i) #this selects each individual iteration's otu table and 
    iter_list_500[[j]]$ASVname<- row.names(iter_list_500[[j]]) #this makes a column with asv names
  }
  
  sample_df_500<- reduce(iter_list_500[rep_500], full_join, by='ASVname') #this combines all the iterations of a sample into one dataframe
  sample_df_500[is.na(sample_df_500)]<-0 #make NAs into 0s
  row.names(sample_df_500)<- sample_df_500$ASVname #make row names the ASV names
  sample_df_500<- sample_df_500[,c(1, 3:(1+length(rep_500)))] #remove the ASV name column
  sample_average_500 <- data.frame(rowMeans(sample_df_500)) #calculate the mean of each row (which is the avg abundance on each ASV across iterations)
  #in this data frame, it has all the ASVs and each column is the same sample but each iteraiton of it. so sample 13, but 500 iterations.
  #then it averages the abundance of each ASV across each iteraion of sample 13. and then repeats this for each sample.
  colnames(sample_average_500) <- sample_id[[i]] #make the column name the sample number
  average_counts_500[[i]] <- sample_average_500 #put into list which has an element for each sample
}
average_count_df_500 <- do.call(cbind, average_counts_500)

#check: each have the rarefied number of ASVs
colSums(average_count_df_500)

write.csv(x=average_count_df_500, file="500rep_averaged_OTUtable.csv") #save as CSV

#add to phyloseq
mirl_phyloseq <- final_filtered_phy_16S
mirl_phyloseq@otu_table@.Data <- as.matrix(average_count_df_500)
#check: should print 'TRUE'
rowSums(mirl_phyloseq@otu_table)==rowSums(average_count_df_500) 


# Final phyloseq (filtered and rarefied) ----
#save the data as an RDS:
saveRDS(mirl_phyloseq, file="filt_rare_phy_16s.rds") 
filt_rare_phy_16s<-readRDS("filt_rare_phy_16s.rds")






















































































































