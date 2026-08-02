#This script loads in filtered and processed phyloseqs and metadata files for diversity calculations 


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


# Load Metadata & alpha diversity, process ----
metadata_filt_16s <- read.csv("16s_metadata_filt.csv")
metadata_filt_18s <- read.csv("18s_metadata_filt.csv")


#Factor the variables in the models and scale elevation
metadata_filt_16s <- metadata_filt_16s %>% 
  mutate(treatment=as.factor(treatment), soilAge=as.factor(soilAge), 
         class=factor(class, levels=c('LIA', 'LIA-1931','1931-1962','1984-2024'))) %>% 
  mutate(elevation_sc= scale(elevation))
names(metadata_filt_16s)

metadata_filt_18s <- metadata_filt_18s %>% 
  mutate(treatment=as.factor(treatment), soilAge=as.factor(soilAge), 
         class=factor(class, levels=c('LIA', 'LIA-1931','1931-1962','1984-2024'))) %>% 
  mutate(elevation_sc= scale(elevation))
names(metadata_filt_18s)

#Wet season subsets
metadata_wet_16s<- metadata_filt_16s %>% 
  filter(`month.collected`=='wet')
metadata_wet_18s<- metadata_filt_18s %>% 
  filter(`month.collected`=='wet')

#RGM subsets 
metadata_RGM_16s<-metadata_filt_16s %>% 
  filter(soilAge=='rgm')
metadata_RGM_18s<-metadata_filt_18s %>% 
  filter(soilAge=='rgm')

#RGM dry subsets 
metadata_RGMD_16s<- metadata_filt_16s %>% 
  filter(soilAge=='rgm' & `month.collected`=='dry')
#RGM dry subsets 
metadata_RGMD_18s<- metadata_filt_18s %>% 
  filter(soilAge=='rgm' & `month.collected`=='dry')


# Load phyloseqs & process for beta diversity ----
filt_rare_phy_16s<-readRDS("filt_rare_phy_16s.rds")
filt_rare_phy_18s<-readRDS("filt_rare_phy_18s.rds")


##16S filtered phyloseq and beta diversity calculations 

### NECESSARY Reroot the tree.----
ps_tree<- phy_tree(filt_rare_phy_16s) #put tree into an object
is.binary(ps_tree) #asking if it is binary. if false, go to next step

phy_tree(filt_rare_phy_16s)<-multi2di(ps_tree) #fix the tree and put it back in the phyloseq
is.binary(phy_tree(filt_rare_phy_16s)) #check if it's binary, should be true

#factor metadata & create class x treatment column 
metadata_factored_16s<- metadata_filt_16s
metadata_factored_16s$treatment<- as.factor(metadata_factored_16s$treatment)
metadata_factored_16s$soilAge<- as.factor(metadata_factored_16s$soilAge)
metadata_factored_16s$`month.collected`<- as.factor(metadata_factored_16s$`month.collected`)
metadata_factored_16s$trt_month<- as.factor(metadata_factored_16s$trt_month)
metadata_factored_16s$trt_soilAge<- as.factor(metadata_factored_16s$trt_soilAge)
metadata_factored_16s$class<- factor(metadata_factored_16s$class, levels=c('LIA','LIA-1931','1931-1962','1984-2024'))
metadata_factored_16s$trt_class<- factor(paste(metadata_factored_16s$treatment, metadata_factored_16s$class, sep='_'), 
                                     levels=c('control_LIA','latrine_LIA','control_LIA-1931','latrine_LIA-1931','control_1931-1962','latrine_1931-1962','control_1984-2024','latrine_1984-2024'))


#Select one methodological replicate 
filt_rare_rep2_16s<- subset_samples(filt_rare_phy_16s, replicate %in% (2))

#Make a dataframe that has the original and new asv names for convenience
taxa<- as.data.frame(tax_table(filt_rare_rep2_16s)) #pull out taxa table
tree<- phy_tree(filt_rare_rep2_16s) #pull out the tree
sum(tree$tip.label==row.names(taxa)) #make sure tips are in same order as taxa
#if using replicate 2, it should print 28372 (because that's how many asvs there are
## and so that tells us that the tree tips are in the same order of the taxa table)

#put original names into df
both_names<- data.frame(original=rownames(taxa)) #use both_names to look up the original qiime2 asv name
rownames(taxa)<- paste('ASV', seq(1,28372,1), sep='_') #rename asvs in taxa table and add to df
both_names$number<- rownames(taxa)
asvfull<- otu_table(filt_rare_rep2_16s) #take out asv table and rename that too
rownames(asvfull)<- paste('ASV', seq(1,28372,1), sep='_')
tax<- tax_table(as.matrix(taxa)) #convert them into matrix to put back into phyloseq
otu<- otu_table(as.matrix(asvfull), taxa_are_rows = T)
sample<- sample_data(filt_rare_rep2_16s)
tree$tip.label<- paste('ASV', seq(1,28372,1), sep='_') #rename the tree tips too

#put all this back into phyloseq so ASVs now have a normal number name
rep2_named_phy_16s<- phyloseq(otu, tax, sample, tree)
#this is the phyloseq we will use

#Data subsets 

#Wet season
metadata_wet2_16s<- metadata_factored_16s %>% 
  filter(`month.collected`=='wet' & replicate==2)
filt_rare_wet2_16s<- subset_samples(rep2_named_phy_16s, `month.collected` %in% ('wet'))
#reorder the metadata to match the order of the phyloseq
samp<- sample_data(filt_rare_wet2_16s) #pull out data from phyloseq
metadata_wet2_16s<-metadata_wet2_16s[ order(match(metadata_wet2_16s$`SampleID`, row.names(samp))), ]

#RGM 
metadata_RGM2_16s<- metadata_factored_16s %>% 
  filter(soilAge=='rgm', replicate==2) 
filt_rare_RGM2_16s<- rep2_named_phy_16s%>% 
  subset_samples(soilAge %in% ('rgm')) %>% 
  subset_samples(replicate %in% (2)) 
#order samples
sampR<- sample_data(filt_rare_RGM2_16s) #pull out data from phyloseq
metadata_RGM2_16s<-metadata_RGM2_16s[order(match(metadata_RGM2_16s$`SampleID`, row.names(sampR))), ]

#RGM dry
filt_rare_RGMD_16s<- subset_samples(filt_rare_RGM2_16s, `month.collected` %in% ('dry'))
metaDryRGM2_16s <- metadata_RGM2_16s %>% 
  filter(`month.collected`=='dry') 
#order samples
sampRd<- sample_data(filt_rare_RGMD_16s) #pull out data from phyloseq
metaDryRGM2_16s<-metaDryRGM2_16s[order(match(metaDryRGM2_16s$`SampleID`, row.names(sampRd))), ]




##18S filtered phyloseq and beta diversity calculations 

### NECESSARY Reroot the tree.----
ps_tree<- phy_tree(filt_rare_phy_18s) #put tree into an object
is.binary(ps_tree) #asking if it is binary. if false, go to next step
phy_tree(filt_rare_phy_18s)<-multi2di(ps_tree) #fix the tree and put it back in the phyloseq
is.binary(phy_tree(filt_rare_phy_18s)) #check if it's binary, should be true

#factor metadata & create class x treatment column 
metadata_factored_18s<- metadata_filt_18s
metadata_factored_18s$treatment<- as.factor(metadata_factored_18s$treatment)
metadata_factored_18s$soilAge<- as.factor(metadata_factored_18s$soilAge)
metadata_factored_18s$`month.collected`<- as.factor(metadata_factored_18s$`month.collected`)
metadata_factored_18s$trt_month<- as.factor(metadata_factored_18s$trt_month)
metadata_factored_18s$trt_soilAge<- as.factor(metadata_factored_18s$trt_soilAge)
metadata_factored_18s$class<- factor(metadata_factored_18s$class, levels=c('LIA','LIA-1931','1931-1962','1984-2024'))
metadata_factored_18s$trt_class<- factor(paste(metadata_factored_18s$treatment, metadata_factored_18s$class, sep='_'), 
                                     levels=c('control_LIA','latrine_LIA','control_LIA-1931','latrine_LIA-1931','control_1931-1962','latrine_1931-1962','control_1984-2024','latrine_1984-2024'))

#filter out second methodological replicate 
filt_rare_rep2_18s <- subset_samples(filt_rare_phy_18s, replicate==1 |row.names(filt_rare_phy_18s@sam_data) %in% c('10', '14') )
#change to include samples dropped during rarefy
sample_names(filt_rare_rep2_18s) #check

#Make a dataframe that has the original and new asv names for convenience
taxa<- as.data.frame(tax_table(filt_rare_rep2_18s)) #pull out taxa table
tree<- phy_tree(filt_rare_rep2_18s) #pull out the tree
sum(tree$tip.label==row.names(taxa)) #make sure tips are in same order as taxa

#put original names into df
both_names<- data.frame(original=rownames(taxa)) #use both_names to look up the original qiime2 asv name
rownames(taxa)<- paste('ASV', seq(1,21724,1), sep='_') #rename asvs in taxa table and add to df
both_names$number<- rownames(taxa)
asvfull<- otu_table(filt_rare_rep2_18s) #take out asv table and rename that too
rownames(asvfull)<- paste('ASV', seq(1,21724,1), sep='_')
tax<- tax_table(as.matrix(taxa)) #convert them into matrix to put back into phyloseq
otu<- otu_table(as.matrix(asvfull), taxa_are_rows = T)
sample<- sample_data(filt_rare_rep2_18s)
tree$tip.label<- paste('ASV', seq(1,21724,1), sep='_') #rename the tree tips too

#put all this back into phyloseq so ASVs now have a normal number name
rep2_named_phy_18s<- phyloseq(otu, tax, sample, tree)
#this is the phyloseq we will use

#Data subsets 

#Wet season
metadata_wet2_18s <- metadata_factored_18s %>% 
  filter((`month.collected` == 'wet' & replicate == 1))
filt_rare_wet2_18s<- subset_samples(rep2_named_phy_18s, `month.collected` %in% ('wet'))
#reorder the metadata to match the order of the phyloseq
samp<- sample_data(filt_rare_wet2_18s) #pull out data from phyloseq
metadata_wet2_18s<-metadata_wet2_18s[ order(match(metadata_wet2_18s$`SampleID`, row.names(samp))), ]
#check both match 
sample_names(filt_rare_wet2_18s)
metadata_wet2_18s$SampleID

#RGM
metadata_RGM2_18s<- metadata_factored_18s %>% 
  filter(soilAge=='rgm' & (replicate==1 | `SampleID` %in% c('10','14'))) 
filt_rare_RGM2_18s<- rep2_named_phy_18s%>% 
  subset_samples(soilAge %in% ('rgm'))
#order samples
sampR<- sample_data(filt_rare_RGM2_18s) #pull out data from phyloseq
metadata_RGM2_18s<-metadata_RGM2_18s[order(match(metadata_RGM2_18s$`SampleID`, row.names(sampR))), ]
#check both match 
sample_names(filt_rare_RGM2_18s)
metadata_RGM2_18s$SampleID

#RGM dry
filt_rare_RGMD_18s<- subset_samples(filt_rare_RGM2_18s, `month.collected` %in% ('dry'))
metaDryRGM2_18s <- metadata_RGM2_18s %>% 
  filter(`month.collected`=='dry') 
#order samples
sampRd<- sample_data(filt_rare_RGMD_18s) #pull out data from phyloseq
metaDryRGM2_18s<-metaDryRGM2_18s[order(match(metaDryRGM2_18s$`SampleID`, row.names(sampRd))), ]

























