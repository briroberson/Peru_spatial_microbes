######Camera trap vicuna movement
library(tidyverse)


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

###Shannon diversity
diversity(shannon_matrix, index = "shannon")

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

#run specaccum
acc_trapdays <- specaccum(comm_trapdays, method = "random", permutations = 1000)

#accumulation curve pooled for all locations
acc_trapdays_pooled <- specaccum(comm_trapdays, method = "random", permutations = 1000)

#convert to dataframe with 95% CI
acc_df_pooled <- data.frame(
  effort = acc_trapdays_pooled$sites,
  richness = acc_trapdays_pooled$richness,
  sd = acc_trapdays_pooled$sd
) %>%
  mutate(
    lower = richness - 1.96 * sd,
    upper = richness + 1.96 * sd
  )

#graph
ggplot(acc_df_pooled, aes(x = effort, y = richness)) +
  geom_ribbon(aes(ymin = lower, ymax = upper),
              fill = "lightblue", alpha = 0.4) +
  geom_line(color = "darkblue", size = 1.2) +
  labs(
    x = "Trap-days",
    y = "Species richness",
    title = "Species Accumulation Curve (All Cameras Pooled)"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold")
  )

###diversity estimator
estimator <- specpool(comm_trapdays, smallsample = TRUE)
estimator

#diversity estimator: birds only
#filter bird and mammal species
birds <- c(
  "Idiopsar speculifer", "Geospizopsis unicolor", "Muscisaxicola griseus",
  "Muscisaxicola cinereus", "Asthenes humilis", "Attagis gayi",
  "Cinclodes albiventris", "Buteo polyosoma", "Phalcoboenus megalopterus",
  "Muscisaxicola juninensis", "Muscisaxicola flavinucha",
  "Chloephaga melanoptera", "Thinocorus orbignyianus",
  "Tinamotis pentlandii", "Spinus atratus", "Geospizopsis plebejus",
  "Muscisaxicola maculirostris", "Falco femoralis", "Gallinago andina",
  "Muscisaxicola frontalis", "Muscisaxicola albilora",
  "Bubo magellanicus"
)

mammals <- c(
  "Lagidium viscacia", "Phyllotis osilae", "Lycalopex culpaeus",
  "Leopardus pajeros", "Vicugna vicugna", "Hippocamelus antisensis",
  "Leopardus jacobitus", "Chinchillula sahamae", "Puma concolor",
  "Lepus europaeus", "Calomys lepidus", "Punomys kofordi", "Auliscomys spp"
)

#Build matrices
obs_group_birdsmammals <- obs_full2 %>%
  mutate(
    group_new = case_when(
      scientificName %in% birds ~ "Birds",
      scientificName %in% mammals ~ "Mammals",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(group_new))

comm_group_birdsmammals <- list(
  Birds = comm_trapdays[, colnames(comm_trapdays) %in% birds, drop = FALSE],
  Mammals = comm_trapdays[, colnames(comm_trapdays) %in% mammals, drop = FALSE]
)

#bird diversity
estimator_birds <- specpool(comm_group_birdsmammals$Birds, smallsample = TRUE)
estimator_birds

#diversity estimator: mammals only
#filter mammal species
estimator_mammals <- specpool(comm_group_birdsmammals$Mammals, smallsample = TRUE)
estimator_mammals