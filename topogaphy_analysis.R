# Examining effect of topographic variables on lat / ref microbial communities 


# Whitebox ----------------------------------------------------------------

# To install: 
whitebox::install_whitebox()

# Setup -------------------------------------------------------------------

# read in merged DSM (this is too large to be stored on github)

dsm <- 
  terra::rast(
    "C:\\Users\\lvbj3q\\Desktop\\bigdata\\crop_trial2.tif"
  )

library(whitebox)


wbt_init()

# Data processing ------------------------------------------------------


# Feature-preserving smoothing 

wbt_feature_preserving_smoothing(
  dem = dsm,
  output = "C:\\Users\\lvbj3q\\Desktop\\bigdata\\DSM_FPS_11_15_3.tif",
  filter = 11,
  norm_diff = 15,
  num_iter = 3
)

